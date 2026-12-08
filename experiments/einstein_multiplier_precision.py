"""Multiprecision preservation on frozen finite ADM input matrices."""

import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
from mpmath.libmp import from_man_exp, round_nearest


def exact_matrix_product(left, right):
    """Accumulate the dyadic dot products exactly and round once at mp.prec."""
    def integers(matrix):
        entries = [value._mpf_ for value in matrix]
        exponent = min((exp for _, man, exp, _ in entries if man), default=0)
        coefficients = [(-man if sign else man) << (exp - exponent) if man else 0
                        for sign, man, exp, _ in entries]
        return np.array(coefficients, dtype=object).reshape(matrix.rows, matrix.cols), exponent

    a, ea = integers(left)
    b, eb = integers(right)
    result = mp.zeros(left.rows, right.cols)
    for (i, j), coefficient in np.ndenumerate(a @ b):
        if coefficient:
            result[i, j] = mp.make_mpf(from_man_exp(coefficient, ea + eb, mp.mp.prec, round_nearest))
    return result


def resolve_multiplier_image(mapping, cutoff, product):
    """Certify a seeded multiplier image, with a full mp eigensystem on failure."""
    _, singular, right = np.linalg.svd(np.asarray(mapping.tolist(), dtype=float),
                                       full_matrices=False)
    rank = np.count_nonzero(singular > float(cutoff))
    if 0 < rank < min(mapping.rows, mapping.cols):
        directions = mp.matrix(right[:rank].T.tolist())
        for _ in range(3):
            directions = product(directions,
                                 mp.cholesky(product(directions.T, directions)).T**-1)
            directions = product(mapping.T, product(mapping, directions))
        directions = product(directions, mp.cholesky(product(directions.T, directions)).T**-1)
        image = product(mapping, directions)
        small = product(image.T, image)
        leakage = product(mapping.T, image) - product(directions, small)
        remainder = mapping - product(image, directions.T)
        bound = mp.norm(remainder)
        values, vectors = mp.eigsy(small)
        if values[0] > cutoff**2 and bound < cutoff:
            gap = values[0] - bound**2
            if mp.norm(leakage) < gap * mp.eps**mp.mpf(".75"):
                resolved = product(image, vectors)
                for i, value in enumerate(values):
                    resolved[:, i] /= mp.sqrt(value)
                return resolved, bound, mp.sqrt(values[0])
    values, vectors = mp.eigsy(product(mapping.T, mapping))
    active = [i for i, value in enumerate(values) if value > cutoff**2]
    resolved = mp.zeros(mapping.rows, len(active))
    for k, i in enumerate(active):
        resolved[:, k] = (mapping @ vectors[:, i]) / mp.sqrt(values[i])
    discarded = len(values) - len(active)
    bound = mp.sqrt(max(mp.mpf(0), values[discarded - 1])) if discarded else mp.mpf(0)
    return resolved, bound, mp.sqrt(values[active[0]]) if active else mp.mpf(0)


def orthonormal_primary_rows(rows, cutoff, exact_products):
    """Use pivoted rows only when their multiprecision span certifies the rank."""
    if exact_products:
        from scipy.linalg import qr

        values = np.asarray(rows.tolist(), dtype=float)
        singular = np.linalg.svd(values, compute_uv=False)
        rank = np.count_nonzero(singular > float(cutoff))
        if rank:
            _, _, order = qr(values.T, mode="economic", pivoting=True)
            selected = mp.matrix([rows[int(index), :].tolist()[0] for index in order[:rank]])
            inverse = mp.cholesky(exact_matrix_product(selected, selected.T))**-1
            basis = exact_matrix_product(inverse, selected)
            remainder = rows-exact_matrix_product(exact_matrix_product(rows, basis.T), basis)
            if mp.norm(remainder) < cutoff and mp.norm(inverse)*cutoff < 1:
                return basis
    _, singular, right = mp.svd(rows)
    return right[:sum(value > cutoff for value in singular), :]


def primary_null_basis(matrix, cutoff):
    span = orthonormal_primary_rows(matrix, cutoff, True)
    if not span.rows:
        return mp.eye(matrix.cols)
    if span.rows == matrix.cols:
        return mp.zeros(0, matrix.cols)
    _, _, right = np.linalg.svd(np.asarray(span.tolist(), dtype=float), full_matrices=True)
    seeds = mp.matrix(right[span.rows:].tolist())
    seeds -= exact_matrix_product(exact_matrix_product(seeds, span.T), span)
    return seeds



def resolved_residual(residual, cutoff, product=lambda a, b: a @ b):
    """Certify a small left singular subspace before falling back to full mp."""
    _,approximate,seeds = np.linalg.svd(np.array(residual.tolist(),dtype=float),
                                       full_matrices=False)
    if not approximate.size or approximate[0] <= float(cutoff):
        bound = mp.norm(residual)
        if bound <= cutoff:
            return mp.zeros(0, 1), mp.zeros(residual.rows, 0), bound
    gram = product(residual, residual.T)
    count = np.count_nonzero(approximate>float(cutoff)/2)
    if 0 < count <= 8:
        # Use approximate right vectors only as starting directions.
        left = residual@mp.matrix(seeds[:count].T.tolist())
        for _ in range(4):
            left = left@mp.cholesky(left.T@left).T**-1
            left = gram@left
        left = left@mp.cholesky(left.T@left).T**-1
        small = left.T@gram@left
        leak = mp.norm(gram@left-left@small)
        remainder = mp.norm(residual-left@(left.T@residual))
        values,vectors = mp.eigsy(small)
        if leak < mp.mpf("1e-30") and remainder < cutoff/4 and min(values)>cutoff**2:
            return values,left@vectors,remainder
    values,vectors = mp.eigsy(gram)
    keep = sum(value>cutoff**2 for value in values)
    discarded = len(values)-keep
    bound = mp.sqrt(max(mp.mpf(0), values[discarded-1])) if discarded else mp.mpf(0)
    return values[discarded:],vectors[:,vectors.cols-keep:],bound



def propagate(initial, drift, source_flow, multiplier_flow, digits, *, keep_mp=False,
              max_stage=8, homogeneous_audit=False, source_audit=None, stage_audit=None,
              uniform_multiplier_cutoff=None, exact_products=False):
    """Use small Gram eigensystems for ranks while retaining wide rows in mp."""
    with mp.workdps(digits):
        rows = mp.matrix(initial.tolist())
        rows = mp.cholesky(rows@rows.T)**-1@rows
        h = mp.matrix(drift.tolist())
        d = mp.matrix(source_flow.tolist())
        multipliers = mp.matrix(multiplier_flow.tolist())
        product = exact_matrix_product if exact_products else lambda a, b: a @ b
        rhs = mp.zeros(rows.rows,2*d.cols)
        derivative = mp.zeros(2*d.cols)
        for k in range(d.cols):
            derivative[2*k,2*k+1] = mp.pi
            derivative[2*k+1,2*k] = -mp.pi
        history = [(rows,rhs)] if keep_mp else [(initial,np.zeros((len(initial),2)))]
        # Store columns of the drift sparsely to exploit its canonical blocks.
        columns = [[(i,h[i,j]) for i in range(h.rows) if h[i,j]]
                   for j in range(h.cols)]
        def apply_drift(new_rows):
            if exact_products:
                return product(new_rows, h)
            return mp.matrix([
                [mp.fsum(new_rows[k,i]*value for i,value in column) for column in columns]
                for k in range(new_rows.rows)])

        drift_rows = apply_drift(rows)
        drive_rows = product(rows, d)
        mapping = product(rows, multipliers)
        for stage in range(1,max_stage+1):
            # Work in multiplier coordinates. Left singular vectors are
            # reconstructed only for the resolved multiplier directions.
            cutoff = mp.mpf(uniform_multiplier_cutoff or ("1e-8" if stage == 4 else "1e-6"))
            if exact_products:
                resolved, max_discarded, min_active = resolve_multiplier_image(mapping, cutoff, product)
            else:
                eigenvalues, vectors = mp.eigsy(mapping.T@mapping)
                active = [i for i,value in enumerate(eigenvalues) if value>cutoff**2]
                resolved = mp.zeros(rows.rows,len(active))
                for k,i in enumerate(active):
                    resolved[:,k] = (mapping@vectors[:,i])/mp.sqrt(eigenvalues[i])
                discarded = len(eigenvalues) - len(active)
                max_discarded = (mp.sqrt(max(mp.mpf(0), eigenvalues[discarded - 1]))
                                 if discarded else mp.mpf(0))
                min_active = mp.sqrt(eigenvalues[active[0]]) if active else mp.mpf(0)
            residual = drift_rows-product(resolved, product(resolved.T, drift_rows))
            forcing = rhs@derivative
            for k in range(drive_rows.rows):
                for component in range(d.cols):
                    forcing[k,2*component] += drive_rows[k,component]
            forcing -= product(resolved, product(resolved.T, forcing))
            before_subtraction = mp.norm(forcing)
            overlap = product(residual, rows.T)
            residual -= product(overlap, rows)
            inherited = overlap@rhs
            forcing -= inherited
            values,modes,discarded_row_bound = resolved_residual(residual,mp.mpf("1e-6"),product)
            count = len(values)
            unresolved = forcing-modes@(modes.T@forcing)
            mismatch = mp.norm(unresolved)
            if source_audit is not None and stage <= 3:
                geometric = (sum((unresolved[:,2*i:2*i+2] for i in range(3)),
                                 mp.zeros(rows.rows,2)) if d.cols == 3 else unresolved[:,:2])
                print(f"Independent source residuals at stage {stage}:",
                      [mp.nstr(mp.norm(unresolved[:,2*i:2*i+2]),10) for i in range(d.cols)],
                      f"geometric={mp.nstr(mp.norm(geometric),10)}")
            print(f"mp{digits} stage={stage}, added={count}, fixed={resolved.cols}, "
                  f"residual sigma={mp.nstr(mp.sqrt(values[count-1]),8) if count else '0'}, "
                  f"row sigma discarded bound/retained min="
                  f"{mp.nstr(discarded_row_bound,8)}/"
                  f"{mp.nstr(mp.sqrt(values[0]),8) if count else '0'}, "
                  f"multiplier sigma discarded bound/retained min="
                  f"{mp.nstr(max_discarded,8)}/{mp.nstr(min_active,8)}, "
                  f"compatibility={mp.nstr(mismatch,8)}",flush=True)
            if stage >= 35 or not count:
                projected = modes.T@forcing
                fmt = lambda values: [mp.nstr(value,9) for value in values]
                sigmas = [mp.sqrt(v) for v in values]
                print(f"Before normalization stage={stage}: "
                      f"operator norm bound={mp.nstr(mp.norm(residual),9)}, "
                      f"source before/induced/residual={fmt((before_subtraction,mp.norm(inherited),mp.norm(forcing)))}, "
                      f"retained sigmas={fmt(sigmas)}, "
                      f"source projections={fmt(mp.norm(projected[i,:]) for i in range(count))}, "
                      f"inverse gains={fmt(1/v for v in sigmas)}",flush=True)
            if homogeneous_audit and not count:
                if source_audit is not None:
                    source_terms = mp.zeros(rows.rows, 2*d.cols)
                    direct_drive = product(rows, d)
                    for k in range(d.cols):
                        source_terms[:, 2*k] = direct_drive[:, k]
                    # On the affine constraint surface z=-C.T@Q*v is a
                    # particular state for C z + Q v = 0.
                    particular = -product(rows.T, rhs)
                    direct = product(rows, product(h, particular)) + source_terms + rhs@derivative
                    direct -= product(resolved, product(resolved.T, direct))
                    print("Terminal ADM particular-state reconstruction defect="
                          f"{mp.nstr(mp.norm(direct-forcing),12)}", flush=True)
                    compatibility_map = mp.matrix([
                        [forcing[i,2*k+j] for k in range(d.cols)]
                        for j in range(2) for i in range(forcing.rows)])
                    source_audit.append(compatibility_map)
                    _,sigmas,_ = mp.svd(compatibility_map)
                    geometric = (compatibility_map@mp.ones(d.cols,1) if d.cols==3
                                 else compatibility_map[:,0])
                    print("Independent source column defects:",
                          [mp.nstr(mp.norm(compatibility_map[:,i]),12) for i in range(d.cols)])
                    print("Compatibility singular values:",[mp.nstr(x,12) for x in sigmas])
                    print(f"Geometric combination defect={mp.nstr(mp.norm(geometric),12)}",flush=True)
                # The homogeneous chain determines C and the multiplier
                # projector. Replay source data without using it for rank
                # or stopping. The discarded equations then require f=0.
                total_forcing = sum((forcing[:,2*i:2*i+2] for i in range(d.cols)),
                                    mp.zeros(rows.rows,2))
                if d.cols != 3:
                    total_forcing = forcing[:,:2]
                normal = rows@multipliers
                print(f"Homogeneous closure stage={stage}, independent rows={rows.rows}, "
                      f"multiplier rank={resolved.cols}, residual={mp.nstr(mp.norm(residual),10)}, "
                      f"source sin/cos defects="
                      f"{[mp.nstr(mp.norm(total_forcing[:,i]),10) for i in range(2)]}, "
                      f"primary multiplier map norm={mp.nstr(mp.norm(normal),8)}",flush=True)
            if (not homogeneous_audit and mismatch > mp.mpf("1e-6")) or not count:
                print(f"Preservation stop stage={stage}, affine compatibility={mp.nstr(mismatch,9)}")
                break
            transform = modes.T
            # Divide left singular vectors by their singular values.
            for k in range(count):
                for j in range(transform.cols):
                    transform[k,j] /= mp.sqrt(values[len(values)-count+k])
            new_rows,new_rhs = product(transform, residual),product(transform, forcing)
            if stage_audit is not None:
                stage_audit(stage, rows, resolved, transform, new_rows)
            drift_rows = mp.matrix(drift_rows.tolist()+apply_drift(new_rows).tolist())
            drive_rows = mp.matrix(drive_rows.tolist()+product(new_rows,d).tolist())
            mapping = mp.matrix(mapping.tolist()+product(new_rows,multipliers).tolist())
            rows = mp.matrix(rows.tolist()+new_rows.tolist())
            rhs = mp.matrix(rhs.tolist()+new_rhs.tolist())
            history.append((rows,rhs) if keep_mp else
                           (np.array(rows.tolist(),dtype=float),np.array(rhs.tolist(),dtype=float)))
        else:
            print(f"Preservation stage limit reached ({max_stage}); closure not tested beyond it.",
                  flush=True)
        return history


def spline_values(knots, s, *, left_limit=False, second=False):
    """Quartic spline values and derivatives, with explicit knot-side choice."""
    basis = [mp.mpf(knots[i] < s <= knots[i+1] if left_limit
                    else knots[i] <= s < knots[i+1])
             for i in range(len(knots)-1)]
    derivatives = [mp.mpf(0)]*len(basis)
    for degree in range(1,5):
        values, first, second_values = [], [], []
        for i in range(len(basis)-1):
            dl = knots[i+degree]-knots[i]
            dr = knots[i+degree+1]-knots[i+1]
            left = basis[i]/dl if dl else 0
            right = basis[i+1]/dr if dr else 0
            values.append(left*(s-knots[i])+right*(knots[i+degree+1]-s))
            first.append(degree*(left-right))
            second_values.append(degree*((derivatives[i]/dl if dl else 0)
                                         -(derivatives[i+1]/dr if dr else 0)))
        basis,derivatives = values,first
    return (basis,derivatives,second_values) if second else (basis,derivatives)


def check_spline_gram(edges, shape, digits, *, audit_kinetic=False, smearings=None,
                      profile_count=4, bulk_master=False, quadrature_order=None, seam_controls=False,
                      compact_control=False, compact_packet="smooth", strong_compact_lift=False):
    """Independently assemble the radial Gram and kinetic trace blocks."""
    with mp.workdps(digits):
        if shape is None:
            knots = [mp.mpf(r.numerator**2) / r.denominator**2 for r in edges]
            edges = [mp.mpf(r.numerator) / r.denominator for r in edges]
        else:
            edges = [mp.mpf(float(r)) for r in edges]
            knots = [r**2 for r in edges]
        knots = [knots[0]]*5 + [x for x in knots[1:-1] for _ in range(4)] + [knots[-1]]*5
        if shape is not None and len(knots) != len(shape.t):
            # Other continuity choices retain the exact stored knot values.
            knots = [mp.mpf(float(r)) for r in shape.t]
        dimensions = (len(knots)-5)*4 if shape is None else len(shape.c)*4
        gram = mp.zeros(dimensions)
        trace_gram = mp.zeros(dimensions) if audit_kinetic else None
        spatial = mp.zeros(dimensions) if audit_kinetic else None
        load = mp.zeros(dimensions,1)
        distance_load = mp.zeros(dimensions,1)
        anchor = mp.mpf(0)
        profile_load = mp.zeros(dimensions,profile_count)
        profile_anchor = mp.zeros(1,profile_count)
        master_samples, master_test, master_control, smooth_control = [], [], [], []
        independent_metric = mp.zeros(dimensions,1)
        independent_momentum = mp.zeros(dimensions,1)
        control_loads = {}
        if seam_controls and edges[-1] == 1:
            from einstein_lapse_initial_data import seam_matched_metric

            control_loads = {power: (seam_matched_metric(edges, power), mp.zeros(dimensions, 1))
                             for power in (3, 8)}
        compact_loads = []
        if compact_control and edges[-1] == 1:
            from einstein_compact_master_momentum import compact_phase_profiles, compact_support

            compact = compact_phase_profiles(compact_packet)
            compact_loads = [mp.zeros(dimensions, 1) for _ in range(4)]
        generators = mp.zeros(smearings.lapse_count+smearings.shift_count,dimensions) if smearings is not None else None
        order = quadrature_order or max(20, profile_count + 12)
        nodes, weights = mp.gauss_quadrature(order, "legendre")

        def add_outer(matrix, factor, amplitudes, basis):
            values = [(4*i+j,value*amplitude) for i,value in enumerate(basis)
                      if value for j,amplitude in enumerate(amplitudes) if amplitude]
            for i,x in values:
                for j,y in values:
                    matrix[i,j] += factor*x*y

        for lower,upper in zip(edges[:-1],edges[1:]):
            lo,hi = lower,upper
            for point,weight in zip(nodes,weights):
                r = (lo+hi+(hi-lo)*point)/2
                s = r*r
                basis,derivative = spline_values(knots,s)
                angular = ((s,1,2*s,s*s),(0,mp.mpf(".5"),s/2,0),
                           (s,-mp.mpf(".5"),0,0),(0,mp.mpf(".5"),0,0))
                factor = (hi-lo)*weight*r*r*mp.mpf(".4")
                for amplitudes,norm in zip(angular,(1,12,2,12)):
                    add_outer(gram,factor*norm,amplitudes,basis)
                if audit_kinetic:
                    add_outer(trace_gram,factor,(3*s,0,2*s,s*s),basis)
                if audit_kinetic:
                    h,b,c,d = [mp.matrix([v*x for v in basis for x in amps]) for amps in angular]
                    rc = mp.matrix([2*s*x for v,dv in zip(basis,derivative)
                                    for x in (v+s*dv,-dv/2,0,0)])
                    rd = mp.matrix([s*x for dv in derivative for x in (0,dv,0,0)])
                    if bulk_master:
                        dr = (hi-lo)*weight/2
                        master = r*(c+3*d+(h-rc)/2-3*b)/3
                        master_samples.append((mp.sqrt(dr)*master.T).tolist()[0])
                        master_test.append(mp.sqrt(dr)*(r*(2-r))**3)
                        # Regular source-free ball profile with zero shell data.
                        master_control.append(mp.sqrt(dr)*r**3*(1-s)**3 if r < 1 else 0)
                        smooth_control.append(mp.sqrt(dr)*r**3*mp.exp(-1/(1-s)) if r < 1 else 0)
                        if r < 1:
                            # Independent reconstruction in the original tensor chart.
                            k = 6*s*(1-s)**2*(1-2*s)
                            h_value = k+s**2*(-66*s**2+108*s-42)
                            a_value = s*(1-s)**3/6
                            b_value = -a_value/2
                            c_value = s*(1-s)**2*(7-13*s)/12
                            d_value = a_value/2
                            independent_metric += factor*(h_value*h+2*k*c)
                            independent_momentum += factor*(a_value*h+12*b_value*b+2*c_value*c+12*d_value*d)
                    for metric, load_control in control_loads.values():
                        hh, _, kk, _ = metric(r)
                        load_control[:, :] = load_control + factor*(hh*h+2*kk*c)
                    diff = rc-h
                    form = (diff@diff.T/2+6*diff@b.T-3*rd@rd.T
                            +12*rd@(b-d).T+2*h@(c+3*d).T+6*b@b.T-6*d@d.T)
                    spatial -= factor*(form+form.T)/(16*s)
                if generators is not None:
                    f,df,ddf,shift_f,shift_df,shift_g,shift_dg = smearings(s)
                    lap = s*(14*df+4*s*ddf)
                    weights_by_jet = [
                        (2*f[i]+10*s*df[i]+4*s*s*ddf[i]-lap[i],
                         f[i]+2*s*df[i],2*s*df[i]-f[i]-lap[i],f[i])
                        for i in range(smearings.lapse_count)]
                    for i in range(smearings.shift_count):
                        v,dv,g,dg = shift_f[i],shift_df[i],shift_g[i],shift_dg[i]
                        weights_by_jet.append((2*v+4*s*dv+6*s*g+4*s*s*dg,
                                               v+s*dv+s*g,-v+2*s*g,v))
                    for k,amps in enumerate(weights_by_jet):
                        combo = [sum(norm*x*y for norm,x,y in zip((1,12,2,12),amps,col))
                                 for col in zip(*angular)]
                        for i,value in enumerate(basis):
                            if value:
                                for j,amp in enumerate(combo):
                                    generators[k,4*i+j] += factor*value*amp
            if audit_kinetic:
                lower,upper = max(lo,mp.mpf(7)/8),min(hi,mp.mpf(9)/8)
                if lower < upper:
                    for point,weight in zip(nodes,weights):
                        r = (lower+upper+(upper-lower)*point)/2
                        s = r*r
                        values,_ = spline_values(knots,s)
                        curvature = mp.matrix([v*x for v in values for x in (s,1,0,0)])
                        start,end = sorted((r,mp.mpf(1)))
                        breaks = [start]+[e for e in edges if start<e<end]+[end]
                        primitive = mp.zeros(dimensions,1)
                        for l,h in zip(breaks,breaks[1:]):
                            for node,w in zip(nodes,weights):
                                x = (l+h+(h-l)*node)/2
                                val,_ = spline_values(knots,x*x)
                                primitive += w*(h-l)/2*mp.matrix([
                                    v*c for v in val for c in (x*x,1,2*x*x,x**4)])
                        collar = (upper-lower)/2*weight*24*(1-64*(r-1)**2)/s
                        load += collar*curvature
                        distance_load -= collar*mp.sign(r-1)*primitive/r
                        anchor += 2*collar/r
                        x = 8*(r-1)
                        legendre = [mp.mpf(1), x]
                        for order in range(2, profile_count):
                            legendre.append(((2*order-1)*x*legendre[-1]
                                             -(order-1)*legendre[-2])/order)
                        profiles = mp.matrix([legendre])
                        profile_load += (collar*(curvature-mp.sign(r-1)*primitive/r))@profiles
                        profile_anchor += (2*collar/r)*profiles
        if compact_loads:
            # Resolve the compact bump separately from the polynomial action.
            left, right = map(mp.mpf, compact_support(compact_packet))
            cuts = sorted({left, right, *(x for x in edges if left < x < right),
                           *(mp.mpf(i)/32 for i in range(1, 32) if left < mp.mpf(i)/32 < right)})
            for lo, hi in zip(cuts[:-1], cuts[1:]):
                for point, weight in zip(nodes, weights):
                    r = (lo+hi+(hi-lo)*point)/2
                    s = r*r
                    basis, _ = spline_values(knots, s)
                    factor = (hi-lo)*weight*s*mp.mpf(".4")
                    for load_control, (a, b, c, d) in zip(compact_loads, compact(r)):
                        coefficients = (s*(a+2*c), a+6*b-c+6*d, s*(2*a+6*b), s*s*a)
                        for i, value in enumerate(basis):
                            if value:
                                for j, coefficient in enumerate(coefficients):
                                    load_control[4*i+j] += factor*value*coefficient
        root = mp.cholesky(gram)
        defect = mp.norm(root@root.T-gram)/mp.norm(gram)
        print(f"mp{digits} spline Gram Cholesky relative defect={mp.nstr(defect,8)}")
        if audit_kinetic:
            basis,derivative = spline_values(knots,mp.mpf(1),left_limit=edges[-1]==1)
            transform = root**-1
            kinetic = 32*(mp.eye(dimensions)-transform@trace_gram@transform.T/2)
            trace = mp.matrix([[v*c for v in basis for c in (2,-1,0,0)]])@transform.T
            radial_deriv = mp.matrix([[
                c for v,dv in zip(basis,derivative) for c in (2*(v+dv),-dv,0,0)
            ]])@transform.T
            orientation = 1 if edges[-1] == 1 else -1
            inertia = -mp.mpf(".4")*orientation-(trace@kinetic@trace.T)[0]/400
            print(f"mp{digits} inertia={mp.nstr(inertia,25)}, "
                  f"angular derivative norm={mp.nstr(mp.norm(radial_deriv),18)}")
            radial = mp.matrix([[v*c for v in basis for c in (1,1,2,1)]])@transform.T
            mixed = mp.matrix([[v*c for v in basis for c in (0,mp.mpf(".5"),mp.mpf(".5"),0)]])@transform.T
            scalar_value = 2*radial-trace-2*radial_deriv-12*mixed
            charge_rows = mp.matrix([
                row.tolist()[0] for row in (scalar_value,trace,2*radial,12*mixed)
            ])*mp.mpf(".8")*orientation
            print("Signed Green charge row norms:",
                  [mp.nstr(mp.norm(charge_rows[i,:]),16) for i in range(4)])
            if generators is not None:
                joint = generators@transform.T

                shift_rows = joint[smearings.lapse_count:,:]
                ward = mp.zeros(shift_rows.rows,3)
                ward[:,0],ward[:,1] = shift_rows@transform@load,shift_rows@transform@distance_load
                ward[0,2] = -anchor
                _,ward_sv,_ = mp.svd(ward)
                jet_variation = ward@mp.ones(3,1)
                print(f"Completed source shift Ward defect={mp.nstr(mp.norm(jet_variation),10)}, "
                      f"Ward singular values={[mp.nstr(x,10) for x in ward_sv]}")
                print("Four unit-jet ADM row norms:",
                      [mp.nstr(mp.norm(joint[i,:]),16) for i in (0,1,smearings.lapse_count,smearings.lapse_count+1)])
            induced = mp.matrix([[v*c for v in basis for c in (1,1,0,0)]])@transform.T
            energy = (induced+3*mixed-(radial-radial_deriv)/2)/5
            master_bulk = None
            if bulk_master:
                sample_rows = mp.matrix(master_samples) @ transform.T
                master_bulk = (sample_rows, mp.matrix(master_test).T @ sample_rows,
                               mp.matrix(master_control), transform@independent_metric,
                               transform@independent_momentum, mp.matrix(smooth_control))
            compact_probe = None
            if compact_control:
                from einstein_compact_phase_audit import compact_observations

                def basis_at(r):
                    s = r*r
                    values, derivatives = spline_values(knots, s)
                    maps = ((s, 1, 2*s, s*s), (s, -mp.mpf('.5'), 0, 0),
                            (0, mp.mpf('.5'), s/2, 0), (0, mp.mpf('.5'), 0, 0))
                    h, c, b, d = (mp.matrix([[v*a for v in values for a in row]]) for row in maps)
                    rc = mp.matrix([[2*s*a for v, dv in zip(values, derivatives)
                                     for a in (v+s*dv, -dv/2, 0, 0)]])
                    return rc, h, c, (b, d)

                compact_probe = compact_observations(edges, transform, basis_at, nodes, weights,
                                                     packet=compact_packet)
            strong_trial = None
            if strong_compact_lift and edges[-1] == 1:
                from einstein_compact_master_momentum import compact_spline_loads

                strong_trial = compact_spline_loads(edges, knots, transform, spline_values, nodes, weights)
            return (inertia, kinetic, trace, radial_deriv, joint if generators is not None else None,
                    charge_rows, energy, transform@spatial@transform.T, transform@(load+distance_load),
                    anchor, smearings.lapse_count, transform@load, transform@distance_load,
                    transform@profile_load, profile_anchor, master_bulk,
                    {power: transform@load for power, (_, load) in control_loads.items()},
                    [transform@load for load in compact_loads], compact_probe, strong_trial)
        return np.array(root.tolist(),dtype=float)


def smearing_lifts(cells, *, rational_mesh=False, radial_nodes=None):
    """Minimum-norm lifts of the four seam jets inside the wall kernel."""
    squared_edges = [mp.mpf(i*i)/(cells*cells) if rational_mesh else (mp.mpf(i)/cells)**2
                     for i in range(2*cells+1)]
    if radial_nodes is not None:
        squared_edges = [mp.mpf(r.numerator**2)/r.denominator**2 for r in radial_nodes]

    def traces(continuity):
        knots = [mp.mpf(0)]*5 + [s for s in squared_edges[1:-1]
                                for _ in range(4-continuity)] + [mp.mpf(4)]*5
        return knots,spline_values(knots,mp.mpf(1)),spline_values(knots,mp.mpf(4),left_limit=True)

    lapse_knots,(lf,ld),(wf,wd) = traces(2)
    lapse_jets = mp.matrix([lf,[2*(f+d) for f,d in zip(lf,ld)]])
    lapse_wall = mp.matrix([wf,wd])
    shift_knots,(sf,_),(sw,_) = traces(1)
    zeros = [mp.mpf(0)]*len(sf)
    shift_jets = mp.matrix([sf+sf,[value/2 for value in sf]+zeros])
    shift_wall = mp.matrix([sw+zeros,zeros+sw])

    lifts = []
    for label,jets,wall in (("lapse",lapse_jets,lapse_wall),("shift",shift_jets,shift_wall)):
        projected = jets.T-wall.T@((wall@wall.T)**-1)@wall@jets.T
        kernel_gram = jets@projected
        lift = projected@kernel_gram**-1
        lifts.append(lift)
        eigenvalues = mp.eigsy(kernel_gram,eigvals_only=True)
        assert eigenvalues[0] > 0
        seam_error = mp.norm(jets@lift-mp.eye(2))
        wall_error = mp.norm(wall@lift)
        print(f"{label} jet lift: seam defect={mp.nstr(seam_error,6)}, "
              f"wall defect={mp.nstr(wall_error,6)}, "
              f"minimum squared jet singular value={mp.nstr(eigenvalues[0],15)}")


    clamp = mp.matrix(lapse_jets.tolist()+lapse_wall.tolist())
    q,_ = mp.qr(clamp.T)
    proper = q[:,clamp.rows:]
    assert mp.norm(clamp@proper) < mp.eps*1000
    lifts[0] = mp.matrix([a+b for a,b in zip(lifts[0].tolist(),proper.tolist())])

    shift_knot_count = len(sf)
    shift_clamp = mp.matrix([sf,sw])
    shift_q,_ = mp.qr(shift_clamp.T)
    proper_shift = shift_q[:,2:]
    assert mp.norm(shift_clamp@proper_shift) < mp.eps*1000
    extra = mp.zeros(2*shift_knot_count,2*proper_shift.cols)
    extra[:shift_knot_count,:proper_shift.cols] = proper_shift
    extra[shift_knot_count:,proper_shift.cols:] = proper_shift
    lifts[1] = mp.matrix([a+b for a,b in zip(lifts[1].tolist(),extra.tolist())])

    def evaluate(s):
        f,df,ddf = spline_values(lapse_knots,s,second=True)
        v,dv = spline_values(shift_knots,s)
        lapse_lift,shift_lift = lifts
        n = len(v)
        return tuple((mp.matrix([values])@lift) for values,lift in (
            (f,lapse_lift),(df,lapse_lift),(ddf,lapse_lift),
            (v,shift_lift[:n,:]),(dv,shift_lift[:n,:]),
            (v,shift_lift[n:,:]),(dv,shift_lift[n:,:])))
    evaluate.lapse_count = lifts[0].cols
    evaluate.shift_count = lifts[1].cols
    return evaluate


def knot_lapse_lifts(radial_knots):
    """Proper C² lapse additions with designated third and fourth derivative jumps."""
    knots = [mp.mpf(r.numerator**2)/r.denominator**2 for r in radial_knots]
    endpoints = (mp.mpf(1), mp.mpf(4))
    hermite = mp.matrix([[1,x,x*x,x**3] for x in endpoints]
                        + [[0,1,2*x,3*x*x] for x in endpoints])
    lifts = []
    for knot in knots:
        for order in (3, 4):
            value = [max(0,x-knot)**order for x in endpoints]
            slope = [order*max(0,x-knot)**(order-1) for x in endpoints]
            lifts.append((knot, order, mp.lu_solve(hermite, mp.matrix(value+slope))))

    def evaluate(s):
        columns = []
        for knot, order, (a,b,c,d) in lifts:
            t = max(0,s-knot)
            columns.append((t**order-(a+b*s+c*s*s+d*s**3),
                            order*t**(order-1)-(b+2*c*s+3*d*s*s),
                            order*(order-1)*t**(order-2)-(2*c+6*d*s)))
        return tuple(mp.matrix([row]) for row in zip(*columns))
    return evaluate


def audit_lapse_range(faces, *, common_chart=False, max_stage=8, homogeneous_audit=False, split_source=False, radial_profiles=False, primary_charge_basis=False, omit_primary=None, omission_target="both", history_output=None, uniform_multiplier_cutoff=None, exact_products=False, audit_frame=None, fine_test_faces=None):
    """All common lapse rows and their constrained kinetic inverse."""
    masses, rows = [], []
    kappa = mp.mpf(".1")
    for sign,face in zip((1,-1),faces):
        inverse_mass,trace,generators,lapse_count = face[1],face[2],face[4],face[10]
        n = inverse_mass.rows
        cross = -sign*kappa*trace/2
        mass = mp.zeros(n+1)
        mass[:n,:n] = inverse_mass**-1
        mass[n,:n],mass[:n,n] = cross,cross.T
        mass[n,n] = -4*sign*kappa
        masses.append(mass)
        lapse = generators[:lapse_count,:]
        block = mp.zeros(lapse.rows,n+1)
        block[:,:n] = lapse
        block[0,n],block[1,n] = 8*sign*kappa,2*sign*kappa
        rows.append(block)
    combined = mp.matrix([a+b for a,b in zip(rows[0].tolist(),rows[1].tolist())])
    kinetic = mp.zeros(sum(m.rows for m in masses))
    n = masses[0].rows
    kinetic[:n,:n],kinetic[n:,n:] = masses
    q,r = mp.qr(combined.T)
    assert min(abs(r[i,i]) for i in range(combined.rows)) > mp.mpf("1e-12")
    tangent = q[:,combined.rows:]
    restricted = tangent.T@kinetic@tangent
    values,basis = mp.eigsy(restricted)
    keep = [i for i,v in enumerate(values) if abs(v)>mp.mpf("1e-12")*max(map(abs,values))]
    inverse = mp.zeros(restricted.rows)
    projector = mp.zeros(restricted.rows)
    for i in keep:
        vector = basis[:,i]
        projector += vector@vector.T
        inverse += (vector@vector.T)/values[i]
    defect = mp.norm(restricted@inverse-projector)
    print(f"Full lapse rows={combined.rows}, kinetic dimension={restricted.rows}, "
          f"nullity={restricted.rows-len(keep)}, "
          f"range inverse defect={mp.nstr(defect,8)}, "
          f"lapse defect={mp.nstr(mp.norm(combined@tangent),8)}, "
          f"inverse norm={mp.nstr(mp.norm(inverse),20)}")

    null_basis = mp.matrix([[basis[i,j] for j in range(len(values)) if j not in keep]
                            for i in range(restricted.rows)])
    return audit_full_primary(faces,masses,tangent,inverse,null_basis,common_chart=common_chart,max_stage=max_stage,
                       homogeneous_audit=homogeneous_audit,split_source=split_source,radial_profiles=radial_profiles,
                       primary_charge_basis=primary_charge_basis, omit_primary=omit_primary,
                       omission_target=omission_target, history_output=history_output,
                       uniform_multiplier_cutoff=uniform_multiplier_cutoff,
                       exact_products=exact_products, audit_frame=audit_frame, fine_test_faces=fine_test_faces)


def canonical_rows(covectors, configuration_count, shift_count):
    """Apply the signed canonical Poisson row permutation exactly."""
    shift = 2*configuration_count
    charge = shift+shift_count
    return mp.matrix(covectors[configuration_count:shift, :].tolist()
                     +(-covectors[:configuration_count, :]).tolist()
                     +covectors[charge:, :].tolist()+(-covectors[shift:charge, :]).tolist())


def audit_full_primary(faces, masses, tangent, inverse, null_basis, *, common_chart=False, max_stage=8, homogeneous_audit=False, split_source=False, radial_profiles=False, primary_charge_basis=False, omit_primary=None, omission_target="both", history_output=None, uniform_multiplier_cutoff=None, exact_products=False, audit_frame=None, fine_test_faces=None):
    """Assemble frame, shift and kinetic-kernel rows in a single mp chart."""
    count = tangent.cols
    nq = count+6
    shift_count = faces[0][4].rows-faces[0][10]
    ambient = 2*nq+2*shift_count
    eye = mp.eye(ambient)
    p = eye[nq:nq+count,:]
    q = eye[:count,:]
    shift_slot = eye[2*nq:2*nq+shift_count,:]
    frames = eye[count:nq,:]
    charges = eye[nq+count:2*nq,:]
    couplings, gradients = [],[]
    for sign,face,mass in zip((1,-1),faces,masses):
        gradient = face[4][face[10]:,:].T
        gradients.append(gradient)
        couplings.extend(((-mass[:mass.rows-1,:mass.cols-1]@gradient).tolist()
                          +[[mp.mpf("-.2")*sign,mp.mpf("-.6")*sign]+[0]*(shift_count-2)]))
    mixed = tangent.T@mp.matrix(couplings)
    mixed_shift = mixed
    shift_hessian = mixed.T@inverse@mixed
    for mass,gradient in zip(masses,gradients):
        shift_hessian -= gradient.T@mass[:mass.rows-1,:mass.cols-1]@gradient
    print(f"Full lapse shift Hessian norm={mp.nstr(mp.norm(shift_hessian),10)}")
    shift_rows = -mixed.T@inverse@p
    velocity = tangent@inverse@(p-mixed@shift_slot)
    zero_momenta = null_basis.T@p
    refined_rows = {}
    if fine_test_faces is not None:
        lapse_blocks, shift_blocks = [], []
        fine_lapse = fine_test_faces[0][10]
        fine_shift = fine_test_faces[0][4].rows - fine_lapse
        shift_square = mp.zeros(fine_shift, shift_count)
        for sign, face, mass, gradient in zip((1,-1),fine_test_faces,masses,gradients):
            lapse = mp.zeros(fine_lapse, mass.rows)
            lapse[:, :-1] = face[4][:fine_lapse, :]
            lapse[0, -1], lapse[1, -1] = 8*sign*mp.mpf(".1"), 2*sign*mp.mpf(".1")
            lapse_blocks.append(lapse)
            refined = face[4][fine_lapse:, :].T
            tensor_mass = mass[:-1, :-1]
            shift_blocks.extend((-tensor_mass@refined).tolist())
            shift_blocks.append([mp.mpf("-.2")*sign,mp.mpf("-.6")*sign]+[0]*(fine_shift-2))
            shift_square += refined.T@tensor_mass@gradient
        lapse = mp.matrix([a+b for a,b in zip(lapse_blocks[0].tolist(),lapse_blocks[1].tolist())])
        fine_mixed = tangent.T@mp.matrix(shift_blocks)
        cross = fine_mixed.T@inverse@mixed-shift_square
        print(f"Refined/coarse shift Hessian cross norm={mp.nstr(mp.norm(cross),10)}")
        refined_rows = {"lapse_metric": lapse@tangent@q, "lapse_velocity": lapse@velocity,
                        "shift": -fine_mixed.T@inverse@p + cross@shift_slot}
    poisson = mp.zeros(ambient)
    poisson[:nq,nq:2*nq],poisson[nq:2*nq,:nq] = mp.eye(nq),-mp.eye(nq)
    poisson[2*nq:2*nq+shift_count,2*nq+shift_count:] = mp.eye(shift_count)
    poisson[2*nq+shift_count:,2*nq:2*nq+shift_count] = -mp.eye(shift_count)
    frame_rows, fluxes, energies = [],[],[]
    raw_metric, raw_momentum, radial_phase_space = [], [], []
    compact_fields, compact_momenta, compact_q, compact_p = [], [], [], []
    compact_load = mp.zeros(tangent.rows, 1)
    compact_pairing = 0
    offset = 0
    for i,(sign,face,mass,gradient) in enumerate(zip((1,-1),faces,masses,gradients)):
        n = mass.rows-1
        charge = face[5]
        metric = tangent[offset:offset+n,:]@q
        embedding = tangent[offset+n:offset+n+1,:]@q
        momentum = mass[:n,:n]@(velocity[offset:offset+n,:]-gradient@shift_slot)
        t,x,eta = (frames[3*i+j:3*i+j+1,:] for j in range(3))
        if faces[0][15] is not None:
            full_momentum = mass@velocity[offset:offset+n+1,:]
            full_momentum += mp.matrix(couplings[offset:offset+n+1])@shift_slot
            raw_metric.extend(metric.tolist())
            raw_momentum.extend(full_momentum[:n,:].tolist())
            radial_phase_space.extend(embedding.tolist()+full_momentum[n:,:].tolist())
            if face[18] is not None:
                probe_q, probe_p, exact_q, exact_p, pairing, weak_force = face[18]
                compact_fields.extend((probe_q@metric).tolist())
                compact_momenta.extend((probe_p@full_momentum[:n,:]).tolist())
                compact_q.extend(exact_q.tolist())
                compact_p.extend(exact_p.tolist())
                compact_pairing += pairing
                compact_load[offset:offset+n, :] = weak_force.T
        # Recover the normalized bare trace amplitudes from the Green rows.
        radial = charge[2:3,:]/(mp.mpf("1.6")*sign)@momentum+(6*t-2*eta)/16
        tangential = charge[3:4,:]/(mp.mpf("9.6")*sign)@momentum+(-t+eta)/16
        energy = face[6]@metric
        area = mp.mpf(".1")*sign*(face[2]@metric/2+2*embedding)
        energies.append(energy)
        fluxes.append((radial,tangential))
        targets = mp.matrix((-sign*energy).tolist()
                            +(sign*mp.mpf("9.6")*tangential).tolist()+area.tolist())
        frame_rows.extend((charges[3*i:3*i+3,:]-targets).tolist())
        offset += n+1
    relative = frames[:3,:]-frames[3:,:]
    primary_groups = (
        ("frame-charge", mp.matrix(frame_rows)),
        ("shift", shift_rows),
        ("kinetic-null", zero_momenta),
        ("flux-matching", mp.matrix([(fluxes[0][i]-fluxes[1][i]).tolist()[0] for i in range(2)])),
        ("energy-matching", energies[0]-energies[1]),
        ("tangential-frame", relative[1:,:]),
        ("shift-primary", eye[2*nq+shift_count:,:]),
    )
    core_groups = primary_groups
    if primary_charge_basis:
        core_groups = common_charge_groups(primary_groups)
    multiplier_groups = omit_primary_rows(
        core_groups, omit_primary if omission_target in ("both", "channels") else None)
    core_groups = omit_primary_rows(
        core_groups, omit_primary if omission_target in ("both", "rows") else None)
    core = [row for _, group in core_groups for row in group.tolist()]
    if omit_primary:
        print(f"Diagnostic omission: {omit_primary}, target={omission_target}.", flush=True)
    potential = mp.zeros(tangent.rows)
    source = mp.zeros(tangent.rows,1)
    source_components = mp.zeros(tangent.rows,3)
    profile_count = faces[0][13].cols
    profiled_source = mp.zeros(tangent.rows,profile_count)
    master_traces = []
    master_fields, master_moments, master_controls, smooth_controls = [], [], [], []
    independent_metric, independent_momentum = mp.zeros(tangent.rows,1), mp.zeros(tangent.rows,1)
    offset = 0
    for sign,face,mass,gradient in zip((1,-1),faces,masses,gradients):
        n = mass.rows-1
        sl = slice(offset,offset+n)
        u = offset+n
        potential[sl,sl] = face[7]
        # 4c+c'+6d+6b at r=1. Recover c,d,b from the retained trace rows.
        mixed = face[5][3:4,:]/(mp.mpf("9.6")*sign)
        radial = face[5][2:3,:]/(mp.mpf("1.6")*sign)
        induced = 5*face[6]-3*mixed+(radial-face[3])/2
        # The unit-radius RW master row after canceling the shift derivatives.
        master_traces.append(((2*induced-5*face[6])/3) @ tangent[sl,:] @ q)
        if face[15] is not None:
            sample_rows, moment, control, metric_control, momentum_control, smooth = face[15]
            independent_metric[sl,:] = metric_control
            independent_momentum[sl,:] = momentum_control
            configuration = tangent[sl,:] @ q
            master_fields.append(sample_rows @ configuration)
            master_moments.append(moment @ configuration)
            master_controls.append(control)
            smooth_controls.append(smooth)
        cross = -mp.mpf(".1")*sign*(face[2]+2*induced+face[3]+6*mixed)
        potential[u:u+1,sl],potential[sl,u:u+1] = cross,cross.T
        potential[u,u] = -mp.mpf("1.2")*sign
        source[sl,0:1],source[u] = face[8],face[9]
        source_components[sl,0:1],source_components[sl,1:2] = face[11],face[12]
        source_components[u,2] = face[9]
        profiled_source[sl,:],profiled_source[u:u+1,:] = face[13],face[14]
        ward = gradient.T@face[13]
        ward[0:1,:] -= face[14]
        print(f"Spatial shift Ward defects for radial profiles = "
              f"{[mp.nstr(mp.norm(ward[:,i]),9) for i in range(profile_count)]}")
        offset += n+1
    bulk_potential = mp.zeros(potential.rows)
    offset = 0
    for mass in masses:
        n = mass.rows - 1
        bulk_potential[offset:offset+n, offset:offset+n] = potential[offset:offset+n, offset:offset+n]
        offset += n+1
    shift_cross = p.T@inverse@mixed_shift@shift_slot
    config = tangent@q
    hamiltonian_parts = (
        ("bulk-spatial", config.T@bulk_potential@config),
        ("embedding-potential", config.T@(potential-bulk_potential)@config),
        ("kinetic", p.T@inverse@p),
        ("shift-momentum", -shift_cross-shift_cross.T),
    )
    hamiltonian = config.T@potential@config + p.T@inverse@p
    hamiltonian -= shift_cross+shift_cross.T
    if master_fields:
        audit_common_frame_charges(frame_rows, energies, fluxes, charges, core, poisson,
                                   hamiltonian, shift_rows, eye[2*nq+shift_count:,:], relative)
    drive = q.T@tangent.T@source
    split_drive = q.T@tangent.T@source_components
    assert mp.norm(split_drive@mp.ones(3,1)-drive) < 1000*mp.eps
    profiled_drive = q.T@tangent.T@profiled_source
    assert mp.norm(profiled_drive[:,0]-drive)<1000*mp.eps
    # The bare marked time and normal-frame angles are independent
    # configuration directions in this linearized reference chart.
    print("Time and boost directional derivatives of completed profiles:",
          [mp.nstr(mp.norm(frames[i:i+1,:]@profiled_drive),8) for i in (0,2,3,5)])
    time_boost = mp.matrix([frame_rows[i] for i in (0,2,3,5)])
    ward_bracket = time_boost@poisson@profiled_drive
    assert mp.norm(ward_bracket) < 1000*mp.eps
    print(f"Time/boost frame-charge Ward bracket={mp.nstr(mp.norm(ward_bracket),8)}")
    source_audits = []
    print(f"Spatial/source norms={mp.nstr(mp.norm(potential),12)}/"
          f"{mp.nstr(mp.norm(drive),12)}, collar displacement coefficient="
          f"{mp.nstr(sum(face[9] for face in faces),16)}")
    sections, histories = [],[]
    if primary_charge_basis:
        print("Preservation uses the equivalent common time and tangential charge primary rows.")
    primary_cutoff = mp.mpf("1e-10")
    unfixed = orthonormal_primary_rows(mp.matrix(core), primary_cutoff, exact_products)
    multiplier_basis = unfixed
    if omit_primary and omission_target != "both":
        multiplier_rows = mp.matrix([row for _,group in multiplier_groups for row in group.tolist()])
        _, multiplier_singular, multiplier_right = mp.svd(multiplier_rows)
        rank = sum(value > mp.mpf("1e-10") for value in multiplier_singular)
        multiplier_basis = multiplier_right[:rank,:]
    allowed_flow = canonical_rows(multiplier_basis.T, nq, shift_count)
    multiplier_map = unfixed@allowed_flow
    if exact_products:
        free_flow = exact_matrix_product(allowed_flow, primary_null_basis(multiplier_map, primary_cutoff).T)
    else:
        _,free_s,free_basis = mp.svd(multiplier_map,
                                     full_matrices=multiplier_map.cols > multiplier_map.rows)
        free_flow = allowed_flow@free_basis[sum(x>mp.mpf("1e-10") for x in free_s):,:].T
    translation = (frames[:3,:]+frames[3:,:]).T
    momentum_change = mp.mpf(".6")*(charges[1:2,:]-charges[4:5,:]).T
    translation[:,0] -= momentum_change
    translation[:,2] += momentum_change
    transport = eye-translation@frames[:3,:]
    # Extend the section map off the average slice by mapping its common
    # coordinate to the inner frame coordinate. The resulting shear is invertible.
    chart = eye-translation@relative/2
    chart_inverse = eye+translation@relative/2
    assert mp.norm(chart_inverse@chart-eye) < 100*mp.eps
    shear = relative/2

    def transform_drift(matrix):
        pushed = matrix-(matrix@translation)@shear
        return pushed+translation@(shear@pushed)

    for label,gauge in (("average",(frames[:3,:]+frames[3:,:])/2),("inner",frames[:3,:])):
        if audit_frame is not None and audit_frame != label:
            continue
        rows = mp.matrix(core+gauge.tolist())
        basis = orthonormal_primary_rows(rows, primary_cutoff, exact_products)
        independent = basis.rows
        sections.append(basis)
        _,gauge_sv,_ = mp.svd(gauge@free_flow)
        print(f"Gauge-preserving multiplier rank ({label})="
              f"{sum(x>mp.mpf('1e-10') for x in gauge_sv)}")
        initial = basis
        drift = canonical_rows(hamiltonian, nq, shift_count)
        forcing = canonical_rows(drive, nq, shift_count)
        flow = allowed_flow
        common_poisson = poisson
        if split_source:
            forcing = canonical_rows(split_drive, nq, shift_count)
        if radial_profiles:
            forcing = canonical_rows(profiled_drive, nq, shift_count)
        if common_chart and label == "inner":
            initial = basis@chart
            drift = transform_drift(drift)
            forcing = chart_inverse@forcing
            flow = chart_inverse@flow
            poisson_shear = translation@(shear@poisson)
            common_poisson = poisson+poisson_shear-poisson_shear.T+(
                poisson_shear@shear.T)@translation.T
            miss = mp.norm(flow-allowed_flow@(allowed_flow.T@flow))
            print(f"Pulled-back primary multiplier span defect={mp.nstr(miss,10)}")
            # Quotient the ambient flow by the kernel of the unfixed
            # physical primary rows. Compare images in both directions.
            first,second = unfixed@allowed_flow,unfixed@flow
            def range_basis(matrix):
                if exact_products:
                    return orthonormal_primary_rows(matrix.T, primary_cutoff, True).T
                u,s,_ = mp.svd(matrix)
                return u[:,:sum(v>mp.mpf("1e-10") for v in s)]
            a,b = range_basis(first),range_basis(second)
            forward = mp.norm(a-b@(b.T@a))
            reverse = mp.norm(b-a@(a.T@b))
            print(f"Physical-primary quotient ranks={a.cols}/{b.cols}, "
                  f"span defects={mp.nstr(forward,8)}/{mp.nstr(reverse,8)}")
        if common_chart:
            # The multiplier directions use the same Euclidean metric
            # after pullback, independently of the original basis labels.
            flow = flow@mp.cholesky(flow.T@flow).T**-1
        stage_audit = None
        if master_fields:
            field = np.vstack([np.asarray(part.tolist(), dtype=float) for part in master_fields])
            control = np.concatenate([np.asarray(part.tolist(), dtype=float).ravel()
                                      for part in master_controls])
            pullback = chart_inverse if common_chart and label == "inner" else eye
            pushforward = chart if common_chart and label == "inner" else eye
            metric_control = pullback@q.T@tangent.T@independent_metric
            momentum_control = pullback@p.T@tangent.T@independent_momentum
            if faces[0][16]:
                seam_controls = []
                for power, metric in faces[0][16].items():
                    assert mp.norm(metric) > mp.mpf("1e-10")
                    lifted = mp.zeros(tangent.rows, 1)
                    lifted[:metric.rows, :] = metric
                    coordinates = tangent.T @ lifted
                    face_state = q.T @ coordinates
                    state = pullback @ face_state
                    seam_controls.append((power, state))
                    print(f"Seam control p={power} ({label}): lapse projection="
                          f"{mp.nstr(mp.norm(lifted - tangent @ coordinates), 8)}, "
                          f"primary norms={[(name, mp.nstr(mp.norm(rows @ face_state), 8)) for name, rows in primary_groups]}")
            if faces[0][17]:
                references = []
                for index, load in enumerate(faces[0][17]):
                    lifted = mp.zeros(tangent.rows, 1)
                    lifted[:load.rows, :] = load
                    coordinates = tangent.T @ lifted
                    references.append(pullback @ ((p if index % 2 else q).T @ coordinates))
                compact_state = audit_compact_flow(initial, drift, flow, field, references, label)
            phase_controls = audit_independent_evolution(label, initial, drift, flow, field, control,
                                        metric_control, momentum_control, nq, count,
                                        primary_groups, pushforward)
            drift_parts = [(name, canonical_rows(part, nq, shift_count))
                           for name, part in hamiltonian_parts]
            if common_chart and label == "inner":
                drift_parts = [(name, transform_drift(part)) for name, part in drift_parts]
            ancestry = []
            raw_groups = [(name, group@pushforward) for name, group in primary_groups]
            raw_groups.append(("frame-gauge", gauge@pushforward))
            first_loss = {2: 15, 3: 19}.get(masses[0].rows // 16)
            seam_failures = set()
            seam_ancestry = []
            def stage_audit(stage, rows, resolved, transform, new_rows):
                if faces[0][16] and len(seam_failures) < len(seam_controls):
                    parent_map = transform - (transform @ resolved) @ resolved.T
                    seam_ancestry.append((parent_map, -(parent_map @ rows @ drift) @ rows.T))
                    for power, state in seam_controls:
                        rejection = new_rows @ state
                        if power in seam_failures or mp.norm(rejection) <= mp.mpf("1e-8")*mp.norm(state):
                            continue
                        seam_failures.add(power)
                        witness = rejection.T/mp.norm(rejection)
                        parent = witness @ transform
                        parent = (parent - (parent @ resolved) @ resolved.T) @ rows
                        tangent_state = state - rows.T @ (rows @ state)
                        terms = [(name, mp.nstr((parent @ part @ tangent_state)[0], 10))
                                 for name, part in drift_parts]
                        raw = np.array([row for _, group in raw_groups for row in group.tolist()],
                                       dtype=float)
                        parent_array = np.asarray(parent.tolist(), dtype=float).ravel()
                        weights = np.linalg.lstsq(raw.T, parent_array, rcond=1e-10)[0]
                        parent_error = np.linalg.norm(raw.T @ weights - parent_array)
                        print(f"Seam first rejection ({label}) p={power} stage={stage}: "
                              f"norm={mp.nstr(mp.norm(rejection), 10)}, terms={terms}, "
                              f"parent outside primary span={parent_error:.9g}", flush=True)
                        trace_primary_ancestry(f"{label} p={power}", rows, new_rows,
                                               witness, seam_ancestry, raw_groups, drift)
                if (omit_primary or uniform_multiplier_cutoff or first_loss is None
                    or not stage <= first_loss <= max_stage):
                    return
                parent = transform - (transform@resolved)@resolved.T
                inherited = -(parent@rows@drift)@rows.T
                ancestry.append((parent, inherited))
                if stage == first_loss:
                    witness = trace_radiative_row(label, stage, rows, resolved, transform,
                                                  new_rows, drift_parts, field, control, flow)
                    trace_primary_ancestry(label, rows, new_rows, witness, ancestry,
                                           raw_groups, drift)
                    audit_multiplier_lift(label, rows, transform, resolved, witness,
                                          raw_groups, drift, flow, field, control)
        source_audit_count = len(source_audits)
        histories.append(propagate(initial,drift,forcing,flow,mp.mp.dps,keep_mp=True,max_stage=max_stage,
                                   homogeneous_audit=homogeneous_audit,
                                   source_audit=source_audits if split_source or radial_profiles else None,
                                   stage_audit=stage_audit,
                                   uniform_multiplier_cutoff=uniform_multiplier_cutoff,
                                   exact_products=exact_products))
        if faces[0][17]:
            audit_compact_preservation(histories[-1], field, compact_state, label)
            from einstein_compact_phase_audit import audit_history

            to_array = lambda matrix: np.asarray(matrix.tolist(), dtype=float)
            observation_rows = mp.matrix(compact_fields+compact_momenta)
            flux_rows = mp.matrix([row.tolist()[0] for face_flux in fluxes for row in face_flux])
            if common_chart and label == "inner":
                observation_rows -= (observation_rows@translation)@shear
                flux_rows -= (flux_rows@translation)@shear
            observations = to_array(observation_rows)
            targets = to_array(mp.matrix(compact_q+compact_p))
            anchors = np.column_stack([to_array(ref).ravel() for ref in references[:2]])
            cutoff = float(uniform_multiplier_cutoff) if uniform_multiplier_cutoff else None
            boundary_flux = to_array(flux_rows)
            spatial_reference = np.column_stack((to_array(pullback@p.T@tangent.T@compact_load).ravel(),
                                                 to_array(references[3]).ravel()))
            frame_charge_indices = np.arange(nq+count, 2*nq)
            strong_trial = strong_momentum = None
            if faces[0][19] is not None:
                metric_load, momentum_load, momentum_coefficients = faces[0][19]
                inner_tangent = tangent[:metric_load.rows, :]
                momentum_basis = to_array(pullback@p.T@inner_tangent.T@momentum_load)
                coefficients = to_array(momentum_coefficients).ravel()
                strong_momentum = (momentum_basis, coefficients)
                strong_trial = np.column_stack((to_array(pullback@q.T@inner_tangent.T@metric_load),
                                                momentum_basis@coefficients))
            drift_arrays = [(name, to_array(block)) for name, block in drift_parts]
            sampled_stages = {0, 1, 6, 8, 42, 49, 50, len(histories[-1])-1}
            diagnostics = audit_history([to_array(rows) for rows, _ in histories[-1]], observations,
                                        targets, anchors, to_array(drift), to_array(flow),
                                        to_array(common_poisson), len(compact_fields), float(compact_pairing),
                                        label, cutoff, drift_arrays,
                                        stages=sampled_stages,
                                        primary_groups=[(name, to_array(group)) for name, group in raw_groups],
                                        boundary_flux=boundary_flux, spatial_reference=spatial_reference,
                                        frame_charge_indices=frame_charge_indices, strong_trial=strong_trial,
                                        strong_momentum=strong_momentum)
            if history_output is not None:
                history_output.update({f"{label}_compact_{name}": value for name, value in (
                    ("observations", observations), ("targets", targets), ("references", anchors),
                    ("field_count", len(compact_fields)), ("pairing", float(compact_pairing)),
                    ("boundary_flux", boundary_flux),
                    ("bulk_spatial", dict(drift_arrays)["bulk-spatial"]),
                    ("spatial_reference", spatial_reference),
                    ("frame_charge_indices", frame_charge_indices),
                    ("multiplier_cutoff", cutoff if cutoff is not None else np.nan),
                    ("phase_diagnostics", diagnostics))})
                if strong_trial is not None:
                    history_output[f"{label}_compact_strong_trial"] = strong_trial
                    history_output[f"{label}_compact_strong_momentum_basis"] = momentum_basis
                    history_output[f"{label}_compact_strong_momentum_target"] = coefficients
        if history_output is not None:
            if faces[0][17]:
                history_output[f"{label}_compact_state"] = compact_state
            history_output[f"{label}_poisson"] = np.asarray(common_poisson.tolist(), dtype=float)
            if master_fields:
                history_output[f"{label}_master"] = field
            if faces[0][16]:
                for power, state in seam_controls:
                    history_output[f"{label}_seam_control_{power}"] = np.asarray(state.tolist(), dtype=float)
            for name, block in refined_rows.items():
                common_block = block@chart if common_chart and label == "inner" else block
                history_output[f"{label}_refined_{name}"] = np.asarray(common_block.tolist(),dtype=float)
            history_output[f"{label}_flow"] = np.asarray(flow.tolist(), dtype=float)
            history_output[f"{label}_drift"] = np.asarray(drift.tolist(), dtype=float)
            for stage, (stage_rows, _) in enumerate(histories[-1]):
                history_output[f"{label}_rows_{stage}"] = np.asarray(stage_rows.tolist(), dtype=float)
            if len(source_audits) > source_audit_count:
                history_output[f"{label}_source_map"] = np.array([
                    [mp.nstr(value, mp.mp.dps) for value in row]
                    for row in source_audits[-1].tolist()])

        if master_fields:
            audit_master_preservation(histories[-1], master_fields, label, master_controls, smooth_controls)
            audit_phase_preservation(histories[-1], phase_controls, label)
            if faces[0][16]:
                audit_seam_controls(histories[-1], seam_controls, refined_rows, pushforward,
                                    drift, flow, field, label)
            if omit_primary:
                original = dict(primary_groups)
                omitted = (original["flux-matching"][0:1,:] if omit_primary == "radial"
                           else original["shift"])
                audit_omitted_row_recovery(histories[-1], omitted@pushforward, label, omit_primary)
        canonical_basis = -canonical_rows(basis.T, nq, shift_count).T
        bracket = canonical_basis@basis.T
        if exact_products:
            null_basis = primary_null_basis(bracket.T, primary_cutoff)
            rank = bracket.rows - null_basis.rows
            directions = null_basis@canonical_basis
        else:
            u_bracket,s,_ = mp.svd(bracket)
            rank = sum(x>mp.mpf("1e-10") for x in s)
            directions = u_bracket[:,rank:].T@canonical_basis
        secondary = directions@hamiltonian
        secondary -= (secondary@basis.T)@basis
        _,sec_values,_ = mp.svd(secondary)
        print(f"Sourced preservation ({label}): homogeneous rank="
              f"{sum(x>mp.mpf('1e-6') for x in sec_values)}, "
              f"source norm={mp.nstr(mp.norm(directions@drive),12)}")
        print(f"Full lapse primary ({label}): null momentum rows={zero_momenta.rows}, "
              f"independent rows={independent}, bracket rank={rank}, nullity={independent-rank}")

    if audit_frame is not None:
        return None
    left,right = sections
    mapped_primary = right@transport
    defect = mp.norm(mapped_primary-(mapped_primary@left.T)@left)
    print(f"Full lapse primary frame transport defect={mp.nstr(defect,8)}")

    for stage,((c,b),(other,other_b)) in enumerate(zip(*histories)):
        if radial_profiles and stage not in (0,len(histories[0])-1):
            continue
        mapped = other if common_chart else other@transport
        components = mapped@c.T
        row_defect = mp.norm(mapped-components@c)
        affine_defect = mp.norm(components@b-other_b)
        if stage >= 32:
            previous_rows = histories[1][stage-1][0].rows
            fresh = components@b-other_b
            print(f"New affine rows stage={stage}: " + str([
                mp.nstr(mp.norm(fresh[i,:]),9) for i in range(previous_rows,other.rows)]))
        print(f"Full-shift transport stage={stage}, rows={c.rows}/{other.rows}, "
              f"row defect={mp.nstr(row_defect,9)}, affine defect={mp.nstr(affine_defect,9)}")

    if (split_source or radial_profiles) and len(source_audits) == 2:
        stacked = mp.matrix(source_audits[0].tolist()+source_audits[1].tolist())
        # Equilibrate only for the condition diagnostic. Preserve the
        # original source normalization in the compatibility defect.
        scaled = mp.matrix(stacked)
        for i in range(stacked.cols):
            scaled[:,i] /= mp.norm(stacked[:,i])
        _,values,_ = mp.svd(scaled)
        print("Joint column-normalized compatibility singular values:",
              [mp.nstr(x,12) for x in values])

        if radial_profiles and common_chart:
            motion = mp.zeros(ambient,1)
            unit_radial = mp.zeros(tangent.rows,1)
            for i in (masses[0].rows-1,tangent.rows-1):
                unit_radial[i] = 1
            motion[:count,:] = tangent.T@unit_radial
            for i,sign in enumerate((1,-1)):
                motion[nq+count+3*i+2] = 2*mp.mpf(".1")*sign
            geometry = {}
            if master_fields:
                geometry = {
                    "raw spatial metric": mp.matrix(raw_metric),
                    "raw spatial momentum": mp.matrix(raw_momentum),
                    "radial displacement and momentum": mp.matrix(radial_phase_space),
                    "time and charge": mp.matrix([row for i in (0,3)
                                                  for row in (frames[i,:].tolist()[0], charges[i,:].tolist()[0])]),
                    "tangential frame and charge": mp.matrix([row for i in (1,4)
                                                              for row in (frames[i,:].tolist()[0], charges[i,:].tolist()[0])]),
                    "boost and charge": mp.matrix([row for i in (2,5)
                                                   for row in (frames[i,:].tolist()[0], charges[i,:].tolist()[0])]),
                }
            endpoint_inputs = (histories, profiled_drive,
                               (poisson,chart_inverse@poisson@chart_inverse.T),
                               nq, hamiltonian, q.T@tangent.T@unit_radial, motion, master_traces,
                               (master_fields, master_moments, geometry, chart))
            return stacked, profiled_drive.T @ profiled_drive, endpoint_inputs


def audit_common_frame_charges(frame_rows, energies, fluxes, charges, core, poisson,
                               hamiltonian, shift_rows, shift_primary, relative):
    """Identify common-frame identities before choosing a gauge section."""
    time_charge = charges[0:1,:] + charges[3:4,:]
    tangential_charge = charges[1:2,:] + charges[4:5,:]
    boost_charge = charges[2:3,:] + charges[5:6,:]
    identity = mp.matrix([frame_rows[0]]) + mp.matrix([frame_rows[3]])
    identity -= energies[0]-energies[1]+time_charge
    core_rows = mp.matrix(core)
    time_brackets = time_charge@poisson@core_rows.T
    combined_brackets = (time_charge+boost_charge)@poisson@core_rows.T
    print(f"Common frame charge: time-energy identity={mp.nstr(mp.norm(identity),9)}, "
          f"free time-charge drift={mp.nstr(mp.norm(time_charge@poisson@hamiltonian),9)}, "
          f"time brackets with tangential charges="
          f"{[mp.nstr(time_brackets[index],9) for index in (1,4)]}, "
          f"time-plus-boost primary bracket={mp.nstr(mp.norm(combined_brackets),9)}", flush=True)
    tangential_identity = mp.matrix([frame_rows[1]]) + mp.matrix([frame_rows[4]])
    tangential_identity += mp.mpf("9.6")*(fluxes[0][1]-fluxes[1][1])-tangential_charge
    drift = poisson@hamiltonian
    print(f"Common tangential charge: flux identity={mp.nstr(mp.norm(tangential_identity),9)}, "
          f"free drift={mp.nstr(mp.norm(tangential_charge@drift),9)}, "
          f"primary bracket={mp.nstr(mp.norm(tangential_charge@poisson@core_rows.T),9)}")
    print(f"Shift momentum derivative identity: "
          f"residual={mp.nstr(mp.norm(shift_primary@drift+shift_rows),9)}, "
          f"primary bracket={mp.nstr(mp.norm(shift_primary@poisson@core_rows.T),9)}", flush=True)
    radial = fluxes[0][0]-fluxes[1][0]
    frame_part = (6*relative[0:1,:]-2*relative[2:3,:])/16
    bare_part = radial-frame_part
    for name, block in (("time", mp.matrix([frame_rows[i] for i in (0,3)])),
                        ("boost", mp.matrix([frame_rows[i] for i in (2,5)])),
                        ("linear shift", shift_rows)):
        bare = bare_part@poisson@block.T
        frame = frame_part@poisson@block.T
        bare, frame, total = (mp.norm(value) for value in (bare, frame, bare+frame))
        print(f"Radial matching bracket with {name}: bare={mp.nstr(bare,9)}, "
              f"frame={mp.nstr(frame,9)}, total={mp.nstr(total,9)}", flush=True)


def audit_compact_flow(initial, drift, flow, field, references, label):
    """Compare projected continuum jets and the constrained ADM velocity."""
    c, a, b = (np.asarray(item.tolist(), dtype=float) for item in (initial, drift, flow))
    q, p, dq, dp = (np.asarray(item.tolist(), dtype=float).ravel() for item in references)
    state = q + p
    reference = dq + dp
    free = a @ state
    multipliers = np.linalg.lstsq(c @ b, -c @ free, rcond=1e-8)[0]
    actual = free + b @ multipliers
    error = actual - reference
    print(f"Compact ADM flow ({label}): primary={np.linalg.norm(c @ state):.9g}, "
          f"reference tangency={np.linalg.norm(c @ reference):.9g}, "
          f"ADM tangency={np.linalg.norm(c @ actual):.9g}, "
          f"relative phase error={np.linalg.norm(error)/np.linalg.norm(reference):.9g}, "
          f"relative master velocity error={np.linalg.norm(field @ error)/np.linalg.norm(field @ dq):.9g}",
          flush=True)


    _, singular, right = np.linalg.svd(c, full_matrices=True)
    tangent = right[np.count_nonzero(singular > 1e-10):].T
    sampled = field @ tangent

    def fit(vector):
        target = field @ vector
        coordinates = tangent.T @ vector
        correction = np.linalg.lstsq(sampled, target - sampled @ coordinates, rcond=1e-10)[0]
        return tangent @ (coordinates + correction)

    fitted_q, fitted_p, fitted_dq, fitted_dp = map(fit, (q, p, dq, dp))
    fitted = fitted_q + fitted_p
    fitted_reference = fitted_dq + fitted_dp
    raw = a @ fitted
    left, singular, right = np.linalg.svd(c @ b, full_matrices=False)
    active = singular > 1e-8
    multipliers = -right[active].T @ ((left[:, active].T @ (c @ raw)) / singular[active])
    actual = raw + b @ multipliers
    error = actual - fitted_reference
    print(f"Compact primary fit ({label}): primary={np.linalg.norm(c @ fitted):.9g}, "
          f"metric correction={np.linalg.norm(fitted_q-q)/np.linalg.norm(q):.9g}, "
          f"momentum correction={np.linalg.norm(fitted_p-p)/np.linalg.norm(p):.9g}, "
          f"sample fit error={np.linalg.norm(field @ (fitted_q-q))/np.linalg.norm(field @ q):.9g}, "
          f"reference velocity fit error={np.linalg.norm(field @ (fitted_dq-dq))/np.linalg.norm(field @ dq):.9g}, "
          f"ADM tangency={np.linalg.norm(c @ actual):.9g}, "
          f"relative phase error={np.linalg.norm(error)/np.linalg.norm(fitted_reference):.9g}, "
          f"relative master velocity error={np.linalg.norm(field @ error)/np.linalg.norm(field @ fitted_dq):.9g}",
          flush=True)
    return fitted


def audit_compact_preservation(history, field, state, label):
    target = field @ state
    previous = 0
    for stage, (rows, _) in enumerate(history):
        c = np.asarray(rows.tolist(), dtype=float)
        sampled = field - (field @ c.T) @ c
        left, singular, _ = np.linalg.svd(sampled, full_matrices=False)
        reachable = left[:, singular > 1e-10*np.linalg.norm(field, 2)]
        error = np.linalg.norm(target - reachable @ (reachable.T @ target))/np.linalg.norm(target)
        print(f"Compact preservation ({label}) stage={stage}: "
              f"new={np.linalg.norm(c[previous:] @ state):.9g}, "
              f"total={np.linalg.norm(c @ state):.9g}, sample fit error={error:.9g}", flush=True)
        previous = c.shape[0]


def audit_independent_evolution(label, initial, drift, flow, field, control, metric, momentum, nq, count, primary_groups, pushforward):
    """Compare the discrete ADM vector field on independently reconstructed data."""
    def as_array(matrix):
        return np.asarray(matrix.tolist(), dtype=float)

    c, h, m = map(as_array, (initial, drift, flow))
    q, p = as_array(metric).ravel(), as_array(momentum).ravel()
    chart = c@m
    u, singular, right = np.linalg.svd(chart, full_matrices=False)
    active = singular > 1e-6

    def velocity(state):
        raw = h@state
        normal = c@raw
        coefficients = right[active].T@((u[:, active].T@normal)/singular[active])
        return raw-m@coefficients

    raw_momentum = pushforward @ momentum
    for name, group in primary_groups:
        print(f"Independent momentum primary ({label}) {name}: "
              f"defect={mp.nstr(mp.norm(group@raw_momentum),9)}")
    charges = np.arange(nq+count, 2*nq)
    correction = np.linalg.lstsq(c[:, charges], -c@p, rcond=1e-10)[0]
    completed_p = p.copy()
    completed_p[charges] += correction
    print(f"Independent frame-charge lift ({label}): defect={np.linalg.norm(c@completed_p):.9g}, "
          f"correction norm={np.linalg.norm(correction):.9g}, "
          f"drift change={np.linalg.norm(h@(completed_p-p)):.9g}")
    qdot = velocity(completed_p)
    pdot = velocity(q)
    # ADM Gram convention is 4/5 times the unit spherical-harmonic pairing.
    # The kinetic and potential normalizations relative to the exact control
    # are 16 and 1/16, respectively.
    expected_qdot = (8/3)*control
    expected_force = -192/12155
    measured_force = q[:count]@pdot[nq:nq+count]/0.8
    measured_pairing = q[:count]@p[nq:nq+count]/0.8
    print(f"Independent ADM evolution ({label}): initial metric defect={np.linalg.norm(c@q):.9g}, "
          f"momentum defect={np.linalg.norm(c@p):.9g}, "
          f"master pairing={measured_pairing:.9g}, "
          f"initial master fit={np.linalg.norm(field@q-control)/np.linalg.norm(control):.9g}")
    print(f"Independent ADM evolution ({label}): master velocity relative error="
          f"{np.linalg.norm(field@qdot-expected_qdot)/np.linalg.norm(expected_qdot):.9g}, "
          f"projected force={measured_force:.9g}, expected force={expected_force:.9g}, "
          f"tangency defects={np.linalg.norm(c@qdot):.9g}/{np.linalg.norm(c@pdot):.9g}", flush=True)
    original = dict(primary_groups)
    full_drift = as_array(drift)
    chart_map = as_array(pushforward)
    for name, covectors in (("radial matching", original["flux-matching"][0:1,:]),
                             ("shift", original["shift"]),
                             ("shift momentum", original["shift-primary"])):
        block = as_array(covectors)@chart_map
        for mode, state, projected_velocity in (("metric", q, pdot),
                                                ("momentum", completed_p, qdot)):
            free = full_drift@state
            print(f"Boundary evolution ({label}) {name}, {mode}: "
                  f"state={np.linalg.norm(block@state):.9g}, "
                  f"free derivative={np.linalg.norm(block@free):.9g}, "
                  f"multiplier correction={np.linalg.norm(block@(projected_velocity-free)):.9g}, "
                  f"total derivative={np.linalg.norm(block@projected_velocity):.9g}")
    return (("metric", q), ("charge-completed momentum", completed_p))


def audit_phase_preservation(history, controls, label):
    """Locate incompatibility of reconstructed phase data with the growing row span."""
    for name, state in controls:
        unit = state / np.linalg.norm(state)
        first_failure = None
        for stage, (rows, _) in enumerate(history):
            c = np.asarray(rows.tolist(), dtype=float)
            residual = np.linalg.norm(c@unit)
            if first_failure is None and residual > 1e-8:
                first_failure = stage
                print(f"Phase preservation ({label}) {name}: first failure stage={stage}, "
                      f"relative residual={residual:.9g}", flush=True)
        print(f"Phase preservation ({label}) {name}: terminal relative residual={residual:.9g}, "
              f"first failure={first_failure}", flush=True)


def audit_seam_controls(history, controls, refined, pushforward, drift, flow, field, label):
    """Measure lapse jets and the specific new rows that reject matched data."""
    def array(matrix):
        return np.asarray(matrix.tolist(), dtype=float)

    a, b = array(drift), array(flow)
    moment = array(refined["lapse_metric"] @ pushforward)[-4:]
    expected_velocity = array(refined["lapse_velocity"] @ pushforward)[-4:]
    print(f"Seam lapse velocity identity ({label}): "
          f"drift={np.linalg.norm(moment @ a - expected_velocity):.9g}, "
          f"multiplier={np.linalg.norm(moment @ b):.9g}")
    previous = 0
    master_cutoff = 1e-10*np.linalg.norm(field, 2)
    reported_ranks = None
    for stage, (rows, _) in enumerate(history):
        c = array(rows)
        u, singular, vh = np.linalg.svd(c @ b, full_matrices=True)
        keep = singular > 1e-8
        active = np.count_nonzero(keep)
        free_lapse = moment @ b @ vh[active:].T
        left_lapse, lapse_sigma, _ = np.linalg.svd(free_lapse, full_matrices=False)
        resolved_lapse = left_lapse[:, lapse_sigma > 1e-10*np.linalg.norm(moment, 2)]
        restricted = field - (field @ c.T) @ c
        restricted_moment = moment - (moment @ c.T) @ c
        _, m, vh_m = np.linalg.svd(restricted_moment, full_matrices=False)
        imposed = vh_m[m > 1e-10*np.linalg.norm(moment, 2)]
        conditioned = restricted - (restricted @ imposed.T) @ imposed
        derivative_rows = moment @ a - (
            ((moment @ b @ vh[:active].T) / singular[keep]) @ (u[:, :active].T @ c @ a)
        )
        derivative_rows -= resolved_lapse @ (resolved_lapse.T @ derivative_rows)
        restricted_jet = derivative_rows - (derivative_rows @ c.T) @ c
        restricted_jet -= (restricted_jet @ imposed.T) @ imposed
        _, jet_sigma, jet_vh = np.linalg.svd(restricted_jet, full_matrices=False)
        jets = jet_vh[jet_sigma > 1e-10*np.linalg.norm(moment @ a, 2)]
        conditioned_jet = conditioned - (conditioned @ jets.T) @ jets
        reachable, singular_field, _ = np.linalg.svd(restricted, full_matrices=False)
        ranks = (np.count_nonzero(singular_field > master_cutoff),) + tuple(
            np.count_nonzero(np.linalg.svd(block, compute_uv=False) > master_cutoff)
            for block in (conditioned, conditioned_jet)
        )
        reachable = reachable[:, :ranks[0]]
        if ranks != reported_ranks:
            print(f"Seam master ranks ({label}) stage={stage}: base={ranks[0]}, "
                  f"with four metric moments={ranks[1]}, with resolved time jets={ranks[2]}",
                  flush=True)
            reported_ranks = ranks
        for power, state in controls:
            z = array(state).ravel()
            raw = a @ z
            multiplier = -vh[:active].T @ ((u[:, :active].T @ (c @ raw)) / singular[keep])
            dz = raw + b @ multiplier
            new = c[previous:]
            derivative = moment @ dz
            unresolved = derivative - resolved_lapse @ (resolved_lapse.T @ derivative)
            target = field @ z
            target_error = np.linalg.norm(target - reachable @ (reachable.T @ target))
            relative_target_error = target_error / np.linalg.norm(target)
            print(f"Seam preservation ({label}) p={power} stage={stage}: "
                  f"new={np.linalg.norm(new @ z):.9g}, total={np.linalg.norm(c @ z):.9g}, "
                  f"tangency={np.linalg.norm(c @ dz):.9g}, "
                  f"master={np.linalg.norm(restricted @ z):.9g}, "
                  f"master target residual={relative_target_error:.9g}, "
                  f"moments={moment @ z}, derivative={derivative}, "
                  f"unresolved derivative={np.linalg.norm(unresolved):.9g}", flush=True)
        previous = c.shape[0]


def audit_omitted_row_recovery(history, omitted, label, name):
    """Check whether the original omitted rows are regenerated by preservation."""
    block = np.asarray(omitted.tolist(), dtype=float)
    scale = np.linalg.norm(block, ord=2)
    previous = None
    for stage, (rows, _) in enumerate(history):
        c = np.asarray(rows.tolist(), dtype=float)
        remainder = block - (block@c.T)@c
        singular = np.linalg.svd(remainder, compute_uv=False)
        rank = np.count_nonzero(singular > 1e-10*scale)
        if rank != previous or stage == len(history)-1:
            print(f"Omitted row recovery ({label}) {name}: stage={stage}, "
                  f"missing rank={rank}, relative norm={singular[0]/scale:.9g}", flush=True)
        previous = rank



def trace_radiative_row(label, stage, rows, resolved, transform, new_rows, drift_parts, field, control, flow):
    """Resolve the new constraint combination that removes the field direction."""
    c = np.asarray(rows.tolist(), dtype=float)
    n = np.asarray(new_rows.tolist(), dtype=float)
    before = field - (field @ c.T) @ c
    after = before - (before @ n.T) @ n
    left, singular, _ = np.linalg.svd(after, full_matrices=False)
    reachable = left[:, singular > 1e-10*np.linalg.norm(field, ord=2)]
    removed = before@n.T
    removed -= reachable@(reachable.T@removed)
    _, strength, right = np.linalg.svd(removed, full_matrices=False)
    witness = right[0]
    parent = mp.matrix([witness.tolist()])@transform
    parent = parent - (parent@resolved)@resolved.T
    parent = parent@rows

    def projected_row(drift):
        raw = parent@drift
        return raw-(raw@rows.T)@rows

    control = control/np.linalg.norm(control)
    representative = np.linalg.lstsq(before, control, rcond=1e-10)[0]
    representative -= c.T@(c@representative)
    total_drift = sum((drift for _, drift in drift_parts), mp.zeros(c.shape[1]))
    free_velocity = np.asarray(total_drift.tolist(), dtype=float)@representative
    multiplier_image = np.asarray(resolved.tolist(), dtype=float)
    free_defect = c@free_velocity
    velocity_defect = free_defect - multiplier_image@(multiplier_image.T@free_defect)
    pieces = [(name, projected_row(drift)) for name, drift in drift_parts]
    closure = sum((row for _, row in pieces),mp.zeros(1,c.shape[1])) - mp.matrix([witness.tolist()])@new_rows
    print(f"Radiative ADM row ({label}): stage={stage}, strength={strength[0]:.9g}, "
          f"decomposition error={mp.nstr(mp.norm(closure),8)}, "
          f"parent multiplier defect={mp.nstr(mp.norm(parent@flow),8)}")
    print(f"Radiative control ({label}): field fit={np.linalg.norm(field@representative-control):.9g}, "
          f"best preservation velocity defect={np.linalg.norm(velocity_defect):.9g}, "
          f"removed row on control={witness@n@representative:.9g}")
    for name, row in pieces:
        values = np.asarray(row.tolist(), dtype=float).ravel()
        print(f"Radiative ADM term ({label}) {name}: row norm={np.linalg.norm(values):.9g}, "
              f"control contraction={values@representative:.9g}", flush=True)

    return mp.matrix([witness.tolist()])


def trace_primary_ancestry(label, rows, new_rows, witness, ancestry, groups, drift):
    """Expand a preservation witness in derivatives of the original primary rows."""
    primary_count = ancestry[0][0].cols
    primary = rows[:primary_count, :]
    raw = mp.matrix([row for _, block in groups for row in block.tolist()])
    scales = [mp.norm(raw[i,:]) for i in range(raw.rows)]
    normalized = mp.matrix([[(entry/scale if scale else entry) for entry in row]
                            for row,scale in zip(raw.tolist(), scales)])
    # Solve in the orthonormal primary coordinates, avoiding a wide pseudoinverse.
    chart = normalized @ primary.T
    lift = (chart.T@chart)**-1 @ chart.T
    projected_primary = chart@primary
    print(f"Primary ancestry ({label}): discarded raw span norm="
          f"{mp.nstr(mp.norm(normalized-projected_primary),9)}")
    polynomial = [mp.matrix([[0]*rows.rows + witness.tolist()[0]])]
    for parent,inherited in reversed(ancestry):
        width = parent.cols
        updated = [mp.zeros(1,width) for _ in range(len(polynomial)+1)]
        for order, coefficients in enumerate(polynomial):
            added = coefficients[:,width:]
            updated[order] += coefficients[:,:width] + added@inherited
            updated[order+1] += added@parent
        polynomial = updated
    coefficients = [item@lift for item in polynomial]
    recovered = mp.zeros(1, rows.cols)
    raw_recovered = mp.zeros(1, rows.cols)
    offset = 0
    for name,block in groups:
        indices = slice(offset,offset+block.rows)
        contribution = mp.zeros(1,rows.cols)
        for weights in reversed(coefficients):
            contribution = contribution@drift + weights[:,indices]@projected_primary[indices,:]
        recovered += contribution
        print(f"Primary ancestry ({label}) {name}: coefficient norm="
              f"{mp.nstr(mp.sqrt(sum(mp.norm(w[:,indices])**2 for w in coefficients)), 9)}, "
              f"row norm={mp.nstr(mp.norm(contribution),9)}", flush=True)
        offset += block.rows
    for weights in reversed(coefficients):
        raw_recovered = raw_recovered@drift + weights@normalized
    print(f"Primary ancestry ({label}): max derivative={len(polynomial)-1}, "
          f"reconstruction residual={mp.nstr(mp.norm(recovered-witness@new_rows),9)}, "
          f"raw residual={mp.nstr(mp.norm(raw_recovered-witness@new_rows),9)}", flush=True)

    indices = {}
    offset = 0
    for name, block in groups:
        indices[name] = list(range(offset, offset+block.rows))
        offset += block.rows
    if "frame-charge" in indices and "energy-matching" in indices:
        frames = indices["frame-charge"]
        energy, = indices["energy-matching"]
        time_rows = [frames[0], frames[3]]
        common_time = sum((scales[index]*projected_primary[index,:] for index in time_rows),
                          mp.zeros(1,rows.cols)) - scales[energy]*projected_primary[energy,:]
        if mp.norm(common_time@drift) < mp.mpf("1e-35"):
            for weights in coefficients[1:]:
                energy_weight = weights[0,energy]/scales[energy]
                for index in time_rows:
                    weights[0,index] += energy_weight*scales[index]
                weights[0,energy] = 0
            del indices["frame-charge"]
            indices["time-charge"] = time_rows
            indices["tangential-charge"] = [frames[1], frames[4]]
            indices["boost-charge"] = [frames[2], frames[5]]
            adapted = mp.zeros(1,rows.cols)
            for name, subset in indices.items():
                contribution = mp.zeros(1,rows.cols)
                for weights in reversed(coefficients):
                    contribution = contribution@drift
                    for index in subset:
                        contribution += weights[0,index]*projected_primary[index,:]
                adapted += contribution
                print(f"Charge-adapted ancestry ({label}) {name}: "
                      f"row norm={mp.nstr(mp.norm(contribution),9)}", flush=True)
            print(f"Charge-adapted ancestry ({label}): "
                  f"reconstruction residual={mp.nstr(mp.norm(adapted-witness@new_rows),9)}",
                  flush=True)


def omit_primary_rows(groups, omission):
    """Create a diagnostic starting system with one slot omitted."""
    if omission == "radial":
        return [(name, block[1:,:] if name == "flux-matching" else block)
                for name, block in groups]
    if omission == "linear-shift":
        return [(name, block) for name, block in groups if name != "shift"]
    return groups


def common_charge_groups(groups):
    """Replace the two matching rows by common charges via invertible row operations."""
    maps = dict(groups)
    frames = maps["frame-charge"]
    flux = maps["flux-matching"]
    maps["energy-matching"] = frames[0:1,:] + frames[3:4,:] - maps["energy-matching"]
    tangent = frames[1:2,:] + frames[4:5,:] + mp.mpf("9.6")*flux[1:2,:]
    maps["flux-matching"] = mp.matrix(flux[0:1,:].tolist()+tangent.tolist())
    return [(name, maps[name]) for name, _ in groups]


def audit_multiplier_lift(label, rows, transform, resolved, witness, groups, drift, flow, field, control):
    """Check the first-loss row before and after eliminating the multipliers."""
    from scipy.linalg import null_space

    c = np.asarray(rows.tolist(), dtype=float)
    restricted_field = field - (field @ c.T) @ c
    target = control / np.linalg.norm(control)
    representative = np.linalg.lstsq(restricted_field, target, rcond=1e-10)[0]
    representative -= c.T@(c@representative)
    z = mp.matrix(representative.tolist())
    image = rows@flow
    u = np.asarray(resolved.tolist(), dtype=float)
    normal = np.asarray(image.tolist(), dtype=float)
    reduced = u.T@normal
    rhs = -u.T@np.asarray((rows@drift@z).tolist(), dtype=float).ravel()
    coefficients = np.linalg.lstsq(reduced, rhs, rcond=None)[0]
    velocity = drift@z + flow@mp.matrix(coefficients.tolist())
    parent = witness@transform
    parent -= (parent@resolved)@resolved.T
    adjoint = parent@rows
    residual = rows@velocity
    print(f"Augmented preservation ({label}): multiplier rank={resolved.cols}/{flow.cols}, "
          f"resolved velocity defect={mp.nstr(mp.norm(resolved.T@residual),9)}, "
          f"unresolved velocity defect={mp.nstr(mp.norm(residual-resolved@(resolved.T@residual)),9)}, "
          f"witness on chosen velocity={mp.nstr((adjoint@velocity)[0],9)}, "
          f"witness multiplier norm={mp.nstr(mp.norm(adjoint@flow),9)}")

    tangent = null_space(c, rcond=1e-10)
    free = np.asarray((rows@drift).tolist(), dtype=float)@tangent
    u_all, singular, _ = np.linalg.svd(normal, full_matrices=False)
    tangent_field = field@tangent
    before = np.linalg.norm(tangent_field@np.linalg.lstsq(tangent_field, target, rcond=1e-10)[0]-target)
    for cutoff in (1e-4, 1e-6, 1e-8):
        active = singular > cutoff
        u_cut = u_all[:, active]
        obstruction = free-u_cut@(u_cut.T@free)
        _, obstruction_singular, right = np.linalg.svd(obstruction, full_matrices=True)
        rank = np.count_nonzero(obstruction_singular > 1e-6)
        reachable = tangent_field@right[rank:,:].T
        fitted = reachable@np.linalg.lstsq(reachable, target, rcond=1e-10)[0]
        print(f"Multiplier feasibility ({label}): cutoff={cutoff:g}, "
              f"multiplier rank={np.count_nonzero(active)}, new rank={rank}, "
              f"field residual before={before:.9g}, after={np.linalg.norm(fitted-target):.9g}")
    weakest = singular[singular > 1e-6][-1]
    discarded = singular[singular <= 1e-6]
    print(f"Multiplier gap ({label}): weakest retained={weakest:.9g}, "
          f"strongest discarded={discarded[0] if discarded.size else 0:.9g}", flush=True)

    # Check the geometric row operation and its action on the multiplier flow.
    maps = dict(groups)
    f = maps["frame-charge"]
    flux = maps["flux-matching"]
    energy = maps["energy-matching"]
    time = f[0:1,:]+f[3:4,:]-energy
    tangent = f[1:2,:]+f[4:5,:]+mp.mpf("9.6")*flux[1:2,:]
    primary = mp.matrix([row for _,block in groups for row in block.tolist()])
    changed = dict(common_charge_groups(groups))
    alternative = mp.matrix([row for name,_ in groups for row in changed[name].tolist()])
    # Recover the original two rows using the inverse geometric transformation.
    changed["energy-matching"] = f[0:1,:]+f[3:4,:]-time
    changed["flux-matching"] = mp.matrix(flux[0:1,:].tolist()+
                                         ((tangent-f[1:2,:]-f[4:5,:])/mp.mpf("9.6")).tolist())
    roundtrip = mp.matrix([row for name,_ in groups for row in changed[name].tolist()])
    print(f"Equivalent primary equations ({label}): roundtrip row error="
          f"{mp.nstr(mp.norm(roundtrip-primary),9)}, "
          f"multiplier image roundtrip error={mp.nstr(mp.norm((roundtrip-primary)@flow),9)}, "
          f"rewritten primary rows={alternative.rows}", flush=True)


def audit_master_preservation(history, master_fields, label, master_controls=None, smooth_controls=None):
    """Track the reachable bulk master configurations before taking the quotient."""
    field = np.vstack([np.asarray(rows.tolist(), dtype=float) for rows in master_fields])
    scale = np.linalg.norm(field, ord=2)
    if not scale:
        print(f"Bulk master preservation ({label}): ambient map is zero")
        return
    cutoff = 1e-10 * scale
    previous_rank = None
    control_lost = False
    control = None
    if master_controls is not None:
        control = np.concatenate([np.asarray(column.tolist(), dtype=float).ravel()
                                  for column in master_controls])
        control /= np.linalg.norm(control)
    smooth = None
    smooth_lost = False
    if smooth_controls is not None:
        smooth = np.concatenate([np.asarray(column.tolist(), dtype=float).ravel()
                                 for column in smooth_controls])
        smooth /= np.linalg.norm(smooth)
    for stage, (rows, _) in enumerate(history):
        constraints = np.asarray(rows.tolist(), dtype=float)
        restricted = field - (field @ constraints.T) @ constraints
        left, singular, _ = np.linalg.svd(restricted, full_matrices=False)
        rank = np.count_nonzero(singular > cutoff)
        if rank != previous_rank or stage == len(history)-1:
            print(f"Bulk master preservation ({label}): stage={stage}, "
                  f"constraints={rows.rows}, rank={rank}, "
                  f"relative norm={singular[0]/scale:.9g}", flush=True)
        reachable = left[:, :rank]
        if smooth is not None:
            if stage == 0:
                initial_smooth = reachable@(reachable.T@smooth)
                print(f"Smooth master control ({label}): primary approximation residual="
                      f"{np.linalg.norm(smooth-initial_smooth):.9g}")
                initial_norm = np.linalg.norm(initial_smooth)
                if initial_norm <= 1e-10:
                    print(f"Smooth master control ({label}): no resolved primary projection")
                    smooth = None
                else:
                    initial_smooth /= initial_norm
        if smooth is not None:
            error = np.linalg.norm(initial_smooth-reachable@(reachable.T@initial_smooth))
            lost = error > 1e-8
            if (lost and not smooth_lost) or stage == len(history)-1:
                print(f"Smooth master control ({label}): stage={stage}, "
                      f"additional reachability residual={error:.9g}", flush=True)
            smooth_lost = lost
        if control is not None:
            control_error = np.linalg.norm(control - reachable @ (reachable.T @ control))
            lost = control_error > 1e-8
            if stage == 0 or (lost and not control_lost) or stage == len(history)-1:
                print(f"Bulk master control ({label}): stage={stage}, "
                      f"unit-profile residual={control_error:.9g}", flush=True)
            control_lost = lost
        previous_rank = rank


def test_profile_endpoints(stacked, histories, drives, tensors, nq, hamiltonian, radial_covector, motion, master_traces, bulk_master_data,
                           profile_weights=None, packet_observable="curvature"):
    """Test compatible radial weights in the original coefficient units."""
    cutoff = mp.mpf("1e-6")
    if profile_weights is None:
        _,values,vectors = mp.svd(stacked)
        print("Joint unscaled profile spectrum:",[mp.nstr(value,12) for value in values])
        candidates = [vectors[index,:].T for index,value in enumerate(values) if value <= cutoff]
    else:
        weights = mp.matrix(profile_weights)
        residual = mp.norm(stacked @ weights)
        print(f"Fixed profile compatibility residual={mp.nstr(residual,12)}")
        candidates = [weights] if residual <= cutoff else []
    if not candidates:
        print("Packet comparison unavailable: no jointly compatible source profile.")
    for weights in candidates:
        print("Compatible profile weights:",[mp.nstr(x,20) for x in weights])
        print(f"Compatible profile source norm={mp.nstr(mp.norm(drives@weights),12)}")
        affine = []
        closed = []
        reductions = []
        endpoint_defects = []
        for label,history,poisson in zip(("average","inner"),histories,tensors):
            rows,rhs = history[-1]
            columns = [sum(rhs[i,2*k+j]*weights[k] for k in range(weights.rows))
                       for i in range(rows.rows) for j in range(2)]
            field = mp.matrix([columns[i:i+2] for i in range(0,len(columns),2)])
            affine.append(field)
            closed.append(rows)
            # Flat metric, displacement and frame variables at the
            # temporal endpoints. Keep momenta and shared shifts free.
            endpoint = rows[:,nq:]
            u,s,_ = mp.svd(endpoint)
            rank = sum(x>mp.mpf("1e-10") for x in s)
            cos = field[:,1]
            defect = mp.norm(cos-u[:,:rank]@(u[:,:rank].T@cos))
            endpoint_defects.append(defect)
            print(f"Compatible profile flat endpoint ({label}): "
                  f"defect={mp.nstr(defect,12)}, affine norm={mp.nstr(mp.norm(cos),12)}")
            reductions.append(audit_characteristics(
                rows,field,poisson,hamiltonian,drives@weights,radial_covector,motion,nq,label,
                master_traces if packet_observable == "master" else None,
                bulk_master_data if packet_observable == "bulk-master" else None))
        section_defect = mp.norm(closed[1]@closed[0].T@affine[0]-affine[1])
        print(f"Compatible profile section mismatch={mp.nstr(section_defect,12)}")
        if profile_weights is not None and max(section_defect, *endpoint_defects) > cutoff:
            print("Packet comparison unavailable: the transported flat affine preparation disagrees.")
            continue

        left,right = reductions
        physical_lift = right[0].T@left[0]
        jacobian_sign,jacobian = np.linalg.slogdet(physical_lift)
        if jacobian_sign:
            print(f"Transported quotient log-density gap="
                  f"{abs(left[1]-right[1]-jacobian):.9g}")

        if left[0].shape[1] == right[0].shape[1] == 2:
            compare_flat_packets(left, right, observable=packet_observable if profile_weights is not None else None)
        else:
            print("Packet comparison unavailable: the quotient is not a single canonical pair.")


def compare_flat_packets(left, right, *, observable=None):
    """Compare unit-width Gaussians in a common transported polarization."""
    reference = left[0]
    if observable:
        coordinates = [canonical_observable_pair(reduction, observable) for reduction in (left, right)]
        if any(pair is None for pair in coordinates):
            return
        left_pair,right_pair = coordinates
        reference = reference @ np.linalg.inv(left_pair)
        mismatch = np.linalg.norm(right_pair @ right[0].T @ reference - np.eye(2))
        print(f"Transported {observable} coordinate mismatch={mismatch:.9g}")
        if mismatch > 1e-6:
            print(f"Packet comparison unavailable: {observable} coordinates disagree.")
            return
    center_difference = left[5][:, 1] - right[5][:, 1]
    print(f"Transported flat center gap={np.linalg.norm(right[0].T @ center_difference):.9g}")
    for label, reduction in zip(("average", "inner"), (left, right)):
        physical, _, omega, h, drive, origin, _ = reduction
        lift = physical @ (physical.T @ reference)
        volume = (lift.T @ omega @ lift)[0, 1]
        print(f"Packet ({label}): transported Liouville density={abs(volume):.12g}")
        # q is the first transported coordinate and p is its canonical
        # momentum. The density |volume| is absorbed in the p conversion.
        lift[:, 1] /= volume
        amplitude, response = evolve_flat_packet(lift, omega, h, drive, origin)
        sourced_amplitude = amplitude * np.exp(response / 2)
        print(f"Packet ({label}): zero-source amplitude={amplitude!r}, "
              f"unit-source amplitude={sourced_amplitude!r}, "
              f"log-amplitude source Hessian={response!r}")
        if label == "average":
            reference_values = amplitude, sourced_amplitude, response
        else:
            print(f"Packet gaps: zero-source amplitude={abs(amplitude-reference_values[0]):.9g}, "
                  f"unit-source amplitude={abs(sourced_amplitude-reference_values[1]):.9g}, "
                  f"source Hessian={abs(response-reference_values[2]):.9g}")


def canonical_observable_pair(reduction, observable):
    """Use a descended metric observable and its Hamiltonian derivative."""
    physical, _, omega, h, _, _, covector = reduction
    if covector is None:
        return None
    coordinate = covector @ physical
    omega_reduced = physical.T @ omega @ physical
    poisson = -np.linalg.inv(omega_reduced)
    velocity = coordinate @ poisson @ (physical.T @ h @ physical)
    normalization = coordinate @ poisson @ velocity
    scale = np.linalg.norm(coordinate @ poisson) * np.linalg.norm(velocity)
    print(f"{observable.capitalize()} coordinate norm={np.linalg.norm(coordinate):.9g}, "
          f"double bracket={normalization:.9g}")
    if abs(normalization) < max(1e-12, 1e-8 * scale):
        print(f"Packet comparison unavailable: {observable} does not define a regular canonical pair.")
        return None
    return np.vstack((coordinate, velocity / normalization))


def evolve_flat_packet(lift, omega, h, drive, origin):
    """Weyl-ordered Gaussian propagation on [0,1], with hbar set to one."""
    from scipy.integrate import solve_ivp

    stiffness, shear, kinetic = (lift.T @ h @ lift)[(0, 0, 1), (0, 1, 1)]
    # Use Weyl-translated endpoint states, so the translation's endpoint
    # phase is already in the state map. Keep the scalar phase in the
    # Hamiltonian and factor out the source amplitude in the exponent.
    def rhs(t, state):
        width, linear, phase, contact = state
        angle = np.pi * t
        u = np.array([np.sin(angle), np.cos(angle)])
        du = np.pi * np.array([u[1], -u[0]])
        center = origin @ u
        center_velocity = origin @ du
        applied = drive * u[0]
        dq, dp = lift.T @ (h @ center + omega @ center_velocity - applied)
        scalar = center @ (h @ center + omega @ center_velocity) / 2 - applied @ center
        return [
            1j * (stiffness - kinetic * width**2) - 2 * shear * width,
            -1j * (kinetic * width * linear + dq) - shear * linear + dp * width,
            -1j * kinetic * width / 2 - shear / 2,
            1j * (kinetic * linear**2 / 2 - scalar) - dp * linear,
        ]

    evolved = solve_ivp(rhs, (0, 1), [1+0j, 0j, 0j, 0j],
                        rtol=2e-11, atol=2e-13, method="DOP853")
    if not evolved.success:
        raise RuntimeError(evolved.message)
    width, linear, phase, contact = evolved.y[:, -1]
    amplitude = np.sqrt(2 / (1 + width)) * np.exp(phase)
    return amplitude, 2 * contact + linear**2 / (1 + width)


def audit_characteristics(rows, affine, poisson, hamiltonian, source, radial, motion, nq, label, master_traces=None, bulk_master_data=None):
    """Classify the closed presymplectic tangent and its endpoint restriction."""
    from scipy.linalg import null_space

    def array(matrix):
        return np.array(matrix.tolist(),dtype=float)

    c,b,j,h,d = map(array,(rows,affine,poisson,hamiltonian,source))
    d = d.ravel()
    omega = -np.linalg.inv(j)
    tangent = null_space(c,rcond=1e-10)
    pulled = tangent.T@omega@tangent
    u,s,_ = np.linalg.svd(pulled)
    rank = np.count_nonzero(s>1e-10)
    gauge = tangent@u[:,rank:]
    physical = tangent@u[:,:rank]
    if bulk_master_data is not None:
        count = nq-6
        blocks = {
            "bulk": np.r_[0:count, nq:nq+count],
            "embedding": np.r_[count:nq, nq+count:2*nq],
            "shift": np.arange(2*nq, j.shape[0]),
        }
        # The representative can change by a characteristic direction.
        # Report quotient reachability with each sector fixed to zero.
        maps = {sector: np.eye(j.shape[0])[indices] for sector, indices in blocks.items()}
        _, _, geometry, chart = bulk_master_data
        for sector, matrix in geometry.items():
            maps[sector] = array(matrix@chart if label == "inner" else matrix)
        obstruction_directions = {}
        for sector, mapping in maps.items():
            scale = np.linalg.norm(mapping, ord=2)
            if not scale:
                continue
            mapping = mapping/scale
            _, block_singular, block_right = np.linalg.svd(mapping@tangent, full_matrices=True)
            fixed = block_right[np.count_nonzero(block_singular > 1e-10):].T
            reachable = physical.T@tangent@fixed
            fixed_rank = np.linalg.matrix_rank(reachable, tol=1e-10) if reachable.size else 0
            gauge_left, gauge_singular, _ = np.linalg.svd(mapping@gauge, full_matrices=False)
            gauge_image = gauge_left[:, gauge_singular > 1e-10]
            remaining = mapping@physical
            remaining -= gauge_image@(gauge_image.T@remaining)
            _, residual_singular, residual_right = np.linalg.svd(remaining, full_matrices=False)
            if np.count_nonzero(residual_singular > 1e-10) == 1:
                obstruction_directions[sector] = residual_right[0]
            print(f"Canonical sector ({label}) {sector}: quotient rank with sector fixed={fixed_rank}, "
                  f"unavoidable sector norm={np.linalg.norm(remaining):.9g}")
        if {"embedding", "shift"} <= obstruction_directions.keys():
            overlap = abs(obstruction_directions["embedding"]@obstruction_directions["shift"])
            print(f"Canonical sector ({label}): frame/shift obstruction overlap={overlap:.9g}")
    endpoint_gauge_rank = np.linalg.matrix_rank(gauge[:nq],tol=1e-10)
    flat = tangent@null_space(tangent[:nq],rcond=1e-10)
    flat_physical_rank = np.linalg.matrix_rank(physical.T@flat,tol=1e-10)
    radial_on_gauge = np.linalg.norm(array(radial).T@gauge)
    direction = c.T@b
    derivative = np.array([[0.,np.pi],[-np.pi,0.]])
    drive = np.column_stack((d,np.zeros(len(d))))
    gauge_h = np.linalg.norm(gauge.T@h@tangent)
    gauge_source = np.linalg.norm(gauge.T@(h@direction+omega@direction@derivative-drive))
    print(f"Characteristic ({label}): tangent={tangent.shape[1]}, physical dimension={rank}, "
          f"nullity={gauge.shape[1]}, flat-preserving={gauge.shape[1]-endpoint_gauge_rank}, "
          f"flat physical dimension={flat_physical_rank}, "
          f"radial change on nulls={radial_on_gauge:.9g}")
    print(f"Gauge pullback ({label}): Hamiltonian defect={gauge_h:.9g}, "
          f"affine defect={gauge_source:.9g}")
    print(f"Charge-lifted common radial displacement constraint defect ({label})="
          f"{np.linalg.norm(c@array(motion)):.9g}, "
          f"radial change on quotient={np.linalg.norm(array(radial).T@physical):.9g}")
    pulled_physical = physical.T@omega@physical
    density = np.linalg.slogdet(pulled_physical)[1]/2
    dynamics = np.linalg.solve(-pulled_physical,physical.T@h@physical)
    print(f"Reduced coordinate log density ({label})={density:.9g}, "
          f"homogeneous Hamiltonian eigenvalues={np.linalg.eigvals(dynamics)}")
    flat_origin = direction.copy()
    flat_origin[:, 1] -= tangent @ np.linalg.lstsq(
        tangent[:nq], direction[:nq, 1], rcond=1e-10)[0]
    print(f"Packet flat center defect ({label})={np.linalg.norm(flat_origin[:nq, 1]):.9g}")
    covector = d
    if master_traces is not None:
        traces = np.vstack([array(row) for row in master_traces])
        jump = np.linalg.norm((traces[0]-traces[1]) @ tangent)
        print(f"Master trace jump on the closed tangent ({label})={jump:.9g}")
        covector = traces.mean(axis=0) if jump <= 1e-10 * max(1, np.linalg.norm(traces)) else None
    if bulk_master_data is not None:
        sample_rows, moments, _, _ = bulk_master_data
        field = np.vstack([array(rows) for rows in sample_rows])
        covector = np.sum([array(row).ravel() for row in moments], axis=0)
        print(f"Bulk master field ({label}): characteristic norm={np.linalg.norm(field @ gauge):.9g}, "
              f"physical norm={np.linalg.norm(field @ physical):.9g}")
    if covector is not None:
        gauge_defect = np.linalg.norm(covector @ gauge)
        print(f"Packet observable gauge defect ({label})={gauge_defect:.9g}")
        if gauge_defect > 1e-10 * max(1, np.linalg.norm(covector)):
            print(f"Packet observable does not descend in the {label} gauge.")
            covector = None
    return physical, density, omega, h, d, flat_origin, covector


def compare_profile_maps(paths):
    """Find a common source in the same Legendre basis on every mesh."""
    payloads = [json.loads(path.read_text()) for path in paths]
    if len({(item["profile_count"], item["half_width"]) for item in payloads}) != 1:
        raise ValueError("Compatibility maps must use the same radial source basis")
    digits = min(item["digits"] for item in payloads)
    with mp.workdps(digits):
        matrices = [mp.matrix(item["compatibility"]) for item in payloads]
        grams = [mp.matrix(item["drive_gram"]) for item in payloads]
        stacked = mp.matrix([row for matrix in matrices for row in matrix.tolist()])
        _, singular_values, right = mp.svd(stacked, full_matrices=stacked.rows < stacked.cols)
        print("Cross-mesh unscaled compatibility spectrum:",
              [mp.nstr(value, 12) for value in singular_values])
        cutoff = mp.mpf("1e-6")
        rank = sum(value > cutoff for value in singular_values)
        if rank == stacked.cols:
            print("No unit profile meets the joint residual threshold.")
            return
        kernel = right[rank:, :].T
        response = kernel.T @ sum(grams, mp.zeros(stacked.cols)) @ kernel
        _, vectors = mp.eigsy(response)
        profile = kernel @ vectors[:, vectors.cols-1]
        drive_norms = [mp.sqrt(max(0, (profile.T@gram@profile)[0])) for gram in grams]
        if min(drive_norms) <= cutoff:
            print("The selected compatible profile does not resolve a drive on every mesh.")
        print("Common profile coefficients:", [mp.nstr(value, digits) for value in profile])
        for item, matrix, drive_norm in zip(payloads, matrices, drive_norms):
            print(f"Cells={item['cells']}, compatibility={mp.nstr(mp.norm(matrix@profile), 12)}, "
                  f"drive norm={mp.nstr(drive_norm, 12)}")


def compare_homogeneous_histories(reference_path, trial_path, offset, audit_frame=None):
    """Measure the inclusion defects for two runs in the same chart."""
    with np.load(reference_path, allow_pickle=False) as reference, np.load(
        trial_path, allow_pickle=False
    ) as trial:
        for frame in (audit_frame,) if audit_frame else ("average", "inner"):
            reference_flow = reference[f"{frame}_flow"]
            trial_flow = trial[f"{frame}_flow"]
            drift_key = f"{frame}_drift"
            if drift_key in reference and drift_key in trial:
                reference_drift = reference[drift_key]
                difference = np.linalg.norm(reference_drift - trial[drift_key], 2)
                norm = max(1, np.linalg.norm(reference_drift, 2))
                print(f"{frame}: relative drift defect={difference / norm:.9g}")
            else:
                print(f"{frame}: drift was not archived for both runs")
            flow_defect = trial_flow - reference_flow @ (reference_flow.T @ trial_flow)
            print(f"{frame}: multiplier inclusion defect={np.linalg.norm(flow_defect, 2):.9g}")
            stage = 0
            while f"{frame}_rows_{stage}" in reference and f"{frame}_rows_{stage + offset}" in trial:
                reference_rows = reference[f"{frame}_rows_{stage}"]
                trial_rows = trial[f"{frame}_rows_{stage + offset}"]
                defect = reference_rows - (reference_rows @ trial_rows.T) @ trial_rows
                print(f"{frame}: stages {stage}/{stage + offset}, "
                      f"rows={len(reference_rows)}/{len(trial_rows)}, "
                      f"constraint inclusion defect={np.linalg.norm(defect, 2):.9g}")
                for name, rows, flow in (("reference", reference_rows, reference_flow),
                                         ("trial", trial_rows, trial_flow)):
                    singular = np.linalg.svd(rows @ flow, compute_uv=False)
                    weak = singular[(singular > 1e-8) & (singular <= 1e-6)]
                    if weak.size:
                        print(f"  {name} multiplier singular values in (1e-8, 1e-6]: "
                              f"{[float(f'{value:.9g}') for value in weak]}")
                stage += 1
            if stage == 0:
                raise ValueError(f"No comparable stages for {frame} with offset {offset}")
            terminal = []
            for archive in (reference, trial):
                prefix = f"{frame}_rows_"
                last = max(int(key.removeprefix(prefix)) for key in archive.files
                           if key.startswith(prefix))
                terminal.append((last, archive[f"{prefix}{last}"]))
            (reference_stage, a), (trial_stage, b) = terminal
            print(f"{frame}: terminal stages {reference_stage}/{trial_stage}, "
                  f"rows={len(a)}/{len(b)}, projection defects="
                  f"{np.linalg.norm(a - (a @ b.T) @ b, 2):.9g}/"
                  f"{np.linalg.norm(b - (b @ a.T) @ a, 2):.9g}")


def replay_homogeneous_history(archive, frame, cutoff, max_stage, *, row_cutoff=1e-6):
    """Independently eliminate allowed multiplier velocities in double precision."""
    rows = archive[f"{frame}_rows_0"]
    drift = archive[f"{frame}_drift"]
    flow = archive[f"{frame}_flow"]
    history = [rows]
    for _ in range(max_stage):
        left, singular, _ = np.linalg.svd(rows @ flow, full_matrices=True)
        rank = np.count_nonzero(singular > cutoff)
        residual = left[:, rank:].T @ (rows @ drift)
        residual -= (residual @ rows.T) @ rows
        _, singular, right = np.linalg.svd(residual, full_matrices=False)
        new_rows = right[singular > row_cutoff]
        if len(new_rows):
            rows = np.linalg.qr(np.vstack((rows, new_rows)).T, mode="reduced")[0].T
        history.append(rows)
    return history


def compare_homogeneous_replays(reference_path, trial_path, offset, max_stage):
    with np.load(reference_path, allow_pickle=False) as reference, np.load(
        trial_path, allow_pickle=False
    ) as trial:
        for frame in ("average", "inner"):
            for cutoff in (1e-6, 1e-8):
                baseline = replay_homogeneous_history(reference, frame, cutoff, max_stage)
                comparison = replay_homogeneous_history(trial, frame, cutoff, max_stage)
                print(f"{frame}: replay with multiplier cutoff {cutoff:.0e}")
                for stage, (rows, other) in enumerate(zip(baseline, comparison[offset:])):
                    defect = rows - (rows @ other.T) @ other
                    print(f"  stages {stage}/{stage + offset}, rows={len(rows)}/{len(other)}, "
                          f"constraint inclusion defect={np.linalg.norm(defect, 2):.9g}")


if __name__ == "__main__":
    import argparse

    from einstein_matched_mesh_sewing import splines

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=8)
    parser.add_argument("--digits", type=int, nargs="+", default=[45,65])
    parser.add_argument("--full-lapse", action="store_true")
    parser.add_argument("--common-chart", action="store_true")
    parser.add_argument("--max-stage", type=int, default=8)
    parser.add_argument("--homogeneous-audit", action="store_true")
    parser.add_argument("--split-source", action="store_true")
    parser.add_argument("--radial-profiles", action="store_true")
    parser.add_argument("--profile-count", type=int, default=4)
    parser.add_argument("--profile-weights", nargs="+")
    parser.add_argument("--packet-observable", choices=("curvature", "master", "bulk-master"), default="curvature")
    parser.add_argument("--primary-charge-basis", action="store_true",
                        help="replace the energy and tangential flux matching rows by common charges")
    parser.add_argument("--diagnostic-omit-primary", choices=("radial", "linear-shift"),
                        help="run a counterfactual starting system with the named rows omitted")
    parser.add_argument("--omission-target", choices=("both", "rows", "channels"), default="both",
                        help="select which part of the counterfactual starting system is omitted")
    parser.add_argument("--save-homogeneous-history", type=Path,
                        help="save orthonormal constraint rows and multiplier images for comparison")
    parser.add_argument("--compare-homogeneous-histories", type=Path, nargs=2,
                        metavar=("REFERENCE", "TRIAL"))
    parser.add_argument("--compare-homogeneous-replays", type=Path, nargs=2,
                        metavar=("REFERENCE", "TRIAL"),
                        help="recompute homogeneous rows from archived drift and multiplier images")
    parser.add_argument("--history-offset", type=int, default=0,
                        help="compare reference stage j with trial stage j plus this offset")
    parser.add_argument("--uniform-multiplier-cutoff", choices=("1e-6", "1e-8", "1e-10"),
                        help="use a single multiplier cutoff throughout a history audit")
    parser.add_argument("--exact-products", action="store_true",
                        help="use integer dot-product accumulation and certified multiplier subspace seeds")
    parser.add_argument("--audit-frame", choices=("average", "inner"),
                        help="compute one frame in a separate uniform-cutoff diagnostic job")
    parser.add_argument("--rational-mesh", action="store_true",
                        help="construct radial and squared knots from integer ratios")
    parser.add_argument("--test-cells", type=int,
                        help="use three or four lapse and shift test cells on the nested four-cell mesh")
    parser.add_argument("--nested-four", action="store_true",
                        help="split the three-cell elements adjoining the seam at 5/6 and 7/6")
    parser.add_argument("--nested-knots", type=Fraction, nargs=2,
                        help="override the two rational seam-adjacent split nodes")
    parser.add_argument("--nested-five", action="store_true",
                        help="insert packet-midpoint knots in the default nested four-cell mesh")
    parser.add_argument("--compact-master-control", action="store_true")
    parser.add_argument("--compact-packet", choices=("smooth", "spline"), default="smooth",
                        help="choose the original smooth bump or the exactly representable tensor control")
    parser.add_argument("--strong-compact-lift", action="store_true",
                        help="fit the smooth packet with compact master splines on the tensor mesh")
    parser.add_argument("--seam-master-controls", action="store_true")
    parser.add_argument("--trace-lapse-knots", action="store_true",
                        help="export the four added proper lapse moments in a jump basis")
    parser.add_argument("--refine-test-sector", choices=("lapse", "shift"),
                        help="refine only the selected test space from three to four cells")
    parser.add_argument("--project-refined-tests", action="store_true",
                        help="export fine test covectors in the coarse phase coordinates")
    parser.add_argument("--quadrature-order", type=int,
                        help="Gauss–Legendre nodes per integration interval")
    parser.add_argument("--save-profile-map", type=Path)
    parser.add_argument("--compare-profile-maps", type=Path, nargs="+")
    args = parser.parse_args()
    if args.strong_compact_lift and not (args.compact_master_control and args.rational_mesh
                                        and args.compact_packet == "smooth" and args.cells >= 2):
        parser.error("--strong-compact-lift requires the smooth compact control on a rational mesh")
    if args.compact_packet != "smooth" and not (args.compact_master_control and args.rational_mesh):
        parser.error("--compact-packet spline requires --compact-master-control and --rational-mesh")
    if args.nested_knots and (not args.nested_four or not (
        Fraction(2,3) < args.nested_knots[0] < Fraction(7,8)
        and Fraction(9,8) < args.nested_knots[1] < Fraction(4,3)
    )):
        parser.error("--nested-knots requires --nested-four and splits outside the collar")
    if args.compact_master_control and not (args.full_lapse and args.packet_observable == "bulk-master"):
        parser.error("--compact-master-control requires full lapse and bulk-master")
    if args.seam_master_controls and not (args.trace_lapse_knots and args.full_lapse
                                          and args.packet_observable == "bulk-master"):
        parser.error("--seam-master-controls requires traced knots, full lapse and bulk-master")
    if args.trace_lapse_knots and not args.project_refined_tests:
        parser.error("--trace-lapse-knots requires --project-refined-tests")
    if args.refine_test_sector and (not args.nested_four or args.test_cells != 3):
        parser.error("--refine-test-sector requires --nested-four --test-cells 3")
    if args.project_refined_tests and (not args.nested_four or args.test_cells != 3
                                      or args.refine_test_sector or not args.save_homogeneous_history):
        parser.error("--project-refined-tests requires an archived nested-four coarse test run")
    if args.nested_four and (args.cells != 4 or not args.rational_mesh):
        parser.error("--nested-four requires --cells 4 and --rational-mesh")
    if args.nested_five and (args.cells != 5 or not args.rational_mesh or args.test_cells != 3):
        parser.error("--nested-five requires --cells 5 --rational-mesh --test-cells 3")
    if args.test_cells is not None and not (args.nested_five or (args.nested_four and args.test_cells in (3, 4))):
        parser.error("--test-cells requires a nested tensor mesh and a supported test count")
    if args.quadrature_order is not None and args.quadrature_order < 1:
        parser.error("--quadrature-order must be positive")
    if args.compare_homogeneous_replays:
        if not 0 <= args.history_offset <= args.max_stage:
            parser.error("Replay offset must be between zero and --max-stage")
        compare_homogeneous_replays(*args.compare_homogeneous_replays,
                                    args.history_offset, args.max_stage)
        raise SystemExit
    if args.compare_homogeneous_histories:
        if args.history_offset < 0:
            parser.error("--history-offset must be nonnegative")
        compare_homogeneous_histories(*args.compare_homogeneous_histories, args.history_offset,
                                      args.audit_frame)
        raise SystemExit
    if args.uniform_multiplier_cutoff and (
        not args.save_homogeneous_history or args.save_profile_map
    ):
        parser.error("A uniform cutoff is available only for homogeneous history diagnostics")
    if args.exact_products and not args.uniform_multiplier_cutoff:
        parser.error("--exact-products requires a uniform-cutoff diagnostic")
    if args.audit_frame and not args.uniform_multiplier_cutoff:
        parser.error("--audit-frame requires a uniform-cutoff diagnostic")
    if args.omission_target != "both" and args.diagnostic_omit_primary is None:
        parser.error("--omission-target requires --diagnostic-omit-primary")
    if args.diagnostic_omit_primary and (
        not args.full_lapse or not args.homogeneous_audit
        or args.packet_observable != "bulk-master" or args.save_profile_map
    ):
        parser.error("Primary omission requires a full-lapse homogeneous bulk-master audit without a profile map")
    if args.primary_charge_basis and not args.full_lapse:
        parser.error("--primary-charge-basis requires --full-lapse")
    if args.compare_profile_maps:
        if len(args.compare_profile_maps) < 2:
            parser.error("Supply at least two profile maps")
        compare_profile_maps(args.compare_profile_maps)
        raise SystemExit
    if args.profile_count < 4:
        parser.error("Use at least the four original radial profiles")
    if args.save_profile_map and not (args.full_lapse and args.common_chart
                                      and args.radial_profiles and len(args.digits) == 1):
        parser.error("Saving a profile map requires a common-chart full-lapse profile run at one precision")
    if (args.split_source or args.radial_profiles) and not args.homogeneous_audit:
        parser.error("Source profile audits require --homogeneous-audit")
    if args.split_source and args.radial_profiles:
        parser.error("Select one source audit at a time")
    if args.packet_observable != "curvature" and args.profile_weights is None:
        parser.error("Use --profile-weights to test the master-normalized packet")
    if args.profile_weights is not None and not (
        args.radial_profiles and args.full_lapse and args.common_chart
        and len(args.profile_weights) == args.profile_count
    ):
        parser.error("Specify one weight per radial profile in a common-chart full-lapse run")
    if args.save_homogeneous_history and not (
        args.full_lapse and args.common_chart and args.homogeneous_audit and len(args.digits) == 1
    ):
        parser.error("Saving homogeneous history requires a common-chart full-lapse homogeneous run at one precision")
    for digits in args.digits:
        with mp.workdps(digits):
            test_cells = args.test_cells or args.cells
            radial_nodes = None
            if args.nested_four or args.nested_five:
                split_nodes = args.nested_knots or [Fraction(5,6), Fraction(7,6)]
                packet_splits = [Fraction(1, 2), Fraction(3, 2)] if args.nested_five else []
                radial_nodes = sorted([Fraction(i,3) for i in range(7)]+split_nodes+packet_splits)
                print("Nested radial nodes:", [str(node) for node in radial_nodes],
                      f"lapse/shift cells per side={test_cells}", flush=True)
            test_nodes = radial_nodes if test_cells == args.cells else None
            smearings = smearing_lifts(test_cells, rational_mesh=args.rational_mesh,
                                      radial_nodes=test_nodes)
            if args.refine_test_sector:
                fine = smearing_lifts(4, rational_mesh=True, radial_nodes=radial_nodes)
                lapse, shift = ((fine, smearings) if args.refine_test_sector == "lapse"
                                else (smearings, fine))
                def hybrid(s):
                    return lapse(s)[:3]+shift(s)[3:]
                hybrid.lapse_count = lapse.lapse_count
                hybrid.shift_count = shift.shift_count
                smearings = hybrid
            inertias = []
            faces = []
            fine_test_faces = [] if args.project_refined_tests else None
            if fine_test_faces is not None:
                fine_tests = smearing_lifts(4, rational_mesh=True, radial_nodes=radial_nodes)
                if args.trace_lapse_knots:
                    added = knot_lapse_lifts(split_nodes)
                    fine_shift = fine_tests
                    def traced_tests(s):
                        coarse_values = smearings(s)
                        return tuple(mp.matrix([base.tolist()[0]+extra.tolist()[0]])
                                     for base,extra in zip(coarse_values[:3], added(s))) + fine_shift(s)[3:]
                    traced_tests.lapse_count = smearings.lapse_count + 4
                    traced_tests.shift_count = fine_shift.shift_count
                    fine_tests = traced_tests
            for side in range(2):
                if args.rational_mesh:
                    begin = side * args.cells
                    edges = (radial_nodes[begin:begin+args.cells+1] if radial_nodes is not None else
                             [Fraction(begin+i, args.cells) for i in range(args.cells+1)])
                    shape = None
                else:
                    edges = np.linspace(side, side+1, args.cells+1)
                    shape = splines(edges,0)
                face = check_spline_gram(edges,shape,digits,audit_kinetic=True,
                                                 smearings=smearings,profile_count=args.profile_count,
                                                 bulk_master=args.packet_observable == "bulk-master",
                                                 quadrature_order=args.quadrature_order,
                                                 seam_controls=args.seam_master_controls,
                                                 compact_control=args.compact_master_control,
                                                 compact_packet=args.compact_packet,
                                                 strong_compact_lift=args.strong_compact_lift)
                faces.append(face)
                inertias.append(face[0])
                if fine_test_faces is not None:
                    fine_test_faces.append(check_spline_gram(
                        edges, shape, digits, audit_kinetic=True, smearings=fine_tests,
                        profile_count=args.profile_count, quadrature_order=args.quadrature_order))
            if args.full_lapse:
                history_output = {} if args.save_homogeneous_history else None
                profile_map = audit_lapse_range(faces,common_chart=args.common_chart,max_stage=args.max_stage,
                                  homogeneous_audit=args.homogeneous_audit,split_source=args.split_source,radial_profiles=args.radial_profiles,
                                  primary_charge_basis=args.primary_charge_basis,
                                  omit_primary=args.diagnostic_omit_primary,
                                  omission_target=args.omission_target, history_output=history_output,
                                  uniform_multiplier_cutoff=args.uniform_multiplier_cutoff,
                                  exact_products=args.exact_products, audit_frame=args.audit_frame,
                                  fine_test_faces=fine_test_faces)
                if history_output is not None:
                    if profile_map is not None and args.profile_weights:
                        compatibility, _, endpoint_inputs = profile_map
                        weights = mp.matrix(args.profile_weights)
                        average_history, _ = endpoint_inputs[0]
                        split = 2 * average_history[-1][0].rows
                        defects = (mp.norm(compatibility[:split, :] @ weights),
                                   mp.norm(compatibility[split:, :] @ weights))
                        history_output["fixed_profile_defects"] = np.array(
                            [mp.nstr(value, digits) for value in defects])
                        print("Fixed profile compatibility (average/inner):",
                              [mp.nstr(value, 12) for value in defects], flush=True)
                    if args.audit_frame and args.profile_weights:
                        key = f"{args.audit_frame}_source_map"
                        if key in history_output:
                            compatibility = mp.matrix(history_output[key].tolist())
                            defect = mp.norm(compatibility @ mp.matrix(args.profile_weights))
                            print(f"Fixed profile compatibility ({args.audit_frame}): "
                                  f"{mp.nstr(defect, 12)}", flush=True)
                    np.savez_compressed(args.save_homogeneous_history, **history_output)
                if args.save_profile_map:
                    if profile_map is None:
                        raise SystemExit("Both gauge chains must close before saving a profile map")
                    compatibility, gram, _ = profile_map
                    args.save_profile_map.write_text(json.dumps({
                        "cells": args.cells,
                        "digits": digits,
                        "profile_count": args.profile_count,
                        "half_width": "1/8",
                        "compatibility": [[mp.nstr(value, digits) for value in row]
                                          for row in compatibility.tolist()],
                        "drive_gram": [[mp.nstr(value, digits) for value in row]
                                       for row in gram.tolist()],
                    }))
                if (profile_map is not None and not args.diagnostic_omit_primary
                    and not args.uniform_multiplier_cutoff
                    and (not args.save_profile_map or args.profile_weights)):
                    compatibility, _, endpoint_inputs = profile_map
                    test_profile_endpoints(compatibility, *endpoint_inputs, args.profile_weights, args.packet_observable)
            coefficient = mp.mpf(".16")*sum(1/value for value in inertias)
            print(f"mp{digits} two-face radial shift coefficient={mp.nstr(coefficient,30)}")
