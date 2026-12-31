"""Strong quadrupole momentum modes in the two original ADM tensor spaces."""

from fractions import Fraction

import mpmath as mp
import numpy as np

import einstein_compact_link_precision as adm
from einstein_compact_master_momentum import smooth_compact_jets
from einstein_junction_multiplier_modes import FIXED_LINK_EDGES, horizontal, mul
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, gauss_nodes


def strong_amplitudes(s, a, first, second, trace, trace_first):
    """Solve both momentum constraints from a(s) and the trace, with s=r²."""
    b = (2*s*first+3*a-trace)/6
    c = (trace-a)/2
    radial_b = 2*s*(5*first+2*s*second-trace_first)/6
    d = (radial_b+3*b+c)/2
    return a,b,c,d


def strong_master(s, radius, first, second, trace, trace_first):
    """Evaluate the exact canonical master scalar on the strong mode."""
    return radius**3*(14*first+4*s*second)+radius*(trace-2*s*trace_first)


def geometric_knots(inner, boundary_panels):
    face = FIXED_LINK_EDGES if inner else tuple(2-r for r in reversed(FIXED_LINK_EDGES))
    metric_edges = sorted(set(adm.collar_metric_edges(face,boundary_panels))
                          |set(adm.junction_cell_edges(boundary_panels,4,inner)))
    return adm.spline_knots(metric_edges,3,2)


def compact_mode_slice(boundary_panels, packet_panels=64):
    exterior_count = len(geometric_knots(True,boundary_panels))-4
    packet_edges = sorted(set(FIXED_LINK_EDGES)|adm.compact_panel_edges(packet_panels,Fraction(0)))
    packet_count = len(adm.spline_knots(packet_edges[:-1],4,3))-9+2
    return slice(exterior_count,exterior_count+packet_count)


def face_profiles(inner, boundary_panels, packet_panels=64):
    """Use the common quartic packet jets and the shared geometric tensor knots."""
    global_knots = geometric_knots(inner,boundary_panels)
    if inner:
        packet_edges = sorted(set(FIXED_LINK_EDGES)|adm.compact_panel_edges(packet_panels,Fraction(0)))
        compact_knots = adm.spline_knots(packet_edges[:-1],4,3)
        smooth = tuple(smooth_compact_jets(mp.eps**2,packet=label) for label in ('smooth','even'))

    def evaluate(s, *, left=False):
        value,dvalue,ddvalue = adm.spline_jet(global_knots,s,3,2,left=left)
        profiles = (s*value,value+s*dvalue,2*dvalue+s*ddvalue)
        if inner:
            compact = adm.spline_jet(compact_knots,s,4,2,left=left,drop=4)
            analytic = tuple(jets(s) for jets in smooth)
            profiles = tuple(np.concatenate((v,c,*(jets[i] for jets in analytic)))
                             for i,(v,c) in enumerate(zip(profiles,compact)))
        zero = np.full(len(profiles[0]),mp.mpf(0),dtype=object)
        trace_zero = np.full(len(value),mp.mpf(0),dtype=object)
        # The actual lapse rows select the allowed trace combinations.
        a,first,second = (np.r_[jet,trace_zero] for jet in profiles)
        return a,first,second,np.r_[zero,s*value],np.r_[zero,value+s*dvalue]

    return evaluate


def face_modes(cuts, order, profiles, coefficients=None):
    rule = adm.radial_rule(cuts,*gauss_nodes(order,mp.mp.prec))
    weighted,master = [],[]
    for r,w in rule:
        arguments = profiles(r*r)
        if coefficients is not None:
            def restrict(profile):
                present = [(i,value) for i,value in enumerate(profile) if value]
                return np.asarray([mp.fdot((value,coefficients[i,j]) for i,value in present)
                                   for j in range(coefficients.cols)],dtype=object)
            arguments = tuple(restrict(profile) for profile in arguments)
        values = strong_amplitudes(r*r,*arguments)
        weighted.append([r*mp.sqrt(mp.mpf('.8')*angular*w)*np.asarray(v,dtype=object)
                         for angular,v in zip(ANGULAR_WEIGHTS,values)])
        master.append(mp.sqrt(w)*strong_master(r*r,r,*arguments[1:]))
    fields = np.concatenate(np.asarray(weighted,dtype=object).transpose(1,0,2),axis=0)
    return adm.matrix(fields),adm.matrix(np.asarray(master,dtype=object))


def endpoint_flux(weighted, cuts, order, endpoint):
    """Read one-sided a and b from the same tensor samples as the action."""
    xs,ws = gauss_nodes(order,mp.mp.prec)
    right = endpoint == cuts[-1]
    if not right and endpoint != cuts[0]:
        raise ValueError('Flux traces require an end of the radial face')
    n = order*(len(cuts)-1)
    start = n-order if right else 0
    edge = mp.mpf(1 if right else -1)
    barycentric = [1/mp.fprod(x-y for j,y in enumerate(xs) if i!=j)/(edge-x)
                   for i,x in enumerate(xs)]
    rule = adm.radial_rule(cuts[-2:] if right else cuts[:2],xs,ws)
    return adm.stack(*(mul(mp.matrix([[b/(r*mp.sqrt(mp.mpf('.8')*angular*w)*mp.fsum(barycentric))
                                       for b,(r,w) in zip(barycentric,rule)]]),
                           weighted[k*n+start:k*n+start+order,:])
                       for k,angular in enumerate(ANGULAR_WEIGHTS[:2])))


def sample_face_family(samplers, cuts, order, boundary_panels):
    """Pull the analytic family into the stored face tensor samplers."""
    raw_faces,targets,errors,widths = [],[],[],[]
    for side,(sampler,edges) in enumerate(zip(samplers,cuts)):
        target,_ = face_modes(edges,order,face_profiles(side == 0,boundary_panels))
        projected = mul(sampler.T,target)
        errors.append(target-mul(sampler,projected))
        targets.append(target)
        widths.append(projected.cols)
        raw_faces.append(adm.stack(projected,mp.zeros(1,projected.cols)))
    raw = adm.diagonal(*raw_faces)
    # The boundary embedding momentum variables complete the lapse chart.
    corners = mp.zeros(raw.rows,2)
    corners[raw_faces[0].rows-1,0] = corners[raw.rows-1,1] = 1
    raw = horizontal(raw,corners)
    return raw,targets,tuple(errors),tuple(widths)


def radial_stencils(native_order, independent_order):
    """Interpolate values and derivatives on nodes absent from the action rule."""
    nodes,_ = gauss_nodes(native_order,mp.mp.prec)
    checks,_ = gauss_nodes(independent_order,mp.mp.prec)
    weights = [1/mp.fprod(x-y for j,y in enumerate(nodes) if i != j)
               for i,x in enumerate(nodes)]
    values,derivatives = [],[]
    for x in (*checks,mp.mpf(-1),mp.mpf(1)):
        inverse = [1/(x-y) for y in nodes]
        unscaled = [w*z for w,z in zip(weights,inverse)]
        denominator = mp.fsum(unscaled)
        row = [value/denominator for value in unscaled]
        scale = mp.fdot(row,inverse)
        values.append(row)
        derivatives.append([value*(scale-z) for value,z in zip(row,inverse)])
    return mp.matrix(values),mp.matrix(derivatives[:independent_order])


def independent_pointwise_constraints(weighted, cuts, native_order, independent_order):
    """Read both divergence components and jumps without using the fitted test functions."""
    from einstein_junction_multiplier_modes import as_report

    nodes,weights = gauss_nodes(native_order,mp.mp.prec)
    holdout,holdout_weights = gauss_nodes(independent_order,mp.mp.prec)
    rule = adm.radial_rule(cuts,nodes,weights)
    check_rule = adm.radial_rule(cuts,holdout,holdout_weights)
    interp,diff = radial_stencils(native_order,independent_order)
    n = len(rule)
    peaks = [[mp.mpf(0)]*weighted.cols for _ in range(2)]
    jump_peaks = [[mp.mpf(0)]*weighted.cols for _ in range(2)]
    end = None
    for cell,(left,right) in enumerate(zip(cuts,cuts[1:])):
        base = cell*native_order
        points = rule[base:base+native_order]
        source = [mp.matrix([[weighted[k*n+base+i,j]/(r*mp.sqrt(mp.mpf('.8')*angular*w))
                              for j in range(weighted.cols)] for i,(r,w) in enumerate(points)])
                  for k,angular in enumerate(ANGULAR_WEIGHTS)]
        a,b,c,d = (mul(interp,field) for field in source)
        scale = 2/adm.scalar(right-left)
        da,db = (scale*mul(diff,field) for field in source[:2])
        for i in range(independent_order):
            r,_ = check_rule[cell*independent_order+i]
            for j in range(weighted.cols):
                residual = (da[i,j]+(2*a[i,j]-2*c[i,j]-6*b[i,j])/r,
                            db[i,j]+(3*b[i,j]+c[i,j]-2*d[i,j])/r)
                for k,value in enumerate(residual):
                    peaks[k][j] = max(peaks[k][j],abs(value))
        start = (a[independent_order,:],b[independent_order,:])
        if end is not None:
            for record,old,new in zip(jump_peaks,end,start):
                for j in range(weighted.cols):
                    record[j] = max(record[j],abs(old[j]-new[j]))
        end = (a[independent_order+1,:],b[independent_order+1,:])
    return dict(pointwise=[list(map(as_report,line)) for line in peaks],
                normal_jumps=[list(map(as_report,line)) for line in jump_peaks])
