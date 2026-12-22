"""Contract the original ADM action with fixed stage-fifteen preservation data."""

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_correction_origin import preservation_surface
from einstein_junction_multiplier_modes import edges_of_phase, horizontal, mul, project_off
from einstein_junction_radial_norm import face_breakpoints, gauss_nodes


def action_inputs(frame, stage, state, primary_cutoff):
    """Collect the original symplectic dual and the state on the inherited surface."""
    link = frame.link
    q, p, tail = edges_of_phase(link)
    shift_count = (link.identity.rows-tail)//2
    parent = mul(mul(stage.lift, stage.inherited), frame.pull)
    if parent.rows != 1:
        raise ValueError('Expected one preservation row per tensor space')
    native = mul(frame.push, preservation_surface(stage, state))
    dual = -adm.canonical_rows(parent.T, p, shift_count)
    packed = horizontal(dual, native)
    shifts = packed[tail:tail+shift_count, :]
    drift_q = mul(link.hamiltonian_drift[:q, :], packed)
    null = link.null_velocity[:q, :].T
    momentum_velocity = project_off(null, mul(link.hamiltonian_drift[:q, p:p+q], packed[p:p+q, :]))
    shift_velocity = -project_off(null, mul(link.hamiltonian_drift[:q, tail:tail+shift_count], shifts))
    seam_velocity, _ = adm.fit_null_seam(link.null_primary_response,-mul(link.raw_primary,native),primary_cutoff)
    seam_rate = mul(link.null_velocity[:q, :],seam_velocity)
    seam_error = seam_rate-(drift_q[:, 1:]-momentum_velocity[:, 1:]+shift_velocity[:, 1:])
    if mp.norm(seam_error) > mp.mpf('1e-34'):
        raise ArithmeticError('The original seam constraint does not reproduce the null-velocity term')
    seam = -mul(parent[:, :q],seam_rate)
    total = -mul(parent, mul(link.hamiltonian_drift, native))
    residual = stage.new_offsets-mul(stage.new, state)
    tangent = link.comparison_geometry[1]
    fields = tuple(mul(tangent, x) for x in (packed[:q, :], momentum_velocity, shift_velocity))
    return dict(fields=fields, shifts=shifts, seam=seam, total=total, residual=residual)


def terms_at_node(metric, velocity, shift, response, r):
    """Original radial integrands including the shift square after the Legendre map."""
    left,right = adm.spatial_bilinear_factors(*(metric[i, :] for i in range(6)))
    spatial = -mp.mpf('.8')/16*sum((pair(a, z)+pair(z, a) for a, z in zip(left,right)),
                                  mp.zeros(1, metric.cols-1))
    mass_weight = mp.mpf('.8')*r*r/32

    def mass(a, z):
        out = sum((weight*pair(a[i, :], z[i, :]) for i, weight in enumerate(adm.TENSOR_ANGULAR_WEIGHTS)),
                  mp.zeros(1, metric.cols-1))
        return mass_weight*(out-pair(a[0, :]+2*a[2, :], z[0, :]+2*z[2, :]))

    return (spatial, mass(velocity, velocity),
            mass(velocity, shift)+mass(shift, velocity)-mass(shift, shift)
            -(mass(shift, response)+mass(response, shift))/2)


def pair(a, b):
    return a[0, 0]*b[:, 1:]


def corner_action(metric, velocity, shifts, qe, ve, we, orientation):
    """Evaluate the oriented embedding and shift terms at the original joint."""
    sign = mp.mpf('.1')*orientation
    _, b, c, d, rc, _ = (metric[i, :] for i in range(6))
    embedding = -sign*(4*c+6*d+rc+6*b)
    spatial = pair(embedding, qe)+pair(qe, embedding)-12*sign*pair(qe, qe)
    angular_trace = velocity[2, :]
    kinetic = -sign*(pair(angular_trace, ve)+pair(ve, angular_trace)+4*pair(ve, ve))
    cross = -sign*(2*shifts[0, :]+6*shifts[1, :])
    shift = -pair(ve, cross)-pair(cross, ve)+(pair(cross, we)+pair(we, cross))/2
    return spatial, kinetic, shift


def evaluate_face(inner, raw, chart, source_cuts, shift_map, normalized, *,
                  inputs, comparison_panels, boundary_panels, orders, samplers):
    """Evaluate the native trial fields and their jets directly on a common Gauss rule."""
    face = 0 if inner else 1
    cached = samplers[face]
    if (normalized.rows,normalized.cols) != (cached.rows,cached.cols):
        raise ArithmeticError('Reassembled native tensor chart has different dimensions')
    chart_error = max(abs(a-b) for a,b in zip(normalized,cached))
    if chart_error > mp.mpf('1e-34'):
        raise ArithmeticError(f'Reassembled native tensor chart differs by {chart_error}')
    start = 0 if inner else samplers[0].cols+1
    stop = start+chart.cols
    cuts = sorted({r for n in comparison_panels for r in face_breakpoints(n,boundary_panels,inner)})
    if not set(source_cuts).issubset(cuts):
        raise ValueError('A native break is absent from the common quadrature')

    # Evaluate all requested linear combinations from the original raw splines.
    packed = []
    for case in inputs.values():
        metric, velocity, response = case['fields']
        shift = mul(shift_map, case['shifts'])
        packed.append(horizontal(metric[start:stop, :],velocity[start:stop, :],
                                 shift,response[start:stop, :]))
    right = adm.multiply_right(mul(chart,horizontal(*packed)))

    def sample(radius, *, seam=False):
        return right(adm.matrix(raw(radius*radius, left=seam and inner)))

    return integrate_face(inner,cuts,orders,inputs,stop,sample),chart_error


def integrate_face(inner,cuts,orders,inputs,stop,sample):
    """Apply one quadrature rule to all terms and both gauges on a face."""
    joint = sample(mp.mpf(1), seam=True)
    names = ('spatial','kinetic','shift')
    results = {}
    for order in orders:
        print(f'{"Inner" if inner else "Outer"} face on the common order-{order} rule',flush=True)
        nodes,weights = gauss_nodes(order,mp.mp.prec)
        data = {}
        offset = 0
        for gauge,case in inputs.items():
            metric, velocity, response = case['fields']
            width = metric.cols
            corner = corner_action(joint[:,offset:offset+width], joint[:,offset+width:offset+2*width],
                                   case['shifts'],
                                   metric[stop:stop+1,:],velocity[stop:stop+1,:],response[stop:stop+1,:],
                                   1 if inner else -1)
            data[gauge] = dict(corner=dict(zip(names,corner)),
                               **{region:{name:mp.zeros(1,width-1) for name in names}
                                  for region in ('collar','exterior')})
            offset += 4*width

        for left,edge in zip(cuts,cuts[1:]):
            region = 'collar' if abs((left+edge)/2-1) < adm.HALF_WIDTH else 'exterior'
            for radius,weight in adm.radial_rule((left, edge),nodes,weights):
                values = sample(radius)
                offset = 0
                for gauge,case in inputs.items():
                    width = case['shifts'].cols
                    blocks = [values[:,offset+i*width:offset+(i+1)*width] for i in range(4)]
                    for name, term in zip(names,terms_at_node(*blocks,radius)):
                        data[gauge][region][name] += weight*term
                    offset += 4*width
        results[order] = data
    return results
