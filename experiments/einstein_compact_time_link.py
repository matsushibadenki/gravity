"""Insert the refined compact packet and matched proper shifts in two-face ADM links."""

import argparse
from dataclasses import dataclass

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.linalg import block_diag, cholesky, eigh, null_space, solve_triangular

from einstein_compact_local_refinement import (
    evaluate, fixed_momenta, master_shift_jets, matched_shift_splines, radial_rule, shift_gradient,
    smooth_packet, spline_space, velocity_jumps, weighted_fit,
)
from einstein_compact_master_momentum import R, compact_spline_amplitudes, compact_spline_knots, compact_support
from einstein_compact_phase_audit import multiplier_solution
from einstein_multiplier_precision import replay_homogeneous_history, smearing_lifts


HALF_WIDTH = 1/8
ANGULAR_NORM = np.array((1., 12., 2., 12.))
MULTIPLIER_CUTOFF = 1e-8


def orthogonal_rows(matrix, cutoff=1e-10):
    _, singular, right = np.linalg.svd(matrix, full_matrices=False)
    return right[singular > cutoff]


def quadrupole_master(radius, columns):
    h, b, c, d, rc, _ = columns
    return radius[:, None]*(c+3*d+(h-rc)/2-3*b)/3


def master_columns(spline, radius):
    s = radius[:, None]**2
    value, first, second = (evaluate(spline, s[:, 0], j) for j in range(3))
    h, _, c, _ = compact_spline_amplitudes(s, value, first, second)
    zero = np.zeros_like(h)
    return np.stack((h, zero, c, zero, h+2*c-6*s*value, zero))


def shift_columns(s, f, df, g, dg):
    return np.concatenate((shift_gradient(s, f, df, g, dg),
                           np.stack((2*s*(-df+2*g+2*s*dg), 2*s*df))))


def matched_columns(splines, s):
    f, df, g, dg = (evaluate(spline, s[:, 0], order) for spline in splines for order in (0, 1))
    zf, zg = np.zeros_like(f), np.zeros_like(g)
    return shift_columns(s, np.c_[f, zg], np.c_[df, zg], np.c_[zf, g], np.c_[zf, dg])


def dewitt_columns(spline, s):
    f, df = (evaluate(spline, s[:, 0], j) for j in (0, 1))
    a, b, c, d = compact_spline_amplitudes(s, f, df)
    trace = a+2*c
    rc = -(16/3)*s*(f+s*df)
    return np.stack((32*(a-trace/2), 32*b, 32*(c-trace/2), 32*d, rc, -rc))


def lapse_tensor(s, f, df, ddf):
    laplacian = s*(14*df+4*s*ddf)
    return np.stack((2*f+10*s*df+4*s*s*ddf-laplacian, f+2*s*df, 2*s*df-f-laplacian, f))


def spatial_jet_columns(spline, s):
    """Carry the compact strong momentum derivative and its lapse image."""
    q, q1, q2, q3, q4 = (evaluate(spline, s[:, 0], j) for j in range(5))
    f = (3/8)*(14*q1+4*s*q2)
    df, ddf = (3/8)*(18*q2+4*s*q3), (3/8)*(22*q3+4*s*q4)
    tensor = np.stack(compact_spline_amplitudes(s, f, df))
    derivatives = np.stack((s*(7*f+11*s*df+2*s*s*ddf)/6, s*(f+s*df)/6))
    n1, n2, n3 = (4*q1+s*q2)/16, (5*q2+s*q3)/16, (6*q3+s*q4)/16
    lapse = lapse_tensor(s, (3*q+s*q1)/16, n1, n2)
    lapse_derivatives = np.stack((2*s*(-13*n1-20*s*n2-4*s*s*n3), 2*s*n1))
    return np.concatenate((np.concatenate((tensor, derivatives)), np.concatenate((lapse, lapse_derivatives))), axis=2)


def chart_map(weighted, original_count, cutoff):
    """Keep the original ADM tensor chart first and orthogonalize its enrichment."""
    original, added = weighted[:, :original_count], weighted[:, original_count:]
    root = cholesky(original.T@original, lower=True)
    base = solve_triangular(root, np.eye(len(root)), lower=True).T
    orthonormal = original@base
    if not added.shape[1]:
        return base
    scales = np.linalg.norm(added, axis=0)
    cross = orthonormal.T@(added/scales)
    _, singular, right = np.linalg.svd(added/scales-orthonormal@cross, full_matrices=False)
    keep = singular > cutoff
    print(f"tensor enrichment rank={np.count_nonzero(keep)}/{len(singular)}, "
          f"discarded/retained edge={max(singular[~keep], default=0.):.9g}/{min(singular[keep], default=0.):.9g}")
    lift = right[keep].T/singular[keep]
    return np.block([[base, -base@cross@lift], [np.zeros((len(scales), len(base))), lift/scales[:, None]]])


@dataclass
class Face:
    basis: object
    mass: np.ndarray
    lapse: np.ndarray
    shift: np.ndarray
    spatial: np.ndarray
    trace: np.ndarray
    radial: np.ndarray
    tangential: np.ndarray
    energy: np.ndarray
    embedding: np.ndarray
    source: np.ndarray
    source_embedding: float
    sample: np.ndarray
    weak_p: np.ndarray
    displacement: np.ndarray
    momentum: np.ndarray
    dewitt: np.ndarray
    target_velocity: np.ndarray
    target_acceleration: np.ndarray
    smooth_acceleration: np.ndarray
    matched_shift: np.ndarray


@dataclass
class Link:
    identity: np.ndarray
    hessian: np.ndarray
    poisson: np.ndarray
    flow: np.ndarray
    constraints: dict
    primary_rows: np.ndarray
    shear: np.ndarray
    frames: np.ndarray
    charges: np.ndarray
    displacement: np.ndarray
    momentum: np.ndarray
    bulk_maps: tuple
    shift: np.ndarray
    null_flow: np.ndarray
    shift_square: np.ndarray
    source: np.ndarray
    kinetic_nullity: int


def assemble_face(edges, tests, q_spline, momentum, shift_splines, shift_count, order,
                  *, direct_mass=False, kinetic_lift=False, spatial_lift=False, chart_cutoff=1e-10):
    interior = edges[0] == 0
    knots = np.r_[[edges[0]**2]*5, np.repeat(np.array(edges[1:-1])**2, 4), [edges[-1]**2]*5]
    polynomial = spline_space(knots, 4)
    extra_knots = [] if q_spline is None else np.sqrt(np.unique(q_spline.t))
    cuts = np.r_[edges, extra_knots, np.arange(7)/3]
    cuts = sorted({edges[0], edges[-1], *(x for x in cuts if edges[0] < x < edges[-1])})
    radius, weights = radial_rule(cuts, order)
    s = radius[:, None]**2
    count = polynomial.c.shape[1]*4
    kinetic_spline = spline_space(compact_spline_knots(edges, 1), 4, 2) if interior and kinetic_lift else None

    def raw(r):
        s = r[:, None]**2
        z, dz = (evaluate(polynomial, s[:, 0], j) for j in (0, 1))
        zero = np.zeros_like(z)
        base = [np.stack(row, axis=-1).reshape(len(r), count) for row in (
            (s*z, z, 2*s*z, s*s*z), (zero, z/2, s*z/2, zero), (s*z, -z/2, zero, zero),
            (zero, z/2, zero, zero), (2*s*(z+s*dz), -s*dz, zero, zero), (zero, s*dz, zero, zero))]
        blocks = [np.stack(base)]
        if q_spline is not None:
            blocks.append(master_columns(q_spline, r))
            if spatial_lift:
                blocks.append(spatial_jet_columns(q_spline, s))
        if shift_splines:
            blocks.append(matched_columns(shift_splines, s))
        if kinetic_spline is not None:
            blocks.append(dewitt_columns(kinetic_spline, s))
        return np.concatenate(blocks, axis=2)

    norm_weights = .8*ANGULAR_NORM[:, None]*s.T*weights
    scale = np.sqrt(norm_weights)[:, :, None]
    raw_columns = raw(radius)
    chart = chart_map((scale*raw_columns[:4]).reshape(4*len(s), -1), count, chart_cutoff)
    columns = raw_columns@chart

    def basis(r):
        return raw(r)@chart

    h, b, c, d, rc, rd = columns
    load = (columns[:4]*norm_weights[:, :, None]).reshape(4*len(radius), -1).T
    trace = h+2*c
    trace_gram = trace.T@(norm_weights[0, :, None]*trace)
    tensor_gram = load@columns[:4].reshape(4*len(radius), -1)
    print(f"tensor Gram orthogonality={np.linalg.norm(tensor_gram-np.eye(len(tensor_gram))):.9g}")
    if direct_mass:
        mass = (tensor_gram-trace_gram)/32
    else:
        mass = np.linalg.inv(32*(np.eye(len(chart.T))-trace_gram/2))
    difference = rc-h
    mu = (.8*weights/16)[:, None]
    form = (difference.T@(mu*(difference/2+6*b)) + rd.T@(mu*(-3*rd+12*(b-d)))
            + 2*h.T@(mu*(c+3*d)) + 6*b.T@(mu*b) - 6*d.T@(mu*d))
    spatial = -form-form.T

    with mp.workdps(30):
        f, df, ddf, v, dv, g, dg = (np.array(x, dtype=float) for x in zip(*(
            tuple(tuple(row) for row in tests(mp.mpf(float(x)))) for x in s[:, 0])))
    lapse_values = lapse_tensor(s, f, df, ddf)
    lapse = (load@lapse_values.reshape(4*len(radius), -1)).T
    shift_values = shift_columns(s, v, dv, g, dg)[:4]
    if shift_splines:
        shift_values = np.concatenate((shift_values, matched_columns(shift_splines, s)[:4]), axis=2)
    shift = load@shift_values.reshape(4*len(radius), -1)
    if shift_splines:
        proper = shift[:, tests.shift_count:]
        print(f"proper shift Ward lapse/spatial={np.linalg.norm(lapse@proper):.9g}/"
              f"{np.linalg.norm(spatial@proper):.9g}")
    shift = np.pad(shift, ((0, 0), (0, shift_count-shift.shape[1])))

    hs, bs, cs, ds, rcs, _ = basis(np.array([1.]))[:, 0]
    surface = cs+3*ds
    energy = (surface+3*bs-(hs-rcs)/2)/5
    orientation = 1 if interior else -1
    base_values = evaluate(polynomial, np.array([1.]))[0]
    derivative = evaluate(polynomial, np.array([1.]), 1)[0]
    zero = np.zeros_like(base_values)
    face_trace = np.pad(np.kron(base_values, [2., -1., 0., 0.]), (0, chart.shape[0]-count))@chart
    face_slope = np.pad(np.stack((2*(base_values+derivative), -derivative, zero, zero), axis=1).ravel(),
                        (0, chart.shape[0]-count))@chart
    embedding = -.1*orientation*(face_trace+2*surface+face_slope+6*bs)

    r_collar, w_collar = radial_rule([1-HALF_WIDTH, 1.] if interior else [1., 1+HALF_WIDTH], order)
    gauss, gauss_weights = radial_rule([0., 1.], order)
    primitive_nodes = 1+(r_collar[:, None]-1)*gauss
    collar_value = basis(r_collar)[2:4]
    primitive = basis(primitive_nodes.ravel())[2:4].reshape(2, len(r_collar), order, -1)
    induced = collar_value[0]+3*collar_value[1]
    path = np.einsum('j,ijk,i->ik', gauss_weights, primitive[0]+3*primitive[1], r_collar-1)
    collar = w_collar*24*(1-64*(r_collar-1)**2)/r_collar**2
    source = collar@(induced-path/r_collar[:, None])

    sample_r, sample_w = radial_rule(np.linspace(edges[0], edges[-1], 9), 10)
    sample = np.sqrt(sample_w)[:, None]*quadrupole_master(sample_r, basis(sample_r))
    u = R-edges[0]
    polynomials = [u**3*(1-u)**3*sp.legendre(i, 2*u-1) for i in range(8)]
    functions = sp.lambdify(R, (polynomials, [R*p.diff(R, 2)+p.diff(R)-3*p/R for p in polynomials],
                               [p.diff(R)+3*p/R for p in polynomials]), 'numpy', cse=True)
    values, a, k = (np.asarray(part) for part in functions(radius))
    normalize = cholesky((values*weights)@values.T, lower=True)
    weak_p = solve_triangular(normalize, ((a*(weights*radius**2))@h+2*(k*(weights*radius**2))@c), lower=True)

    position = np.zeros(chart.shape[1])
    impulse = np.zeros_like(position)
    target_v = np.zeros(len(sample_r))
    target_f = np.zeros(len(values))
    smooth_f = np.zeros_like(target_f)
    matched_shift = np.zeros(shift_count)
    dewitt = np.zeros(chart.shape[1])
    if q_spline is not None:
        fine_r, fine_w = radial_rule([*cuts, *np.arange(1, 32)/32], order)
        packet, _, packet_acceleration = smooth_packet(fine_r)
        q_weighted = weighted_fit(fine_r[:, None]**3*evaluate(q_spline, fine_r**2), packet, fine_w)
        fine_values = np.asarray(functions(fine_r)[0])
        smooth_f = solve_triangular(normalize, fine_values@(fine_w*(3/8)*packet_acceleration), lower=True)
        position = load@(master_columns(q_spline, radius)[:4]@q_weighted).ravel()
        f, df, ddf = (evaluate(momentum, s[:, 0], j) for j in range(3))
        impulse = load@np.stack(compact_spline_amplitudes(s[:, 0], f, df)).ravel()
        scalar_momentum = spline_space(momentum.t, momentum.k)
        dewitt = load@(dewitt_columns(scalar_momentum, s)[:4]@momentum.c).ravel()
        target_v = (8/3)*np.sqrt(sample_w)*sample_r**3*evaluate(momentum, sample_r**2)
        sr = s[:, 0]
        q0, q1, q2, q3 = (evaluate(q_spline, sr, j)@q_weighted for j in range(4))
        acceleration = (3/8)*(14*q1+4*sr*q2)
        target_f = solve_triangular(normalize, values@(weights*radius**3*acceleration), lower=True)
        p_jet = np.stack(compact_spline_amplitudes(sr, acceleration, (3/8)*(18*q2+4*sr*q3)))
        lapse_jet = lapse_tensor(sr, (sr*q1+3*q0)/16, (sr*q2+4*q1)/16, (sr*q3+5*q2)/16)
        strong_load = load@(p_jet+lapse_jet).ravel()
        projected = columns[:4]@(load@p_jet.ravel())
        physical_error = np.linalg.norm(np.sqrt(norm_weights)*(p_jet-projected))/np.linalg.norm(np.sqrt(norm_weights)*p_jet)
        print(f"spatial force strong/weak defect={np.linalg.norm(strong_load+spatial@position)/np.linalg.norm(strong_load):.9g}, "
              f"strong momentum-jet projection defect={physical_error:.9g}")
        if shift_splines:
            gradient = shift_gradient(s[:, 0], *master_shift_jets(s[:, 0], f, df, ddf)).ravel()
            extra = matched_columns(shift_splines, s)[:4].reshape(4*len(s), -1)
            matched_shift[-extra.shape[1]:] = weighted_fit(extra, gradient, norm_weights.ravel())
    return Face(basis, mass, lapse, shift, spatial, face_trace, hs, bs, energy, embedding,
                source, 2*(collar/r_collar).sum(), sample, weak_p,
                position, impulse, dewitt, target_v, target_f, smooth_f, matched_shift)


def assemble_link(faces, *, primary_cutoff=1e-10):
    """Bare ADM midpoint Hessian, constraints, and observables in the lapse tangent."""
    masses, lapse, cross, spatial = [], [], [], []
    for sign, face in zip((1, -1), faces):
        edge = -.05*sign*face.trace
        masses.append(np.block([[face.mass, edge[:, None]], [edge[None, :], np.array([[-.4*sign]])]]))
        lapse.append(np.c_[face.lapse, sign*np.r_[.8, .2, np.zeros(len(face.lapse)-2)]])
        cross.append(np.vstack((-face.mass@face.shift, sign*np.r_[-.2, -.6, np.zeros(face.shift.shape[1]-2)])))
        spatial.append(np.block([[face.spatial, face.embedding[:, None]],
                                 [face.embedding[None, :], np.array([[-1.2*sign]])]]))
    kinetic, mixed, potential = block_diag(*masses), np.vstack(cross), block_diag(*spatial)
    lapse_rows = np.hstack(lapse)
    tangent = null_space(lapse_rows, rcond=1e-12)
    restricted = tangent.T@kinetic@tangent
    eigenvalues, modes = eigh((restricted+restricted.T)/2)
    keep = abs(eigenvalues) > 1e-12*max(abs(eigenvalues))
    inverse = (modes[:, keep]/eigenvalues[keep])@modes[:, keep].T
    mixed_tangent = tangent.T@mixed
    square = mixed_tangent.T@inverse@mixed_tangent-sum(face.shift.T@face.mass@face.shift for face in faces)
    square = (square+square.T)/2

    count, shift_count = tangent.shape[1], mixed.shape[1]
    nq = count+6
    identity = np.eye(2*(nq+shift_count))
    q, p = identity[:count], identity[nq:nq+count]
    frames, charges = identity[count:nq], identity[nq+count:2*nq]
    sigma, sigma_p = np.split(identity[2*nq:], 2)
    poisson = np.r_[identity[nq:2*nq], -identity[:nq], sigma_p, -sigma]
    configuration = tangent@q
    velocity = tangent@inverse@(p-mixed_tangent@sigma)
    shift_rows = -mixed_tangent.T@inverse@p
    coupling = -p.T@inverse@mixed_tangent@sigma
    hessian = configuration.T@potential@configuration+p.T@inverse@p+coupling+coupling.T
    hessian += sigma.T@square@sigma
    shift_rows += square@sigma

    boundary, energies, fluxes = [], [], []
    displacement, momentum, maps = [], [], []
    start = 0
    for side, (face, mass) in enumerate(zip(faces, masses)):
        sign = 1-2*side
        bulk = slice(start, start+len(face.mass))
        face_metric, embedding = configuration[bulk], configuration[bulk.stop]
        face_momentum = face.mass@(velocity[bulk]-face.shift@sigma)
        full_bulk_p = (kinetic@velocity+mixed@sigma)[bulk]
        t, _, eta = frames[3*side:3*side+3]
        radial = face.radial@face_momentum+(6*t-2*eta)/16
        tangential = face.tangential@face_momentum+(-t+eta)/16
        energy = face.energy@face_metric
        area = .1*sign*(face.trace@face_metric/2+2*embedding)
        boundary.extend(charges[3*side:3*side+3]-np.stack((-sign*energy, sign*9.6*tangential, area)))
        energies.append(energy)
        fluxes.append(np.stack((radial, tangential)))
        displacement.extend(np.r_[face.displacement, 0.])
        momentum.extend(np.r_[face.momentum, 0.])
        maps.append((face_metric, full_bulk_p))
        start += len(mass)

    relative = frames[:3]-frames[3:]
    constraints = {'frame charges': np.asarray(boundary), 'shift': shift_rows,
                   'Legendre kernel': modes[:, ~keep].T@p, 'seam flux': fluxes[0]-fluxes[1],
                   'seam energy': (energies[0]-energies[1])[None, :], 'relative frame': relative[1:],
                   'shift momentum': sigma_p}
    _, primary_singular, primary_right = np.linalg.svd(np.vstack(tuple(constraints.values())), full_matrices=False)
    active = primary_singular > primary_cutoff
    primary = primary_right[active]
    print(f"physical primary rank={len(primary)}, discarded/retained edge="
          f"{max(primary_singular[~active], default=0.):.9g}/{min(primary_singular[active], default=0.):.9g}")
    flow = poisson@primary.T
    translation = (frames[:3]+frames[3:]).T
    translation[:, 0] -= .6*(charges[1]-charges[4])
    translation[:, 2] += .6*(charges[1]-charges[4])
    shear = translation@relative/2
    source = configuration.T@np.concatenate([np.r_[face.source, face.source_embedding] for face in faces])
    expected_v = np.concatenate([np.r_[face.dewitt, 0.] for face in faces])
    bare_defect = tangent.T@(kinetic@expected_v-momentum)
    null_velocity = (tangent@modes[:, ~keep])@(modes[:, ~keep].T@tangent.T@expected_v)
    print(f"bare Legendre residual={np.linalg.norm(bare_defect)/np.linalg.norm(momentum):.9g}, "
          f"lapse on exact velocity={np.linalg.norm(lapse_rows@expected_v):.9g}, "
          f"master norm of discarded velocity={np.linalg.norm(faces[0].sample@null_velocity[:len(faces[0].mass)]):.9g}")
    first = q.T@tangent.T@displacement
    second = p.T@tangent.T@momentum
    null_flow = q.T@modes[:, ~keep]
    return Link(identity, hessian, poisson, flow, constraints, primary, shear, frames, charges, first, second,
                tuple(maps), sigma, null_flow, square, source, np.count_nonzero(~keep))


def gauge_diagnostics(link, faces, momentum, name, *, step=2.**-20, row_cutoff=1e-6):
    average = name == 'average'
    identity, frames = link.identity, link.frames
    push = identity if average else identity-link.shear
    pull = identity if average else identity+link.shear
    slice_rows = (frames[:3]+frames[3:])/2 if average else frames[:3]
    rows = orthogonal_rows(np.vstack((link.primary_rows, slice_rows)))@push
    rows = orthogonal_rows(rows)
    drift = pull@link.poisson@link.hessian@push
    flow = orthogonal_rows((pull@link.flow).T).T
    phase = pull@np.column_stack((link.displacement, link.momentum))
    charge_slots = np.flatnonzero(np.any(link.charges, axis=0))
    phase[charge_slots, 1] += np.linalg.lstsq(rows[:, charge_slots], -rows@phase[:, 1], rcond=1e-10)[0]
    bare_rate = drift@phase
    inverse, _, _ = multiplier_solution(rows, flow, MULTIPLIER_CUTOFF)
    minimum_rate = bare_rate-flow@inverse@(rows@bare_rate)
    # Resolve directions of the Legendre kernel before choosing a lift from the
    # other primary multipliers. No continuum velocity data enter this solve.
    preferred = pull@link.null_flow
    inverse, _, _ = multiplier_solution(rows, preferred, MULTIPLIER_CUTOFF)
    adjust = preferred@inverse@rows
    preferred_drift = drift-adjust@drift
    other_flow = flow-adjust@flow
    inverse, _, _ = multiplier_solution(rows, other_flow, MULTIPLIER_CUTOFF)
    generator = preferred_drift-other_flow@inverse@(rows@preferred_drift)
    rate = generator@phase
    # Increment divided by dt from the implicit midpoint equation for this link.
    step_errors = [np.linalg.norm(np.linalg.solve(identity-h/2*generator, rate)-rate)/np.linalg.norm(rate)
                   for h in (step, step/2)]
    pairing = phase[:, 1]@np.linalg.solve(pull@link.poisson@pull.T, phase[:, 0])
    v, f, smooth_f, bare_v, bare_f, minimum_v = [], [], [], [], [], []
    for (metric, bulk_momentum), face in zip(link.bulk_maps, faces):
        v.append(face.sample@metric@push@rate[:, 1]-face.target_velocity)
        measured_force = face.weak_p@bulk_momentum@push@rate[:, 0]
        f.append(measured_force-face.target_acceleration)
        smooth_f.append(measured_force-face.smooth_acceleration)
        bare_v.append(face.sample@metric@push@bare_rate[:, 1]-face.target_velocity)
        bare_f.append(face.weak_p@bulk_momentum@push@bare_rate[:, 0]-face.target_acceleration)
        minimum_v.append(face.sample@metric@push@minimum_rate[:, 1]-face.target_velocity)

    def relative_residual(error, reference):
        return np.linalg.norm(np.concatenate(error))/np.linalg.norm(np.concatenate(reference))

    rad = np.sqrt(np.unique(momentum.t)[1:])
    left, right = (rad+side*8*np.spacing(rad) for side in (-1, 1))
    jump = faces[0].basis(right)[:4]-faces[0].basis(left)[:4]
    metric = link.bulk_maps[0][0]@push
    shift_state = pull@link.shift.T@faces[0].matched_shift
    shift_response = metric@drift@shift_state
    unshifted = metric@rate[:, 1]
    restored = jump@(unshifted-shift_response)
    exact_jump, _ = velocity_jumps(momentum)
    print(f"{name}: primary q/p={np.linalg.norm(rows@phase, axis=0)}, pairing={pairing:.12g}, "
          f"relative dotPsi/dotP={relative_residual(v, [face.target_velocity for face in faces]):.9g}/"
          f"{relative_residual(f, [face.target_acceleration for face in faces]):.9g}, "
          f"midpoint rate errors ({step:.3g}, {step/2:.3g})={step_errors}")
    print(f"{name}: bare dotPsi/dotP errors={relative_residual(bare_v, [face.target_velocity for face in faces]):.9g}/"
          f"{relative_residual(bare_f, [face.target_acceleration for face in faces]):.9g}, "
          f"unweighted primary-solve dotPsi error={relative_residual(minimum_v, [face.target_velocity for face in faces]):.9g}, "
          f"Legendre-kernel-only tangency={np.linalg.norm(rows@preferred_drift@phase, axis=0)}")
    print(f"{name}: dotP error against smooth packet={relative_residual(smooth_f, [face.smooth_acceleration for face in faces]):.9g}, "
          f"tangency after all available multipliers={np.linalg.norm(rows@rate, axis=0)}")
    groups = {key: np.linalg.norm((group@push@rate[:, 0])/np.maximum(np.linalg.norm(group, axis=1), 1e-15))
              for key, group in link.constraints.items()}
    print(f"{name}: spatial-leg normalized group residuals={groups}")
    print(f"{name}: radial jump restored={np.max(abs(restored[0])):.9g}, "
          f"decomposition defect={np.max(abs(restored[0]-exact_jump)):.9g}, "
          f"combined jump={np.max(abs(jump@unshifted)):.9g}")
    history = replay_homogeneous_history({f'{name}_rows_0': rows, f'{name}_drift': drift,
                                          f'{name}_flow': flow}, name, MULTIPLIER_CUTOFF, 8, row_cutoff=row_cutoff)
    for stage, (prior, current) in enumerate(zip(history, history[1:]), 1):
        innovation = current-(current@prior.T)@prior
        print(f"{name} stage={stage} rows={len(current)} added q/p="
              f"{np.linalg.norm(innovation@phase, axis=0)} cumulative q/p={np.linalg.norm(current@phase, axis=0)}")
    return history, np.concatenate(v), np.concatenate(f)


def run(archive, edges, args):
    momenta = list(fixed_momenta(archive, edges))
    momentum = momenta[0][1]
    np.testing.assert_allclose(momentum.c, momenta[1][1].c, atol=2e-12, rtol=0.)
    with mp.workdps(30):
        tests = smearing_lifts(3, rational_mesh=True)
    shifts = () if args.coarse_shift else matched_shift_splines(edges)
    shift_count = tests.shift_count+sum(spline.c.shape[1] for spline in shifts)
    lower, upper = map(float, compact_support('smooth'))
    shell = assemble_face([2.-r for r in reversed(edges)], tests, None, None, (), shift_count, args.order,
                          direct_mass=not args.projected_mass)
    for count in args.panels:
        knots = sorted(set(edges) | (set(np.linspace(lower, upper, count+1)) if count else set()))
        displacement = spline_space(compact_spline_knots(knots, 3), 4, 4)
        ball = assemble_face(edges, tests, displacement, momentum, shifts, shift_count, args.order,
                             direct_mass=not args.projected_mass, kinetic_lift=not args.no_kinetic_lift,
                             spatial_lift=args.spatial_lift, chart_cutoff=args.chart_cutoff)
        faces = ball, shell
        link = assemble_link(faces, primary_cutoff=args.primary_cutoff)
        print(f"panels={count}, order={args.order}, matched={bool(shifts)}, direct mass={not args.projected_mass}, "
              f"kinetic lift={not args.no_kinetic_lift}, spatial lift={args.spatial_lift}, "
              f"phase dimension={len(link.identity)}, nullity={link.kinetic_nullity}, "
              f"shifts={shift_count}, shift square norm={np.linalg.norm(link.shift_square):.9g}, "
              f"collar source norm={np.linalg.norm(link.source):.9g}")
        average, v_average, f_average = gauge_diagnostics(link, faces, momentum, 'average', row_cutoff=args.row_cutoff)
        inner, v_inner, f_inner = gauge_diagnostics(link, faces, momentum, 'inner', row_cutoff=args.row_cutoff)
        defects = [np.linalg.norm(c-(c@d.T)@d, 2) for c, d in zip(average, inner)]
        print(f"absolute dotPsi/dotP difference between gauges: "
              f"{np.linalg.norm(v_average-v_inner):.9g}/{np.linalg.norm(f_average-f_inner):.9g}")
        print('common constraint row defects by stage:', np.array(defects), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive')
    parser.add_argument('--cells', type=int, choices=(4, 5), required=True)
    parser.add_argument('--panels', nargs='+', type=int, default=[0, 4, 8, 16])
    parser.add_argument('--order', type=int, default=24)
    parser.add_argument('--coarse-shift', action='store_true')
    parser.add_argument('--projected-mass', action='store_true', help='retain the archived discrete kinetic convention')
    parser.add_argument('--no-kinetic-lift', action='store_true', help='omit the analytic DeWitt velocity columns')
    parser.add_argument('--spatial-lift', action='store_true', help='also resolve the strong momentum jet and lapse image')
    parser.add_argument('--row-cutoff', type=float, default=1e-6, help='absolute rank threshold for new preservation rows')
    parser.add_argument('--primary-cutoff', type=float, default=1e-10, help='absolute rank threshold for primary rows')
    parser.add_argument('--chart-cutoff', type=float, default=1e-10, help='rank threshold for normalized tensor enrichment')
    args = parser.parse_args()
    if min(args.panels) < 0 or args.order < 16 or min(args.row_cutoff, args.primary_cutoff, args.chart_cutoff) <= 0:
        parser.error('Use nonnegative panel counts, quadrature order at least 16, and positive rank cutoffs')
    interior = [0., 1/3, 2/3, 5/6, 1.]
    if args.cells == 5:
        interior.insert(2, .5)
    with np.load(args.archive, allow_pickle=False) as data:
        run(data, interior, args)
