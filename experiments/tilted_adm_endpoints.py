"""Dirichlet cap and joint potentials on the retained tilted ADM time grid."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import block_diag, expm, svdvals

from tilted_adm_contour import complex_logparts, link_matrix, packet_link
from tilted_adm_grid import DURATION, embedding_gauge_matrix, radial_rule, spatial_gauge_matrix
from tilted_adm_hessian import NEWTON_G, action_form, ambient_tensor, cap_bare_pairing, cap_mode_jets
from tilted_collar_angular_domain import unstable_frequency
from tilted_collar_packet import SECTIONS, canonical_frame, mode_profiles, packet, positive_logdet, propagate


def boost_and_area(metric, beta):
    """Return the unoriented angle and area in the background orthonormal frame."""
    inverse = np.linalg.inv(metric)
    time = np.array([1., -beta, 0., 0.])
    radius = np.eye(4)[1]
    temporal = -(time @ inverse @ time)
    radial = radius @ inverse @ radius
    mixed = -(time @ inverse @ radius)
    return np.arcsinh(mixed / np.sqrt(temporal*radial)), np.sqrt(np.linalg.det(metric[..., 2:, 2:]))


def joint_jets(variations, beta):
    """First variations of the boost and relative area with fixed coordinate faces."""
    inverse = np.diag([-1., 1., 1., 1.])
    conormal = np.array([1., -beta, 0., 0.])
    radial = np.eye(4)[1]
    delta = -inverse @ variations @ inverse
    a = 1-beta**2
    da = -(conormal @ delta @ conormal)
    db = radial @ delta @ radial
    dc = -(conormal @ delta @ radial)
    angle = dc - beta * (da/a + db) / 2
    area = (variations[..., 2, 2] + variations[..., 3, 3]) / 2
    return angle, area


def joint_pairing(radii, weights, variations, beta):
    """Outward radial orientation is negative at the inner sphere."""
    angle, area = joint_jets(variations, beta)
    return np.einsum("a,z,iaz,jaz->ij", np.array([-1., 1.])*radii**2, weights, area, angle) / (4*NEWTON_G)


def check_joint(radii, beta):
    """Differentiate the exact positive area and the two normalized conormals."""
    z, weights = leggauss(10)
    angular = (3*z*z-1)/2
    original = np.diag([-1., 1., 1., 1.])
    bend = np.zeros((2, 2, len(z), 4, 4))
    bend[0, ..., 2, 2] = bend[0, ..., 3, 3] = angular
    bend[1, ..., 0, 1] = bend[1, ..., 1, 0] = angular
    bend[1, ..., 1, 1] = .3 * angular
    # Vary both normal and tangential metric data at each joint.
    bend[:, 0] *= .7
    analytic = np.array(joint_jets(bend, beta))
    step = 2e-5
    direct = (np.array(boost_and_area(original + step*bend, beta))
              - np.array(boost_and_area(original - step*bend, beta))) / (2*step)
    np.testing.assert_allclose(analytic, direct, atol=4e-10, rtol=4e-9)
    pairing = joint_pairing(radii, weights, bend, beta)
    assert abs(pairing[0, 1]) > 1e-3
    np.testing.assert_array_equal(pairing[1], 0.)

    orientation = radii**2 * np.array([-1., 1.])
    def joint(a, b):
        angle, area = boost_and_area(original+a*bend[0]+b*bend[1], beta)
        return np.einsum("r,z,rz->", orientation, weights, angle*area) / (4*NEWTON_G)

    step = 4e-4
    mixed = (joint(step, step) - joint(step, -step) - joint(-step, step) + joint(-step, -step)) / (4*step**2)
    np.testing.assert_allclose(mixed, pairing[0, 1], atol=8e-9, rtol=2e-7)
    return pairing[0, 1]


def cap_dirichlet_pairing(r, weights, frequencies, beta, section, odd):
    """Cap momentum and oriented corner terms in modal position and velocity."""
    # y is measured from the endpoint, so its reference plane starts at t=0.
    bare = cap_bare_pairing(r, weights, frequencies, beta, 0., odd, section)
    z, wz = leggauss(10)
    wall = r[[0, -1]]
    jets = cap_mode_jets(r, frequencies, beta, 0., odd, section)
    metric = np.array([ambient_tensor(z, jet[0][[0, -1]], odd) for jet in jets])
    bend, area = joint_jets(metric, beta)
    if not odd:
        assert np.linalg.norm(bend) > 1e-4
    np.testing.assert_allclose(area, 0., atol=1e-11, rtol=0)
    return bare + joint_pairing(wall, wz, metric, beta)


def phase_form(r, weights, frequencies, mass, frame, beta, section):
    """Difference of quadratic endpoint potentials in common q,p coordinates."""
    to_jets = block_diag(frame, frame @ np.linalg.inv(frame.T @ mass @ frame))
    bare = cap_dirichlet_pairing(r, weights, frequencies, beta, section, False)
    current = bare-bare.T
    # Since the raw coordinates are modal values and velocities, the top
    # exterior power is |det M|. Integrating normalized link momenta then
    # gives the configuration half-density |det M|^(1/2).
    log_measure = complex_logparts(current)[0] / 4
    np.testing.assert_allclose(log_measure, np.linalg.slogdet(mass)[1]/2, atol=2e-9, rtol=0)
    bare = to_jets.T @ bare @ to_jets
    n = len(mass)
    canonical = np.zeros_like(bare)
    canonical[:n, n:] = np.eye(n)
    delta = bare-canonical
    np.testing.assert_allclose(delta, delta.T, atol=3e-9, rtol=0)
    return (delta+delta.T)/2, log_measure


def phase_space_links(mass, stiffness, initial, steps, angle, *, flow=None):
    """Bare discrete p dq - H action with normalized Gaussian endpoint insertions."""
    n = len(mass)
    h = DURATION / steps * np.exp(-1j*angle)
    if flow is None:
        drift, kick = h*np.linalg.inv(mass), h*stiffness/2
    else:
        drift, kick = flow
    dq = np.diff(np.eye(steps+1), axis=0)
    quadrature = np.ones(steps+1)
    quadrature[[0, -1]] = .5
    qq = 2j * np.kron(np.diag(quadrature), kick)
    qp = -1j * np.kron(dq.T, np.eye(n))
    pp = 1j * np.kron(np.eye(steps), drift)
    width, linear, _ = initial
    qq[:n, :n] += width
    qq[-n:, -n:] += width.conj()
    history = np.block([[qq, qp], [qp.T, pp]])
    source = np.zeros(len(history), complex)
    source[:n], source[len(qq)-n:len(qq)] = linear, linear.conj()
    # Recover the two time-node momenta from the adjacent link and the half kick.
    identity = np.eye(len(history))
    coordinates = identity[:len(qq)].reshape(steps+1, n, -1)
    link_momenta = identity[len(qq):].reshape(steps, n, -1)
    pre_kick = link_momenta + kick @ coordinates[:-1]
    final = link_momenta[-1] - kick @ coordinates[-1]
    nodes = np.concatenate((coordinates, np.concatenate((pre_kick, final[None]))), axis=1)
    return history, source, nodes, len(qq)


def wall_traces(r, omega, frame, mass, stiffness, slope):
    values = mode_profiles(r, omega, False, None)[0][0][[0, -1]]
    field = np.stack((values.real, values.imag), axis=-1) @ frame
    zeros = np.zeros_like(mass)
    generator = np.block([[zeros, np.linalg.inv(mass)], [-stiffness, zeros]])
    return np.array([np.r_[row, np.zeros(2)] @ expm(slope*(radius-r.mean())*generator)
                     for row, radius in zip(field, r[[0, -1]])])


def discrete_endpoint_gap(mass, stiffness, width, angle, steps, trace):
    """Propagate the homogeneous initial packet condition before reading the wall."""
    h = DURATION / steps * np.exp(-1j*angle)
    identity, zero = np.eye(len(mass)), np.zeros_like(mass)
    kick = np.block([[identity, zero], [-h*stiffness/2, identity]])
    drift = np.block([[identity, h*np.linalg.inv(mass)], [zero, identity]])
    history = np.linalg.matrix_power(kick @ drift @ kick, steps) @ np.vstack((identity, 1j*width))
    q, p = np.split(history, 2)
    matching = p + 1j*width.conj() @ q
    gap = svdvals(matching / np.linalg.norm(matching, axis=0))[-1]
    bend = trace @ history
    assert np.linalg.norm(bend) > 1e-3
    # Every homogeneous initial datum is removed by the final state, including
    # the nontrivial directions with geometric wall displacement.
    assert gap > .8
    return gap


def integrate_links(history, source, gauge, wall_load, endpoint_phase, coord_count, branch,
                    *, auxiliary_hessian=None, moment_load=None, momentum_source=None):
    """Fourier integrate canonical constraints and gauge rows with the FP weight."""
    n, m = len(history), len(gauge)
    zero = np.zeros((m, m))
    if moment_load is None:
        moment_load = np.zeros((m, n))
    if momentum_source is None:
        momentum_source = np.zeros(m)
    constraint = np.block([[wall_load, gauge, zero],
                           [moment_load, zero, np.eye(m)]])
    # The bare Dirichlet endpoint phase enters e^(i S). The two states are
    # pulled back with their conjugate endpoint phases in the same polarization.
    auxiliary = np.zeros((2*m, 2*m)) if auxiliary_hessian is None else auxiliary_hessian
    action = block_diag(history-1j*endpoint_phase, auxiliary)
    endpoints = block_diag(1j*endpoint_phase, np.zeros((2*m, 2*m)))
    bordered = np.block([[action+endpoints, -1j*constraint.T],
                         [-1j*constraint, np.zeros((2*m, 2*m))]])
    load = np.r_[source, np.zeros(m), momentum_source, np.zeros(2*m)]
    determinant = complex_logparts(bordered)
    weight, ghost_phase = complex_logparts(gauge)
    reference = complex_logparts(history)
    log_ratio = determinant[0] - 2*weight - reference[0]
    phase_ratio = np.angle(np.exp(1j*(determinant[1]-2*ghost_phase-reference[1])))
    solution = np.linalg.solve(bordered, load)
    physical_source = source-moment_load.T @ momentum_source
    direct = np.linalg.solve(history, physical_source)
    contraction = load @ solution
    response_error = contraction - physical_source @ direct
    np.testing.assert_allclose([log_ratio, phase_ratio, response_error], 0., atol=4e-9, rtol=0)
    np.testing.assert_allclose(solution[coord_count:n], direct[coord_count:n], atol=3e-9, rtol=0)
    log_momentum, phase_momentum = complex_logparts(history[coord_count:, coord_count:])
    log_config = determinant[0]-2*weight-log_momentum
    phase_config = determinant[1]-2*ghost_phase-phase_momentum
    phase_config += 2*np.pi*np.rint((branch-phase_config)/(2*np.pi))
    return log_config+1j*phase_config, contraction, max(abs(log_ratio), abs(phase_ratio)), abs(response_error)


def configuration_branch(mass, stiffness, width, steps):
    """Track the Gaussian square root by continuation from the Fresnel contour."""
    angles = np.linspace(0., np.pi/2, 145)
    matrices = [link_matrix(mass, stiffness, width, DURATION, steps, angle) for angle in angles]
    phases = np.unwrap([complex_logparts(matrix)[1] for matrix in matrices])
    start = positive_logdet(matrices[0]+1e-10*np.eye(len(matrices[0])))
    phases += 2*np.pi*np.rint((start.imag-phases[0])/(2*np.pi))
    return phases[[0, -1]]


def normalized_amplitude(logdet, contraction, mass, initial, steps, angle, coordinates):
    n = len(mass)
    signature = np.sign(np.linalg.eigvalsh(mass)).sum()
    real = (np.linalg.slogdet(mass)[1] - n*np.log(2*np.pi*DURATION/steps))/2
    imaginary = n*angle/2-np.pi*signature/4
    return np.exp(steps*(real+1j*imaginary) + 2*initial[-1].real
                  + coordinates*np.log(2*np.pi)/2 + (contraction-logdet)/2)


def proper_ghost_gap(center, beta, radial_order, gauge_order):
    """Check the continued proper orbit in the real starting gauge section."""
    original, _ = spatial_gauge_matrix(center, beta, gauge_order, radial_order)
    scales = np.linalg.norm(original, axis=0)
    dual, _ = np.linalg.qr(original/scales)
    gaps = []
    for angle in np.linspace(0., np.pi/2, 33):
        slope = beta*np.exp(-1j*angle)
        orbit, _ = spatial_gauge_matrix(center, slope, gauge_order, radial_order)
        gaps.append(svdvals(dual.T @ (orbit/scales))[-1])
    assert min(gaps) > .4
    return min(gaps)


def check():
    """Compare two gauge sections under independent radial and time refinement."""
    center = 1.4
    results = {}
    for beta in (.25, -.4):
        for radial_order, gauge_order, steps in ((18, 3, 4), (30, 5, 4), (30, 5, 8), (42, 7, 16)):
            r, weights = radial_rule(center, radial_order)
            omega = unstable_frequency(r[[0, -1]])
            joint = check_joint(r[[0, -1]], beta)
            ghost_gap = proper_ghost_gap(center, beta, radial_order, gauge_order)
            controls = [action_form(r, weights, [omega], False, name, 0.) for name in SECTIONS]
            frame = canonical_frame(controls[0][0])
            initial = packet(frame.T @ controls[0][1] @ frame)
            for name, (raw_mass, raw_stiffness, _) in zip(SECTIONS, controls):
                mass, stiffness = frame.T @ raw_mass @ frame, frame.T @ raw_stiffness @ frame
                base_amplitude, gap, _, _ = packet_link(mass, stiffness, initial, DURATION, steps)
                branch = configuration_branch(mass, stiffness, initial[0], steps)
                samples = []
                for angle, amplitude, determinant_phase in zip((0., np.pi/2), base_amplitude, branch):
                    slope = beta if angle == 0 else -1j*beta
                    gauge = embedding_gauge_matrix(center, gauge_order, steps+1, beta, name,
                                                   radial_count=radial_order, continued_slope=slope)
                    phase, log_measure = phase_form(r, weights, [omega], raw_mass, frame, slope, name)
                    history, source, nodes, count = phase_space_links(mass, stiffness, initial, steps, angle)
                    end = nodes[-1].T @ phase @ nodes[-1] - nodes[0].T @ phase @ nodes[0]
                    # Compare with direct configuration links, including the endpoint source.
                    matrix = link_matrix(mass, stiffness, initial[0], DURATION, steps, angle)
                    reduced = history[:count, :count] - history[:count, count:] @ np.linalg.solve(
                        history[count:, count:], history[count:, :count])
                    np.testing.assert_allclose(reduced, matrix, atol=4e-12, rtol=3e-13)
                    load = np.zeros((len(gauge), len(history)), complex)
                    trace = wall_traces(r, omega, frame, mass, stiffness, slope)
                    if name == "metric":
                        offset = 4 * (gauge_order-1) * (steps+1)
                        load[offset:offset+2*(steps+1)] = np.einsum("wi,tij->wtj", trace, nodes).reshape(-1, len(history))
                    logdet, contraction, det_error, contraction_error = integrate_links(
                        history, source, gauge, load, end, count, determinant_phase)
                    overlap = normalized_amplitude(logdet, contraction, mass, initial, steps, angle, count)
                    np.testing.assert_allclose(overlap, amplitude, atol=3e-10, rtol=0)
                    missing_phase = complex_logparts(history - 1j*end)[0] - complex_logparts(history)[0]
                    endpoint_gap = discrete_endpoint_gap(mass, stiffness, initial[0], angle, steps, trace)
                    exact = propagate(initial, np.linalg.inv(mass), stiffness, DURATION, angle != 0)
                    samples.append((overlap, det_error, contraction_error,
                                    np.linalg.norm(phase), missing_phase, endpoint_gap, log_measure, exact[0]))
                    assert np.linalg.norm(phase) > 1e-3
                assert gap > 4
                results[beta, radial_order, steps, name] = (np.asarray(samples), gap, len(gauge), joint, ghost_gap)
            pos = results[beta, radial_order, steps, "position"][0]
            met = results[beta, radial_order, steps, "metric"][0]
            np.testing.assert_allclose(pos[:, 0], met[:, 0], atol=5e-10, rtol=0)
            assert min(np.max(abs(pos[:, 4])), np.max(abs(met[:, 4]))) > 1e-3
        for name in SECTIONS:
            grids = [results[beta, radial, steps, name][0] for radial, steps in ((18, 4), (30, 4), (30, 8), (42, 16))]
            np.testing.assert_allclose(grids[0][:, 0], grids[1][:, 0], atol=4e-10, rtol=0)
            errors = np.array([abs(samples[:, 0]-samples[:, -1]) for samples in grids[1:]])
            assert np.all(errors[1:] < .27 * errors[:-1])
    return results


if __name__ == "__main__":
    for (beta, order, steps, gauge), (samples, gap, rows, joint, ghost_gap) in check().items():
        print(f"beta={beta:g} radial={order} links={steps} {gauge} rows={rows} joint={joint:.8g}")
        print(f"  amplitudes={samples[:, 0]} det={max(abs(samples[:, 1])):.3e} "
              f"phase norm={samples[:, 3].real} unmatched logdet={samples[:, 4].real}")
        print(f"  scaled Euclidean history gap={gap:.7g} endpoint gaps={samples[:, 5].real} "
              f"log boundary density={samples[:, 6].real} proper ghost gap={ghost_gap:.7g}")
