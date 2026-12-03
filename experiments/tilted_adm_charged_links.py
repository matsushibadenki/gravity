"""Bare ADM multiplier and wall charge checks before the radial cutoff limit."""

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.linalg import block_diag, expm, svdvals
from scipy.special import spherical_jn

from tilted_adm_contour import complex_logparts, wall_gauge_fields
from tilted_adm_endpoints import cap_dirichlet_pairing, integrate_links, phase_space_links
from tilted_adm_grid import DURATION, embedding_gauge_matrix, radial_rule, spatial_gauge_matrix
from tilted_adm_hessian import (
    ETA, NEWTON_G, action_form, cap_mode_jets, integrate_strip, multiplier_hessian, oriented_components,
    radial_jets, tensor_frame, trace,
)
from tilted_collar_angular_domain import HALF_WIDTH, unstable_frequency
from tilted_collar_cutoff import spectral_energy, stable_spectrum
from tilted_collar_packet import (
    SECTIONS, canonical_frame, mode_profiles, packet, positive_logdet, propagate, real_columns, sector_metric,
)
from tilted_wall_high_momentum import de_donder, surface_root


SOURCE_STRENGTH = 1e-3


def wall_momentum(r, z, jets, odd):
    """Linearized outward radial momentum density per background wall volume."""
    h, _, hr, _, ds, lapse, _ = radial_jets(r, z, *jets, odd)
    k0 = np.diag([0., 1., 1.]) / r[:, None, None, None]
    k1 = (hr - ds - ds.swapaxes(-2, -1) - lapse[..., None, None]*k0)/2
    return radial_surface_momentum(h, k0, k1) * np.array([-1., 1.])[:, None, None, None]


def radial_surface_momentum(h, k0, k1):
    """Variation of the unsigned radial momentum per background wall volume."""
    inverse = -ETA @ h @ ETA
    s0, s1 = trace(ETA @ k0), trace(ETA @ k1 + inverse @ k0)
    background = s0[..., None, None]*ETA - ETA @ k0 @ ETA
    varied = s1[..., None, None]*ETA + s0[..., None, None]*inverse
    varied -= inverse @ k0 @ ETA + ETA @ k1 @ ETA + ETA @ k0 @ inverse
    varied += .5*trace(ETA @ h)[..., None, None]*background
    return varied / (16*np.pi*NEWTON_G)


def wall_probe(r, u, step, slot, face, beta):
    """A Dirichlet metric variation supported on one time link and one wall."""
    x = (r-r[0])/(r[-1]-r[0])
    radial = (1-x, x)[face]
    slope = (-1, 1)[face]/(r[-1]-r[0])
    size = (len(r), 7)
    value, derivative, velocity = (np.zeros(size) for _ in range(3))
    pulse = (1-u*u)**3
    dt = -12*u*(1-u*u)**2/step
    value[:, slot], derivative[:, slot], velocity[:, slot] = radial*pulse, slope*pulse-beta*radial*dt, radial*dt
    return value, derivative, velocity


def charge_check(r, weights, beta, omega, odd, steps):
    """Compare independently computed wall momenta with the bare link Hessian."""
    x, wt = leggauss(20)
    z, wz = leggauss(10)
    step = DURATION/steps
    midpoint = step/2
    slots = (2, 6) if odd else (0, 2, 5, 6)
    walls = r[[0, -1]]
    endpoints = [0, -1]
    output = []
    for gauge in SECTIONS:
        bulk = np.zeros((2, len(slots)), dtype=complex)
        wall = np.zeros_like(bulk)
        for u, time_weight in zip(x, wt):
            jets = cap_mode_jets(r, [omega], beta, midpoint+u*step/2, odd, gauge)[0]
            momentum = wall_momentum(walls, z, jets[:, endpoints], odd)
            for face in range(2):
                for j, slot in enumerate(slots):
                    probe = np.asarray(wall_probe(r, u, step, slot, face, beta))
                    plus = integrate_strip(r, weights, z, wz, *(jets+probe), odd)
                    minus = integrate_strip(r, weights, z, wz, *(jets-probe), odd)
                    bulk[face, j] += (plus-minus)*time_weight*step/4
                    metric = tensor_frame(z, probe[0, endpoints], odd=odd)[0]
                    wall[face, j] += np.einsum("z,zab,zab", wz, momentum[face], metric[face])*(
                        np.pi*step*time_weight*walls[face]**2)
        error = np.linalg.norm(bulk-wall)/np.linalg.norm(wall)
        assert error < 2e-8
        output.append((wall, error))
    np.testing.assert_allclose(output[0][0], output[1][0], rtol=2e-8, atol=3e-6)
    return output


def einstein_rows(walls, r, beta, wave, eigenvalue, field):
    """Tilted normal Einstein projections including the metric-gauge Ward term."""
    profile, radial, second = field
    a, b, e, rr, j, s, shear = profile.T
    bar = (a+rr+2*s)/2
    eta = 1/np.sqrt(1+beta*beta)
    slope = -1j*beta
    tt = -a+bar
    rr = rr-bar
    ft, fr, fa = de_donder(r, wave, 2, profile, radial).T
    dt, dr, da = (de_donder(r, wave, 2, radial, second).T
                  - np.array([2*b-6*e, 2*(profile[:, 3]-s)-6*j,
                              3*j-2*shear-(a+profile[:, 3])/2])/r**2)
    divergence = wave*ft + dr + (2*fr-6*fa)/r
    tt += (-2*wave*ft+divergence)/eigenvalue
    rr += (2*dr-divergence)/eigenvalue
    b = b + (dt-wave*fr)/eigenvalue
    e = e + (ft/r-wave*fa)/eigenvalue
    j = j + (da+(fr-fa)/r)/eigenvalue
    components = np.array([
        eta**2*(tt+2*slope*b+slope**2*rr),
        eta**2*(slope*(tt+rr)+(1+slope**2)*b),
        eta*(e+slope*j),
    ])
    return components * np.exp(1j*wave*beta*(r-walls.mean()))


def constraint_projection(center, beta, wave, order, steps):
    """Resolve the radial wall layer and the time-link test space separately."""
    walls = center + HALF_WIDTH*np.array([-1., 1.])
    eigenvalue = surface_root(walls, wave, 0, "position")
    r, rw = radial_rule(center, 2*order+10)
    unit, weights = leggauss(max(64, order+16))
    depth = min(HALF_WIDTH, 24/wave)
    widths = np.array([depth, 2*HALF_WIDTH-depth])
    independent_r = (np.array([walls[0], walls[0]+depth])[:, None] + widths[:, None]*(1+unit)/2).ravel()
    independent_w = (widths[:, None]*weights/2).ravel()*independent_r**2

    def tests(points):
        radial = (points-center)/HALF_WIDTH
        return (1-radial**2)[:, None]*legvander(radial, order-1)

    # The spectral trace reconstruction needs the physical endpoints even
    # when the independent quadrature deliberately excludes them.
    def rows(points):
        augmented = np.r_[walls[0], points, walls[1]]
        gauges = wall_gauge_fields(walls, augmented, wave, eigenvalue)
        values = [einstein_rows(walls, augmented, beta, wave, eigenvalue, field)[:, 1:-1] for field in gauges]
        error = np.linalg.norm(values[0]-values[1])/np.linalg.norm(values[0])
        assert error < 2e-8
        return values[0], error

    coarse, gauge_error = rows(r)
    exact, exact_error = rows(independent_r)
    basis = tests(r)
    measure = rw*r**2
    gram = basis.T @ (measure[:, None]*basis)
    norm = np.sum(independent_w*abs(exact)**2, axis=1)
    xi = wave*DURATION/(2*steps)
    time = np.linalg.norm(np.sqrt([1., 3.])*spherical_jn(np.arange(2), xi))

    def fraction(load):
        gram_projection = np.sum(load.conj()*np.linalg.solve(gram, load), axis=0).real
        return np.sqrt(gram_projection/norm)*time

    return (fraction(basis.T @ (measure[:, None]*coarse.T)),
            fraction(tests(independent_r).T @ (independent_w[:, None]*exact.T)),
            max(gauge_error, exact_error))


def bare_constraint_link(r, weights, beta, wave, steps):
    """Polarize the unprojected metric action against actual ADM multipliers."""
    x, wt = leggauss(14)
    z, wz = leggauss(10)
    walls = r[[0, -1]]
    eigenvalue = surface_root(walls, wave, 0, "position")
    step = DURATION/steps
    slope = -1j*beta
    xf = (r-walls.mean())/HALF_WIDTH
    f, df = 1-xf**2, -2*xf/HALF_WIDTH
    output = []
    for field in wall_gauge_fields(walls, r, wave, eigenvalue):
        g = einstein_rows(walls, r, beta, wave, eigenvalue, field)
        modal, radial = [v * np.array([-1., 1., 1., 1., 1., 1., 1.]) for v in field[:2]]
        exact_radial = (g @ (weights*r**2*f)) * np.array([2., 2., 12.])/5
        probes = []
        for slot, scale in enumerate((-2, 1, 1)):
            value, derivative = np.zeros_like(modal), np.zeros_like(modal)
            value[:, slot], derivative[:, slot] = scale*f, scale*df
            probes.append((oriented_components(value, slope), oriented_components(derivative, slope)))
        values = np.zeros(3, complex)
        for u, w in zip(x, wt):
            time = u*step/2
            factor = np.exp(1j*wave*(time + beta*(r-walls.mean())))[:, None]
            jets = np.array([modal, radial, -wave*modal])*factor
            pulse = (1-u*u)**3
            modulation = np.exp(-1j*wave*time)
            first = (-12*u*(1-u*u)**2/step-1j*wave*pulse)*modulation
            for i, (value, derivative) in enumerate(probes):
                probe = np.array([value*pulse*modulation,
                                  derivative*pulse*modulation-slope*1j*first*value, 1j*first*value])
                plus = integrate_strip(r, weights, z, wz, *(jets+probe))
                minus = integrate_strip(r, weights, z, wz, *(jets-probe))
                values[i] += (plus-minus)*w*step/4
        expected = exact_radial * eigenvalue/(8*NEWTON_G) * step/2 * (wt @ (1-x*x)**3)
        error = np.linalg.norm(values-expected)/np.linalg.norm(expected)
        assert error < 3e-8
        output.append(error)
    return max(output)


def exact_link_flow(mass, stiffness, time):
    """Factor an exact quadratic Hamiltonian link into two kicks and a drift."""
    n = len(mass)
    zero = np.zeros_like(mass)
    generator = np.block([[zero, np.linalg.inv(mass)], [-stiffness, zero]])
    transfer = expm(time*generator)
    drift = transfer[:n, n:]
    kick = np.linalg.solve(drift, np.eye(n)-transfer[:n, :n])
    for matrix in (drift, kick):
        np.testing.assert_allclose(matrix, matrix.T, atol=2e-10, rtol=0)
    return (drift+drift.T)/2, (kick+kick.T)/2


def track_link_determinants(mass, stiffness, initial, steps):
    """Track the finite Gaussian and the one-link normalization on one contour."""
    n = len(mass)
    duration = DURATION/steps
    derivative = np.diff(np.eye(steps+1), axis=0)
    weight = np.ones(steps+1)
    weight[[0, -1]] = .5
    config_phases, drift_logs = [], []
    # The total determinant phase winds with the number of link oscillators.
    # A fixed angle count can miss a winding even when no link is near a pole.
    for angle in np.linspace(0., np.pi/2, max(129, 4*steps*n+1)):
        drift, kick = exact_link_flow(mass, stiffness, duration*np.exp(-1j*angle))
        config = -1j*np.kron(derivative.T @ derivative, np.linalg.inv(drift))
        config += 2j*np.kron(np.diag(weight), kick)
        config[:n, :n] += initial[0]
        config[-n:, -n:] += initial[0].conj()
        if angle == 0:
            anchor = positive_logdet(config+1e-10*np.eye(len(config))).imag
            momentum_anchor = np.pi*np.sign(np.linalg.eigvalsh(drift.real)).sum()/2
        config_phases.append(complex_logparts(config)[1])
        drift_logs.append(complex_logparts(1j*drift))
    phases = np.unwrap(config_phases)
    phases += 2*np.pi*np.rint((anchor-phases[0])/(2*np.pi))
    euclidean_inertia = np.count_nonzero(np.linalg.eigvalsh(config.real) < 0)
    np.testing.assert_allclose(phases[-1], np.pi*euclidean_inertia, atol=3e-9, rtol=0)
    real, imaginary = np.asarray(drift_logs).T
    momentum_phase = np.unwrap(imaginary)
    momentum_phase += 2*np.pi*np.rint((momentum_anchor-momentum_phase[0])/(2*np.pi))
    return phases[[0, -1]], (real+1j*momentum_phase)[[0, -1]]


def proper_link_hessian(r, w, beta, slope, steps, order, rows, time):
    """Legendre transform the bare compatible velocity block on each link."""
    matrices = []
    for odd in (False, True):
        mass, cross, quadratic = multiplier_hessian(r, w, slope, order, odd, True)
        scale = np.linalg.norm(mass)
        for residue in (mass+cross, mass-quadratic):
            assert np.linalg.norm(residue)/scale < 2e-9
        matrices.append(mass)
    mass = block_diag(*matrices)
    original, _ = spatial_gauge_matrix(r.mean(), beta, order+1, len(r), bubble_power=2)
    normalization = np.linalg.norm(original, axis=0)
    inverse = np.linalg.inv(mass) * np.outer(normalization, normalization)
    nodes = steps+1
    n = len(mass)*nodes
    derivative = np.zeros((nodes, nodes))
    derivative[:-1] = np.diff(np.eye(nodes), axis=0)
    link_weights = np.r_[np.ones(steps), 0.]
    # The proper coordinate momenta are integrated with their constraint rows.
    # The last coordinate momentum belongs to the cap gauge condition.
    hessian = np.zeros((2*rows, 2*rows), complex)
    hessian[rows:rows+n, :n] = -1j*np.kron(np.eye(len(mass)), derivative)
    hessian[:n, rows:rows+n] = hessian[rows:rows+n, :n].T
    hessian[rows:rows+n, rows:rows+n] = 1j*time*np.kron(inverse, np.diag(link_weights))
    assert np.linalg.norm(hessian) > 1.
    return hessian


def wall_stress_rows(r, frequencies, slope, section, odd):
    """Pair the two wall stresses with a fixed lapse and tangential shift probe."""
    wall = r[[0, -1]]
    z, wz = leggauss(10)
    probe = np.zeros((2, 7))
    probe[:, 0] = .3 if not odd else 0.
    probe[:, 2] = (-.5, .7)
    induced = tensor_frame(z, probe, odd=odd)[0]
    momenta = [wall_momentum(wall, z, jets[:, [0, -1]], odd)
               for jets in cap_mode_jets(r, frequencies, slope, 0., odd, section)]
    return 2*np.pi*np.einsum("z,i,wizab,izab->iw", wz, wall**2, momenta, induced)


def modal_boundary_data(r, weights, rates, frames, mass, slope, section):
    """Return the Dirichlet phase and boundary stress in one chart."""
    forms, charges = [], []
    index = 0
    for odd, (frequencies, frame) in enumerate(zip(rates, frames)):
        count = len(frame)
        metric = mass[index:index+count, index:index+count]
        to_jets = block_diag(frame, frame @ np.linalg.inv(metric))
        bare = cap_dirichlet_pairing(r, weights, frequencies, slope, section, odd)
        forms.append(to_jets.T @ bare @ to_jets)
        charges.append(wall_stress_rows(r, frequencies, slope, section, odd) @ to_jets)
        index += count
    even, odd = (len(frame) for frame in frames)
    permutation = np.r_[np.arange(even), 2*even+np.arange(odd),
                        even+np.arange(even), 2*even+odd+np.arange(odd)]
    form = block_diag(*forms)[np.ix_(permutation, permutation)]
    n = even+odd
    standard = np.zeros_like(form)
    standard[:n, n:] = np.eye(n)
    delta = form-standard
    np.testing.assert_allclose(delta, delta.T, atol=4e-8, rtol=0)
    stress = np.concatenate(charges, axis=1)[:, permutation]
    return (delta+delta.T)/2, stress


def charge_vacuum_tail(center, beta, count, section):
    """Integrate the time profile of each stable oscillator before taking the mode sum."""
    wall = center+HALF_WIDTH*np.array([-1., 1.])
    r, w = radial_rule(center, max(44, 3*count+8))
    output = []
    for odd in (False, True):
        frequency, _, _ = stable_spectrum(wall, odd, count)
        stable = []
        for omega in frequency:
            mass, _, _ = sector_metric(r, w, [omega], odd, None)
            scale = np.sqrt(mass[0, 0])
            stress = wall_stress_rows(r, [omega], -1j*beta, section, odd) / scale
            q, p = stress.T
            annihilation, creation = q-1j*omega*p, q+1j*omega*p
            contraction = np.outer(annihilation, creation)/(2*omega)
            b = 2*np.pi/DURATION
            difference = b**2/(omega*(omega**2+b**2))
            integrated = DURATION/(2*omega) + DURATION*omega/(4*(omega**2+b**2))
            integrated -= -np.expm1(-omega*DURATION)*difference**2/2
            # The source envelope is the same at both walls. The sum includes
            # both time orderings and isolates their cross-wall contribution.
            unshifted = wall_stress_rows(r, [omega], 0., section, odd) / scale
            offset = beta*(wall[0]-wall[1])
            geometric = geometric_time_cross(omega, unshifted, offset)
            ordered = (SOURCE_STRENGTH**2/2)*integrated*np.array([
                np.trace(contraction), contraction[0, 1]+contraction[1, 0],
            ])
            commutator = charge_ordering_commutator(omega, unshifted, offset)
            np.testing.assert_allclose(geometric-ordered[1], commutator, atol=2e-10, rtol=3e-10)
            stable.append(np.r_[ordered, geometric])
        output.append(stable)
    return np.asarray(output)


def source_autocorrelation(separation, duration=DURATION):
    lag = abs(separation)
    rate = 2*np.pi/duration
    return ((duration-lag)*(1+np.cos(rate*lag)/2) + 3*np.sin(rate*lag)/(2*rate))/4


def geometric_time_cross(omega, stress, offset):
    """Control with Euclidean ordering at the actual times of the two insertions."""
    q, p = stress.T
    a, b = q-1j*omega*p, q+1j*omega*p
    nodes, weights = leggauss(24)
    boundaries = sorted({-DURATION, 0., -offset, DURATION})
    integral = 0j
    for lo, hi in zip(boundaries[:-1], boundaries[1:]):
        separation = lo+(hi-lo)*(nodes+1)/2
        gap = separation+offset
        contraction = a[0]*b[1] if gap[0] > 0 else a[1]*b[0]
        integral += contraction*(hi-lo)/2*(weights @ (source_autocorrelation(separation)*np.exp(-omega*abs(gap))))
    # Both wall orderings contribute to the quadratic term in the log.
    return SOURCE_STRENGTH**2*integral/(2*omega)


def charge_ordering_commutator(omega, stress, offset):
    """Quadratic BCH difference on the interval where the two orderings disagree."""
    q, p = stress.T
    a, b = q-1j*omega*p, q+1j*omega*p
    nodes, weights = leggauss(24)
    separation = -offset*(1+nodes)/2
    gap = separation+offset
    difference = a[0]*b[1]*np.exp(-omega*gap) - a[1]*b[0]*np.exp(omega*gap)
    integral = offset/2*(weights @ (source_autocorrelation(separation)*difference))
    return SOURCE_STRENGTH**2*integral/(2*omega)


def charge_time_refinement(center, beta, analytic):
    """Compare one sourced oscillator on the links with its exact time integral."""
    r, w = radial_rule(center, 48)
    omega = stable_spectrum(r[[0, -1]], False, 5)[0][-1]
    mass, _, _ = sector_metric(r, w, [omega], False, None)
    row = wall_stress_rows(r, [omega], -1j*beta, "position", False).sum(axis=0)/np.sqrt(mass[0, 0])
    initial = np.array([[omega]]), np.zeros(1), np.log(omega/np.pi)/4
    mass, stiffness = np.eye(1), np.array([[omega**2]])
    errors = []
    for steps in (16, 64, 256):
        time = -1j*DURATION/steps
        flow = exact_link_flow(mass, stiffness, time)
        history, _, nodes, _ = phase_space_links(mass, stiffness, initial, steps, np.pi/2, flow=flow)
        envelope = np.sin(np.pi*np.arange(steps+1)/steps)**2
        source = 1j*time*SOURCE_STRENGTH*np.einsum("t,w,twi->i", envelope, row, nodes)
        response = source @ np.linalg.solve(history, source)/2
        errors.append(abs(response-analytic))
    assert errors[-1] < errors[0]/20
    return errors


def charged_transfer(r, w, rates, frames, section, beta, mass, stiffness, initial, steps, stable_energy, determinants):
    """Integrate the finite charged links and compare with exact endpoint evolution."""
    n = len(mass)
    angle_grid = (0., np.pi/2)
    config, drift = determinants
    output = []
    zero = np.zeros_like(mass)
    generator = np.block([[zero, np.linalg.inv(mass)], [-stiffness, zero]])
    wall_profiles = [real_columns(mode_profiles(r, omega, False, None)[0][0][[0, -1]], bool(omega.imag))
                     for omega in rates[0]]
    rr = np.hstack(wall_profiles) @ frames[0]
    wall_trace = np.pad(rr, ((0, 0), (0, 2*n-rr.shape[1])))
    for angle, determinant_phase, link_log in zip(angle_grid, config, drift):
        slope = beta if angle == 0 else -1j*beta
        time = DURATION/steps*np.exp(-1j*angle)
        phase, stress = modal_boundary_data(r, w, rates, frames, mass, slope, section)
        flow = exact_link_flow(mass, stiffness, time)
        history, source, nodes, count = phase_space_links(mass, stiffness, initial, steps, angle, flow=flow)
        end = nodes[-1].T @ phase @ nodes[-1] - nodes[0].T @ phase @ nodes[0]
        gauge_order = 2
        gauge = embedding_gauge_matrix(r.mean(), gauge_order+1, steps+1, beta, section,
                                       radial_count=len(r), continued_slope=slope, bubble_power=2)
        auxiliary = proper_link_hessian(r, w, beta, slope, steps, gauge_order, len(gauge), time)
        load = np.zeros((len(gauge), len(history)), complex)
        trace = np.array([row @ expm(slope*(radius-r.mean())*generator)
                          for row, radius in zip(wall_trace, r[[0, -1]])])
        if section == "metric":
            offset = 4*gauge_order*(steps+1)
            load[offset:offset+2*(steps+1)] = np.einsum("wi,tij->wtj", trace, nodes).reshape(-1, len(history))
        logdet, contraction, defect, _ = integrate_links(history, source, gauge, load, end, count, determinant_phase,
                                                         auxiliary_hessian=auxiliary)
        stable_factor = (1j if angle == 0 else 1.) * DURATION*stable_energy
        amplitude = np.exp(2*initial[-1].real + (count-steps*n)*np.log(2*np.pi)/2
                           + (contraction-logdet-steps*link_log)/2 + stable_factor)
        drive = np.sin(np.pi*np.arange(steps+1)/steps)**2
        wall_load = 1j*time*SOURCE_STRENGTH*np.einsum("t,wi,tij->j", drive, stress, nodes)
        _, sourced, sourced_defect, _ = integrate_links(history, source+wall_load, gauge, load, end, count,
                                                        determinant_phase, auxiliary_hessian=auxiliary)
        assert abs(sourced-contraction) > 1e-9
        # Test the homogeneous packet equations on the same links. A long
        # Euclidean transfer mixes exponentially growing and decaying columns
        # in floating point and is unsuitable for this kernel check.
        momentum = history[count:, count:]
        condition = history[:count, :count] - history[:count, count:] @ np.linalg.solve(
            momentum, history[count:, :count])
        gap = steps**2*svdvals(condition/np.linalg.norm(condition, axis=0))[-1]
        assert gap > .25 and np.linalg.norm(trace) > 1e-3
        output.append((amplitude, (sourced-contraction)/2, gap, max(defect, sourced_defect)))
    return np.asarray(output)


def physical_trial(center, count, quadrature, steps, slopes):
    r, w = radial_rule(center, quadrature)
    walls = r[[0, -1]]
    even, _, _ = stable_spectrum(walls, False, count)
    odd, _, low = stable_spectrum(walls, True, count)
    rates = ([unstable_frequency(walls), *even], [low, *odd])
    stable_energy = (even.sum()+odd.sum()+low)/2
    reference = [sector_metric(r, w, frequency, parity, None)[:2] for parity, frequency in enumerate(rates)]
    frames = (canonical_frame(reference[0][0]), np.diag(1/np.sqrt(np.diag(reference[1][0]))))
    oscillator_mass = block_diag(*[frame.T @ sector[0] @ frame for frame, sector in zip(frames, reference)])
    oscillator_stiffness = block_diag(*[frame.T @ sector[0] @ sector[1] @ frame
                                       for frame, sector in zip(frames, reference)])
    oscillator_stiffness = (oscillator_stiffness+oscillator_stiffness.T)/2
    initial = packet(oscillator_stiffness)
    # The unstable-sector state is identical at every finite cutoff. The
    # appended modes use normalized stable ground-state factors.
    unstable = packet(oscillator_stiffness[:2, :2])
    target = np.array([propagate(unstable, np.linalg.inv(oscillator_mass[:2, :2]),
                                 oscillator_stiffness[:2, :2], DURATION, euclidean)[0]
                       for euclidean in (False, True)])
    result = {}
    for section in SECTIONS:
        raw = [action_form(r, w, frequency, parity, section, 0., frame)
               for parity, (frequency, frame) in enumerate(zip(rates, frames))]
        mass, stiffness, gyro = (block_diag(*forms) for forms in zip(*raw))
        np.testing.assert_allclose(mass, oscillator_mass, atol=2e-8, rtol=2e-8)
        np.testing.assert_allclose(stiffness, oscillator_stiffness, atol=2e-7, rtol=2e-8)
        np.testing.assert_allclose(gyro, 0., atol=3e-8, rtol=0)
        determinants = track_link_determinants(mass, stiffness, initial, steps)
        for slope in slopes:
            samples = charged_transfer(r, w, rates, frames, section, slope, mass, stiffness, initial, steps,
                                       stable_energy, determinants)
            np.testing.assert_allclose(samples[:, 0], target, atol=5e-8, rtol=0)
            result[slope, section] = samples
    for slope in slopes:
        np.testing.assert_allclose(result[slope, "position"], result[slope, "metric"], atol=5e-8, rtol=0)
    return result, target


def check():
    center = 1.4
    slopes = (.25, -.4)
    r, w = radial_rule(center, 44)
    fine_r, fine_w = radial_rule(center, 112)
    walls = r[[0, -1]]
    stable_even, _, _ = stable_spectrum(walls, False, 4)
    stable_odd, _, _ = stable_spectrum(walls, True, 4)
    charges, gates = {}, {}
    for beta in slopes:
        charges[beta] = [
            max(row[1] for row in charge_check(r, w, beta, frequency, odd, 16))
            for frequency, odd in ((unstable_frequency(walls), False), (stable_even[3], False), (stable_odd[2], True))
        ]
        direct = [bare_constraint_link(r, w, beta, wave, 32) for wave in (64., 256.)]
        direct.append(bare_constraint_link(fine_r, fine_w, beta, 1024., 128))
        cross_wave = [constraint_projection(center, beta, wave, order, steps)
                      for wave, order, steps in ((64., 20, 32), (256., 48, 96), (1024., 108, 384))]
        finest = [constraint_projection(center, beta, 4096., order, steps)
                  for order, steps in ((8, 16), (160, 512), (160, 1536), (240, 1536), (320, 2048))]
        assert np.max(finest[0][0]) < 1e-3
        assert np.min(finest[-1][0]) > .989
        high = constraint_projection(center, beta, 8192., 456, 4096)
        assert np.min(high[0]) > .99
        assert all(np.min(x[0]) > .94 for x in cross_wave)
        for sampled, independent, _ in cross_wave+finest[1:]+[high]:
            np.testing.assert_allclose(sampled, independent, atol=2e-9, rtol=0)
        gates[beta] = (direct, cross_wave, finest, high)

    trials = [physical_trial(center, count, quadrature, steps, slopes)
              for count, quadrature, steps in ((1, 28, 6), (3, 44, 10), (5, 64, 16))]
    refined, _ = physical_trial(center, 3, 56, 16, (.25,))
    for section in SECTIONS:
        np.testing.assert_allclose(refined[.25, section][:, 0], trials[1][0][.25, section][:, 0],
                                   atol=5e-8, rtol=0)
    energy, _, _, cutoff = spectral_energy(walls)
    normalizer = np.array([1j, 1.])*DURATION
    measured = np.array([trials[-1][0][beta, section][:, 0] for beta in slopes for section in SECTIONS])
    limits = measured * np.exp(-energy*normalizer)
    cutoff_amplitudes = measured[:, None, :] * np.exp(-cutoff[:, 2, None]*normalizer)
    assert np.max(abs(limits-cutoff_amplitudes[:, -1])) < 4e-7
    for limit in limits:
        np.testing.assert_allclose(limit, limits[0], atol=5e-8, rtol=0)

    tail = {}
    for beta in (0., *slopes):
        pos, met = [charge_vacuum_tail(center, beta, 20, section) for section in SECTIONS]
        np.testing.assert_allclose(pos, met, atol=2e-9, rtol=1e-9)
        accumulated = pos.sum(axis=0).cumsum(axis=0)
        if beta == 0.:
            np.testing.assert_allclose(accumulated[:, 1], accumulated[:, 2], atol=2e-12, rtol=0)
        else:
            assert abs(accumulated[-1, 1]) > 100*abs(accumulated[11, 1])
            assert abs(accumulated[-1, 2]-accumulated[15, 2]) < 5e-6
        tail[beta] = accumulated
        if beta == -.4:
            charge_time_refinement(center, beta, pos[0, 4, :2].sum())
    return charges, gates, trials, limits, cutoff_amplitudes, tail


if __name__ == "__main__":
    charges, gates, trials, limits, cutoff, tail = check()
    for beta, (direct, cross_wave, finest, high) in gates.items():
        print(f"beta={beta:g} wall charge error={max(charges[beta]):.3g} raw constraint error={max(direct):.3g}")
        print("  cross-frequency projected fractions:", np.array([row[0] for row in cross_wave]))
        print("  k=4096 projected fractions:", np.array([row[0] for row in finest]))
        print("  k=8192 projected fractions:", high[0])
        for modes, (results, _) in zip((5, 9, 13), trials):
            for section in SECTIONS:
                samples = results[beta, section]
                print(f"  {modes} modes, {section}: overlap={samples[:, 0]}, "
                      f"charge response={samples[:, 1]}, scaled packet gap={samples[:, 2].real}, "
                      f"det error={max(samples[:, 3].real):.3g}")
    print("Reduced cutoff limits:", limits)
    print("Shortest-band discrepancy:", np.max(abs(cutoff[:, -1]-limits)))
    for beta, response in tail.items():
        print(f"beta={beta:g} stable charge sums at 5, 12, 20 modes per parity")
        print("  same wall, cap-ordered cross wall, geometrically ordered cross wall")
        print(response[[4, 11, 19]])
