"""Chronological packet transfer for the unswitched tilted York quadrupole."""

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from scipy.linalg import block_diag, expm, svdvals

from tilted_adm_charged_links import DURATION, proper_link_hessian
from tilted_adm_contour import complex_logparts
from tilted_adm_grid import embedding_gauge_matrix, radial_rule
from tilted_adm_hessian import ETA, pure_gauge, radial_density, radial_jets, tensor_frame, trace
from tilted_adm_wall_order import CENTER, advance_packet, wall_spectral_data
from tilted_adm_york_wall import (
    compliance_blocks, dirichlet_core, relative_history, wall_return_covariance,
)
from tilted_collar_angular_domain import unstable_frequency
from tilted_collar_cutoff import spectral_energy, stable_spectrum
from tilted_collar_packet import ADM_FACTOR, NEWTON_G, SECTIONS, propagate


def conditional_packet(core, theta):
    """Canonical ordered two-point matrix between the original endpoint packets."""
    mass, stiffness, (width, linear, normal), readout = core
    eta = np.exp(-1j*theta)
    n = len(mass)
    zero = np.zeros_like(mass)
    generator = np.block([[zero, np.linalg.inv(mass)], [-stiffness, zero]])
    # The final bra is propagated back as a transpose under the same
    # analytic evolution. Conjugating after continuation changes the state.
    terminal = width.conj(), linear.conj(), normal.conj()
    bra_width, bra_linear, _ = advance_packet(terminal, expm(eta*DURATION*generator))
    qcov = np.linalg.inv(width+bra_width)
    qmean = qcov @ (linear+bra_linear)
    derivative = np.vstack((np.eye(n), 1j*width))
    mean = derivative @ qmean - np.r_[np.zeros(n), 1j*linear]
    contraction = np.block([[zero, zero], [-1j*np.eye(n), width]])
    ordered = derivative @ qcov @ derivative.T+contraction
    commutator = np.block([[zero, 1j*np.eye(n)], [-1j*np.eye(n), zero]])
    np.testing.assert_allclose(ordered-ordered.T, commutator, atol=2e-14, rtol=0)
    return generator, readout, mean, ordered


def stationary_wall_kernel(y, walls, beta, theta, rates, residue):
    """Chronological Feynman kernel from a complete set of residue weights."""
    eta = np.exp(-1j*theta)
    count = len(y)
    differences = (y[1]-y[0])*np.arange(1-count, count)
    index = np.arange(count)[:, None]-np.arange(count)+count-1
    blocks = {}
    for a in range(2):
        for b in range(2):
            lag = abs(differences+beta*(walls[a]-walls[b]))
            values = np.exp(-1j*eta*lag[:, None]*rates) @ (residue[a, b]/(2*rates))
            blocks[a, b] = values[index]
    return np.block([[blocks[a, b] for b in range(2)] for a in range(2)])


def wall_packet_covariance(y, walls, beta, theta, core, rates, traces, epsilon, companion=0.):
    """The two wall traces at their own physical times on the original cap packet."""
    eta = np.exp(-1j*theta)
    generator, readout, mean, ordered = conditional_packet(core, theta)
    row = np.hstack((readout, np.zeros_like(readout)))
    ticks = y[None, :]+beta*(walls-CENTER)[:, None]
    transported = np.array([
        [row[a] @ expm(eta*time*generator) for time in ticks[a]] for a in range(2)
    ]).reshape(2*len(y), -1)
    time = ticks.ravel()
    later = time[:, None] >= time
    greater = transported @ ordered @ transported.T
    cov = np.where(later, greater, greater.T)
    residue = traces[:, None]*traces[None, :]
    cov += stationary_wall_kernel(y, walls, beta, theta, rates, residue*np.exp(-epsilon*rates**2))
    if companion:
        # The massive companions shift K by Lambda^2 M, including the two
        # signed trace masses. Include the complex pair to preserve the
        # full spatial resolution used in each local auxiliary wave equation.
        omega = unstable_frequency(walls)
        pair = np.array([omega, omega.conjugate()])
        values, norms = wall_spectral_data(walls, pair, False)
        special = values[:, None]*values[None, :]/norms
        all_rates = np.r_[rates, pair]
        residues = np.concatenate((residue, special), axis=2)
        for power, coefficient in ((1., -2.), (2., 1.)):
            heavier = np.sqrt(all_rates**2+power*companion**2)
            cov += coefficient*stationary_wall_kernel(y, walls, beta, theta, heavier, residues)
    np.testing.assert_allclose(cov, cov.T, atol=2e-12, rtol=2e-11)
    return cov, transported @ mean


def unswitched_blocks(walls, beta, theta, steps, core, rates, traces, epsilon, companion=0.):
    """York coupling across both entire wall intervals, with fixed corner sizes."""
    y = np.arange(1, steps)*DURATION/steps
    cov, mean = wall_packet_covariance(y, walls, beta, theta, core, rates, traces, epsilon, companion)
    # Both wall oscillators have duration DURATION in their own clock.
    # Their cap values vanish, so the end nodes carry no coupling weight.
    wall = wall_return_covariance(y, walls, 0., theta)
    product = 1j*np.exp(-1j*theta)*DURATION/steps
    coupling = product*np.repeat(6*np.array([-1., 1.])/walls, len(y))
    return cov, mean, wall, coupling


def ratio_from_blocks(cov, mean, wall, coupling):
    """Normalized York/decoupled determinant and source contractions."""
    correction = wall @ (coupling[:, None]*cov*coupling)
    matrix = np.eye(len(correction))-correction
    log_magnitude, phase = complex_logparts(matrix)
    source = coupling*mean
    contraction = source @ np.linalg.solve(matrix, wall @ source)
    gap = svdvals(matrix)[-1]
    return log_magnitude+1j*phase, contraction, gap


def replay_existing_benchmarks(walls, theta, core, rates, traces):
    """Check the arbitrary-time covariance against both previous packet tests."""
    steps = 36
    cov, mean, wall, coupling = unswitched_blocks(walls, 0., theta, steps, core, rates, traces, 0.)
    actual = ratio_from_blocks(cov, mean, wall, coupling)
    reference = relative_history(walls, 0., theta, steps, core, rates, traces, 0., switched=False)
    np.testing.assert_allclose(actual, reference, atol=2e-12, rtol=2e-10)

    beta = -.4
    old_cov, old_mean, old_wall, old_coupling, active = compliance_blocks(
        walls, beta, theta, steps, core, rates, traces, 0.,
    )
    y = np.linspace(0., DURATION, steps+1)[active]
    # In the old switched test both events are compared at the same inertial
    # times, even on different walls. The signed wall return still uses
    # its true tilted-cap start and end times.
    cov, mean = wall_packet_covariance(y, walls, 0., theta, core, rates, traces, 0.)
    np.testing.assert_allclose(cov, old_cov, atol=4e-13, rtol=2e-10)
    np.testing.assert_allclose(mean, old_mean, atol=4e-13, rtol=2e-10)
    np.testing.assert_allclose(ratio_from_blocks(cov, mean, old_wall, old_coupling),
                               relative_history(walls, beta, theta, steps, core, rates, traces, 0.),
                               atol=2e-12, rtol=2e-10)


def free_wall_kernel(walls, theta, oscillators=None):
    """Fixed-size wall kernels with the canonical dpsi dp/(2 pi) normalization."""
    eta = np.exp(-1j*theta)
    out = 1.+0j
    if oscillators is None:
        oscillators = zip(-6*np.array([-1., 1.])*walls, np.sqrt(7.)/walls)
    for mass, omega in oscillators:
        interval = DURATION*omega
        assert interval < np.pi
        normalization = np.sqrt(abs(mass)*omega/(2*np.pi*np.sin(interval)))
        out *= normalization*np.exp(-1j*np.pi*np.sign(mass)/4
                                   -.5*np.log(np.sin(eta*interval)/np.sin(interval)))
    return out


def corner_measure_check(walls, theta):
    """Recover the free fixed-size corner normalization from exact time links."""
    results = []
    for steps in (4, 8, 16):
        result = 1.+0j
        for radius, sign in zip(walls, (-1., 1.)):
            mass, omega = -6*sign*radius, np.sqrt(7.)/radius
            initial_drift = np.sin(omega*DURATION/steps)/(mass*omega)
            phase0 = -np.pi/2*np.sign(mass)*(steps-1)
            logs = []
            for angle in np.linspace(0., theta, 65):
                step = np.exp(-1j*angle)*DURATION/steps
                drift = np.sin(omega*step)/(mass*omega)
                matrix = 2*np.cos(omega*step)*np.eye(steps-1)
                matrix -= np.eye(steps-1, k=1)+np.eye(steps-1, k=-1)
                logs.append(complex_logparts((-1j/drift)*matrix))
            magnitude, phase = np.asarray(logs).T
            phase = np.unwrap(phase)
            phase += 2*np.pi*np.rint((phase0-phase[0])/(2*np.pi))
            prefactor = -.5*(np.log(2*np.pi*abs(initial_drift))+np.log(drift/initial_drift))
            prefactor -= 1j*np.pi*np.sign(mass)/4
            result *= np.exp(steps*prefactor+(steps-1)*np.log(2*np.pi)/2-(magnitude[-1]+1j*phase[-1])/2)
        results.append(result)
    expected = free_wall_kernel(walls, theta)
    np.testing.assert_allclose(results, expected, atol=5e-12, rtol=2e-12)
    return max(abs(np.asarray(results)-expected))


def vacuum_mass_subtractions(walls, energy, count=8192):
    """The inherited finite radial scheme evaluated with local massive companions."""
    width = walls[1]-walls[0]
    even, _, _ = stable_spectrum(walls, False, count)
    odd, _, low = stable_spectrum(walls, True, count)
    rates = np.r_[even, odd, low]
    cutoff = np.array([32., 64., 128., 256., 512.])
    mu = 1/width
    bulk_shift = 6/np.prod(walls)
    wall_shift = -2/np.prod(walls)
    nodes, weights = leggauss(12)
    results = []
    for depth in (32., 64.):
        # The subtracted heat trace is O(s) here. Set the smaller-s
        # asymptotic remainder to zero and vary that matching point.
        edges = np.linspace(np.log(depth/even[-1]**2), np.log(1e8), 84)
        center = (edges[1:]+edges[:-1])/2
        span = np.diff(edges)/2
        time = np.exp((center[:, None]+span[:, None]*nodes).ravel())
        quadrature = (span[:, None]*weights).ravel()
        heat = np.zeros_like(time)
        for block in np.array_split(rates, 24):
            heat += np.exp(-time[:, None]*block**2).sum(axis=1)
        bulk = width/np.sqrt(np.pi*time)
        wall = -(bulk_shift+wall_shift)*width*np.sqrt(time/np.pi)*np.exp(-mu**2*time)
        spectral = -(quadrature*(heat-bulk-wall)/np.sqrt(time))/(4*np.sqrt(np.pi))
        pv = (-np.expm1(-time[:, None]*cutoff**2))**2
        # The bulk tail above the last integration point is analytic.
        results.append(spectral @ pv+width/(4*np.pi*1e8))
    np.testing.assert_allclose(results[0], results[1], atol=2e-7, rtol=0)
    assert abs(results[-1][-1]-energy) < abs(results[-1][0]-energy)/60
    assert abs(results[-1][-1]-energy) < 3e-5
    # These are the radial bulk and logarithmic wall/curvature terms
    # removed by the *same* Pauli--Villars filter. Corner state factors
    # are normalized separately in this reduced radial problem.
    area_counterterm = width/(4*np.pi)*2*cutoff**2*np.log(2.)
    log_factor = width/(4*np.pi)*np.log(
        (mu**2+cutoff**2)**2/(mu**2*(mu**2+2*cutoff**2)))
    return cutoff, results[-1], area_counterterm, bulk_shift*log_factor, wall_shift*log_factor


def bare_york_link_audit(r, w, beta, steps, *, wall_material=None):
    """Polarize the raw metric and wall action before eliminating any multiplier."""
    walls = r[[0, -1]]
    z, wz = leggauss(8)
    x = (r-walls.mean())/((walls[1]-walls[0])/2)
    time = Polynomial([1., 0., -1.])**3
    radial = Polynomial([1., 0., -1.])
    physical, ghost, compensation = [], [], []
    for j in range(9):
        values = np.zeros((len(r), 7))
        derivative = np.zeros_like(values)
        if j < 7:
            profile = (radial if j not in (1, 3, 4) else Polynomial([.7, .2]))
            values[:, j] = profile(x)
            derivative[:, j] = profile.deriv()(x)/(walls[1]-walls[0])*2
        else:
            sign = -1 if j == 7 else 1
            values[:, [0, 5]] = (1+sign*x)[:, None]*[-1, 1]
            derivative[:, [0, 5]] = 2*sign/(walls[1]-walls[0])*np.array([-1, 1])
        physical.append(np.array([[values, np.zeros_like(values)],
                                  [derivative, np.zeros_like(values)]]))
        coordinate = Polynomial([.5, .5])
        basis = (coordinate*(1-coordinate)**2, coordinate**2*(coordinate-1))
        field = sum(p*v for p, v in zip(basis, -values[[0, -1], 3]))*(walls[1]-walls[0])/2
        jet = [field.deriv(k)(x)*(2/(walls[1]-walls[0]))**k for k in range(3)]
        compensation.append(np.asarray(pure_gauge(r, beta, "radial", jet)))
    jets = [radial.deriv(k)(x)*(2/(walls[1]-walls[0]))**k for k in range(3)]
    for name in ("lapse", "radial", "polar"):
        ghost.append(np.asarray(pure_gauge(r, beta, name, jets)))
    # The action is evaluated before eliminating any lapse or shift column.
    wall_sign = 2*np.array([-1., 1.])*walls

    def instantaneous(pairs, q, dq, ddq):
        (profile, boost), (derivative, d_boost) = pairs.transpose(1, 2, 0, 3, 4)
        value = profile*q+boost*dq
        velocity = profile*dq+boost*ddq
        hr = derivative*q+d_boost*dq-beta*velocity
        count = len(pairs)
        points = np.tile(r, count)
        fields = [v.reshape(-1, 7) for v in (value, hr, velocity)]
        density = radial_density(points[:, None], *radial_jets(points, z, *fields))
        bulk = np.einsum("r,z,irz->i", w*r**2, wz, density.reshape(count, len(r), len(z)))/(8*NEWTON_G)
        metric = tensor_frame(z, value[:, [0, -1]].reshape(-1, 7))[0]
        raised = ETA @ metric
        measure2 = trace(raised)**2/8-trace(raised @ raised)/4
        wall = -np.einsum("a,z,iaz->i", wall_sign, wz, measure2.reshape(count, 2, len(z)))/(6*NEWTON_G)
        if wall_material is not None:
            mass, gradient, spring = np.asarray(wall_material).T
            trace_value, trace_velocity = (data[:, [0, -1]] @ np.array([-1., 0., 0., 0., 0., 2., 0.])/6
                                           for data in (value, velocity))
            # The harmonic used in tensor_frame is P_2 with integral 2/5 in z.
            wall += (trace_velocity**2 @ (mass*walls**3)
                     -trace_value**2 @ (walls*(6*gradient+spring)))/(10*NEWTON_G)
        return bulk+wall

    def time_coefficients(columns):
        columns = np.asarray(columns)
        i, j = np.triu_indices(len(columns), 1)
        pairs = np.concatenate((columns, columns[i]+columns[j]))
        matrices = []
        for q, dq, ddq in ((1., 0., 0.), (0., 1., 0.), (0., 0., 1.), (1., 0., 1.)):
            values = np.concatenate([instantaneous(chunk, q, dq, ddq) for chunk in np.array_split(pairs, 8)])
            diagonal, mixed = values[:len(columns)], values[len(columns):]
            matrix = 2*np.diag(diagonal)
            matrix[i, j] = matrix[j, i] = mixed-diagonal[i]-diagonal[j]
            matrices.append(matrix)
        a, b, c, ac = matrices
        # Odd cross moments vanish. The q*ddq moment equals minus the
        # dq*dq moment by integration by parts at the compact ends.
        return np.array([a, b-(ac-a-c), c])

    position = time_coefficients(physical+ghost)
    metric = time_coefficients([p+c for p, c in zip(physical, compensation)]+ghost)
    audit = []
    for count in steps:
        h = DURATION/count
        weights = []
        for k in range(3):
            derivative = time.deriv(k)
            integral = (derivative*derivative).integ()
            weights.append((2/h)**(2*k-1)*(integral(1)-integral(-1)))
        first, second = [np.einsum("k,kij->ij", weights, item) for item in (position, metric)]
        scale = np.linalg.norm(first)
        errors = np.array([np.linalg.norm(first-second), np.linalg.norm(first[-3:])])/scale
        assert np.max(errors) < 2e-10
        wall_coupling = np.linalg.norm(first[-5:-3, :7])/scale
        assert wall_coupling > 1e-3
        audit.append((errors, wall_coupling))
    return audit


def bordered_unswitched_system(r, w, beta, theta, section, rates, traces, epsilon, companion,
                              blocks=unswitched_blocks, *, steps=24, outgoing_speed=1.):
    """Retain the two dynamical wall sizes and the proper ADM multiplier blocks."""
    order = 2
    walls = r[[0, -1]]
    core = dirichlet_core(r, w, "position" if section == "outgoing" else section)
    cov, mean, wall, coupling = blocks(walls, beta, theta, steps, core, rates, traces, epsilon, companion)
    q_inverse, w_inverse = np.linalg.inv(cov), np.linalg.inv(wall)
    bare = block_diag(q_inverse, w_inverse)
    linked = bare+np.block([[np.zeros_like(q_inverse), np.diag(coupling)],
                            [np.diag(coupling), np.zeros_like(w_inverse)]])
    src = np.r_[q_inverse @ mean, np.zeros(len(w_inverse))]
    slope = beta if theta == 0. else -1j*beta
    gauge = embedding_gauge_matrix(CENTER, order+1, steps+1, beta, section,
                                   radial_count=len(r), continued_slope=slope, bubble_power=2,
                                   time_factor=np.exp(1j*theta) if theta else 1., outgoing_speed=outgoing_speed)
    dim, m = len(bare), len(gauge)
    lapse = DURATION/steps*np.exp(-1j*theta)
    auxiliary = proper_link_hessian(r, w, beta, slope, steps, order, m, lapse)
    load = np.zeros((m, dim))
    if section in ("metric", "outgoing"):
        # The h_rr coordinate chart sees the physical conformal extension
        # at every interior node. The fixed corner rows remain in the chart.
        active = np.ones(steps+1, bool)
        active[[0, -1]] = False
        rows = 4*order*(steps+1)+np.flatnonzero(np.tile(active, 2))
        indices = np.arange(len(w_inverse))
        scale = -np.sqrt(12)/(2*walls*np.sqrt(ADM_FACTOR/NEWTON_G))
        load[rows, len(q_inverse)+indices] = np.repeat(scale, steps-1)
    constraint = np.block([[load, gauge, np.zeros((m, m))],
                           [np.zeros((m, dim+m)), np.eye(m)]])
    src = np.r_[src, np.zeros(4*m)]
    log_ghost, phase_ghost = complex_logparts(gauge)
    return bare, linked, src, auxiliary, constraint, (log_ghost, phase_ghost), (cov, mean, wall, coupling)


def bordered_history_matrix(history, auxiliary, constraint):
    """Phase-space kernel with the very same canonical and gauge multipliers."""
    multipliers = len(constraint)
    return np.block([[block_diag(history, auxiliary), -1j*constraint.T],
                     [-1j*constraint, np.zeros((multipliers, multipliers))]])


def bordered_unswitched(r, w, beta, theta, section, rates, traces, epsilon, companion,
                        blocks=unswitched_blocks, *, steps=24, outgoing_speed=1.):
    """Integrate the phase-space kernel and compare with the reduced Gaussian."""
    bare, linked, src, auxiliary, constraint, ghost, reduced = bordered_unswitched_system(
        r, w, beta, theta, section, rates, traces, epsilon, companion, blocks,
        steps=steps, outgoing_speed=outgoing_speed)
    log_ghost, phase_ghost = ghost

    def integrate(matrix):
        bordered = bordered_history_matrix(matrix, auxiliary, constraint)
        log, phase = complex_logparts(bordered)
        weighted_phase = np.angle(np.exp(1j*(phase-2*phase_ghost)))
        return log-2*log_ghost+1j*weighted_phase, src @ np.linalg.solve(bordered, src)

    coupled, response = integrate(linked)
    disconnected, reference = integrate(bare)
    expected, expected_response, _ = ratio_from_blocks(*reduced)
    error = coupled-disconnected-expected
    defect = max(abs(error.real), abs(np.angle(np.exp(1j*error.imag))), abs(response-reference-expected_response))
    assert defect < 2e-9
    return coupled, response, defect


def check():
    r, w = radial_rule(CENTER, 48)
    walls = r[[0, -1]]
    rates = stable_spectrum(walls, False, 1024)[0]
    fields, norm = wall_spectral_data(walls, rates, False)
    traces = fields/np.sqrt(norm)
    radial_energy = spectral_energy(walls)[0]
    vacuum = vacuum_mass_subtractions(walls, radial_energy)
    corners = [corner_measure_check(walls, theta) for theta in (0., np.pi/2)]
    audit = {beta: bare_york_link_audit(r, w, beta, (8, 16)) for beta in (.25, -.4)}
    responses, bordered = {}, {}
    for section in SECTIONS:
        core = dirichlet_core(r, w, section)
        for theta in (0., np.pi/2):
            replay_existing_benchmarks(walls, theta, core, rates, traces)
            euclidean = theta != 0.
            mass, stiffness, state, _ = core
            old, gap, _ = propagate(state, np.linalg.inv(mass), stiffness, DURATION, euclidean)
            assert gap > .8
            zero_point = np.exp(-(1. if euclidean else 1j)*DURATION*radial_energy)
            normalization = old*zero_point*free_wall_kernel(walls, theta)
            for beta in (.25, -.4):
                links = np.array([ratio_from_blocks(*unswitched_blocks(walls, beta, theta, steps, core,
                                                                      rates, traces, 0.))
                                  for steps in (24, 48, 96, 192)])
                assert np.all(abs(np.diff(links[:, 0]))[1:] < .35*abs(np.diff(links[:, 0]))[:-1])
                limit = (4*links[-1, :2]-links[-2, :2])/3
                horizon = (walls[1]-walls[0])/np.pi
                bands = np.array([ratio_from_blocks(*unswitched_blocks(walls, beta, theta, 96, core,
                                                                      rates, traces, (horizon/count)**2))
                                  for count in (16, 32, 64, 128)])
                errors = abs(bands[:, 0]-links[-2, 0])
                assert errors[-1] < errors[0]/40
                massive = np.array([ratio_from_blocks(*unswitched_blocks(walls, beta, theta, 96, core,
                                                                        rates, traces, 0., regulator))
                                    for regulator in (16., 32., 64., 128., 256.)])
                errors = abs(massive[:, 0]-links[-2, 0])
                assert errors[-1] < 2e-6 and errors[-1] < errors[0]/50
                relative = np.exp((limit[1]-limit[0])/2)
                # Use the same local regulator masses in the vacuum factor
                # and the wall response at each finite cutoff.
                unit = 1. if euclidean else 1j
                normalized_massive = old*free_wall_kernel(walls, theta)*np.exp(
                    -unit*DURATION*vacuum[1][:-1]+(massive[1:, 1]-massive[1:, 0])/2)
                absolute = normalization*relative
                assert abs(normalized_massive[-1]-absolute) < abs(normalized_massive[0]-absolute)/12
                responses[beta, section, theta] = (absolute, relative, links, bands, massive,
                                                   abs(normalized_massive[-1]-absolute))
            bordered[section, theta] = bordered_unswitched(r, w, -.4, theta, section, rates, traces, 0., 256.)
        for beta in (.25, -.4):
            rotation = [ratio_from_blocks(*unswitched_blocks(walls, beta, theta, 48, core, rates, traces, 0.))
                        for theta in np.linspace(0., np.pi/2, 17)]
            assert min(row[2] for row in rotation) > .98
            assert max(abs(row[0].imag) for row in rotation) < .015
    for beta in (.25, -.4):
        for theta in (0., np.pi/2):
            pos, met = [responses[beta, section, theta] for section in SECTIONS]
            np.testing.assert_allclose(pos[0], met[0], atol=3e-10, rtol=0)
            np.testing.assert_allclose(pos[2], met[2], atol=3e-10, rtol=0)
    for theta in (0., np.pi/2):
        pos, met = [bordered[section, theta] for section in SECTIONS]
        np.testing.assert_allclose([pos[0].real, np.exp(1j*pos[0].imag), pos[1]],
                                   [met[0].real, np.exp(1j*met[0].imag), met[1]], atol=2e-9, rtol=0)
    return audit, radial_energy, vacuum, responses, bordered, corners


if __name__ == "__main__":
    audit, reference, vacuum, responses, bordered, corners = check()
    print("Bare link gauge and Ward errors and wall mixing:", audit)
    print("Reference radial vacuum energy:", reference)
    print("Mass cutoffs, renormalized energies, bulk power, bulk log and wall log subtractions:", vacuum)
    print("Fixed-size corner measure errors:", corners)
    for key, (amplitude, ratio, links, bands, massive, error) in responses.items():
        print(key, f"packet kernel={amplitude:.12g} relative={ratio:.12g}")
        print("  last link gap, Gaussian and massive determinant errors:",
              links[-1, 2].real, abs(bands[-1, 0]-links[-2, 0]), abs(massive[-1, 0]-links[-2, 0]))
        print("  consistently mass-regulated packet kernel error:", error)
    print("Bordered determinant, response and relative defect:", bordered)
