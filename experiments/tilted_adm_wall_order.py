"""Wall embedding Ward checks and causal ordering for the charged quadrupole."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag, expm, svdvals
from scipy.special import spherical_jn, spherical_yn

from tilted_adm_charged_links import (
    SOURCE_STRENGTH, exact_link_flow, modal_boundary_data, proper_link_hessian, radial_surface_momentum,
    source_autocorrelation, track_link_determinants, wall_momentum, wall_stress_rows,
)
from tilted_adm_contour import complex_logparts
from tilted_adm_endpoints import integrate_links, phase_form, phase_space_links, wall_traces
from tilted_adm_grid import DURATION, embedding_gauge_matrix, radial_rule
from tilted_adm_hessian import (
    NEWTON_G, action_form, integrate_strip, mode_history, pure_gauge, tensor_frame,
)
from tilted_collar_angular_domain import HALF_WIDTH, unstable_frequency
from tilted_collar_cutoff import spectral_energy, stable_spectrum
from tilted_collar_packet import (
    ADM_FACTOR, SECTIONS, canonical_frame, mode_profiles, overlap, packet, propagate, real_columns, sector_metric,
)


CENTER = 1.4
SUPPORT = (.115, .235)
PULSE_WIDTH = SUPPORT[1]-SUPPORT[0]


def compensated_wall_jets(walls, beta):
    """Compare metric Lie derivatives with independent wall displacement variations."""
    z, _ = leggauss(10)
    k0 = np.diag([0., 1., 1.])/walls[:, None, None, None]
    harmonic = (3*z*z-1)/2
    derivative = -3*z*np.sqrt(1-z*z)
    second = 3*(1-2*z*z)
    width = walls[1]-walls[0]
    q, dt, ddt = .42, -.73, 1.1
    errors = []
    for face in range(2):
        value = np.eye(2)[face]
        dr = np.full(2, (-1, 1)[face]/width)
        for kind in ("lapse", "radial"):
            base, slope = pure_gauge(walls, beta, kind, (value, dr, np.zeros(2)))
            h = base[0]*q+base[1]*dt
            ht = base[0]*dt+base[1]*ddt
            hr = slope[0]*q+slope[1]*dt-beta*ht
            pulled = np.zeros((2, len(z), 3, 3))
            dk = np.zeros_like(pulled)
            y = value[:, None]*harmonic
            angular = value[:, None]*derivative/walls[:, None]
            if kind == "lapse":
                # The wall vector is -value*q*Y partial_t. K has no time leg.
                pulled[..., 0, 0] = 2*dt*y
                pulled[..., 0, 1] = pulled[..., 1, 0] = q*angular
            else:
                # Normal graph variation with displacement value*q*Y.
                pulled = 2*q*y[..., None, None]*k0
                dk[..., 0, 0] = -ddt*y
                dk[..., 0, 1] = dk[..., 1, 0] = -dt*angular
                radial = value[:, None]/walls[:, None]**2
                dk[..., 1, 1] = q*radial*(harmonic-second)
                dk[..., 2, 2] = q*radial*(harmonic-z*derivative/np.sqrt(1-z*z))
            induced = tensor_frame(z, h)[0]
            actual = wall_momentum(walls, z, (h, hr, ht), False)
            geometrical = radial_surface_momentum(pulled, k0, dk)*np.array([-1., 1.])[:, None, None, None]
            np.testing.assert_allclose(induced, pulled, atol=1e-12, rtol=0)
            error = np.linalg.norm(actual-geometrical)/np.linalg.norm(geometrical)
            assert error < 2e-12
            errors.append(error)
    return max(errors)


def embedded_link_charge(r, weights, beta, cycles, steps, section):
    """Vary two wall clock histories in the bare action at fixed geometric data."""
    z, wz = leggauss(8)
    nodes, wt = leggauss(10)
    walls = r[[0, -1]]
    # Each wall has its own time map. Their compact variations fix the caps
    # and joints. The lapse Jacobian is retained at each radial quadrature point.
    affine = (r-walls[0])/(walls[1]-walls[0])
    lifts = np.stack((1-affine, affine))
    lift_gradient = np.array([-1., 1.])/(walls[1]-walls[0])
    freq = stable_spectrum(walls, False, 1)[0][0]
    profile, radial = mode_history(r, freq, False, section, 0.)
    probe_tensor = np.array([.3, 0., .47, 0., 0., 0., .18])
    step = DURATION/steps
    bulk = np.zeros(2)
    stress = np.zeros(2)
    omitted = np.zeros(2)
    for index in range(steps):
        for node, time_weight in zip(nodes, wt):
            y = (index+(node+1)/2)*step
            fraction = y/DURATION
            amplitudes = np.asarray(cycles)*fraction**2*(1-fraction)**2
            rates = np.asarray(cycles)*2*fraction*(1-fraction)*(1-2*fraction)/DURATION
            t = y+beta*(r-CENTER)+amplitudes @ lifts
            jacobian = 1+rates @ lifts
            assert np.min(jacobian) > 0 and abs(beta+amplitudes @ lift_gradient) < 1.
            q, p = np.cos(freq*t)[:, None], -freq*np.sin(freq*t)[:, None]
            jets = np.array([profile[0]*q+profile[1]*p, radial[0]*q+radial[1]*p,
                             profile[0]*p-freq**2*profile[1]*q])
            for face in range(2):
                clock = t-beta*(walls[face]-CENTER)
                u = (2*clock-sum(SUPPORT))/PULSE_WIDTH
                base = np.maximum(1-u*u, 0.)
                pulse = base**5
                d_pulse = (-20/PULSE_WIDTH)*u*base**4
                radial_lift = lifts[face]
                probe = np.array([radial_lift*pulse, lift_gradient[face]*pulse, radial_lift*d_pulse])[
                    ..., None]*probe_tensor
                plus = integrate_strip(r, weights*jacobian, z, wz, *(jets+probe))
                minus = integrate_strip(r, weights*jacobian, z, wz, *(jets-probe))
                bulk[face] += (plus-minus)*step*time_weight/4
                momentum = wall_momentum(walls, z, jets[:, [0, -1]], False)
                metric = tensor_frame(z, probe[0, [0, -1]])[0]
                power = np.einsum("z,zab,zab", wz, momentum[face], metric[face])
                density = power*np.pi*walls[face]**2*step*time_weight
                stress[face] += density*jacobian[[0, -1]][face]
                omitted[face] += density
    error = np.linalg.norm(bulk-stress)/np.linalg.norm(stress)
    assert error < 6e-8
    return stress, omitted, error


def master_resolvent(walls, s, odd):
    """Cross-wall resolvent for a retarded boundary impulse in the weak pencil."""
    r = np.asarray(walls)
    z = s*r
    w_plus, w_minus = 1-3/z+3/z**2, 1+3/z+3/z**2
    factor = np.exp(s*np.stack((r-r[1], r[0]-r), axis=1))
    values = np.stack((w_plus, w_minus), axis=-1)*factor
    radial = s*np.stack((w_plus+3/z**2-6/z**3, -w_minus-3/z**2-6/z**3), axis=-1)*factor
    robin = 1/r if odd else 3/r+s**2*r
    boundary = np.array([-1., 1.])[:, None]*(radial+robin[:, None]*values)
    result = values @ np.linalg.inv(boundary)
    np.testing.assert_allclose(result[0, 1], result[1, 0], rtol=5e-12, atol=0)
    return result[0, 1]


def wall_spectral_data(walls, omega, odd):
    """Use the Bessel norm primitive and the signed even wall norm."""
    omega = np.atleast_1d(omega)
    r = np.asarray(walls)[:, None]
    z = r*omega
    inner_row = np.array([
        z[0]*fn(2, z[0], True) + (2 if odd else 4-z[0]**2)*fn(2, z[0])
        for fn in (spherical_jn, spherical_yn)
    ])
    coefficients = np.stack((-inner_row[1], inner_row[0]))
    coefficients /= np.linalg.norm(coefficients, axis=0)
    v1, v2, v3 = [spherical_jn(ell, z)*coefficients[0]+spherical_yn(ell, z)*coefficients[1]
                   for ell in (1, 2, 3)]
    values = r*v2
    primitive = r**3*(v2**2-v1*v3)/2
    norm = primitive[1]-primitive[0]
    if not odd:
        norm += r[1]*values[1]**2-r[0]*values[0]**2
    return values, norm


def stable_charge_factors(walls, rates, odd):
    """Independent wall stress formula in normalized master coordinates."""
    phi, norm = wall_spectral_data(walls, rates, odd)
    assert np.min(norm) > 0
    scale = np.sqrt((ADM_FACTOR/NEWTON_G)*norm)
    signs = np.array([-1., 1.])[:, None]
    tangent = np.array([-.5, .7])[:, None]
    if odd:
        q = np.zeros_like(phi)
        p = -np.sqrt(3)*signs*tangent*phi/(10*NEWTON_G*rates*scale)
    else:
        q = -np.sqrt(12)*.3*signs*phi/(40*NEWTON_G*scale)
        p = -np.sqrt(12)*signs*tangent*np.asarray(walls)[:, None]*phi/(20*NEWTON_G*scale)
    return np.stack((q, p), axis=-1)


def spectral_pencil(walls, count):
    """Both real towers, the low odd pole and the even conjugate pair."""
    even, _, _ = stable_spectrum(walls, False, count)
    odd, _, low = stable_spectrum(walls, True, count)
    unstable = unstable_frequency(walls)
    return np.r_[unstable, unstable.conjugate(), even], np.r_[low, odd]


def window_transform(rates, interval):
    """Even Fourier transform of the quartic compact bump in a centered interval."""
    half = (interval[1]-interval[0])/2
    k = half*rates
    envelope = half*768*spherical_jn(4, k)/k**4
    arg = rates*np.mean(interval)
    return envelope*np.sin(arg), envelope*np.cos(arg)


def causal_checks(walls, rates):
    """Compare the boundary Green function and physical charged commutator."""
    radii = np.asarray(walls)
    sign = np.array([-1., 1.])
    tangent = np.array([-.5, .7])
    scale = NEWTON_G/ADM_FACTOR
    a = -.3*sign*np.sqrt(12)/(40*NEWTON_G)
    b = -sign*tangent*radii*np.sqrt(12)/(20*NEWTON_G)
    c = -np.sqrt(3)*sign*tangent/(10*NEWTON_G)
    # Both separations in the first interval are less than the radial light
    # travel time. The last interval includes events after the first arrival.
    intervals = ((.03, .16), (.14, .23), (.26, .34))
    laplace, smeared = [], []
    for odd, wave in enumerate(rates):
        values, norm = wall_spectral_data(walls, wave, odd)
        residue = values[0]*values[1]/norm
        errors = []
        for s in (5., 12., 20.):
            spectral = np.sum(residue/(s*s+wave**2))
            exact = master_resolvent(walls, s, odd)
            errors.append(abs(spectral/exact-1))
        assert max(errors) < 2e-5
        # An exact exponential factor encodes the propagation delay. The
        # scaled prefactors are polynomial and have a nonzero high-s limit.
        s = np.array([128., 256., 512.])
        decay = np.array([master_resolvent(walls, p, odd) for p in s])
        wavefront = decay*np.exp(s*(radii[1]-radii[0]))*s**(1 if odd else 3)
        assert abs(wavefront[-1]/wavefront[-2]-1) < .05
        laplace.append((errors, wavefront))
        terms = []
        for interval in intervals:
            sine, cosine = window_transform(wave, interval)
            if odd:
                terms.append(scale*residue*np.prod(c)*sine/wave)
            else:
                terms.append(scale*residue*((np.prod(a)+wave**2*np.prod(b))*sine/wave
                                             +(b[0]*a[1]-a[0]*b[1])*cosine))
        smeared.append(np.array(terms))
    cutoff = np.array([16, 32, 64, 128, 256])
    sums = np.array([smeared[0][:, :n+2].sum(axis=1)+smeared[1][:, :n+1].sum(axis=1)
                     for n in cutoff])
    assert max(abs(sums[-1, :2])) < 2e-5*abs(sums[-1, -1])
    assert max(abs(sums[-1, :2])) < max(abs(sums[0, :2]))/100
    return laplace, sums


def exponential_moments(rate, width):
    """The first two moments of a decaying or oscillatory link kernel."""
    rate = np.asarray(rate, complex)
    arg = rate*width
    small = abs(arg) < 1e-4
    safe = np.where(small, 1., rate)
    zeroth = -np.expm1(-arg)/safe
    first = (-np.expm1(-arg)-arg*np.exp(-arg))/safe**2
    zeroth[small] = width*(1-arg[small]/2+arg[small]**2/6)
    first[small] = width**2*(.5-arg[small]/3+arg[small]**2/8)
    return zeroth, first


def source_kernel(wave, lo, hi, delay, unit):
    """Exact integration of the wall pulse autocorrelation on one ordered interval."""
    face = np.sign((lo+hi)/2+delay)
    start = min(abs(lo+delay), abs(hi+delay))
    width = hi-lo
    origin = face*start-delay
    sign = np.sign((lo+hi)/2)
    rate = 2*np.pi/PULSE_WIDTH
    rate0 = unit*wave
    amplitude = PULSE_WIDTH-sign*origin
    slope = -sign*face
    first, second = exponential_moments(rate0, width)
    result = (amplitude*first+slope*second)/4
    for direction in (-1., 1.):
        first, second = exponential_moments(rate0-1j*direction*rate*face, width)
        result += np.exp(1j*direction*rate*origin)*(
            (amplitude*first+slope*second)/16+3*sign*direction*first/(16j*rate))
    return result*np.exp(-rate0*start)


def stable_source_terms(walls, rates, beta, euclidean=True):
    """Geometric-time ordered quadratic source exponent, summed after time integration."""
    offset = beta*(walls[0]-walls[1])
    # Different wall clocks sample distinct geometric events. Split at their
    # coincidence and at the cusp of the source autocorrelation.
    segments = sorted({-PULSE_WIDTH, 0., -offset, PULSE_WIDTH})
    unit = 1. if euclidean else 1j
    result = []
    for odd, wave in enumerate(rates):
        stress = stable_charge_factors(walls, wave, odd)
        q, p = np.moveaxis(stress, -1, 0)
        a, b = q-1j*wave*p, q+1j*wave*p
        sums = np.zeros((2, len(wave)), complex)
        for first, second in ((0, 0), (1, 1), (0, 1)):
            delay = offset if first != second else 0.
            limits = segments if delay else (-PULSE_WIDTH, 0., PULSE_WIDTH)
            for lo, hi in zip(limits[:-1], limits[1:]):
                integrals = source_kernel(wave, lo, hi, delay, unit)
                insertion = a[first]*b[second] if (lo+hi)/2+delay > 0 else a[second]*b[first]
                sums[int(first != second)] += insertion*integrals*(2 if first != second else 1)
        result.append((unit*SOURCE_STRENGTH)**2*sums/(4*wave))
    return result


def geometric_source(time, offsets):
    """The two prescribed sources at the physical events on their own walls."""
    u = (np.asarray(time)[..., None] - offsets - SUPPORT[0])/PULSE_WIDTH
    return SOURCE_STRENGTH*np.where((u > 0.) & (u < 1.), np.sin(np.pi*u)**2, 0.)


def driven_packet(initial, mass, stiffness, wall_charge, offsets, euclidean):
    """Independently integrate the ordered forced transfer of the original packet."""
    inverse_mass = np.linalg.inv(mass)
    unit = 1. if euclidean else 1j
    n = len(mass)

    def unpack(data):
        return data[:n*n].reshape(n, n), data[n*n:-1], data[-1]

    def derivative(time, data):
        a, b, _ = unpack(data)
        field, momentum = np.split(geometric_source(time, offsets) @ wall_charge, 2)
        da = stiffness-a @ inverse_mass @ a
        db = -a @ inverse_mass @ b+field+1j*a @ momentum
        dc = (b @ inverse_mass @ b-np.trace(inverse_mass @ a))/2-1j*momentum @ b
        return unit*np.r_[da.ravel(), db, dc]

    start = np.r_[initial[0].ravel(), initial[1], initial[2]].astype(complex)
    result = solve_ivp(derivative, (0., DURATION), start, rtol=5e-11, atol=2e-12, max_step=.002)
    assert result.success
    return overlap(initial, unpack(result.y[:, -1]))


def advance_packet(state, evolution):
    """Exact free propagation over a short chronological sublink."""
    a, b, c = state
    n = len(b)
    x, y = evolution[:n, :n], evolution[:n, n:]
    z, w = evolution[n:, :n], evolution[n:, n:]
    push = x+1j*y @ a
    gradient = z+1j*w @ a
    log, angle = complex_logparts(push)
    return (-1j*np.linalg.solve(push.T, gradient.T).T,
            np.linalg.solve(push.T, b),
            c-(log+1j*angle)/2+1j*b @ np.linalg.solve(push, y @ b)/2)


def write_charge_event(state, field, momentum, weight):
    """Apply one Weyl exponential of the linear Brown--York insertion."""
    a, b, c = state
    field, momentum = weight*field, weight*momentum
    shift = -1j*momentum
    return a, b-a @ shift+field, c+b @ shift-shift @ a @ shift/2+field @ shift/2


def ordered_wall_links(initial, mass, stiffness, wall_charge, offsets, euclidean, order, clocks):
    """Compose wall events on distinct parameter lattices with their lapse Jacobians."""
    z, w = leggauss(order)
    parameter = (z+1)/2
    unit = 1. if euclidean else 1j
    drift = -1j if euclidean else 1.
    zero = np.zeros_like(mass)
    generator = np.block([[zero, np.linalg.inv(mass)], [-stiffness, zero]])
    events = []
    for face, (offset, clock) in enumerate(zip(offsets, clocks)):
        pulled = parameter+clock*parameter*(1-parameter)
        rate = 1+clock*(1-2*parameter)
        assert np.min(rate) > 0.
        times = SUPPORT[0]+offset+PULSE_WIDTH*pulled
        weights = SOURCE_STRENGTH*PULSE_WIDTH/2*w*rate*np.sin(np.pi*pulled)**2
        events.extend(zip(times, weights, np.full(order, face)))
    state = initial
    previous = 0.
    for time, weight, face in sorted(events):
        assert previous <= time <= DURATION
        state = advance_packet(state, expm(drift*(time-previous)*generator))
        state = write_charge_event(state, *np.split(wall_charge[face], 2), unit*weight)
        previous = time
    state = advance_packet(state, expm(drift*(DURATION-previous)*generator))
    return overlap(initial, state)


def dirac_clock_links(r, w, section, beta, mass, stiffness, initial, readout, steps, euclidean,
                     branch, link_log, phase, trace, stable_energy=0.):
    """Keep the two source shifts of wall clock momenta in the bordered ADM action."""
    angle = np.pi/2 if euclidean else 0.
    slope = -1j*beta if euclidean else beta
    time = DURATION/steps*(-1j if euclidean else 1.)
    n = len(mass)
    flow = exact_link_flow(mass, stiffness, time)
    history, source, nodes, count = phase_space_links(mass, stiffness, initial, steps, angle, flow=flow)
    end = nodes[-1].T @ phase @ nodes[-1]-nodes[0].T @ phase @ nodes[0]
    order = 1
    gauge = embedding_gauge_matrix(CENTER, order+1, steps+1, beta, section,
                                   radial_count=len(r), continued_slope=slope, bubble_power=2)
    aux = proper_link_hessian(r, w, beta, slope, steps, order, len(gauge), time)
    wall_load = np.zeros((len(gauge), len(history)), complex)
    first_wall = 4*order*(steps+1)
    if section == "metric":
        wall_load[first_wall:first_wall+2*(steps+1)] = np.einsum("wi,tij->wtj", trace, nodes).reshape(-1, len(history))

    # The wall rows are arranged as two radial rows, two clock rows and
    # four angular rows per time node. Keeping the existing coordinate
    # clocks avoids introducing duplicate endpoint gauge pairs.
    clock = slice(first_wall+2*(steps+1), first_wall+4*(steps+1))
    moment = np.zeros_like(wall_load)
    momentum_source = np.zeros(len(gauge), complex)
    offsets = beta*(r[[0, -1]]-CENTER)
    drive = geometric_source(np.linspace(0., DURATION, steps+1), offsets)
    moment[clock] = -np.einsum("tw,wi,tij->wtj", drive, readout, nodes).reshape(-1, len(history))
    momentum_source[clock] = 1j*time
    derivative = np.zeros((steps+1, steps+1))
    derivative[:-1] = np.diff(np.eye(steps+1), axis=0)
    target = slice(len(gauge)+clock.start, len(gauge)+clock.stop)
    aux[target, clock] = -1j*np.kron(np.eye(2), derivative)
    aux[clock, target] = aux[target, clock].T
    logdet, response, defect, _ = integrate_links(history, source, gauge, wall_load, end, count, branch,
                                                 auxiliary_hessian=aux, moment_load=moment,
                                                 momentum_source=momentum_source)
    subtraction = (1. if euclidean else 1j)*DURATION*stable_energy
    amplitude = np.exp(2*initial[-1].real+(count-steps*n)*np.log(2*np.pi)/2
                       +(response-logdet-steps*link_log)/2+subtraction)
    kinetic = history[count:, count:]
    kernel = history[:count, :count]-history[:count, count:] @ np.linalg.solve(kinetic, history[count:, :count])
    gap = steps**2*svdvals(kernel/np.linalg.norm(kernel, axis=0))[-1]
    assert gap > .24 and np.linalg.norm(trace) > 1e-3
    return amplitude, defect, gap


def check_source_kernel():
    """Check the analytic temporal primitive independently on all branches."""
    nodes, weights = leggauss(60)
    wave = np.array([1.44, 52.35987755983, 128., 430.])
    offset = .0625
    limits = (-PULSE_WIDTH, -offset, 0., PULSE_WIDTH)
    for unit in (1., 1j):
        for lo, hi in zip(limits[:-1], limits[1:]):
            lag = lo+(hi-lo)*(nodes+1)/2
            direct = np.exp(-unit*wave[:, None]*abs(lag+offset)) @ (weights*source_autocorrelation(lag, PULSE_WIDTH))
            direct *= (hi-lo)/2
            np.testing.assert_allclose(source_kernel(wave, lo, hi, offset, unit), direct, atol=3e-14, rtol=2e-10)


def extended_clock_links(waves, unstable_results):
    """Exercise the independent clock momentum rows in the thirteen-mode system."""
    beta, steps = -.4, 16
    r, w = radial_rule(CENTER, 64)
    even, odd = waves[0][2:7].real, waves[1][:6]
    rates = ([waves[0][0], *even], odd)
    references = [sector_metric(r, w, f, parity, None)[:2] for parity, f in enumerate(rates)]
    frames = (canonical_frame(references[0][0]), np.diag(1/np.sqrt(np.diag(references[1][0]))))
    stiffness = block_diag(*[f.T @ m @ d @ f for f, (m, d) in zip(frames, references)])
    initial = packet((stiffness+stiffness.T)/2)
    energy = (even.sum()+odd.sum())/2
    values = {}
    for section in SECTIONS:
        forms = [action_form(r, w, f, parity, section, 0., frame)
                 for parity, (f, frame) in enumerate(zip(rates, frames))]
        m, k, _ = (block_diag(*form) for form in zip(*forms))
        generator = np.block([[np.zeros_like(m), np.linalg.inv(m)], [-k, np.zeros_like(m)]])
        wall = np.concatenate([
            real_columns(mode_profiles(r, omega, False, None)[0][0][[0, -1]], bool(omega.imag))
            for omega in rates[0]
        ], axis=1) @ frames[0]
        wall = np.pad(wall, ((0, 0), (0, 2*len(m)-wall.shape[1])))
        _, readout = modal_boundary_data(r, w, rates, frames, m, 0., section)
        log_config, log_kinetic = track_link_determinants(m, k, initial, steps)
        for i, euclidean in enumerate((False, True)):
            slope = -1j*beta if euclidean else beta
            phase, _ = modal_boundary_data(r, w, rates, frames, m, slope, section)
            trace = np.array([row @ expm(slope*(radius-CENTER)*generator) for row, radius in zip(wall, r[[0, -1]])])
            value, det, gap = dirac_clock_links(r, w, section, beta, m, k, initial, readout, steps, euclidean,
                                                log_config[i], log_kinetic[i], phase, trace, energy)
            stable = sum(t.sum() for t in stable_source_terms(r[[0, -1]], (even, odd), beta, euclidean))
            target = unstable_results[beta, section, euclidean][-1]*np.exp(stable)
            assert abs(value-target) < .003
            values[section, euclidean] = (value, det, gap, abs(value-target))
    for euclidean in (False, True):
        np.testing.assert_allclose(values["position", euclidean][0], values["metric", euclidean][0],
                                   atol=4e-9, rtol=0)
    return values


def check():
    check_source_kernel()
    r, w = radial_rule(CENTER, 42)
    walls = r[[0, -1]]
    slopes = (.25, -.4)
    embeddings = {}
    for beta in slopes:
        jet_error = compensated_wall_jets(walls, beta)
        for section in SECTIONS:
            base, _, base_error = embedded_link_charge(r, w, beta, (0., 0.), 36, section)
            varied, omitted, varied_error = embedded_link_charge(r, w, beta, (.3, -.43), 36, section)
            relative = np.linalg.norm(varied-base)/np.linalg.norm(base)
            no_lapse = np.linalg.norm(omitted-base)/np.linalg.norm(base)
            assert relative < 2e-7 and no_lapse > .03
            embeddings[beta, section] = (jet_error, max(base_error, varied_error), relative, no_lapse, varied)
        np.testing.assert_allclose(embeddings[beta, "position"][-1], embeddings[beta, "metric"][-1],
                                   atol=1e-7, rtol=1e-9)

    waves = spectral_pencil(walls, 4096)
    causal = causal_checks(walls, waves)
    rates = (waves[0][2:].real, waves[1])
    for odd, frequency in enumerate(rates):
        trial = frequency[[0, 1, 5]]
        analytical = stable_charge_factors(walls, trial, odd)
        for section in SECTIONS:
            for i, omega in enumerate(trial):
                mass, _, _ = sector_metric(r, w, [omega], odd, None)
                measured = wall_stress_rows(r, [omega], 0., section, odd)/np.sqrt(mass[0, 0])
                np.testing.assert_allclose(measured, analytical[:, i], atol=3e-8, rtol=2e-10)

    vacuum_energy = spectral_energy(walls)[0]
    omega = waves[0][0]
    raw_reference, frequency_map, _ = sector_metric(r, w, [omega], False, None)
    frame = canonical_frame(raw_reference)
    initial = packet(frame.T @ raw_reference @ frequency_map @ frame)
    results = {}
    for section in SECTIONS:
        raw_mass = sector_metric(r, w, [omega], False, section)[0]
        mass, stiffness, _ = action_form(r, w, [omega], False, section, 0., frame)
        readout = wall_stress_rows(r, [omega], 0., section, False) @ block_diag(frame, frame @ np.linalg.inv(mass))
        branches = {n: track_link_determinants(mass, stiffness, initial, n) for n in (16, 32)}
        for beta in slopes:
            offsets = beta*(walls-CENTER)
            for i, euclidean in enumerate((False, True)):
                exact = driven_packet(initial, mass, stiffness, readout, offsets, euclidean)
                samples = np.array([ordered_wall_links(initial, mass, stiffness, readout, offsets, euclidean,
                                                       n, (.47, -.59)) for n in (16, 32, 64, 128)])
                unwarped = ordered_wall_links(initial, mass, stiffness, readout, offsets, euclidean, 128, (0., 0.))
                event_errors = abs(samples-exact)
                assert event_errors[-1] < 5e-8 and event_errors[-1] < event_errors[0]/30
                assert abs(unwarped-exact) < 5e-8
                slope = -1j*beta if euclidean else beta
                phase, _ = phase_form(r, w, [omega], raw_mass, frame, slope, section)
                trace = wall_traces(r, omega, frame, mass, stiffness, slope)
                dirac = [dirac_clock_links(r, w, section, beta, mass, stiffness, initial, readout, n, euclidean,
                                           branches[n][0][i], branches[n][1][i], phase, trace)
                         for n in branches]
                dirac_errors = [abs(row[0]-exact) for row in dirac]
                assert dirac_errors[1] < .75*dirac_errors[0]
                assert propagate(initial, np.linalg.inv(mass), stiffness, DURATION, euclidean)[1] > .8
                tail = stable_source_terms(walls, rates, beta, euclidean)
                counts = (16, 64, 256, 1024, 2048, 4096)
                series = np.array([sum(v[:, :n+(p == 1)].sum(axis=1) for p, v in enumerate(tail)) for n in counts])
                smooth = sum(v @ np.exp(-(f/rates[0][-1])**2) for v, f in zip(tail, rates))
                extrapolated = 2*series[-1]-series[-2]
                np.testing.assert_allclose(smooth, extrapolated, atol=4e-6, rtol=0)
                assert np.max(abs(series[-1]-series[-2])) < 1.2e-6
                assert abs(series[-1, 1]-series[-2, 1]) < 2e-9
                unit = 1. if euclidean else 1j
                limit = exact*np.exp(extrapolated.sum()-unit*DURATION*vacuum_energy)
                results[beta, section, euclidean] = (
                    limit, max(row[1] for row in dirac), event_errors, dirac_errors, series, exact,
                )
    for beta in slopes:
        for euclidean in (False, True):
            np.testing.assert_allclose(results[beta, "position", euclidean][0],
                                       results[beta, "metric", euclidean][0], atol=4e-10, rtol=0)
    return embeddings, causal, results, extended_clock_links(waves, results)


if __name__ == "__main__":
    embeddings, (resolvent, commutator), results, extended = check()
    for (beta, section), (jet, ward, reparam, omitted, _) in embeddings.items():
        print(f"beta={beta:g} {section}: embedding charge errors {jet:.3g}, {ward:.3g}, {reparam:.3g}")
        print(f"  charge shift when the embedding lapse is removed: {omitted:.5g}")
    print("Boundary resolvent errors and scaled asymptotics:", resolvent)
    print("Charge commutators before and after the wall light-travel time:\n", commutator.real)
    for (beta, section, euclidean), (limit, defect, events, dirac, series, _) in results.items():
        print(f"beta={beta:g} {section} euclidean={euclidean} cutoff amplitude={limit:.12g} "
              f"bordered determinant defect={defect:.3g}")
        print("  ordered event and constrained nodal errors:", events, dirac)
        print("  stable source extrapolation:", 2*series[-1]-series[-2])
    print("Thirteen-mode clock constraint amplitudes, determinant defects, gaps and transfer errors:", extended)
