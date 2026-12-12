"""Reduced symplectic flux and finite Gaussian transfer on tilted collar caps."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag, expm, lu_factor

from tilted_collar_angular_domain import (
    CAP_TIMES, HALF_WIDTH, master_solution, spatial_ghost_for_section,
    stable_frequencies, unstable_frequency,
)


# For Y=P_2 the angular integral divided by 32 pi is 1/40.
ADM_FACTOR = 1 / 40
NEWTON_G = 1e-6
SECTIONS = ("position", "metric")


def mode_profiles(radius, omega, odd, section):
    """Return TT profiles and the displacement data for a wall gauge section."""
    walls = radius[[0, -1]]
    radial, mixed, shear = master_solution(walls, omega, odd)(radius)
    if odd:
        phi = radius**2 * mixed
        derivative = 2 * radius * shear - phi / radius
        return (radial, mixed, shear), phi, derivative, np.zeros(2), np.zeros(2)

    phi = radius**3 * radial
    derivative = 6 * radius**2 * mixed
    chi = radius * radial / 4
    angular = -radial / 2
    angular_derivative = (3 * radial - 6 * mixed) / (2 * radius)
    if section is None:
        return (radial, mixed, shear), phi, derivative, np.zeros(2), chi[[0, -1]]

    target = chi if section == "position" else -radial
    ghost, slopes = spatial_ghost_for_section(radius, 2, omega, target[[0, -1]], section)
    v, w = ghost.T
    dv, dw = slopes.T
    fixed_rr = radial + 2 * dv
    fixed_chi = chi - v
    fixed_angular = angular + (2 * v - 6 * w) / radius
    fixed_angular_derivative = angular_derivative + (2 * dv - 6 * dw) / radius - (2 * v - 6 * w) / radius**2
    fixed_mixed = mixed + dw + (v - w) / radius
    fixed_shear = shear + 2 * w / radius
    master = radius * ((fixed_rr + 2 * fixed_angular - radius * fixed_angular_derivative) / 6
                       - fixed_mixed + fixed_shear)
    np.testing.assert_allclose(master, -omega**2 * phi / 12, rtol=2e-9, atol=2e-11)
    fixed = fixed_chi if section == "position" else fixed_rr
    np.testing.assert_allclose(fixed[[0, -1]], 0., rtol=0, atol=1e-11)
    return (radial, mixed, shear), -12 * master / omega**2, derivative, v[[0, -1]], fixed_chi[[0, -1]]


def real_columns(columns, complex_mode):
    """Use a real basis even for the conjugate-frequency pair."""
    return np.stack((columns.real, columns.imag), axis=-1) if complex_mode else columns.real[..., None]


def sector_metric(radius, weights, frequencies, odd, section):
    metric, wall_displacement, master, evolution = [], [], [], []
    for omega in frequencies:
        tt, phi, _, wall_ghost, wall_chi = mode_profiles(radius, omega, odd, section)
        pair = bool(omega.imag)
        metric.append(real_columns(np.stack(tt, axis=1), pair))
        wall_displacement.append(real_columns(wall_ghost + wall_chi, pair))
        scale = np.sqrt(3.) * omega if odd else omega**2 / np.sqrt(12.)
        master.append(real_columns(scale * phi, pair))
        lam = omega**2
        evolution.append([[lam.real, lam.imag], [-lam.imag, lam.real]] if pair else [[lam.real]])

    radial, mixed, shear = np.moveaxis(np.concatenate(metric, axis=2), 1, 0)
    oriented_area = np.array([-1., 1.]) * radius[[0, -1]]**2
    wall = np.concatenate(wall_displacement, axis=1)
    boundary = 2 * wall.T @ (oriented_area[:, None] * radial[[0, -1]])
    bulk = sum(column.T @ ((factor * weights * radius**2)[:, None] * column)
               for factor, column in ((1.5, radial), (12., mixed), (12., shear)))
    np.testing.assert_allclose(boundary, boundary.T, rtol=0, atol=1e-12)
    direct = ADM_FACTOR * (bulk + boundary)

    fields = np.concatenate(master, axis=1)
    measure = weights.copy()
    if not odd:
        measure[[0, -1]] += np.array([-radius[0], radius[-1]])
    weak = ADM_FACTOR * fields.T @ (measure[:, None] * fields)
    np.testing.assert_allclose(direct, weak, rtol=2e-9, atol=1e-12)
    d = block_diag(*evolution)
    np.testing.assert_allclose(d.T @ direct, direct @ d, rtol=2e-9, atol=8e-11)
    return direct / NEWTON_G, d, wall


def cap_current(radius, weights, center, slope, offset, frequencies, odd, section):
    """Integral of the conserved bulk current plus the two charged wall traces."""
    time = offset + slope * (radius - center)
    field, temporal, radial = [], [], []

    def basis(profile, omega, differentiate=False):
        def terms(frequency):
            cosine, sine = np.cos(frequency * time), np.sin(frequency * time)
            return (-frequency * sine, cosine) if differentiate else (cosine, sine / frequency)

        amplitudes = terms(omega)
        if not omega.imag:
            return tuple((profile * a)[:, None] for a in amplitudes)
        conjugate_amplitudes = terms(omega.conjugate())
        components = []
        for a, b in zip(amplitudes, conjugate_amplitudes):
            first, second = profile * a, profile.conj() * b
            components.append(np.stack(((first + second) / 2, (first - second) / (2j)), axis=1))
        return components

    for omega in frequencies:
        _, phi, derivative, _, _ = mode_profiles(radius, omega, odd, section)
        scale = np.sqrt(3.) * omega if odd else omega**2 / np.sqrt(12.)
        field.append(basis(phi * scale, omega))
        temporal.append(basis(phi * scale, omega, differentiate=True))
        radial.append(basis(derivative * scale, omega))

    f, ft, fr = (np.hstack([*values, *velocities])
                 for values, velocities in (zip(*rows) for rows in (field, temporal, radial)))
    flux = f.T @ (weights[:, None] * (ft + slope * fr))
    if not odd:
        flux += f[[0, -1]].T @ (np.array([-radius[0], radius[-1]])[:, None] * ft[[0, -1]])
    return (ADM_FACTOR / NEWTON_G) * (flux - flux.T)


def canonical_matrix(mass):
    zero = np.zeros_like(mass)
    return np.block([[zero, mass], [-mass, zero]])


def whitened_spectrum(matrix, lower):
    """Spectrum of a symmetric pencil with positive weight lower @ lower.T."""
    # Avoid the generalized SciPy LAPACK path that crashed on Linux runners.
    scaled = np.linalg.solve(lower, np.linalg.solve(lower, matrix).T).T
    return np.linalg.eigvalsh((scaled + scaled.T) / 2)


def positive_logdet(matrix):
    """Follow each Gaussian eigenphase from a positive real part."""
    real, imaginary = (matrix.real + matrix.real.T) / 2, (matrix.imag + matrix.imag.T) / 2
    lower = np.linalg.cholesky(real)
    spectrum = whitened_spectrum(imaginary, lower)
    # Taking log(det) directly would wrap the accumulated phase modulo 2*pi.
    return 2 * np.log(np.diag(lower)).sum() + np.log(1 + 1j * spectrum).sum()


def overlap(initial, final):
    a0, b0, c0 = initial
    a, b, c = final
    kernel = a0.conj() + a
    linear = b0.conj() + b
    return np.exp(c0.conjugate() + c + len(b) * np.log(2 * np.pi) / 2
                  - positive_logdet(kernel) / 2 + linear @ np.linalg.solve(kernel, linear) / 2)


def endpoint_norm(initial, frame, mass):
    """Check the same wavefunction in the unbalanced mode coordinates."""
    inverse = np.linalg.inv(frame)
    width, linear, constant = initial
    pulled = (inverse.T @ width @ inverse, inverse.T @ linear, constant)
    log_measure = np.linalg.slogdet(mass)[1] / 2
    normalized = np.exp(log_measure) * overlap(pulled, pulled)
    np.testing.assert_allclose(normalized, 1., rtol=0, atol=2e-12)
    return log_measure


def packet(stiffness):
    """Fix the same unstable pair packet and normalize the appended stable oscillators."""
    n = len(stiffness)
    width = np.diag(np.sqrt(np.abs(np.diag(stiffness))))
    width[:2, :2] = [[1.45, .18], [.18, 1.10]]
    center, momentum = np.zeros(n), np.zeros(n)
    center[:2], momentum[:2] = [.08, -.06], [-.12, .09]
    linear = width @ center + 1j * momentum
    log_norm = np.linalg.slogdet(width)[1] / 4 - n * np.log(np.pi) / 4 - center @ width @ center / 2
    initial = width, linear, log_norm
    np.testing.assert_allclose(overlap(initial, initial), 1., rtol=0, atol=2e-14)
    return initial


def canonical_frame(mass):
    eigenvalues, axes = np.linalg.eigh(mass[:2, :2])
    assert eigenvalues[0] < 0 < eigenvalues[1]
    pivots = axes[np.argmax(np.abs(axes), axis=0), np.arange(2)]
    unstable = axes * np.sign(pivots) / np.sqrt(np.abs(eigenvalues))
    stable = np.diag(1 / np.sqrt(np.diag(mass)[2:]))
    return block_diag(unstable, stable)


def propagate(initial, inverse_mass, stiffness, time, euclidean):
    """Exact Gaussian transfer with the determinant branch followed from t=0."""
    a, b, c = initial
    n = len(b)
    zero = np.zeros_like(stiffness)
    generator = np.block([[zero, inverse_mass], [-stiffness, zero]])
    step = -1j * time if euclidean else time
    determinants, minimum = [], np.inf
    for parameter in np.linspace(0., step, 97):
        transfer = expm(parameter * generator)
        x, y, z, w = (transfer[:n, :n], transfer[:n, n:], transfer[n:, :n], transfer[n:, n:])
        q, p = x + 1j * y @ a, z + 1j * w @ a
        lu, pivots = lu_factor(q)
        diagonal = lu.diagonal()
        phase = np.angle(diagonal).sum() + np.pi * np.count_nonzero(pivots != np.arange(n))
        determinants.append((np.angle(np.exp(1j * phase)), np.log(np.abs(diagonal)).sum()))
        evolved_width = -1j * np.linalg.solve(q.T, p.T).T
        minimum = min(minimum, np.linalg.eigvalsh((evolved_width.real + evolved_width.real.T) / 2)[0])
    assert minimum > 0
    phase, logabs = np.array(determinants).T
    logdet = logabs[-1] + 1j * np.unwrap(phase)[-1]
    evolved_linear = np.linalg.solve(q.T, b)
    evolved_normal = c - logdet / 2 + 1j * b @ np.linalg.solve(q, y @ b) / 2
    # The homogeneous Gaussian endpoint equations p_-=i A q_-, p_+=-i A* q_+.
    match = p + 1j * a.conj() @ q
    norms = np.linalg.norm(match, axis=0)
    null_gap = np.linalg.svd(match / norms, compute_uv=False)[-1]
    assert null_gap > 1e-8
    return overlap(initial, (evolved_width, evolved_linear, evolved_normal)), null_gap, minimum


def riccati_overlap(initial, inverse_mass, stiffness, time, euclidean):
    """Independent Schrödinger-equation check of the full normalized overlap."""
    a0, b0, c0 = initial
    n = len(b0)
    unit = 1. if euclidean else 1j

    def unpack(data):
        return data[:n*n].reshape(n, n), data[n*n:-1], data[-1]

    def derivative(_, data):
        a, b, _ = unpack(data)
        da = stiffness - a @ inverse_mass @ a
        db = -a @ inverse_mass @ b
        dc = (b @ inverse_mass @ b - np.trace(inverse_mass @ a)) / 2
        return unit * np.r_[da.ravel(), db, dc]

    initial_data = np.r_[a0.ravel(), b0, c0].astype(complex)
    result = solve_ivp(derivative, (0., time), initial_data, rtol=4e-11, atol=2e-12)
    assert result.success
    return overlap(initial, unpack(result.y[:, -1]))


def check(center=1.4, count=2, quadrature=40):
    x, w = leggauss(quadrature)
    radius = center + HALF_WIDTH * np.r_[-1., x, 1.]
    weights = HALF_WIDTH * np.r_[0., w, 0.]
    walls = radius[[0, -1]]
    frequencies = ([unstable_frequency(walls), *stable_frequencies(walls, False, count)],
                   stable_frequencies(walls, True, count))
    results, measures, bends = [], [], []
    flux_error = solver_error = 0.
    for section in (None, *SECTIONS):
        even, odd = [sector_metric(radius, weights, waves, is_odd, section)
                     for is_odd, waves in enumerate(frequencies)]
        mass = block_diag(even[0], odd[0])
        evolution = block_diag(even[1], odd[1])
        assert np.linalg.norm(even[2][:, :2]) > 1e-4
        if section is None:
            frame = canonical_frame(mass)
            stiffness = frame.T @ mass @ evolution @ frame
            initial = packet((stiffness + stiffness.T) / 2)
        for slope in (.25, -.4, -.25j, .4j):
            for is_odd, (waves, sector) in enumerate(zip(frequencies, (even, odd))):
                expected = canonical_matrix(sector[0])
                for offset in CAP_TIMES:
                    clock = -1j * offset if np.iscomplexobj(slope) else offset
                    computed = cap_current(radius, weights, center, slope, clock, waves, is_odd, section)
                    relative = np.linalg.norm(computed - expected) / np.linalg.norm(expected)
                    assert relative < 1e-7
                    flux_error = max(flux_error, relative)
        m = frame.T @ mass @ frame
        np.testing.assert_allclose(m @ m, np.eye(len(m)), rtol=0, atol=2e-10)
        measures.append(endpoint_norm(initial, frame, mass))
        unstable_bend = np.zeros((2, len(m)))
        unstable_bend[:, :2] = even[2][:, :2]
        projection = unstable_bend @ frame
        variance = np.diag(projection @ np.linalg.solve(initial[0], projection.T)) / 2
        assert 0 < min(variance) <= max(variance) < HALF_WIDTH**2 / 100
        bends.append(variance)
        stiffness = frame.T @ mass @ evolution @ frame
        stiffness = (stiffness + stiffness.T) / 2
        time = CAP_TIMES[1] - CAP_TIMES[0]
        entries = []
        for euclidean in (False, True):
            inverse_mass = np.linalg.inv(m)
            amplitude, null_gap, width = propagate(initial, inverse_mass, stiffness, time, euclidean)
            independent = riccati_overlap(initial, inverse_mass, stiffness, time, euclidean)
            relative = abs(amplitude / independent - 1)
            assert relative < 2e-8
            solver_error = max(solver_error, relative)
            entries.append((amplitude, null_gap, width))
        results.append(entries)
    agreement = np.max(np.abs(np.array(results[1:]) / np.array(results[0]) - 1))
    assert agreement < 2e-8
    np.testing.assert_allclose(measures[1:], measures[0], rtol=0, atol=2e-12)
    np.testing.assert_allclose(bends[1:], [bends[0], bends[0]], rtol=2e-12, atol=2e-12)
    zero_point = np.sum(np.r_[frequencies[0][1:], frequencies[1]]) / 2
    unstable_packet = packet(stiffness[:2, :2])
    np.testing.assert_allclose(initial[0][:2, :2], unstable_packet[0], rtol=0, atol=1e-14)
    reduced = []
    for euclidean, (amplitude, _, _) in enumerate(results[0]):
        factor = np.exp((1 if euclidean else 1j) * time * zero_point)
        isolated, _, _ = propagate(unstable_packet, np.linalg.inv(m)[:2, :2],
                                    stiffness[:2, :2], time, euclidean)
        np.testing.assert_allclose(amplitude * factor, isolated, rtol=2e-9, atol=0)
        reduced.append(amplitude * factor)
    return results[0], (flux_error, agreement, solver_error), bends[0], reduced


def check_refinement():
    cases = {}
    for center in (1.4, 3.):
        baseline = check(center, count=2, quadrature=40)
        refined = check(center, count=3, quadrature=64)
        np.testing.assert_allclose(baseline[-1], refined[-1], rtol=2e-9, atol=0)
        cases[center] = (baseline, refined)
    return cases


if __name__ == "__main__":
    for mid, cases in check_refinement().items():
        for modes, (amplitudes, errors, variances, reduced) in zip((2, 3), cases):
            print(f"R={mid:g} stable modes per parity={modes}")
            print("  flux, gauge, solver errors:", *(f"{error:.3e}" for error in errors))
            print("  unstable bend variances:", *(f"{variance:.6g}" for variance in variances))
            for label, (amplitude, gap, width), unstable in zip(("Lorentzian", "Euclidean"), amplitudes, reduced):
                print(f"  {label}: amplitude={amplitude:.10g}, endpoint gap={gap:.6g}, min width={width:.6g}")
                print(f"    stripped stable vacuum factor: {unstable:.10g}")
