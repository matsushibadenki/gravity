"""ADM constraint test for wall modes and a canonical tilted-packet contour."""

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from scipy.linalg import lu_factor

from tilted_collar_angular_domain import CAP_TIMES, HALF_WIDTH, unstable_frequency
from tilted_collar_cutoff import spectral_energy
from tilted_collar_packet import (
    ADM_FACTOR, NEWTON_G, SECTIONS, canonical_frame, canonical_matrix, cap_current,
    endpoint_norm, mode_profiles, packet, positive_logdet, propagate, sector_metric,
)
from tilted_wall_high_momentum import (
    corner_ward, de_donder, ghost_lie_trace, metric_profile, orbital_traces, surface_root,
)


def adm_rows(r, wave, field):
    """Linear scalar curvature and momentum constraint from the ADM multipliers."""
    _, b, e, rr, j, s, l = field[0].T
    _, db, de, dr, dj, ds, _ = field[1].T
    _, ddb, dde, ddr, ddj, dds, _ = field[2].T
    trace, dt, ddt = rr + 2 * s, dr + 2 * ds, ddr + 2 * dds
    radial = dr + (2 * (rr - s) - 6 * j) / r
    radial_prime = ddr + (2 * (dr - ds) - 6 * dj) / r - (2 * (rr - s) - 6 * j) / r**2
    tangent = dj + (3 * j + s - 2 * l) / r
    scalar = radial_prime + (2 * radial - 6 * tangent) / r - ddt - 2 * dt / r + 6 * trace / r**2

    kr = wave * rr / 2 + db
    kj = (wave * j + de + (b - e) / r) / 2
    ks = wave * s / 2 + (b - 3 * e) / r
    kl = wave * l / 2 + e / r
    dkr = wave * dr / 2 + ddb
    dkj = (wave * dj + dde + (db - de) / r - (b - e) / r**2) / 2
    dks = wave * ds / 2 + (db - 3 * de) / r - (b - 3 * e) / r**2
    pr, pj, ps, pl = -2 * ks, kj, -kr - ks, kl
    momentum_r = -2 * dks + (2 * (pr - ps) - 6 * pj) / r
    momentum_a = dkj + (3 * pj + ps - 2 * pl) / r
    return np.stack((scalar, momentum_r, momentum_a)), (pr, pj, ps)


def wall_gauge_fields(walls, r, wave, eigenvalue):
    position = metric_profile(walls, r, wave, eigenvalue, 0)
    decay = np.sqrt(wave**2 - eigenvalue)
    v, dv, ddv = orbital_traces(r, walls, decay, 2, ((0, 1), (1, 2)))
    ends = [0, -1]
    boundary = np.vstack((v[ends, 0], v[ends, 2], 2 * dv[ends, 1]))
    orbit = np.linalg.solve(boundary, np.r_[0., 0., 0., 0., -position[0][ends, 3]])
    h, _ = ghost_lie_trace(r, wave, v, dv, ddv, orbit)
    trace = (position[0] + h)[ends].ravel()
    space = orbital_traces(r, walls, decay, 2, ((0, 1), (1, 2), (2, 4)))
    coefficient = np.linalg.solve(space[0][ends].reshape(14, 14), trace)
    metric = tuple(rows @ coefficient for rows in space)
    return position, metric


def scalar_constraint_coordinates(r, field):
    """The exact Regge–Wheeler scalar constraint coordinates for the even quadrupole."""
    _, _, _, rr, j, s, shear = field[0].T
    _, _, _, dr, dj, ds, dl = field[1].T
    dds = field[2][:, 5]
    master = r * ((rr + 2 * s - r * ds) / 6 - j + shear)
    derivative = master / r + r * ((dr + ds - r * dds) / 6 - dj + dl)
    induced = s - 2 * j + r * dl + 3 * shear
    constrained_induced = derivative + 3 * master / r
    return master, induced - constrained_induced


def constraint_audit(center, wave):
    walls = center + HALF_WIDTH * np.array([-1., 1.])
    eigenvalue = surface_root(walls, wave, 0, "position")
    # The lapse test is supported strictly inside the annulus, across one layer width.
    nodes, weights = leggauss(24)
    r = np.r_[walls[0], walls[0] + (1 + nodes / 2) / wave, walls[1]]
    weights = weights * (1 - nodes**2)**2 * r[1:-1]**2
    weights /= weights.sum()
    position, metric = wall_gauge_fields(walls, r, wave, eigenvalue)
    rows, _ = adm_rows(r, wave, position)
    transformed, _ = adm_rows(r, wave, metric)
    np.testing.assert_allclose(rows, transformed, rtol=2e-8, atol=2e-8)
    master, scalar_offset = scalar_constraint_coordinates(r, position)
    alternate_master, alternate_offset = scalar_constraint_coordinates(r, metric)
    np.testing.assert_allclose(master, alternate_master, rtol=2e-8, atol=2e-8)
    np.testing.assert_allclose(scalar_offset, alternate_offset, rtol=2e-8, atol=2e-8)
    np.testing.assert_allclose(rows[0], -12 * scalar_offset / r**2, rtol=2e-8, atol=2e-8)
    f = de_donder(r, wave, 2, position[0], position[1])
    np.testing.assert_allclose(f, 0., rtol=0, atol=2e-9)
    _, b, e, rr, _, s, _ = position[0].T
    expected = eigenvalue * np.stack((rr + 2 * s, -b, -e)) / 2
    np.testing.assert_allclose(rows, expected, rtol=2e-8, atol=2e-8)
    # Gauss and Codazzi with a rotated unit cap normal. These constraints
    # are projections of the same linearized Einstein tensor.
    tr_bar = -(rr + 2 * s) / 2
    rr_bar = rr + tr_bar
    tilt = []
    for beta in (.25, -.4):
        normal = (tr_bar + 2j * beta * b + beta**2 * rr_bar) / (1 + beta**2)
        mixed = (beta * (tr_bar - rr_bar) - 1j * (1 - beta**2) * b) / (1 + beta**2)
        tilt.append([abs(weights @ normal[1:-1]), abs(weights @ mixed[1:-1])])
    assert np.min(tilt) > .15
    lapse_row = weights @ rows[0, 1:-1]
    assert abs(lapse_row / eigenvalue) > .15
    return eigenvalue, lapse_row, min(np.ravel(tilt))


def geometric_boundary_measure(center, wave):
    """Pull back the ADM one-form and test the independent wall flux expression."""
    walls = center + HALF_WIDTH * np.array([-1., 1.])
    nodes, weights = leggauss(64)
    x = np.r_[0., (1 + nodes) / 2, 1.]
    width = walls[1] - walls[0]
    r = walls[0] + width * x
    weights = width * np.r_[0., weights / 2, 0.]
    eig = surface_root(walls, wave, 0, "position")
    field = metric_profile(walls, r, wave, eig, 0)
    rows, (pr, pj, ps) = adm_rows(r, wave, field)
    coord = Polynomial([0., 1.])
    profiles = ((1 - coord)**2 * (1 + .7 * coord) + .3 * coord**2 * (1 - coord),
                coord**2 * (1 + .4 * (1 - coord)) - .2 * coord * (1 - coord)**2)
    value = np.stack([p(x) for p in profiles], axis=1)
    slope = np.stack([p.deriv()(x) / width for p in profiles], axis=1)
    oriented_area = np.array([-1., 1.]) * r[[0, -1]]**2
    direct = (2 * weights * r**2 * pr) @ slope + (weights * r * (12 * pj + 4 * ps)) @ value
    flux = (2 * oriented_area * pr[[0, -1]]) @ value[[0, -1]]
    divergence = (2 * weights * r**2 * rows[1]) @ value
    np.testing.assert_allclose(direct, flux - divergence, atol=2e-9, rtol=2e-9)
    np.testing.assert_allclose(value[[0, -1]], np.eye(2), rtol=0, atol=2e-15)
    return -2 * slope[[0, -1]], np.linalg.norm(divergence)


def separated_dirichlet_hessian(walls, wave, eigenvalue):
    """Bare action on the separated profile, per unit temporal harmonic norm."""
    nodes, weights = leggauss(72)
    half = (walls[1] - walls[0]) / 2
    radius = np.mean(walls) + half * nodes
    field = metric_profile(walls, radius, wave, eigenvalue, 0)[0]
    a, _, _, rr, _, s, _ = field.T
    norm = (field**2 @ [1., 2., 12., 1., 12., 2., 12.]) - (a + rr + 2 * s)**2 / 2
    norm = half * weights @ (radius**2 * norm) * ADM_FACTOR / NEWTON_G
    assert norm > 0
    return eigenvalue * norm


def complex_logparts(matrix):
    lu, pivots = lu_factor(matrix)
    diagonal = lu.diagonal()
    phase = np.angle(diagonal).sum() + np.pi * np.count_nonzero(pivots != np.arange(len(matrix)))
    return np.log(np.abs(diagonal)).sum(), np.angle(np.exp(1j * phase))


def link_matrix(mass, stiffness, width, duration, steps, angle):
    step = duration * np.exp(-1j * angle) / steps
    difference = np.diff(np.eye(steps + 1), axis=0)
    weights = np.ones(steps + 1)
    weights[[0, -1]] = .5
    matrix = -1j * np.kron(difference.T @ difference, mass) / step
    matrix += 1j * step * np.kron(np.diag(weights), stiffness)
    n = len(mass)
    matrix[:n, :n] += width
    matrix[-n:, -n:] += width.conj()
    return matrix


def packet_link(mass, stiffness, initial, duration, steps):
    """Follow the full configuration Gaussian from the real Lorentzian cycle."""
    width, linear, normalization = initial
    n = len(mass)
    count = n * (steps + 1)
    source = np.zeros(count, complex)
    source[:n], source[-n:] = linear, linear.conj()
    inertia = np.sign(np.linalg.eigvalsh(mass))
    sign = inertia.sum()
    negatives = np.count_nonzero(inertia < 0)
    bare_lorentz = link_matrix(mass, stiffness, width, duration, steps, 0.)
    start = positive_logdet(bare_lorentz + 1e-10 * np.eye(count))
    angles = np.linspace(0., np.pi / 2, 145)
    logs = np.array([complex_logparts(link_matrix(mass, stiffness, width, duration, steps, angle))
                     for angle in angles])
    unwrapped = np.unwrap(logs[:, 1])
    unwrapped += 2 * np.pi * np.rint((start.imag - unwrapped[0]) / (2 * np.pi))
    euclidean = link_matrix(mass, stiffness, width, duration, steps, np.pi / 2)
    spectrum = np.linalg.eigvalsh(euclidean.real)
    assert np.count_nonzero(spectrum < 0) == negatives * steps
    np.testing.assert_allclose(unwrapped[-1], np.pi * negatives * steps, rtol=0, atol=1e-8)
    ends = np.r_[0:n, count-n:count]
    middle = np.arange(n, count - n)
    cross = euclidean.real[np.ix_(middle, ends)]
    end_real = euclidean.real[np.ix_(ends, ends)] - cross.T @ np.linalg.solve(euclidean.real[np.ix_(middle, middle)], cross)
    assert np.linalg.eigvalsh(end_real)[0] < 0
    overlaps = []
    for index, matrix in ((0, bare_lorentz), (-1, euclidean)):
        logdet = logs[index, 0] + 1j * unwrapped[index]
        log_prefactor = (np.linalg.slogdet(mass)[1] - n * np.log(2 * np.pi * duration / steps)) / 2
        log_prefactor += 1j * (n * angles[index] / 2 - np.pi * sign / 4)
        amplitude = np.exp(steps * log_prefactor + 2 * normalization.real + count * np.log(2 * np.pi) / 2
                           - logdet / 2 + source @ np.linalg.solve(matrix, source) / 2)
        overlaps.append(amplitude)
    return np.array(overlaps), np.min(abs(spectrum)) * steps / duration, euclidean, source


def constraint_determinant(physical, source, lapse_row, negative_curvature, normal_fp, wall_rr, gauge):
    """Border the physical history with the original linear constraint pairs."""
    # a and p_a are the tested lapse pair. chi and pi are the two
    # embedding pairs. The h_rr slice also has nonzero physical and a traces.
    n = len(physical)
    fixed = np.eye(2) if gauge == "position" else normal_fp
    rows = np.eye(6)
    rows[0, 0] = lapse_row
    rows[2:4, 2:4] = fixed
    if gauge == "metric":
        rows[2:4, 0] = [1., 0.]  # h_rr of the normalized inner-wall probe
    coupling = np.zeros((6, n))
    if gauge == "metric":
        coupling[2:4, :2] = wall_rr
    constraint = np.hstack((coupling, rows))
    ambient = np.zeros((n + 6, n + 6), complex)
    ambient[:n, :n] = physical
    # In the DeWitt norm the Dirichlet pencil contributes this negative
    # quadratic coefficient on the tested admissible metric variation.
    ambient[n, n] = negative_curvature
    bordered = np.block([[ambient, -1j * constraint.T],
                         [-1j * constraint, np.zeros((6, 6))]])
    log_full, phase_full = complex_logparts(bordered)
    log_reduced, phase_reduced = complex_logparts(physical)
    poisson = np.zeros((6, 6))
    for q, p in ((0, 1), (2, 4), (3, 5)):
        poisson[q, p], poisson[p, q] = 1, -1
    density = np.linalg.slogdet(rows @ poisson @ rows.T)[1] / 2
    np.testing.assert_allclose(density, np.linalg.slogdet(rows)[1], rtol=0, atol=2e-11)
    defect = np.array([log_full - 2 * density - log_reduced,
                       np.angle(np.exp(1j * (phase_full - phase_reduced)))])
    np.testing.assert_allclose(defect, 0., rtol=0, atol=2e-9)
    full_source = np.r_[source, np.zeros(12)]
    left = full_source @ np.linalg.solve(bordered, full_source)
    right = source @ np.linalg.solve(physical, source)
    np.testing.assert_allclose(left, right, rtol=0, atol=2e-11)
    return np.linalg.norm(defect)


def check():
    output = {}
    duration = CAP_TIMES[1] - CAP_TIMES[0]
    for center in (1.4, 3.):
        negative = np.array([constraint_audit(center, k) for k in (64., 128., 256., 512., 1024.)])
        normal_fp, bulk_flux = geometric_boundary_measure(center, 64.)
        assert bulk_flux > 0
        x, w = leggauss(40)
        r = center + HALF_WIDTH * np.r_[-1., x, 1.]
        weights = HALF_WIDTH * np.r_[0., w, 0.]
        bare_negative = separated_dirichlet_hessian(r[[0, -1]], 64., negative[0, 0])
        omega = unstable_frequency(r[[0, -1]])
        reference_mass, d, _ = sector_metric(r, weights, [omega], False, None)
        frame = canonical_frame(reference_mass)
        initial = packet(frame.T @ reference_mass @ d @ frame)
        base_rr = mode_profiles(r, omega, False, None)[0][0][[0, -1]]
        boundary = np.stack((base_rr.real, base_rr.imag), axis=1) @ frame
        results, defects = [], []
        for gauge in SECTIONS:
            mass, d, _ = sector_metric(r, weights, [omega], False, gauge)
            endpoint_norm(initial, frame, mass)
            for beta in (.25, -.4):
                for offset in CAP_TIMES:
                    actual = cap_current(r, weights, center, -1j * beta, -1j * offset, [omega], False, gauge)
                    np.testing.assert_allclose(actual, canonical_matrix(mass), atol=2e-8, rtol=2e-10)
            stiffness = frame.T @ mass @ d @ frame
            stiffness = (stiffness + stiffness.T) / 2
            mass = frame.T @ mass @ frame
            target = np.array([propagate(initial, np.linalg.inv(mass), stiffness, duration, euclidean)[0]
                               for euclidean in (False, True)])
            overlaps = []
            for steps in (4, 8, 16, 32):
                entry, gap, history, source = packet_link(mass, stiffness, initial, duration, steps)
                defects.append(constraint_determinant(history, source, negative[0, 1], bare_negative,
                                                      normal_fp, boundary, gauge))
                overlaps.append((entry, gap))
            error = np.array([np.max(abs(entry - target)) for entry, _ in overlaps])
            assert np.all(error[1:] < error[:-1] / 3.5)
            assert min(gap for _, gap in overlaps) > .2
            results.append((target, overlaps, error))
        np.testing.assert_allclose(results[0][0], results[1][0], rtol=0, atol=2e-11)
        np.testing.assert_allclose([p[0] for p in results[0][1]], [p[0] for p in results[1][1]], rtol=0, atol=2e-10)
        energy, _, _, _ = spectral_energy(r[[0, -1]])
        energies = np.exp(-duration * energy * np.array([1j, 1.]))
        renormalized = np.array([case[0] * energies for case in results])
        np.testing.assert_allclose(renormalized[0], renormalized[1], rtol=2e-10, atol=0)
        output[center] = (negative, results[0], max(defects), np.linalg.det(normal_fp), renormalized[0])
    corner_ward()
    return output


if __name__ == "__main__":
    for center, (rows, (limit, overlaps, error), defect, fp, renormalized) in check().items():
        print(f"R={center:g} negative branch [lambda, ADM scalar row, min tilted projection]")
        print(rows)
        print(f"  normal metric FP determinant={fp:.9g}; max bordered determinant defect={defect:.3e}")
        print("  time-link errors", *(f"{value:.3e}" for value in error))
        print("  minimum time-normalized Euclidean history gap", min(gap for _, gap in overlaps))
        print("  pair overlap (Lorentzian, Euclidean)", limit)
        print("  reduced radial-cutoff limit", renormalized)
