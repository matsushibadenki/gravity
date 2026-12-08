"""Common proper-time cutoff for tilted collar packets and the normal ghost block."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.special import erfc, exp1

from curved_collar_angular_domain import orbital_basis
from embedded_euclidean_wall import check_embedded_symbol
from tilted_collar_angular_domain import CAP_TIMES, HALF_WIDTH, master_pencil, unstable_frequency
from tilted_collar_packet import SECTIONS, canonical_frame, endpoint_norm, packet, propagate, sector_metric


DURATION = CAP_TIMES[1] - CAP_TIMES[0]


def wall_phase_polynomial(z, odd):
    if odd:
        return 3 - 2 * z**2 + 1j * z * (z**2 - 3)
    return -z**4 + 3 * z**2 - 3 + 1j * z * (3 - 2 * z**2)


def stable_spectrum(walls, odd, count):
    """One root per positive high phase index, and the low odd Robin root."""
    inner, outer = walls
    width = outer - inner
    spacing = np.pi / width

    def wall_phase(omega):
        values = wall_phase_polynomial(omega * np.array(walls), odd)
        return np.angle(values[1]) - np.angle(values[0])

    assert 0. < 2 * width / inner + wall_phase(2 / inner) < np.pi
    free = spacing * np.arange(1, count + 1)
    shifts = np.array([brentq(lambda delta: delta + wall_phase(base + delta / width),
                              -.35 * np.pi, .35 * np.pi, xtol=4e-15) / width
                       for base in free])
    high = free + shifts
    for omega in high[np.unique(np.linspace(0, count - 1, 5, dtype=int))]:
        rows = master_pencil(walls, omega, odd)
        unit_rows = rows / np.linalg.norm(rows, axis=1)[:, None]
        assert np.linalg.svd(unit_rows, compute_uv=False)[-1] < 1e-10
    if not odd:
        return high, shifts, None
    low = brentq(lambda omega: np.linalg.det(master_pencil(walls, omega, True)),
                 2 / outer, 2 / inner, xtol=1e-13)
    return high, shifts, low


def proper_energy(omega, epsilon):
    """Per-mode contribution from -int ds s^-3/2 exp(-s*w^2)/(4 sqrt(pi))."""
    x = np.sqrt(epsilon) * omega
    return omega * erfc(x) / 2 - np.exp(-x**2) / (2 * np.sqrt(np.pi * epsilon))


def spectral_energy(walls, count=8192):
    width = walls[1] - walls[0]
    inner, outer = walls
    even, even_shift, _ = stable_spectrum(walls, False, count)
    odd, odd_shift, low = stable_spectrum(walls, True, count)
    free = np.pi * np.arange(1, count + 1) / width
    bulk_shift = 6 / (inner * outer)
    wall_shift = -2 / (inner * outer)
    shift = bulk_shift + wall_shift
    high = np.stack((even, odd))
    spectral_shift = np.stack((even_shift, odd_shift))
    np.testing.assert_allclose(spectral_shift[:, -16:] * (high[:, -16:] + free[-16:]),
                               shift, rtol=1e-5)
    # A stable ground-state mode in oscillator units is an invariant complex
    # line. The two-end matching coefficient is 2i after its time factor.
    omega = np.r_[high.ravel(), low]
    angle = omega * DURATION
    lorentz = 2j * (np.cos(angle) + 1j * np.sin(angle)) * np.exp(-1j * angle)
    decay = np.exp(-2 * angle)
    euclidean = 2j * ((1 + decay) / 2 + (1 - decay) / 2)
    np.testing.assert_allclose(lorentz, 2j, rtol=0, atol=2e-15)
    np.testing.assert_allclose(euclidean, 2j, rtol=0, atol=2e-15)
    mu = 1 / width
    log_coefficient = shift * width / (4 * np.pi)
    remainder = spectral_shift - shift / (2 * free)
    # The reference has two Dirichlet towers and the low odd root restores the
    # endpoint heat constant to zero. This is the Mellin-summation cross-check.
    exact = (-np.pi / (12 * width) + low / 2 + remainder.sum() / 2
             + 2 * log_coefficient * (np.euler_gamma + np.log(mu * width / (2 * np.pi))))
    assert np.abs(remainder[:, count // 2:]).sum() / 2 < 1e-8
    samples = []
    for effective_count in (8, 16, 32, 64, 128, 256, 512, 1024):
        epsilon = (width / (np.pi * effective_count))**2
        retained = 8 * effective_count
        assert count >= retained
        stable = proper_energy(high[:, :retained], epsilon).sum() + proper_energy(low, epsilon)
        bulk = width / (4 * np.pi * epsilon)
        logarithm = log_coefficient * exp1(epsilon * mu**2)
        samples.append((epsilon, stable, stable + bulk - logarithm))
    samples = np.array(samples)
    discrepancies = abs(samples[:, 2] - exact)
    assert discrepancies[-1] < 9e-7 and discrepancies[-1] < discrepancies[0] / 50
    return exact, low, (bulk_shift, wall_shift), samples


def ghost_matrices(center, slope, radial_cells, time_cells, *, dirichlet_degree=None):
    """Galerkin matrices for a polar spatial block or a Dirichlet orbital component."""
    radial = np.linspace(center - HALF_WIDTH, center + HALF_WIDTH, radial_cells + 1)
    dy = DURATION / time_cells
    dx = radial[1] - radial[0]
    nodes, weights = leggauss(3)
    points = (nodes + 1) / 2
    weights = weights / 2
    if dirichlet_degree is None:
        degrees, directions = orbital_basis(2, 1, False, 8)
        rotation = np.sqrt([1 / 5, 6 / 5])[:, None] * directions
        angular = (rotation * (degrees * (degrees + 1))) @ rotation.T
    else:
        angular = np.array([[dirichlet_degree * (dirichlet_degree + 1)]])
    components = len(angular)
    n = components * (radial_cells + 1) * (time_cells + 1)
    mass, stiffness = np.zeros((n, n)), np.zeros((n, n))
    identity = np.eye(components)
    for i, left in enumerate(radial[:-1]):
        cell_mass, gradient, cell_angular = (np.zeros((4, 4)) for _ in range(3))
        for x, wx in zip(points, weights):
            for y, wy in zip(points, weights):
                shape = np.array([(1-x)*(1-y), (1-x)*y, x*(1-y), x*y])
                dr = np.array([y-1, -y, 1-y, y]) / dx
                dt = np.array([x-1, 1-x, -x, x]) / dy
                dr -= slope * dt
                jacobian = dx * dy * wx * wy
                r = left + x * dx
                outer = jacobian * np.outer(shape, shape)
                cell_mass += r**2 * outer
                cell_angular += outer
                gradient += r**2 * jacobian * (np.outer(dr, dr) + np.outer(dt, dt))
        local_mass = np.kron(cell_mass, identity)
        local_stiffness = np.kron(gradient, identity) + np.kron(cell_angular, angular)
        for j in range(time_cells):
            base = i * (time_cells + 1) + j
            vertices = np.array([base, base+1, base+time_cells+1, base+time_cells+2])
            indices = (components * vertices[:, None] + np.arange(components)).ravel()
            mass[np.ix_(indices, indices)] += local_mass
            stiffness[np.ix_(indices, indices)] += local_stiffness
    interior = [components * (i * (time_cells + 1) + j) + component
                for i in range(1, radial_cells) for j in range(1, time_cells) for component in range(components)]
    trace = []
    if dirichlet_degree is None:
        trace = [components * (wall * (time_cells + 1) + j)
                 for wall in (0, radial_cells) for j in range(1, time_cells)]
    active = np.ix_(interior + trace, interior + trace)
    return stiffness[active], mass[active], len(interior)


def logdet(matrix):
    sign, value = np.linalg.slogdet(matrix)
    assert sign > 0
    return value


def schur(matrix, interior):
    left = matrix[:interior, interior:]
    ext = solve(matrix[:interior, :interior], left, assume_a="pos")
    return matrix[interior:, interior:] - left.T @ ext, ext


def ghost_spectrum(stiffness, mass):
    """Reduce the definite pencil K-λM to an ordinary symmetric spectrum."""
    # SciPy's generalized eigensolvers have crashed on some Linux runners.
    # The Cholesky congruence gives the same spectrum through NumPy's LAPACK.
    lower = np.linalg.cholesky(mass)
    scaled = np.linalg.solve(lower, np.linalg.solve(lower, stiffness).T).T
    return np.linalg.eigvalsh((scaled + scaled.T)/2)


def ghost_boundary_match(center, slope, radial_cells, time_cells, cutoffs):
    """Evaluate the bulk determinant ratio and its mass-normalized trace Schur factor."""
    stiffness, mass, ni = ghost_matrices(center, slope, radial_cells, time_cells)
    free = ghost_spectrum(stiffness, mass)
    fixed = ghost_spectrum(stiffness[:ni, :ni], mass[:ni, :ni])
    assert min(free[0], fixed[0]) > 0
    trace_mass = schur(mass, ni)[0]
    for z in (0., 40., 500., 4000.):
        trace, ext = schur(stiffness + z * mass, ni)
        lift = np.vstack((-ext, np.eye(len(trace))))
        trace_resolvent = np.trace(solve(trace, lift.T @ mass @ lift, assume_a="pos"))
        direct_resolvent = np.sum(1 / (free + z)) - np.sum(1 / (fixed + z))
        np.testing.assert_allclose(trace_resolvent, direct_resolvent, rtol=2e-10)
        direct_log = np.log(free + z).sum() - np.log(fixed + z).sum()
        np.testing.assert_allclose(logdet(trace) - logdet(trace_mass), direct_log, rtol=0, atol=2e-10)

    # The Schur zeros and poles interlace. Integrate their combined heat
    # measure independently of the exponential integral for each bulk root.
    def boundary_log(epsilon):
        def heat(log_time):
            instant = epsilon * np.exp(log_time)
            paired = np.exp(-instant * free[:len(fixed)]) * (-np.expm1(-instant * (fixed-free[:len(fixed)])))
            return paired.sum() + np.exp(-instant * free[len(fixed):]).sum()
        return -quad(heat, 0., max(1., np.log(48 / (epsilon * free[0]))),
                     epsabs=2e-10, epsrel=2e-11)[0]

    regulated = []
    for epsilon in cutoffs:
        ghost = exp1(epsilon * fixed).sum() - exp1(epsilon * free).sum()
        trace = boundary_log(epsilon)
        np.testing.assert_allclose(ghost, trace, rtol=1e-10, atol=2e-9)
        regulated.append((ghost, trace))
    return logdet(schur(stiffness, ni)[0]) - logdet(trace_mass), np.array(regulated)


def unstable_overlaps(center):
    """Use the same real physical pair packet as in the finite-mode test."""
    x, w = leggauss(40)
    radius = center + HALF_WIDTH * np.r_[-1., x, 1.]
    weights = HALF_WIDTH * np.r_[0., w, 0.]
    frequency = unstable_frequency(radius[[0, -1]])
    reference, d, _ = sector_metric(radius, weights, [frequency], False, None)
    frame = canonical_frame(reference)
    initial = packet(frame.T @ reference @ d @ frame)
    overlaps = []
    for gauge in SECTIONS:
        mass, d, _ = sector_metric(radius, weights, [frequency], False, gauge)
        endpoint_norm(initial, frame, mass)
        stiffness = frame.T @ mass @ d @ frame
        inverse_mass = np.linalg.inv(frame.T @ mass @ frame)
        result = [propagate(initial, inverse_mass, (stiffness + stiffness.T) / 2, DURATION, euclidean)
                  for euclidean in (False, True)]
        assert min(entry[1] for entry in result) > .85
        overlaps.append([entry[0] for entry in result])
    np.testing.assert_allclose(overlaps[0], overlaps[1], rtol=2e-13, atol=0)
    return np.array(overlaps)


def check():
    output = {}
    for center in (1.4, 3.):
        walls = center + HALF_WIDTH * np.array([-1., 1.])
        energy, low, shifts, samples = spectral_energy(walls)
        reduced = unstable_overlaps(center)
        amplitudes = reduced * np.exp(-np.array([1j, 1.]) * DURATION * energy)
        for slope in (.25, -.4):
            meshes = [ghost_boundary_match(center, slope, nr, nt, samples[:, 0])
                      for nr, nt in ((4, 6), (8, 12), (12, 18))]
            for _, regulated in meshes:
                for subtracted_energy, (ghost, boundary) in zip(samples[:, 2], regulated):
                    cutoff_amplitudes = reduced[:, 1] * np.exp(-DURATION * subtracted_energy)
                    cutoff_amplitudes[1] *= np.exp(ghost - boundary)
                    np.testing.assert_allclose(cutoff_amplitudes[0], cutoff_amplitudes[1], rtol=2e-9)
            output[center, slope] = (energy, low, shifts, samples, amplitudes, meshes)
    # Resolve a fixed proper-time band before shortening the heat cutoff.
    fixed_band = [ghost_boundary_match(1.4, .25, nr, nt, [.002, .0005])[1][:, 0]
                  for nr, nt in ((4, 6), (8, 12), (16, 24), (24, 36))]
    coarse, medium, fine, finer = np.asarray(fixed_band)
    assert np.all(abs(finer - fine) < abs(fine - medium))
    assert np.all(abs(finer - fine) < abs(finer - coarse) / 3)
    check_embedded_symbol()
    return output


if __name__ == "__main__":
    for (center, slope), (energy, low, shifts, samples, amplitudes, meshes) in check().items():
        print(f"R={center:g} beta={slope:g} odd low={low:.9f} renormalized E={energy:.9f}")
        print(f"  Lorentzian Z={amplitudes[0,0]:.9g} Euclidean Z={amplitudes[0,1]:.9g}")
        print(f"  final proper-time difference={samples[-1, 2]-energy:.3e}")
        print("  raw normal ghost log det ratio:", *(f"{det:.8g}" for det, _ in meshes))
        print("  max paired proper-time difference:",
              f"{max(np.max(abs(b[:,0]-b[:,1])) for _, b in meshes):.3e}")
