"""High-frequency boundary spectrum and spectral Ward identities of the collar."""

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from scipy.linalg import svd
from scipy.optimize import brentq
from scipy.special import ive, kve, logsumexp

from curved_collar_angular_domain import orbital_basis
from tilted_collar_angular_domain import CAP_TIMES, HALF_WIDTH
from tilted_collar_cutoff import ghost_matrices, ghost_spectrum


def scaled_radial(r, walls, decay, degree):
    """Growing and decaying radial harmonics, bounded at both ends of the collar."""
    inner, outer = walls
    order = degree + .5
    z = r * decay
    grows = ive(order, z)
    dies = kve(order, z)
    values = np.stack((np.sqrt(outer / r) * grows / ive(order, outer * decay)
                       * np.exp(decay * (r - outer)),
                       np.sqrt(inner / r) * dies / kve(order, inner * decay)
                       * np.exp(-decay * (r - inner))), axis=-1)
    slopes = values * decay * np.stack((ive(order + 1, z) / grows + degree / z,
                                        -kve(order + 1, z) / dies + degree / z), axis=-1)
    second = -2 * slopes / r[:, None] + (decay**2 + degree * (degree + 1) / r[:, None]**2) * values
    return values, slopes, second


def orbital_traces(r, walls, decay, ell, groups):
    """Component rows and radial derivatives in Cartesian orbital harmonics."""
    shapes = [[], [], []]
    for spin, count in groups:
        degrees, directions = orbital_basis(ell, spin, False, 8)
        assert len(degrees) == count
        channel = [[], [], []]
        for i, degree in enumerate(degrees):
            radial = scaled_radial(r, walls, decay, degree)
            for blocks, derivative in zip(channel, radial):
                blocks.append(derivative[:, None, :] * directions[None, :, i, None])
        for totals, blocks in zip(shapes, channel):
            totals.append(np.concatenate(blocks, axis=2))

    arrays = []
    for terms in shapes:
        length = sum(t.shape[1] for t in terms)
        result = np.zeros((len(r), length, 2 * length))
        start = 0
        for term in terms:
            stop = start + term.shape[1]
            result[:, start:stop, 2 * start:2 * stop] = term
            start = stop
        arrays.append(result)
    return arrays


def de_donder(r, wave, ell, h, derivative):
    """F_t, F_r and the polar angular coefficient, in the sin/cos convention."""
    a, b, e, rr, j, s, l = np.moveaxis(h, 1, 0)
    da, db, _, dr, dj, ds, _ = np.moveaxis(derivative, 1, 0)
    q = ell * (ell + 1)
    ft = db + (2 * b - q * e) / r + wave * (rr + 2 * s - a) / 2
    fr = wave * b + (dr - da - 2 * ds) / 2 + (2 * (rr - s) - q * j) / r
    fa = wave * e + dj + (3 * j + (2 - q) * l / 2 - (a + rr) / 2) / r
    return np.stack((ft, fr, fa), axis=1)


def trace_pencil(walls, wave, eigenvalue, gauge):
    """Position, naive radial metric, and Ward-completed radial metric rows."""
    r = np.asarray(walls)
    decay = np.sqrt(wave**2 - eigenvalue)
    h, derivative, _ = orbital_traces(r, walls, decay, 2, ((0, 1), (1, 2), (2, 4)))
    fixed = (1, 3, 4) if gauge == "position" else (1, 4, 5)
    trace_inverse = np.linalg.inv(h.reshape(14, 14))
    lift = trace_inverse[:, np.r_[fixed, np.array(fixed) + 7]]
    f = de_donder(r[:, None], wave, 2, h @ lift, derivative @ lift)
    if gauge == "ward":
        chi = -r[:, None] * (h @ lift)[:, 5] / 2
        f[:, 1] -= eigenvalue * chi
    return f.reshape(6, 6) / wave, lift


def surface_root(walls, wave, face, gauge):
    radius = walls[face]
    target = 4 * wave / radius * (1 if face else -1)
    lower, upper = sorted((.5 * target, 1.5 * target))
    return brentq(lambda lam: np.linalg.det(trace_pencil(walls, wave, lam, gauge)[0]),
                  lower, upper, xtol=5e-10)


def metric_profile(walls, r, wave, eigenvalue, face):
    pencil, lift = trace_pencil(walls, wave, eigenvalue, "position")
    _, singular, right = svd(pencil)
    assert singular[-1] < 2e-10
    boundary = right[-1]
    boundary /= boundary[3 * face + 1]  # normalize h_rr=1 at the populated wall
    coefficients = lift @ boundary
    traces = orbital_traces(r, walls, np.sqrt(wave**2 - eigenvalue), 2,
                            ((0, 1), (1, 2), (2, 4)))
    return tuple(matrix @ coefficients for matrix in traces)


def ghost_lie_trace(r, wave, values, slopes, second, coefficient):
    potential, radial, angular = (values @ coefficient).T
    dp, dv, dw = (slopes @ coefficient).T
    ddp, ddv, ddw = (second @ coefficient).T
    generated = np.stack((2 * wave * potential, dp - wave * radial, potential / r - wave * angular,
                          2 * dv, dw + (radial - angular) / r,
                          (2 * radial - 6 * angular) / r, 2 * angular / r), axis=1)
    generated_derivative = np.stack((
        2 * wave * dp, ddp - wave * dv, dp / r - potential / r**2 - wave * dw,
        2 * ddv, ddw + (dv - dw) / r - (radial - angular) / r**2,
        (2 * dv - 6 * dw) / r - (2 * radial - 6 * angular) / r**2,
        2 * dw / r - 2 * angular / r**2), axis=1)
    return generated, generated_derivative


def ghost_ward(walls, wave, eigenvalue, face):
    """Lift a position eigenfunction into the radial metric section at the same lambda."""
    r = np.array([walls[0], np.mean(walls), walls[1]])
    h, dh, _ = metric_profile(walls, r, wave, eigenvalue, face)
    decay = np.sqrt(wave**2 - eigenvalue)
    values, slopes, second = orbital_traces(r, walls, decay, 2, ((0, 1), (1, 2)))
    ends = [0, -1]
    full_trace = np.vstack((values[ends, 0], values[ends, 2], 2 * slopes[ends, 1]))
    coefficient = np.linalg.solve(full_trace, np.r_[0., 0., 0., 0., -h[ends, 3]])
    generated, generated_derivative = ghost_lie_trace(r, wave, values, slopes, second, coefficient)
    radial = (values @ coefficient)[:, 1]
    shift = -radial
    # Independent bulk Ward check includes the lapse ghost and both tangential vectors.
    polar_probe = np.array([.12, -.24, .16, .34, -.23, .31])
    test, test_derivative = ghost_lie_trace(r, wave, values, slopes, second, polar_probe)
    polar_error = de_donder(r, wave, 2, test, test_derivative) + eigenvalue * (values @ polar_probe)
    axial, d_axial, dd_axial = [a @ [.4, -.2] for a in scaled_radial(r, walls, decay, 2)]
    j = d_axial - axial / r
    d_j = dd_axial - d_axial / r + axial / r**2
    axial_error = -wave**2 * axial + d_j + 3 * j / r - 4 * axial / r**2 + eigenvalue * axial
    residual = max(np.max(abs(polar_error)), np.max(abs(axial_error))) / (1 + wave**2)
    assert residual < 2e-9
    lifted = h + generated
    f = de_donder(r, wave, 2, lifted, dh + generated_derivative)
    np.testing.assert_allclose(lifted[ends, 3], 0., atol=2e-11, rtol=0)
    np.testing.assert_allclose(lifted[ends, 5] + 2 * shift[ends] / r[ends], 0., atol=2e-11, rtol=0)
    np.testing.assert_allclose(f[ends, 1] - eigenvalue * shift[ends], 0., atol=2e-8, rtol=0)
    np.testing.assert_allclose(f[ends][:, [0, 2]], 0., atol=2e-8, rtol=0)
    curvature = dh[:, 0] / 2 - wave * h[:, 1]
    lifted_curvature = (dh + generated_derivative)[:, 0] / 2 - wave * lifted[:, 1] + wave**2 * shift
    np.testing.assert_allclose(lifted_curvature[ends], curvature[ends], atol=2e-9, rtol=0)
    assert abs(curvature[ends][face]) / wave > .45
    return residual, np.linalg.norm(f[ends, 1]), abs(shift[ends][face])


def corner_ward():
    rng = np.random.default_rng(77)
    u_r, u_t, v_r, v_t = rng.normal(size=(4, 12)) * 1024
    maximum = 0.
    for beta in (.25, -.4):
        cap = -(u_r + beta * u_t - beta * (v_r + beta * v_t))
        wall = -(1 + beta**2) * v_t
        metric = u_r + v_t + beta * (u_t - v_r)
        maximum = max(maximum, np.max(abs(cap + wall + metric)))
    assert maximum < 2e-12
    return maximum


def angular_operator():
    result = np.zeros((7, 7))
    left = 0
    for spin in range(3):
        degree, vectors = orbital_basis(2, spin, False, 8)
        right = left + len(degree)
        result[left:right, left:right] = (vectors * (degree * (degree + 1))) @ np.linalg.inv(vectors)
        left = right
    return result


def localized_mode(walls, wave, eigenvalue):
    """A boundary-domain quasimode supported away from both tilted ends."""
    nodes, weights = leggauss(60)
    width = walls[1] - walls[0]
    layer = min(24 / wave, width / 2)
    radius = walls[0] + np.r_[0., (1 + nodes) * layer / 2,
                             layer + (1 + nodes) * (width - layer) / 2, width]
    weights = np.r_[0., layer * weights / 2, (width - layer) * weights / 2, 0.]
    support = .09
    for slope in (.25, -.4):
        assert support < min(abs(t) for t in CAP_TIMES) - abs(slope) * HALF_WIDTH
    t_nodes, t_weights = leggauss(40)
    time = support * t_nodes
    envelope = Polynomial([1, 0, -1 / support**2])**6
    temporal = np.stack([(-1j)**j * envelope.deriv(j)(time) for j in range(5)])
    ends = [0, -1]

    # The radial family is analytic in the time momentum. The first derivative
    # cancels the order-k commutator from multiplying by the time envelope.
    step = .125
    higher = wave + step
    lower = wave - step
    before = metric_profile(walls, radius, lower, surface_root(walls, lower, 0, "position"), 0)
    after = metric_profile(walls, radius, higher, surface_root(walls, higher, 0, "position"), 0)
    h0 = metric_profile(walls, radius, wave, eigenvalue, 0)
    h1 = [(high - low) / (2 * step) for high, low in zip(after, before)]
    terms = [np.stack((value, derivative, np.zeros_like(value))) for value, derivative in zip(h0, h1)]
    h, dh, _ = terms

    def boundary_rows(fields, slopes):
        h_wall, dh_wall = (np.moveaxis(values[:, ends], 0, -1) for values in (fields, slopes))
        args = (2, h_wall, dh_wall)
        r_wall = radius[ends, None]
        boundary = np.moveaxis(de_donder(r_wall, wave, *args), -1, 0)
        time_part = de_donder(r_wall, 1, *args) - de_donder(r_wall, 0, *args)
        time_part = np.moveaxis(time_part, -1, 0)
        boundary[1:] += time_part[:-1]
        return boundary

    defects = boundary_rows(h, dh)
    # Complete the normal first jet with zero Dirichlet trace. This step
    # imposes all three de Donder rows before evaluating the bulk residual.
    shape = Polynomial([0., 1., -2 / width, 1 / width**2])
    for face, sign in enumerate((-1., 1.)):
        x = sign * (walls[face] - radius)
        exponential = np.exp(-wave * x)
        value = -sign * exponential * shape(x)
        radial = exponential * (shape.deriv()(x) - wave * shape(x))
        second = -sign * exponential * (shape.deriv(2)(x) - 2 * wave * shape.deriv()(x) + wave**2 * shape(x))
        jet = -defects[:, face] * np.array([1., 2., 1.])
        for array, basis in zip(terms, (value, radial, second)):
            array[:, :, [1, 3, 4]] += basis[None, :, None] * jet[:, None, :]
    np.testing.assert_allclose(boundary_rows(h, dh), 0., atol=1e-9, rtol=0)
    np.testing.assert_allclose(h[:, ends][:, :, [0, 2, 5, 6]], 0., atol=1e-12, rtol=0)

    field = np.einsum("mt,mri->tri", temporal[:3], h)
    second = terms[2]
    radial_residual = (wave**2 - eigenvalue) * h - second - 2 * dh / radius[None, :, None]
    radial_residual += (h @ angular_operator().T) / radius[None, :, None]**2
    residual = np.einsum("mt,mri->tri", temporal[:3], radial_residual)
    residual += np.einsum("mt,mri->tri", 2 * wave * temporal[1:4] + temporal[2:5], h)
    measure = t_weights[:, None, None] * (weights * radius**2)[None, :, None]
    component = np.array([1., 2., 12., 1., 12., 2., 12.])
    norm = np.sum(abs(field)**2 * measure * component)
    dewitt_norm = norm - np.sum(abs(field[:, :, 0] + field[:, :, 3] + 2 * field[:, :, 5])**2
                               * measure[:, :, 0]) / 2
    assert dewitt_norm / norm > .6
    return np.sqrt(np.sum(abs(residual)**2 * measure * component) / norm)


def ghost_heat_checks():
    """All four l=2 vector components at fixed proper time on two tilted strips."""
    bands = np.array([.008, .02])
    results = {}
    for slope in (.25, -.4):
        traces = []
        for nr, nt in ((4, 6), (8, 12), (16, 24)):
            stiffness, mass, interior = ghost_matrices(1.4, slope, nr, nt)
            radial_metric = ghost_spectrum(stiffness, mass)
            position = ghost_spectrum(stiffness[:interior, :interior], mass[:interior, :interior])
            scalar_k, scalar_m, _ = ghost_matrices(1.4, slope, nr, nt, dirichlet_degree=2)
            common = ghost_spectrum(scalar_k, scalar_m)
            assert min(radial_metric[0], position[0], common[0]) > 0
            common_heat = 2 * np.exp(-bands[:, None] * common).sum(axis=1)
            traces.append([common_heat + np.exp(-bands[:, None] * values).sum(axis=1)
                           for values in (position, radial_metric)])
        coarse, medium, fine = np.array(traces)
        assert np.all(abs(fine - medium) < .5 * abs(medium - coarse))
        results[slope] = traces
    return results


def check():
    tables = {}
    for center in (1.4, 3.):
        walls = (center - HALF_WIDTH, center + HALF_WIDTH)
        entries = []
        for wave in (32., 64., 128., 256., 512., 1024., 2048., 4096., 8192.):
            roots = [surface_root(walls, wave, face, "position") for face in (0, 1)]
            residual = []
            for face, root in enumerate(roots):
                matching = surface_root(walls, wave, face, "ward")
                np.testing.assert_allclose(matching, root, rtol=5e-9, atol=5e-8)
                naive = trace_pencil(walls, wave, root, "naive")[0]
                assert svd(naive, compute_uv=False)[-1] > .1
                checks = ghost_ward(walls, wave, root, face)
                assert checks[1] > .01 and checks[2] > 0
                residual.append(checks[0])
            entries.append([wave, *roots, max(residual)])
        table = np.array(entries)
        asymptotic = 4 * np.array([-1 / walls[0], 1 / walls[1]])
        np.testing.assert_allclose(table[-1, 1:3] / table[-1, 0], asymptotic, rtol=.006)
        # This is the open-wall surface sector at fixed positive proper time.
        # It is evaluated in log form, with no heat-cutoff limit involved.
        partial_heat = np.array([logsumexp(-.02 * table[:i, 1]) for i in range(1, len(table) + 1)])
        assert partial_heat[-1] - partial_heat[-2] > 10
        quasimodes = np.array([localized_mode(walls, wave, root) for wave, root in table[-3:, :2]])
        assert max(quasimodes) / min(quasimodes) < 1.4
        assert quasimodes[-1] / abs(table[-1, 1]) < quasimodes[0] / abs(table[-3, 1]) / 3
        tables[center] = (table, partial_heat, quasimodes)
    return tables, corner_ward(), ghost_heat_checks()


if __name__ == "__main__":
    tables, corner, ghost_heat = check()
    for radius, (table, heat, quasimodes) in tables.items():
        print(f"R={radius:g}, columns [k, lambda_inner, lambda_outer, scaled ghost Ward residual]")
        print(table)
        print("open-wall log heat partial sums at s=.02", heat)
        print("tilted-domain quasimode residuals at k=2048,4096,8192", quasimodes)
    print(f"Tilted corner Ward residual {corner:.3e}")
    for slope, traces in ghost_heat.items():
        print(f"Slope={slope:g}, ghost heat for both gauges at s=.008,.02")
        print(np.asarray(traces))
