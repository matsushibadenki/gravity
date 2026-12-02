"""Dipole and quadrupole boundary kernels of the finite Euclidean collar."""

from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.linalg import null_space
from scipy.special import eval_legendre

from curved_collar_boundary_domain import normalized_rows, radial_basis


def sphere_quadrature(order):
    z, weights = leggauss(order)
    phi = np.arange(2 * order) * np.pi / order
    z, phi = np.meshgrid(z, phi, indexing="ij")
    rho = np.sqrt(1 - z**2)
    normal = np.stack((rho * np.cos(phi), rho * np.sin(phi), z), axis=-1).reshape(-1, 3)
    return normal, np.repeat(weights / (4 * order), 2 * order)


def angular_fields(ell, spin, odd, n):
    """Cartesian components of the axisymmetric geometric harmonics."""
    z = n[:, 2]
    y = Legendre.basis(ell)
    if spin == 0:
        return y(z)[:, None, None]
    polar = np.array([0., 0., 1.]) - z[:, None] * n
    axial = np.cross(n, polar)
    tangent = axial if odd else polar
    vector = y.deriv()(z)[:, None] * tangent
    if spin == 1:
        return vector[:, None] if odd else np.stack((y(z)[:, None] * n, vector), axis=1)

    nn = n[:, :, None] * n[:, None, :]
    projector = np.eye(3) - nn
    mixed = n[:, :, None] * vector[:, None, :]
    tensors = [mixed + mixed.transpose(0, 2, 1)]
    if not odd:
        tensors = [y(z)[:, None, None] * nn, *tensors, y(z)[:, None, None] * projector]
    if ell > 1:
        second = polar[:, :, None] * tangent[:, None, :]
        if odd:
            second = (second + second.transpose(0, 2, 1)) / 2
        else:
            second -= (1 - z**2)[:, None, None] * projector / 2
        tensors.append(y.deriv(2)(z)[:, None, None] * second)
    return np.stack(tensors, axis=1).reshape(len(n), len(tensors), 9)


@lru_cache(maxsize=None)
def orbital_basis(ell, spin, odd, order):
    """Diagonalize the Cartesian component angular Laplacian by its projectors."""
    n, weights = sphere_quadrature(order)
    fields = angular_fields(ell, spin, odd, n)
    gram = np.einsum("mac,mbc,m->ab", fields, fields, weights)
    scales = np.sqrt(np.diag(gram))
    fields = fields / scales[None, :, None]
    np.testing.assert_allclose(np.einsum("mac,mbc,m->ab", fields, fields, weights),
                               np.eye(len(scales)), rtol=0, atol=1e-12)
    dot = n @ n.T
    angular_laplacian = np.zeros_like(gram)
    projectors = []
    for degree in range(ell + spin + 1):
        kernel = (2 * degree + 1) * eval_legendre(degree, dot) * weights[None, :]
        projected = (kernel @ fields.reshape(len(n), -1)).reshape(fields.shape)
        projection = np.einsum("mac,mbc,m->ab", fields, projected, weights)
        np.testing.assert_allclose(projection @ projection, projection, rtol=0, atol=1e-12)
        projectors.append(projection)
        angular_laplacian -= degree * (degree + 1) * projection
    np.testing.assert_allclose(sum(projectors), np.eye(len(scales)), rtol=0, atol=1e-12)
    values, directions = np.linalg.eigh(angular_laplacian)
    degrees = np.rint((np.sqrt(1 - 4 * values) - 1) / 2).astype(int)
    np.testing.assert_allclose(values, -degrees * (degrees + 1), rtol=0, atol=1e-12)
    return degrees, directions / scales[:, None]


class CollarHarmonic:
    """Exact radial Helmholtz solutions in one angular parity."""

    def __init__(self, ell, odd, walls, wave, angular_order):
        self.ell, self.odd, self.walls, self.wave = ell, odd, walls, wave
        self.q = ell * (ell + 1)
        angular = "L" if ell > 1 else ""
        vector = "E" if odd else "BE"
        tensor = ("J" if odd else "RJS") + angular
        self.metric_names = ("" if odd else "A") + vector + tensor
        self.ghost_names = "W" if odd else "UVW"
        self.metric_bases = self.bases((("" if odd else "A"), vector, tensor), angular_order)
        self.ghost_bases = self.bases((("" if odd else "U"), "W" if odd else "VW"), angular_order)
        self.size = 2 * len(self.metric_names) + (0 if odd else 2)

    def bases(self, groups, order):
        return [(names, *orbital_basis(self.ell, spin, self.odd, order))
                for spin, names in enumerate(groups) if names]

    def traces(self, radius, bases, size):
        result, derivatives = {}, {}
        first = 0
        for names, degrees, directions in bases:
            values = np.zeros((len(names), size))
            slopes = np.zeros_like(values)
            for i, degree in enumerate(degrees):
                value, slope = radial_basis(radius, self.walls, self.wave, degree)
                block = slice(first + 2 * i, first + 2 * i + 2)
                values[:, block] = np.outer(directions[:, i], value)
                slopes[:, block] = np.outer(directions[:, i], slope)
            result.update(zip(names, values))
            derivatives.update(zip(names, slopes))
            first += 2 * len(names)
        return result, derivatives

    def metric(self, r):
        h, dh = self.traces(r, self.metric_bases, self.size)
        return tuple(np.stack([data.get(name, np.zeros(self.size)) for name in "ABERJSL"]) for data in (h, dh))

    def ghost(self, r):
        size = 2 * len(self.ghost_names)
        g, dg = self.traces(r, self.ghost_bases, size)
        return tuple(np.stack([data.get(name, np.zeros(size)) for name in "UVW"]) for data in (g, dg))

    def chi(self, face):
        return np.eye(self.size)[self.size - 2 + face] / self.wave

    def wall(self, face):
        r, k = self.walls[face], self.wave
        (a, b, e, rr, j, s, tensor), (da, db, _, dr, dj, ds, _) = self.metric(r)
        gauge_tangent = k * e + dj + (3 * j + (2 - self.q) * tensor / 2 - (a + rr) / 2) / r
        if self.odd:
            return np.vstack((e, tensor, gauge_tangent / k))
        induced = np.stack((a, e, s + 2 * self.chi(face) / r, tensor))
        ft = db + (2 * b - self.q * e) / r + k * (rr + 2 * s - a) / 2
        fr = k * b + (dr - da - 2 * ds) / 2 + (2 * (rr - s) - self.q * j) / r
        return np.vstack((induced, np.stack((ft, fr, gauge_tangent)) / k))

    def cap(self, r):
        """Local cap pullback after eliminating its spatial coordinate map."""
        (_, _, _, rr, j, s, tensor), (_, _, _, _, _, ds, dtensor) = self.metric(r)
        if self.ell == 1:
            return np.empty((0, self.size)) if self.odd else np.stack((rr - 2 * j - r * ds,))
        tangential = -r * tensor / 2
        tangential_slope = -(tensor + r * dtensor) / 2
        if self.odd:
            return np.stack((j + tangential_slope - tangential / r,))
        radial = (-r * s + self.q * tangential) / 2
        radial_slope = (-s - r * ds + self.q * tangential_slope) / 2
        return np.stack((rr + 2 * radial_slope, j + tangential_slope + (radial - tangential) / r))

    def caps(self):
        rows = [self.cap(r) for r in np.linspace(*self.walls, 9)]
        if self.ell == 1:
            # The dipole tensor harmonic vanishes. Integrate the equation
            # for the tangential cap map between its two zero corner values.
            points, weights = leggauss(24)
            inner, outer = self.walls
            integrands = []
            for point in points:
                r = (outer + inner + (outer - inner) * point) / 2
                (_, _, _, _, j, s, _), _ = self.metric(r)
                integrands.append(j / r if self.odd else j - s / 2)
            rows.append(np.stack((weights @ np.stack(integrands),)))
        return np.vstack(rows)

    def lie_derivative(self, r):
        (u, v, w), (du, dv, dw) = self.ghost(r)
        k = self.wave
        return np.stack((2 * k * u, du - k * v, u / r - k * w, 2 * dv,
                         dw + (v - w) / r, (2 * v - self.q * w) / r if not self.odd else 0 * w,
                         2 * w / r if self.ell > 1 else 0 * w))

    def ghost_lift(self):
        """Interpolate the exact harmonic Lie derivative from both walls."""
        basis = np.vstack([self.metric(r)[0] for r in self.walls])
        generated = np.vstack([self.lie_derivative(r) for r in self.walls])
        present = np.linalg.norm(basis, axis=1) > 0
        metric = np.linalg.solve(basis[present, :2 * len(self.metric_names)], generated[present])
        if self.odd:
            return metric
        return np.vstack((metric, *[-self.wave * self.ghost(r)[0][1] for r in self.walls]))

    def gauge_maps(self):
        tangential = np.vstack([self.ghost(r)[0][[0, 2]] for r in self.walls])
        residual = null_space(normalized_rows(tangential), rcond=1e-11)
        if self.odd:
            return residual, ()
        fixed_position = np.stack([self.wave * self.chi(i) for i in (0, 1)])
        fixed_metric = np.stack([self.metric(r)[0][3] for r in self.walls])
        return residual, (fixed_position, fixed_metric)

    def bending(self, face):
        """Normal displacement relative to the temporal metric gauge."""
        r, k = self.walls[face], self.wave
        (_, b, *_), (da, *_) = self.metric(r)
        return self.chi(face) + (da / (2 * k) - b) / k

    def shape_response(self, face):
        """Mean curvature and Einstein-GHY displacement momentum."""
        r, k = self.walls[face], self.wave
        (a, b, _, rr, j, s, _), (da, _, _, _, _, ds, _) = self.metric(r)
        chi = self.chi(face)
        time_curvature = da / 2 - k * b + k**2 * chi
        angular_curvature = ds + (self.q * j - rr) / r + (self.q - 2) * chi / r**2
        momentum = 2 * (a + 2 * (s + 2 * chi / r)) / r**2
        momentum += (8 * time_curvature + 4 * angular_curvature) / r
        return np.stack((time_curvature + angular_curvature, momentum))


def check_case(ell, odd, walls, wave, angular_order=8):
    problem = CollarHarmonic(ell, odd, walls, wave, angular_order)
    lift = problem.ghost_lift()
    residual, fixings = problem.gauge_maps()
    for r in np.linspace(*walls, 7)[1:-1]:
        np.testing.assert_allclose(problem.metric(r)[0] @ lift, problem.lie_derivative(r), rtol=0, atol=2e-11)
    walls_matrix = normalized_rows(np.vstack([problem.wall(i) for i in (0, 1)]))
    full = np.vstack((walls_matrix, normalized_rows(problem.caps())))
    ghost = lift @ residual
    np.testing.assert_allclose(full @ ghost, 0, rtol=0, atol=2e-11)
    # The wall equations alone have full row rank on these samples.
    wall_minimum = np.linalg.svd(walls_matrix, compute_uv=False)[-1]
    assert wall_minimum > 1e-6
    assert problem.size - walls_matrix.shape[0] == residual.shape[1]
    spectrum = np.linalg.svd(full, compute_uv=False)
    assert (spectrum < 1e-10).sum() == residual.shape[1] == (0 if odd else 2)
    if odd:
        return [spectrum[-1]] * 2

    bends = np.stack([problem.bending(i) for i in (0, 1)])
    np.testing.assert_allclose(bends @ lift, 0, rtol=0, atol=2e-11)
    np.testing.assert_allclose(bends @ null_space(full, rcond=1e-10), 0, rtol=0, atol=2e-11)
    shapes = np.vstack([problem.shape_response(i) for i in (0, 1)])
    np.testing.assert_allclose(shapes[::2] @ lift, 0, rtol=0, atol=2e-10)
    np.testing.assert_allclose(shapes @ ghost, 0, rtol=0, atol=2e-10)
    minima = []
    for fixing in fixings:
        fp = np.linalg.svd(normalized_rows(fixing @ ghost), compute_uv=False)
        assert len(fp) == 2 and fp[-1] > 1e-6
        minimum = np.linalg.svd(np.vstack((full, normalized_rows(fixing))), compute_uv=False)[-1]
        assert minimum > 1e-6
        minima.append(minimum)
    return minima


def check():
    results = {}
    for ell in (1, 2):
        for odd in (False, True):
            samples = [check_case(ell, odd, (radius - 1/8, radius + 1/8), wave)
                       for radius in (1.4, 3., 10.) for wave in (1., 3., 8.)]
            walls = (1.4 - 1/8, 1.4 + 1/8)
            np.testing.assert_allclose(check_case(ell, odd, walls, 3., angular_order=10),
                                       check_case(ell, odd, walls, 3.), rtol=1e-10, atol=1e-12)
            results[ell, odd] = np.min(samples, axis=0)
    return results


if __name__ == "__main__":
    for (degree, odd), minimum in check().items():
        print(f"ell={degree} {'odd' if odd else 'even'}", *(f"{value:.6e}" for value in minimum))
