"""Compare the continuum and spline lapse moments of regular master data."""

from fractions import Fraction

import mpmath as mp
import sympy as sp

from einstein_multiplier_precision import knot_lapse_lifts, spline_values


def reconstruction(power):
    r = sp.symbols("r", positive=True)
    psi = r**3 * (1 - r**2)**power
    k = sp.expand(psi.diff(r) + 3 * psi / r)
    h = sp.expand(6 * psi / r - 2 * k + r * k.diff(r))
    divergence = h.diff(r) + 2 * (h - k) / r
    trace = h + 2 * k
    curvature = ((r**2 * (divergence - trace.diff(r))).diff(r)
                 - 6 * k + 6 * trace) / r**2
    assert sp.expand(curvature) == 0
    # H has only one derivative in the scalar constraint. K and K'
    # must match the zero outer solution to avoid a seam distribution.
    assert all(value.subs(r, 1) == 0 for value in (h, k, k.diff(r)))
    return sp.lambdify(r, (h, 0, k, 0), "mpmath")


def samples(edges, order):
    nodes, weights = mp.gauss_quadrature(order, "legendre")
    for lo, hi in zip(edges[:-1], edges[1:]):
        for x, w in zip(nodes, weights):
            r = (lo + hi + (hi - lo) * x) / 2
            yield r, (hi - lo) * w * r**2 * mp.mpf(2) / 5


def seam_matched_metric(edges, power, order=20):
    """Fit the metric using a C2 quartic master profile with matched seam data."""
    if power == 3:
        return reconstruction(power)
    modes = [(end**2, degree) for end in edges[1:-1] for degree in (3, 4)]
    modes.append((mp.mpf(1), 4))
    def amplitudes(r):
        s = r**2
        radial, angular = [], []
        for knot, degree in modes:
            t = max(0, knot-s)
            f, df, ddf = t**degree, -degree*t**(degree-1), degree*(degree-1)*t**(degree-2)
            k = s*(6*f + 2*s*df)
            radial.append(k + s**2*(14*df + 4*s*ddf))
            angular.append(k)
        return mp.matrix(radial), mp.matrix(angular)

    gram, load = mp.zeros(len(modes)), mp.zeros(len(modes), 1)
    exact = reconstruction(power)
    for r, weight in samples(edges, order):
        h, k = amplitudes(r)
        exact_h, _, exact_k, _ = exact(r)
        gram += weight * (h @ h.T + 2*k @ k.T)
        load += weight * (exact_h*h + 2*exact_k*k)
    coefficients = mp.lu_solve(gram, load)

    def evaluate(r):
        h, k = amplitudes(r)
        return mp.fdot(h, coefficients), 0, mp.fdot(k, coefficients), 0

    return evaluate


def tensor_basis(knots, r, *, left_limit=False):
    s = r**2
    basis, _ = spline_values(knots, s, left_limit=left_limit)
    angular = mp.matrix([[s, 1, 2*s, s*s], [0, mp.mpf(".5"), s/2, 0],
                         [s, -mp.mpf(".5"), 0, 0], [0, mp.mpf(".5"), 0, 0]])
    return mp.matrix([[amplitude * value for value in basis for amplitude in row]
                      for row in angular.tolist()])


def compare(split, outer_split, power):
    edges = [mp.mpf(x.numerator) / x.denominator
             for x in (Fraction(0), Fraction(1, 3), Fraction(2, 3), split, Fraction(1))]
    knots = [edges[0]**2]*5 + [x**2 for x in edges[1:-1] for _ in range(4)] + [edges[-1]**2]*5
    exact = reconstruction(power)
    lapse = knot_lapse_lifts((split, outer_split))
    angular_norm = mp.diag([1, 12, 2, 12])
    size = 4*(len(knots)-5)
    gram, load = mp.zeros(size), mp.zeros(size, 1)
    for r, weight in samples(edges, 30):
        basis = tensor_basis(knots, r)
        dual = basis.T @ angular_norm
        gram += weight * (dual @ basis)
        load += weight * (dual @ mp.matrix(exact(r)))
    coefficients = mp.lu_solve(gram, load)

    def integrate(order):
        direct, projected = mp.zeros(4, 1), mp.zeros(4, 1)
        error, scale = mp.mpf(0), mp.mpf(0)
        for r, weight in samples(edges, order):
            s = r**2
            f, df, ddf = lapse(s)
            rows = mp.matrix([(2*v-4*s*d, v+2*s*d, 2*s*d-v-s*(14*d+4*s*dd), v)
                              for v, d, dd in zip(f, df, ddf)]) @ angular_norm
            metric = mp.matrix(exact(r))
            fit = tensor_basis(knots, r) @ coefficients
            direct += weight * (rows @ metric)
            projected += weight * (rows @ fit)
            delta = fit - metric
            error += weight * (delta.T @ angular_norm @ delta)[0]
            scale += weight * (metric.T @ angular_norm @ metric)[0]
        return direct, projected, mp.sqrt(error / scale)

    direct, reference, fit_error = integrate(30)
    print(f"knots {split}, {outer_split}, power {power}")
    print("relative tensor projection error", mp.nstr(fit_error, 10))
    seam = tensor_basis(knots, edges[-1], left_limit=True) @ coefficients
    print("projected inner seam metric", mp.nstr(seam.T, 8))
    print("exact-data moments", mp.nstr(direct.T, 8))
    print("projected-data moments", mp.nstr(reference.T, 8))
    assert mp.norm(direct) < mp.mpf("1e-45")
    assert mp.norm(reference - direct) < mp.mpf("1e-45")
    for order in (8, 12, 20):
        raw, projected, _ = integrate(order)
        print(f"order {order}: exact-data quadrature error={mp.nstr(mp.norm(raw-direct), 8)}, "
              f"projected-data quadrature error={mp.nstr(mp.norm(projected-reference), 8)}")


if __name__ == "__main__":
    s, f, df, ddf = sp.symbols("s f df ddf")
    half = sp.Rational(1, 2)
    chart = sp.Matrix([[s, 1, 2*s, s*s], [0, half, s*half, 0],
                       [s, -half, 0, 0], [0, half, 0, 0]])
    representative = sp.Matrix([-12*df - 4*s*ddf, 2*f, 4*df, 4*ddf])
    lapse_row = sp.Matrix([2*f - 4*s*df, f + 2*s*df,
                          2*s*df - f - s*(14*df + 4*s*ddf), f])
    assert (chart @ representative - lapse_row).applyfunc(sp.expand) == sp.zeros(4, 1)
    with mp.workdps(55):
        for pair in ((Fraction(5, 6), Fraction(7, 6)), (Fraction(3, 4), Fraction(5, 4))):
            for exponent in (3, 8):
                compare(*pair, exponent)
