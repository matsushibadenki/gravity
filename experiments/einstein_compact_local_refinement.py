"""Refine the master displacement and audit the shift of a fixed ADM momentum."""

import argparse
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import BSpline

from einstein_compact_master_momentum import R, compact_master_fields, compact_spline_knots, compact_support
from einstein_compact_phase_audit import compatible_spline_momentum, multiplier_solution
from einstein_multiplier_precision import smearing_lifts


def radial_rule(edges, order):
    nodes, weights = leggauss(order)
    edges = np.array(sorted(set(edges)))
    left, right = edges[:-1, None], edges[1:, None]
    return ((left + right + (right-left)*nodes)/2).ravel(), ((right-left)*weights/2).ravel()


def spline_space(knots, degree, zero_modes=0):
    count = len(knots)-degree-1
    return BSpline(knots, np.eye(count)[:, :count-zero_modes], degree, extrapolate=False)


def evaluate(spline, s, derivative=0):
    return np.nan_to_num(spline(s, nu=derivative), nan=0.)


def weighted_fit(basis, target, weights):
    root = np.sqrt(weights)
    return np.linalg.lstsq(root[:, None]*basis, root*target, rcond=None)[0]


def relative_norm(error, reference, weights):
    return np.linalg.norm(np.sqrt(weights)*error)/np.linalg.norm(np.sqrt(weights)*reference)


def smooth_packet(radius):
    lower, upper = map(float, compact_support("smooth"))
    inside = (lower < radius) & (radius < upper)
    fields = np.zeros((3, len(radius)))
    fields[:, inside] = sp.lambdify(R, compact_master_fields(), "numpy", cse=True)(radius[inside])
    return fields


def fixed_momenta(archive, edges):
    """Recover the strong scalar splines from the canonical common-chart archive."""
    radius, weights = radial_rule([*edges, *np.arange(1, 32)/32], 32)
    spline = spline_space(compact_spline_knots(edges, 1), 4, 2)
    modes = radius[:, None]**3*evaluate(spline, radius**2)
    cholesky = np.linalg.cholesky(modes.T @ (weights[:, None]*modes))
    exact_momentum = 3*smooth_packet(radius)[1]/8
    norm = np.linalg.norm(np.sqrt(weights)*exact_momentum)
    projected = np.linalg.solve(cholesky, modes.T @ (weights*exact_momentum))/norm

    for gauge in ("average", "inner"):
        def data(name):
            return archive[f"{gauge}_{name}"]

        basis, target = data("compact_strong_momentum_basis"), data("compact_strong_momentum_target")
        np.testing.assert_allclose(target, projected, atol=2e-12, rtol=0.)
        rows, charges = data("rows_0"), data("compact_frame_charge_indices")
        canonical, _, _ = compatible_spline_momentum(rows, charges, basis, target)
        coefficients = np.linalg.lstsq(basis, canonical, rcond=None)[0]
        physical = BSpline(spline.t, spline.c @ np.linalg.solve(cholesky.T, coefficients)*norm,
                           spline.k, extrapolate=False)
        canonical[charges] += np.linalg.lstsq(rows[:, charges], -rows@canonical, rcond=1e-10)[0]
        np.testing.assert_allclose(rows@canonical, 0., atol=1e-12, rtol=0.)

        inverse, _, _ = multiplier_solution(rows, data("flow"), float(data("compact_multiplier_cutoff")))
        velocity = data("drift") @ canonical
        velocity -= data("flow") @ inverse @ rows @ velocity
        nodes, node_weights = leggauss(10)
        sample = ((2*np.arange(8)[:, None]+1+nodes)/16).ravel()
        interior = np.tile(np.sqrt(node_weights/16), 8)*8/3*sample**3*evaluate(physical, sample**2)
        field_count = int(data("compact_field_count"))
        expected = np.pad(interior, (0, field_count-len(interior)))
        measured = data("compact_observations")[:field_count] @ velocity
        error = np.linalg.norm(expected-measured)/np.linalg.norm(expected)
        yield gauge, physical, error


def spatial_force_moments(radius, weights, value, first, second, tests):
    """Vary the inner ADM spatial form against compact scalar-constraint solutions."""
    # For Regge–Wheeler metric amplitudes h,k, r*k'-h=2*k-6*Psi/r.
    # Use the algebraic cancellation before quadrature to avoid third derivatives.
    s = radius**2
    field = radius**3*value
    k = 2*s*(s*first+3*value)
    h = k + s*s*(14*first+4*s*second)
    test, test_k, test_h = tests
    difference, test_difference = 2*k-6*field/radius, 2*test_k-6*test/radius[:, None]
    integrand = difference[:, None]*test_difference + 2*(h[:, None]*test_k+k[:, None]*test_h)
    return weights @ integrand / 16


def displacement_sweep(edges, momentum, panels, order):
    lower, upper = map(float, compact_support("smooth"))
    terms = [R**3*(1-R)**3*sp.legendre(i, 2*R-1) for i in range(8)]
    test_jets = sp.lambdify(R, (terms, [term.diff(R) for term in terms],
                                [term.diff(R, 2) for term in terms]), "numpy", cse=True)

    for count in panels:
        knots = sorted(set(edges) | (set(np.linspace(lower, upper, count+1)) if count else set()))
        spline = spline_space(compact_spline_knots(knots, 3), 4, 4)
        cuts = [*knots, *np.arange(1, 32)/32]
        radius, weights = radial_rule(cuts, order)
        coefficients = weighted_fit(radius[:, None]**3*evaluate(spline, radius**2),
                                    smooth_packet(radius)[0], weights)

        radius, weights = radial_rule(cuts, 2*order)
        s = radius**2
        exact, smooth_velocity, acceleration = smooth_packet(radius)
        value, first, second = (evaluate(spline, s, j) @ coefficients for j in range(3))
        displacement = radius**3*value
        lifted_p = radius**3*evaluate(momentum, s)
        lifted_acceleration = radius**3*(14*first+4*s*second)
        test, derivative, derivative2 = (np.asarray(jet).T for jet in test_jets(radius))
        r = radius[:, None]
        test_k = derivative+3*test/r
        test_h = 6*test/r-2*test_k+r*derivative2+3*derivative-3*test/r
        lower_gram = np.linalg.cholesky(test.T @ (weights[:, None]*test))
        moment = np.linalg.solve(lower_gram, spatial_force_moments(radius, weights, value, first, second,
                                                                  (test, test_k, test_h)))
        reference = np.linalg.solve(lower_gram, (3/8)*(test.T @ (weights*acceleration)))
        predicted = np.linalg.solve(lower_gram, (3/8)*(test.T @ (weights*lifted_acceleration)))
        agreement = np.linalg.norm(moment-predicted)/np.linalg.norm(reference)

        pairing = .8*np.dot(weights*displacement, lifted_p)
        fixed_limit = .8*np.dot(weights*exact, lifted_p)
        smooth_pairing = .3*np.dot(weights*exact, smooth_velocity)
        yield (count, len(coefficients), relative_norm(displacement-exact, exact, weights),
               relative_norm(lifted_acceleration-acceleration, acceleration, weights),
               np.linalg.norm(moment-reference)/np.linalg.norm(reference), agreement,
               pairing, pairing-fixed_limit, fixed_limit-smooth_pairing)


def shift_gradient(s, tangential, d_tangential, radial, d_radial):
    return np.array((2*tangential+4*s*d_tangential+6*s*radial+4*s*s*d_radial,
                     tangential+s*d_tangential+s*radial, -tangential+2*s*radial, tangential))


def master_shift_jets(s, f, df, ddf):
    return (8/3*s*f, 8/3*(f+s*df), -8/3*(3*f+s*df), -8/3*(4*df+s*ddf))


def velocity_jumps(momentum):
    """Return the knot jumps of the master metric velocity and its shift."""
    knots = np.unique(momentum.t)[1:]
    sides = np.stack((np.nextafter(knots, -np.inf), np.nextafter(knots, np.inf)))
    f, df, ddf = (evaluate(momentum, sides, j) for j in range(3))
    s = sides
    k = (16/3)*s*(s*df+3*f)
    master = k + (8/3)*s*s*(14*df+4*s*ddf)
    shift = shift_gradient(s, *master_shift_jets(s, f, df, ddf))[0]
    return (np.diff(master, axis=0)[0], np.diff(shift, axis=0)[0])


def shift_sweep(edges, momentum, order):
    """Use zero seam and wall data for both the production and matched shifts."""
    with mp.workdps(30):
        production = smearing_lifts(3, rational_mesh=True)
        cuts = [*edges, *(j/3 for j in range(7))]
        radius, weights = radial_rule(cuts, order)
        s = radius**2
        f, df, ddf = (evaluate(momentum, s, j) for j in range(3))
        exact = master_shift_jets(s, f, df, ddf)
        tensors = shift_gradient(s, *exact)
        tensor_weights = (np.array([1, 12, 2, 12])[:, None]*s*weights).ravel()
        jets = np.array([[np.asarray(list(row)[2:], dtype=float) for row in production(mp.mpf(x))[3:]]
                         for x in s]).transpose(1, 0, 2)

    def project(space):
        gradients = shift_gradient(s[:, None], *space).reshape(4*len(s), -1)
        coefficients = weighted_fit(gradients, tensors.ravel(), tensor_weights)
        residual = relative_norm(gradients@coefficients-tensors.ravel(), tensors.ravel(), tensor_weights)
        return (residual, relative_norm(space[0]@coefficients-exact[0], exact[0], weights),
                relative_norm(space[2]@coefficients-exact[2], exact[2], weights))

    tangent, radial = matched_shift_splines(edges)
    f_modes, df_modes = (evaluate(tangent, s, j) for j in (0, 1))
    g_modes, dg_modes = (evaluate(radial, s, j) for j in (0, 1))
    f_zero, g_zero = np.zeros_like(f_modes), np.zeros_like(g_modes)
    matched = (np.c_[f_modes, g_zero], np.c_[df_modes, g_zero], np.c_[f_zero, g_modes], np.c_[f_zero, dg_modes])
    return project(jets), project(matched)


def matched_shift_splines(edges):
    bounds = np.array(edges[:-1])**2
    return tuple(spline_space(np.r_[[bounds[0]]*(degree+1), np.repeat(bounds[1:-1], degree-continuity),
                                  [bounds[-1]]*(degree+1)], degree, zero_modes)
                 for degree, continuity, zero_modes in ((5, 1, 2), (4, 0, 1)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="common-chart archive built with --strong-compact-lift")
    parser.add_argument("--inner-knots", nargs="+", type=Fraction, required=True)
    parser.add_argument("--panels", nargs="+", type=int, default=(0, 8, 16, 32, 64, 128))
    parser.add_argument("--order", type=int, default=16)
    args = parser.parse_args()
    edges = list(map(float, args.inner_knots))
    if len(edges) < 3 or edges != sorted(set(edges)) or edges[0] != 0 or edges[-1] != 1:
        parser.error("Supply the increasing inner tensor knots from 0 to 1")
    if edges[-2] <= float(compact_support("smooth")[1]) or args.order < 8 or min(args.panels) < 0:
        parser.error("The spline cutoff must clear the packet support, and quadrature order must be at least eight")
    with np.load(args.archive, allow_pickle=False) as archive:
        for gauge, momentum, defect in fixed_momenta(archive, edges):
            production, matched = shift_sweep(edges, momentum, args.order)
            master_jump, shift_jump = velocity_jumps(momentum)
            print(f"{gauge}: archived ADM kinetic velocity relative error={defect:.9g}")
            print(f"{gauge}: shift errors (tensor, tangential, radial) "
                  f"production={production}, matched={matched}")
            print(f"{gauge}: max radial metric velocity jump={np.max(np.abs(master_jump)):.9g}, "
                  f"max after adding the matched shift={np.max(np.abs(master_jump+shift_jump)):.9g}")
            print("panels modes displacement L2_force weak_ADM_force ADM_master_agreement "
                  "pairing pairing_error_at_fixed_P fixed_P_bias")
            for count, modes, *values in displacement_sweep(edges, momentum, args.panels, args.order):
                print(count, modes, *(f"{value:.9g}" for value in values))


if __name__ == "__main__":
    main()
