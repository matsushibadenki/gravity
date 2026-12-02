"""Classical Einstein and GHY control on a curved spherical radial collar."""

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss


def integrate(density, inner, outer, order=12):
    nodes, weights = leggauss(order)
    midpoint = (inner+outer)/2
    half_width = (outer-inner)/2
    return half_width*(weights @ density(midpoint+half_width*nodes))


def curvature_density(x, lapse, radius):
    """Return N f^2 R for ds^2 = N^2 dτ^2 + dx^2 + f^2 dΩ^2."""
    n, f = lapse(x), radius(x)
    dn, df = lapse.deriv()(x), radius.deriv()(x)
    return 2*n*(1-df**2)-4*n*f*radius.deriv(2)(x)-4*dn*f*df-2*lapse.deriv(2)(x)*f**2


def radial_ghy(x, lapse, radius, orientation):
    """Return 2 sqrt(h) K per unit time and solid angle with the outward normal."""
    f = radius(x)
    return 2*orientation*(lapse.deriv()(x)*f**2+2*lapse(x)*f*radius.deriv()(x))


def collar_action(inner, outer, lapse, radius):
    """Compute the Einstein bulk and radial Dirichlet face terms separately."""
    bulk = integrate(lambda x: curvature_density(x, lapse, radius), inner, outer)
    faces = radial_ghy(inner, lapse, radius, -1), radial_ghy(outer, lapse, radius, 1)
    return bulk, faces


def reduced_density(x, lapse, radius):
    df = radius.deriv()(x)
    return 2*lapse(x)*(1+df**2)+4*lapse.deriv()(x)*radius(x)*df


def lapse_constraint(x, radius):
    """Return f^2 times the intrinsic scalar curvature of a static time slice."""
    return 2*(1-radius.deriv()(x)**2)-4*radius(x)*radius.deriv(2)(x)


def radius_variation(x, lapse, radius):
    """Return the bulk variation with respect to the areal radius."""
    return -4*(lapse(x)*radius.deriv(2)(x)+lapse.deriv()(x)*radius.deriv()(x)+lapse.deriv(2)(x)*radius(x))


def dirichlet_momenta(x, lapse, radius):
    f, df = radius(x), radius.deriv()(x)
    return np.array([4*f*df, 4*(lapse(x)*df+lapse.deriv()(x)*f)])


def total_action(inner, outer, lapse, radius):
    bulk, faces = collar_action(inner, outer, lapse, radius)
    return bulk+sum(faces)


def check():
    lapse = Polynomial([1.2, 0.3, -0.08])
    radius = Polynomial([1.0, 0.7, -0.2, 0.09])
    inner, seam, outer = -0.23, 0.04, 0.31
    full = total_action(inner, outer, lapse, radius)
    reduced = integrate(lambda x: reduced_density(x, lapse, radius), inner, outer)
    left = total_action(inner, seam, lapse, radius)
    right = total_action(seam, outer, lapse, radius)
    np.testing.assert_allclose([reduced, left+right], full, rtol=0, atol=3e-14)

    # Test the lapse constraint with fixed induced data on both faces.
    shift = Polynomial([-inner, 1])*Polynomial([outer, -1])
    delta = 2e-5
    measured = (total_action(inner, outer, lapse+delta*shift, radius)
                -total_action(inner, outer, lapse-delta*shift, radius))/(2*delta)
    expected = integrate(lambda x: shift(x)*lapse_constraint(x, radius), inner, outer)
    np.testing.assert_allclose(measured, expected, rtol=0, atol=2e-10)

    # Vary both induced fields on the curved reference. Separate the analytic
    # bulk response from the oriented endpoint response.
    variations = Polynomial([0.4, 0.8]), Polynomial([0.2, -0.3])
    expected = integrate(lambda x: variations[0](x)*lapse_constraint(x, radius)
                         +variations[1](x)*radius_variation(x, lapse, radius), inner, outer)
    expected += sum(sign*(dirichlet_momenta(x, lapse, radius) @ np.array([v(x) for v in variations]))
                   for sign, x in ((-1, inner), (1, outer)))
    measured = (total_action(inner, outer, lapse+delta*variations[0], radius+delta*variations[1])
                -total_action(inner, outer, lapse-delta*variations[0], radius-delta*variations[1]))/(2*delta)
    np.testing.assert_allclose(measured, expected, rtol=0, atol=2e-10)

    center = reduced_density(0., lapse, radius)
    widths = (0.2, 0.1, 0.05, 0.025)
    errors = [abs(total_action(-d/2, d/2, lapse, radius)/d-center) for d in widths]
    np.testing.assert_allclose(np.array(errors[1:])/errors[:-1], 0.25, rtol=0.007, atol=0)
    return full, abs(left+right-full), errors


if __name__ == "__main__":
    action, seam_error, thickness_errors = check()
    print(f"Normalized collar action {action:.12g}")
    print(f"Split action defect {seam_error:.3e}")
    print("Thin-collar errors", *(f"{error:.3e}" for error in thickness_errors))
