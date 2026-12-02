"""Einstein, GHY and real Hayward action for tilted caps in a spherical collar."""

import numpy as np
from numpy.polynomial import Polynomial

from curved_collar_action import (
    curvature_density, integrate, lapse_constraint, radial_ghy, radius_variation, reduced_density, total_action,
)


def boost(x, lapse, cap):
    velocity = lapse(x)*cap.deriv()(x)
    if np.any(np.abs(velocity) >= 1.):
        raise ValueError("The time cap must be spacelike.")
    return np.arctanh(velocity)


def cap_ghy_density(x, lapse, radius, cap, time_orientation):
    """Return the spacelike face density with the minus sign from n squared."""
    n, f, slope = lapse(x), radius(x), cap.deriv()(x)
    rapidity = boost(x, lapse, cap)
    boost_gradient = (lapse.deriv()(x)*slope+n*cap.deriv(2)(x))/(1-(n*slope)**2)
    # sqrt(h) = f**2 / cosh(rapidity). The divergence uses the future
    # directed unit normal before multiplication by time_orientation.
    return -2*time_orientation*f**2*(boost_gradient
                                    +(lapse.deriv()(x)/n+2*radius.deriv()(x)/f)*np.tanh(rapidity))


def joint(x, lapse, radius, cap, radial_orientation, time_orientation):
    """Return the oriented real joint with the orthogonal value set to zero."""
    return 2*radial_orientation*time_orientation*radius(x)**2*boost(x, lapse, cap)


def action_terms(inner, outer, lapse, radius, lower, upper, order=24):
    """Return the bulk, wall, cap, and joint action per unit solid angle."""
    sides = ((-1, inner), (1, outer))
    caps = ((-1, lower), (1, upper))
    bulk = integrate(lambda x: (upper(x)-lower(x))*curvature_density(x, lapse, radius), inner, outer, order)
    walls = sum((upper(x)-lower(x))*radial_ghy(x, lapse, radius, sign) for sign, x in sides)
    cap_action = sum(integrate(lambda x: cap_ghy_density(x, lapse, radius, cap, sign), inner, outer, order)
                     for sign, cap in caps)
    joints = sum(joint(x, lapse, radius, cap, side, sign) for side, x in sides for sign, cap in caps)
    return np.array([bulk, walls, cap_action, joints])


def reduced_tilted_density(x, lapse, radius, lower, upper):
    rapidity = boost(x, lapse, upper)-boost(x, lapse, lower)
    return (upper(x)-lower(x))*reduced_density(x, lapse, radius)+4*radius(x)*radius.deriv()(x)*rapidity


def boost_variation(x, lapse, cap, delta_lapse, delta_cap):
    slope = cap.deriv()(x)
    return (delta_lapse(x)*slope+lapse(x)*delta_cap.deriv()(x))/(1-(lapse(x)*slope)**2)


def variation_density(x, lapse, radius, lower, upper, variations):
    dn, df, dt_lower, dt_upper = variations
    n, f = lapse(x), radius(x)
    lapse_gradient, radius_gradient = lapse.deriv()(x), radius.deriv()(x)
    delta_static = (2*dn(x)*(1+radius_gradient**2)+4*n*radius_gradient*df.deriv()(x)
                    +4*(dn.deriv()(x)*f*radius_gradient+lapse_gradient*df(x)*radius_gradient
                        +lapse_gradient*f*df.deriv()(x)))
    rapidity = boost(x, lapse, upper)-boost(x, lapse, lower)
    delta_rapidity = (boost_variation(x, lapse, upper, dn, dt_upper)
                      -boost_variation(x, lapse, lower, dn, dt_lower))
    return ((dt_upper(x)-dt_lower(x))*reduced_density(x, lapse, radius)+(upper(x)-lower(x))*delta_static
            +4*(df(x)*radius_gradient+f*df.deriv()(x))*rapidity+4*f*radius_gradient*delta_rapidity)


def radial_momenta(x, lapse, radius, lower, upper):
    """Radial boundary coefficients for N, f, T_lower and T_upper."""
    n, f, fp = lapse(x), radius(x), radius.deriv()(x)
    thickness = upper(x)-lower(x)
    rapidity = boost(x, lapse, upper)-boost(x, lapse, lower)
    lower_norm = 1-(n*lower.deriv()(x))**2
    upper_norm = 1-(n*upper.deriv()(x))**2
    return np.array([4*thickness*f*fp, 4*thickness*(n*fp+lapse.deriv()(x)*f)+4*f*rapidity,
                     -4*n*f*fp/lower_norm, 4*n*f*fp/upper_norm])


def bulk_variations(x, lapse, radius, lower, upper):
    """Euler coefficients of the reduced action in the same field order."""
    n, dn = lapse(x), lapse.deriv()(x)
    f, df, ddf = radius(x), radius.deriv()(x), radius.deriv(2)(x)
    thickness, thickness_gradient = upper(x)-lower(x), upper.deriv()(x)-lower.deriv()(x)
    source, source_gradient = n*f*df, dn*f*df+n*(df**2+f*ddf)
    lower_slope, upper_slope = lower.deriv()(x), upper.deriv()(x)
    lower_v, upper_v = n*lower_slope, n*upper_slope
    lower_dv = dn*lower_slope+n*lower.deriv(2)(x)
    upper_dv = dn*upper_slope+n*upper.deriv(2)(x)
    lower_norm, upper_norm = 1-lower_v**2, 1-upper_v**2
    boost_gradient = upper_dv/upper_norm-lower_dv/lower_norm
    static = reduced_density(x, lapse, radius)
    d_lower = -static+4*(source_gradient/lower_norm+2*source*lower_v*lower_dv/lower_norm**2)
    d_upper = static-4*(source_gradient/upper_norm+2*source*upper_v*upper_dv/upper_norm**2)
    return np.array([thickness*lapse_constraint(x, radius)+4*f*df*(upper_slope/upper_norm
                                                                 -lower_slope/lower_norm-thickness_gradient),
                     thickness*radius_variation(x, lapse, radius)-4*thickness_gradient*(n*df+dn*f)-4*f*boost_gradient,
                     d_lower, d_upper])


def rounded_cap(left, right, inner, outer):
    """Join two cap graphs with their face data using a local Hermite segment."""
    z = Polynomial([0., 1.])
    width = outer-inner
    interpolant = ((2*z**3-3*z**2+1)*left(inner)+(-2*z**3+3*z**2)*right(outer)
                   +(z**3-2*z**2+z)*width*left.deriv()(inner)
                   +(z**3-z**2)*width*right.deriv()(outer))
    return Polynomial(interpolant.coef, domain=[inner, outer], window=[0., 1.])


def check():
    inner, seam, outer = -0.23, 0.04, 0.31
    lapse = Polynomial([1.2, 0.3, -0.08])
    radius = Polynomial([1.0, 0.7, -0.2, 0.09])
    lower = Polynomial([-0.4, -0.20, 0.08])
    upper = Polynomial([0.7, 0.32, -0.10, 0.06])
    geometry = lapse, radius, lower, upper
    full = action_terms(inner, outer, *geometry).sum()
    split = action_terms(inner, seam, *geometry)+action_terms(seam, outer, *geometry)
    reduced = integrate(lambda x: reduced_tilted_density(x, *geometry), inner, outer, 24)
    np.testing.assert_allclose([split.sum(), reduced], full, rtol=0, atol=5e-14)
    np.testing.assert_allclose(action_terms(inner, outer, *geometry, order=12),
                               action_terms(inner, outer, *geometry, order=32), rtol=0, atol=5e-14)
    np.testing.assert_allclose(action_terms(inner, outer, lapse, radius, -upper, -lower),
                               action_terms(inner, outer, *geometry), rtol=0, atol=5e-14)
    reflection = Polynomial([0., -1.])
    np.testing.assert_allclose(action_terms(-outer, -inner, *(field(reflection) for field in geometry)),
                               action_terms(inner, outer, *geometry), rtol=0, atol=5e-14)
    static_caps = Polynomial([0.]), Polynomial([1.3])
    np.testing.assert_allclose(action_terms(inner, outer, lapse, radius, *static_caps).sum(),
                               1.3*total_action(inner, outer, lapse, radius), rtol=0, atol=5e-14)

    half_width = 1/8
    fixed_action = action_terms(-half_width, half_width, *geometry).sum()
    fixed_split = (action_terms(-half_width, 0., *geometry)+action_terms(0., half_width, *geometry)).sum()
    np.testing.assert_allclose(fixed_split, fixed_action, rtol=0, atol=5e-14)

    center = reduced_tilted_density(0., *geometry)
    thin_errors = [abs(action_terms(-width/2, width/2, *geometry).sum()/width-center)
                   for width in (0.2, 0.1, 0.05, 0.025)]
    np.testing.assert_allclose(np.array(thin_errors[1:])/thin_errors[:-1], 0.25, rtol=0.01, atol=0.)

    variations = (Polynomial([0.15, -0.10]), Polynomial([-0.07, 0.13, -0.05]),
                  Polynomial([0.04, 0.09]), Polynomial([0.12, -0.17, 0.21]))
    step = 2e-5
    minus, plus = (tuple(field+sign*step*delta for field, delta in zip(geometry, variations))
                   for sign in (-1, 1))

    def derivative(lo, hi):
        return (action_terms(lo, hi, *plus)-action_terms(lo, hi, *minus)).sum()/(2*step)

    expected = integrate(lambda x: variation_density(x, *geometry, variations), inner, outer, 24)
    measured = derivative(inner, outer)
    bulk = integrate(lambda x: np.sum(bulk_variations(x, *geometry)*[v(x) for v in variations], axis=0), inner, outer, 24)
    boundary = sum(sign*(radial_momenta(x, *geometry) @ [v(x) for v in variations])
                   for sign, x in ((-1, inner), (1, outer)))
    np.testing.assert_allclose([measured, derivative(inner, seam)+derivative(seam, outer), bulk+boundary],
                               expected, rtol=0, atol=8e-10)

    # Tilt the top graph while keeping its intersection times and areas fixed.
    # Omitting the joints leaves a spurious variation of the face normals.
    tilt = Polynomial([-inner, 1])*Polynomial([outer, -1])
    delta_terms = (action_terms(inner, outer, lapse, radius, lower, upper+step*tilt)
                   -action_terms(inner, outer, lapse, radius, lower, upper-step*tilt))/(2*step)
    delta_joint = sum(2*sign*radius(x)**2*boost_variation(x, lapse, upper, Polynomial([0.]), tilt)
                      for sign, x in ((-1, inner), (1, outer)))
    slope_expected = integrate(lambda x: variation_density(x, *geometry, (Polynomial([0.]),)*3+(tilt,)),
                               inner, outer, 24)
    np.testing.assert_allclose([delta_terms.sum(), delta_terms[3]], [slope_expected, delta_joint],
                               rtol=0, atol=8e-10)
    assert abs(delta_terms[:3].sum()-slope_expected) > 0.1

    # A continuous cap with a slope jump has a genuine cap-cap joint. Verify
    # its coefficient with a shrinking smooth cap instead of inserting a
    # second copy of the mixed-wall joint formula into the reference.
    right_upper = upper+0.19*Polynomial([-seam, 1.])
    sharp = (action_terms(inner, seam, *geometry)+action_terms(seam, outer, lapse, radius, lower, right_upper)).sum()
    kink = 2*radius(seam)**2*(boost(seam, lapse, upper)-boost(seam, lapse, right_upper))
    assert abs(kink) > 0.1
    errors = []
    for width in (0.08, 0.04, 0.02, 0.01):
        lo, hi = seam-width/2, seam+width/2
        rounded = rounded_cap(upper, right_upper, lo, hi)
        smooth = sum(action_terms(a, b, lapse, radius, lower, cap).sum()
                     for a, b, cap in ((inner, lo, upper), (lo, hi, rounded), (hi, outer, right_upper)))
        errors.append(abs(smooth-sharp))
    assert all(new < 0.6*old for old, new in zip(errors, errors[1:]))
    assert errors[-1] < 0.02*abs(kink)
    return full, abs(split.sum()-full), abs(measured-expected), delta_joint, kink, errors, thin_errors, fixed_action


if __name__ == "__main__":
    action, sewing_defect, variation_defect, joint_variation, kink, errors, thin_errors, fixed_action = check()
    print(f"Normalized tilted-collar action {action:.12g}")
    print(f"Smooth sewing defect {sewing_defect:.3e}")
    print(f"First-variation defect {variation_defect:.3e}")
    print(f"Joint variation at fixed times and areas {joint_variation:.9g}")
    print(f"Cap-cap joint {kink:.9g}")
    print("Rounded-kink errors", *(f"{error:.3e}" for error in errors))
    print("Thin-collar errors", *(f"{error:.3e}" for error in thin_errors))
    print(f"Action at collar half-width 1/8 {fixed_action:.12g}")
