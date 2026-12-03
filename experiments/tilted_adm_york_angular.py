"""Physical high-angular-frequency modes of the flat York annulus."""

import numpy as np
from scipy.optimize import root
from scipy.special import hankel2e, jve

from tilted_adm_york_wall import CENTER, master_rows
from tilted_collar_angular_domain import CAP_TIMES, HALF_WIDTH


# Simple Airy root for the interior York cavity. See Liu et al.,
# https://arxiv.org/html/2505.20410v2, equations (40)--(42).
AIRY_ROOT = -.067424262+.427904905j


def angular_polynomials(ell, z):
    """The York boundary row acting on the value and first radial jet."""
    lam = ell*(ell+1)
    delta = z*z-lam
    return lam-4-2*delta, 2*delta*delta+4*delta+lam


def reconstructed_pressure(ell, r, time_rate, value, derivative):
    """Bare induced metric, displacement and mean curvature in the even sector."""
    lam = ell*(ell+1)
    x = (r*time_rate)**2
    rr = value/r**3
    angular = -rr/2
    shear = ((lam+2*x)*value+2*r*derivative)/(lam*(lam-2)*r**3)
    tangent = -r*shear/2
    clock = r*time_rate*tangent
    conformal = time_rate*clock
    displacement = r*(conformal-angular/2)+lam*tangent/2
    fixed = (r*derivative+value)/(2*r**4)
    varied = fixed+(time_rate**2+(lam-2)/r**2)*displacement
    return varied, conformal


def check_pressure_row(walls):
    for ell in (2, 3, 17, 256):
        rate = (.17+.83j)*ell
        value = np.array([.28, -.31])
        derivative = np.array([.17, .43])
        lam = ell*(ell+1)
        a, b = angular_polynomials(ell, 1j*rate*walls)
        measured, conformal = reconstructed_pressure(ell, walls, rate, value, derivative)
        predicted = -rate**2*(a*walls*derivative+b*value)/(2*lam*(lam-2)*walls**2)
        np.testing.assert_allclose(measured, predicted, rtol=3e-11, atol=3e-12)
        assert np.linalg.norm(conformal) > 0
        if ell == 2:
            np.testing.assert_allclose((a*walls*derivative+b*value)/2,
                                       master_rows(walls, rate, value, derivative), atol=3e-12, rtol=2e-12)


def scaled_wall_pencil(ell, omega, walls):
    """Two independent waves without the exponential conditioning of raw Bessel columns."""
    z = omega*walls
    order = ell+.5
    a, b = angular_polynomials(ell, z)
    # Use z J'_nu = nu J_nu - z J_(nu+1) on both columns.
    left = jve(order, z)
    right = hankel2e(order, z)
    dj = (ell+1)*left-z*jve(order+1, z)
    dh = (ell+1)*right-z*hankel2e(order+1, z)
    j, h = a*dj+b*left, a*dh+b*right
    # The J wave is tied to the outer turning point and H2 to the inner
    # wall. Normalize each at its anchor, preserving the two-wall zeros.
    norm_j, norm_h = abs(left[1]), abs(right[0])
    scale_j = np.exp(abs(z.imag)-abs(z[1].imag))/norm_j
    scale_h = np.exp(-1j*(z-z[0]))/norm_h
    pencil = np.stack((j*scale_j, h*scale_h), axis=1)
    # r*j_l is proportional to sqrt(r)*J_(l+1/2). Common constants
    # cancel from the two boundary rows and the radial profile.
    values = np.sqrt(walls[:, None])*np.stack((left*scale_j, right*scale_h), axis=1)
    slopes = np.stack((dj*scale_j, dh*scale_h), axis=1)/np.sqrt(walls[:, None])
    return pencil, values, slopes


def outer_branch(walls, ell):
    """Follow the inner-facing outer-wall pole into the exact two-wall annulus."""
    guess = (ell+.5-AIRY_ROOT*(ell/2)**(1/3))/walls[1]

    def residual(x, coupled):
        omega = complex(*x)
        pencil, _, _ = scaled_wall_pencil(ell, omega, walls)
        # Eliminate the inner row. A residual scaled by the norm of the
        # outer row itself becomes unusable as the second wave decays.
        inner = pencil[1, 1]*pencil[0, 0]/pencil[0, 1] if coupled else 0.
        value = (pencil[1, 0]-inner)/ell**3
        return [value.real, value.imag]

    single = root(residual, (guess.real, guess.imag), args=(False,), tol=1e-11)
    np.testing.assert_allclose(single.fun, 0., atol=3e-10, rtol=0)
    both = root(residual, single.x, args=(True,), tol=1e-11)
    np.testing.assert_allclose(both.fun, 0., atol=3e-10, rtol=0)
    omega = complex(*both.x)
    pencil, values, slopes = scaled_wall_pencil(ell, omega, walls)
    mode = np.array([pencil[0, 1], -pencil[0, 0]])/np.linalg.norm(pencil[0])
    phi = values @ mode
    normalized_residual = np.linalg.norm((pencil @ mode)/[ell**4, ell**3])
    assert normalized_residual < 4e-10
    pressure, surface_size = reconstructed_pressure(ell, walls, 1j*omega, phi, slopes @ mode)
    assert np.linalg.norm(pressure)/(1+abs(omega)**2*np.linalg.norm(surface_size)) < 2e-9
    assert abs(surface_size[-1]) > 1e-4
    # R^(1)_trtr = omega^2 phi/(2 r^3) in the synchronous physical
    # reconstruction. It is gauge invariant because the background is flat.
    curvature_ratio = abs(phi[0]/phi[1])*(walls[1]/walls[0])**3
    assert omega.imag < 0 and abs(phi[1]) > .1
    return omega, abs(omega-complex(*single.x)), curvature_ratio, normalized_residual


def static_even_gap(walls, ell):
    """Static vacuum reconstruction without dividing a frequency row by omega."""
    # The potential is A r^ell + B r^(-ell-1). With the conformal wall
    # pullback, delta K = (2 ell(ell+1)-2) U/r - U'.
    # Divide each column by its largest boundary value.
    ratio = walls[0]/walls[1]
    row = np.array([[ratio**(ell-1), 1.], [1., ratio**(ell+2)]])
    return np.linalg.svd(row, compute_uv=False)[-1]


def check():
    walls = CENTER+HALF_WIDTH*np.array([-1., 1.])
    check_pressure_row(walls)
    orders = np.array([24, 48, 96, 192, 384, 768, 1536, 3072])
    rows = [outer_branch(walls, ell) for ell in orders]
    frequencies = np.array([row[0] for row in rows])
    scaled = -frequencies.imag*walls[1]/(orders/2)**(1/3)
    gain = np.exp(-frequencies.imag*(CAP_TIMES[-1]-CAP_TIMES[0]))
    assert np.all(np.diff(gain) > 0)
    assert abs(scaled[-1]-AIRY_ROOT.imag) < .015
    assert rows[-1][2] < rows[0][2]*1e-15
    # Away from the turning point, the inner-to-outer ratio carries the
    # Debye barrier exponent. This separates angular localization from
    # under-resolution of the radial annulus.
    ratio = walls[0]/walls[1]
    barrier = np.arccosh(1/ratio)-np.sqrt(1-ratio**2)
    observed = -np.log(rows[-1][2])/orders[-1]
    assert abs(observed-barrier)/barrier < .1
    assert min(static_even_gap(walls, ell) for ell in np.r_[2, orders]) > .16
    return orders, rows, scaled, gain


if __name__ == "__main__":
    orders, rows, scaled, gain = check()
    for ell, (omega, shift, localization, residual), unit, factor in zip(orders, rows, scaled, gain):
        print(f"ell={ell:4d} omega={omega:.9g} scaled growth={unit:.7f} gain={factor:.7g} "
              f"two-wall shift={shift:.3g} curvature ratio={localization:.3g} wall residual={residual:.3g}")
