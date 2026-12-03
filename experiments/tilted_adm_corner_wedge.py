"""Independent local heat check for the leading tilted scalar joint terms."""

import numpy as np
from scipy.integrate import quad
from scipy.special import ive

from tilted_adm_elastic_walls import WALLS
from tilted_adm_proper_time_ghost import SUBCRITICAL
from tilted_adm_proper_time_reference import dirichlet_coefficients


def wedge_sum(angle, cutoff, mixed=False):
    """Radial Gaussian trace of a sector, summed after the Bessel Laplace transform."""
    a = np.arccosh(1+cutoff)
    spacing = np.pi/angle
    start = .5 if mixed else 1.
    return np.exp(-start*spacing*a)/(2*np.sinh(a)*(-np.expm1(-spacing*a)))


def corner_coefficient(angle, mixed=False):
    spacing = np.pi/angle
    return -(spacing+2/spacing)/48 if mixed else (spacing-1/spacing)/24


def wedge_remainder(angle, cutoff, mixed=False):
    volume = angle/(4*np.pi*cutoff)
    wall = 0. if mixed else -1/(4*np.sqrt(2*cutoff))
    return wedge_sum(angle, cutoff, mixed)-volume-wall


def bessel_integral(angle, cutoff, mixed):
    """Numerically integrate the scaled sector heat kernel prior to summing its transform."""
    start = .5 if mixed else 1.
    orders = (start+np.arange(120))*np.pi/angle

    def integrand(u):
        return .5*np.exp(-cutoff*u)*np.sum(ive(orders, u))

    return quad(integrand, 0., 42/cutoff, epsabs=3e-11, epsrel=3e-11)[0]


def tilt_result(beta):
    """Local scalar joint area term and the intrinsic product logarithm."""
    r = WALLS
    sphere_area = 4*np.pi*r*r
    # Each wall has opposite angle shifts at the two caps. Euclidean real
    # tilt gives arctan(b); analytic continuation replaces it by i artanh(beta).
    real_angles = np.pi/2+np.array([-1, 1])*np.arctan(beta)
    continued_angles = np.pi/2+1j*np.array([-1, 1])*np.arctanh(beta)
    real_pair = corner_coefficient(real_angles).sum()
    continued_pair = corner_coefficient(continued_angles).sum()
    assert abs(continued_pair.imag) < 1e-14
    area = sphere_area.sum()*continued_pair.real/(4*np.pi)
    intrinsic_log = 2*continued_pair.real/3
    # The product model supplies only the intrinsic curvature of a sphere.
    # Compare with the exact warped-shell result in the orthogonal limit.
    return real_pair, continued_pair.real, area, intrinsic_log


def oblique_indicial_check():
    """Local Dirichlet-cap ghost exponents for the subcritical oblique wall."""
    speeds = (0., SUBCRITICAL)
    lowest = []
    errors = []
    for beta in (.25, -.4):
        for speed in speeds:
            exponents = []
            for wall in (-1, 1):
                for cap in (-1, 1):
                    angle = np.pi/2+1j*wall*cap*np.arctanh(beta)
                    root = (np.pi/2+1j*cap*np.arctanh(speed))/angle
                    # f=sin(z theta) solves f''+z^2 f=0 and the cap Dirichlet
                    # condition. The wall derivative includes i*c*partial_r.
                    defect = np.cos(root*angle)+1j*cap*speed*np.sin(root*angle)
                    exponents.append(root.real)
                    errors.append(abs(defect))
            lowest.append((beta, speed, min(exponents), max(exponents)))
    assert max(errors) < 1e-14
    assert min(entry[2] for entry in lowest) > .8
    return lowest, max(errors)


def check():
    discrepancies, integral_errors = [], []
    cuts = np.array([2e-3, 5e-4, 1.25e-4, 3.125e-5])
    for angle in (np.pi/3, np.pi/2, np.pi/2-np.arctan(.4), np.pi/2+np.arctan(.4)):
        for mixed in (False, True):
            analytic = corner_coefficient(angle, mixed)
            values = np.array([wedge_remainder(angle, cut, mixed) for cut in cuts])
            # The smooth weighted-subtraction remainder starts at sqrt(cut).
            fine = 2*values[1:]-values[:-1]
            if mixed:
                fine = (4*values[1:]-values[:-1])/3
            extrapolated = (4*fine[-1]-fine[-2])/3
            discrepancies.append(abs(extrapolated-analytic))
            integral_errors.append(abs(bessel_integral(angle, .17, mixed)-wedge_sum(angle, .17, mixed)))
    assert max(discrepancies) < 2e-6 and max(integral_errors) < 2e-9
    tilted = [tilt_result(beta) for beta in (0., .25, -.4)]
    warped_zero = -np.sqrt(np.pi)*dirichlet_coefficients(WALLS)[3]/(4*np.pi)**2
    np.testing.assert_allclose([tilted[0][3], warped_zero], [1/12, 1/48], atol=2e-14)
    # The unequal values benchmark the missing extrinsic terms, so the
    # intrinsic product result cannot stand in for the tilted shell log.
    return max(discrepancies), max(integral_errors), tilted, warped_zero, oblique_indicial_check()


if __name__ == '__main__':
    print('Wedge extrapolation and Bessel checks, tilted pairs, orthogonal shell log:', check())
