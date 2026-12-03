"""Localized wall modes and the propagating radial UV symbol of the elastic annulus."""

import numpy as np
from scipy.linalg import block_diag, solve
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import exp1, ive, kve, zeta
from numpy.polynomial.legendre import leggauss

from tilted_adm_elastic_causality import master_dtn
from tilted_adm_elastic_walls import (
    MATERIAL, ORIENTATION, WALLS, boundary_forms, forbidden_dirichlet_map, forbidden_waves, surface_speeds,
    weak_forms,
)
from tilted_adm_grid import DURATION


# The roots are tracked by wall and by the increasing squared surface speed.
SURFACE_SPEEDS = surface_speeds().real
TRACE_INDICES = [0, 2]
RADIAL_LOG = np.sum(ORIENTATION/WALLS)


def wall_frequency_coefficients(side, v):
    """Coefficients of nu, 1, nu^-1 and nu^-2 from the forbidden Riccati equation."""
    r, sign = WALLS[side], ORIENTATION[side]
    mass, gradient, spring = MATERIAL[side]
    inertia = mass-sign
    shift = spring+2*sign
    d = gradient-1.5*sign-inertia*v
    w = 1-v
    f0_first = -sign-inertia/(4*d**2)
    f0_second = -inertia**2/(2*d**3)
    f0_third = -3*inertia**3/(2*d**4)
    f1 = np.sqrt(w)
    f1_first = -1/(2*f1)
    f1_second = -1/(4*f1**3)
    f2 = sign/(2*w)+1/(2*d)+shift/(4*d*d)
    f2_first = sign/(2*w*w)+inertia/(2*d*d)+shift*inertia/(2*d**3)
    f3 = (6/w-5/w**2)/(8*f1)
    v1 = -f1/f0_first
    v2 = -(f0_second*v1*v1/2+f1_first*v1+f2)/f0_first
    v3 = -(f0_second*v1*v2+f0_third*v1**3/6+f1_first*v2+f1_second*v1*v1/2
           +f2_first*v1+f3)/f0_first
    leading = np.sqrt(v)/r
    return np.array([leading, leading*v1/(2*v),
                     leading*(v2/(2*v)-v1*v1/(8*v*v)-1/8),
                     leading*(v3/(2*v)-v1*v2/(4*v*v)+v1**3/(16*v**3))])


def branch_coefficients():
    return np.array([wall_frequency_coefficients(a, v) for a in range(2) for v in SURFACE_SPEEDS[a]])


def exact_surface_modes(ell, *, norms=False):
    """Track the four actual two-wall roots in the completely forbidden band."""
    q = ell*(ell+1)
    mass, stiffness = boundary_forms(WALLS, ell)
    mass, stiffness = block_diag(*mass), block_diag(*stiffness)
    guesses = (SURFACE_SPEEDS/WALLS[:, None]**2).ravel()

    def matrix(x):
        omega = np.sqrt(q*x)
        dtn, anchor, inverse = forbidden_dirichlet_map(WALLS, omega, ell)
        b = (stiffness-omega**2*mass)/q
        b[np.ix_(TRACE_INDICES, TRACE_INDICES)] += dtn/q
        return b, anchor, inverse

    frequencies, physical = [], []
    for j, guess in enumerate(guesses):
        separation = np.min(abs(np.delete(guesses, j)-guess))
        delta = min(.03, .23*separation)
        root = brentq(lambda x: np.linalg.det(matrix(x)[0]), guess-delta, guess+delta, xtol=5e-16)
        omega = np.sqrt(q*root)
        frequencies.append(omega)
        if norms:
            pencil, anchor, inverse = matrix(root)
            side = j//2
            local = slice(2*side, 2*side+2)
            other = slice(2*(1-side), 2*(1-side)+2)
            transmitted = np.linalg.solve(pencil[other, other], pencil[other, local])
            local_pencil = pencil[local, local]-pencil[local, other] @ transmitted
            _, _, vectors = np.linalg.svd(local_pencil)
            mode = np.empty(4)
            mode[local] = vectors[-1]
            mode[other] = -transmitted @ mode[local]
            slopes = inverse @ mode[TRACE_INDICES]
            bulk_mass = quad(lambda r: (forbidden_waves(r, omega, ell, anchor)[0] @ slopes)**2,
                             *WALLS, epsabs=3e-12)[0]
            total_mass = mode @ mass @ mode+bulk_mass
            absolute = mode @ abs(mass) @ mode+bulk_mass
            localized = abs(mode[2*(1-side)]/mode[2*side])
            physical.append((total_mass/absolute, localized, np.linalg.norm(pencil @ mode)))
    return np.array(frequencies), np.array(physical)


def surface_check():
    coefficients = branch_coefficients()
    orders = np.arange(256, 513)
    nu = orders+.5
    measured = np.array([exact_surface_modes(ell)[0] for ell in orders])
    approximation = np.stack((nu, np.ones_like(nu), 1/nu, 1/nu**2), axis=1) @ coefficients.T
    residual = measured-approximation
    assert np.max(abs(residual[-1]/residual[0])) < .17
    assert np.max(abs(residual[-1])) < 6e-5
    frequency, physical = exact_surface_modes(512, norms=True)
    np.testing.assert_array_equal(np.sign(physical[:, 0]), [1, -1, 1, 1])
    assert np.min(abs(physical[:, 0])) > .15
    assert np.max(physical[:, 1]) < 1e-19
    assert np.max(physical[:, 2]) < 1e-13
    # Strip the four non-summable terms per root. Energy signs are the
    # signs of the full bulk-plus-wall kinetic norm, not the wall orientation.
    signed = -np.sign(physical[:, 0])
    phases = []
    for last in (384, 448, 512):
        keeping = orders <= last
        tail = (orders >= last-64) & keeping
        b, a = np.polyfit(1/nu[tail], nu[tail, None]**3*residual[tail], 1)
        value = (nu[keeping, None]*residual[keeping]).sum(axis=0)
        phases.append((value+a*zeta(2, last+1.5)+b*zeta(3, last+1.5))*signed*DURATION)
    reference = a*zeta(2, nu[0])+b*zeta(3, nu[0])
    deviation = nu[:, None]*residual-a/nu[:, None]**2-b/nu[:, None]**3
    smooth = [reference+np.exp(-(nu/cutoff)**2) @ deviation for cutoff in (512., 1024., 2048.)]
    gaussian = (4*smooth[-1]-smooth[-2])*signed*DURATION/3
    np.testing.assert_allclose(gaussian, phases[-1], rtol=0, atol=8e-6)
    return coefficients, physical, residual[[0, -1]], np.vstack((phases, gaussian)), measured


def wall_symbol(t):
    """Imaginary-frequency outward normal derivative p*nu+d0+d1/nu+d2/nu^2."""
    r, sign = WALLS, ORIENTATION
    w = t*t+1/r**2
    first, second, third = -2/r**3, 6/r**4, -24/r**5
    p = np.sqrt(w)
    d0 = -sign*first/(4*w)
    d0_prime = -sign*(second/w-first**2/w**2)/4
    d0_second = -sign*(third/w-3*first*second/w**2+2*first**3/w**3)/4
    d1 = (-1/(4*r**2)-d0**2-sign*d0_prime)/(2*p)
    d1_prime = (1/(2*r**3)-2*d0*d0_prime-sign*d0_second)/(2*p)-d1*first/(2*w)
    d2 = (-sign*d1_prime-2*d0*d1)/(2*p)
    return p, d0, d1, d2


def local_principal(t):
    mass, gradient, _ = MATERIAL.T
    leading = np.zeros((2, 2, 2))
    leading[:, 0, 0] = ORIENTATION*(WALLS*t*t+1/(2*WALLS))
    leading[:, 1, 1] = (mass-ORIENTATION)*WALLS*t*t+(gradient-1.5*ORIENTATION)/WALLS
    leading[:, 0, 1] = leading[:, 1, 0] = -ORIENTATION/(2*WALLS)
    return leading


def imaginary_master_dtn(ell, rate):
    """Use the real modified-Bessel pencil, with a bounded small-argument fallback."""
    if rate == 0.:
        return master_dtn(ell, rate)
    r = WALLS
    nu = ell+.5
    z = rate*r
    grows, dies = ive(nu, z), kve(nu, z)
    if np.all(np.isfinite(dies)) and np.all(grows > 1e-295):
        values = np.sqrt(r[:, None]/r[np.array([1, 0])]) * np.stack(
            (grows/grows[-1]*np.exp(z-z[-1]), dies/dies[0]*np.exp(z[0]-z)), axis=1)
        slopes = (ell+1)/r[:, None]+rate*np.stack(
            (ive(nu+1, z)/grows, -kve(nu+1, z)/dies), axis=1)
        return (ORIENTATION[:, None]*values*slopes) @ np.linalg.inv(values)
    # I grows at least as r^(ell+1), and K decays at least as r^(-ell)
    # in master normalization. The other-wall trace is then below roundoff.
    assert (r[0]/r[-1])**ell < 2e-17
    kratio = 1+1/z[0]
    for k in range(1, ell+1):
        kratio = (2*k+1)/z[0]+1/kratio
    iratio = 0.
    for k in range(64, 0, -1):
        iratio = z[-1]/(2*(nu+k)+z[-1]*iratio)
    return np.diag([rate*kratio-(ell+1)/r[0], (ell+1)/r[-1]+rate*iratio])


def imaginary_symbol(t, coefficients):
    """Log symbol for the radial propagation after factoring the four surface poles."""
    p, d0, d1, d2 = wall_symbol(t)
    principal = local_principal(t)
    first = np.zeros_like(principal)
    second = np.zeros_like(principal)
    third = np.zeros_like(principal)
    first[:, 0, 0] = p
    second[:, 0, 0] = d0-ORIENTATION/(8*WALLS)
    second[:, 1, 1] = (MATERIAL[:, 2]+2*ORIENTATION-(MATERIAL[:, 1]-1.5*ORIENTATION)/4)/WALLS
    second[:, 1, 0] = second[:, 0, 1] = 5*ORIENTATION/(8*WALLS)
    third[:, 0, 0] = d1
    c, d, e = (np.linalg.solve(principal, value) for value in (first, second, third))
    bulk_even = np.array([np.trace(c, axis1=1, axis2=2).sum(),
                          np.trace(d-c @ c/2, axis1=1, axis2=2).sum(),
                          np.trace(e-c @ d+c @ c @ c/3, axis1=1, axis2=2).sum()])
    c1, c0, cm1, cm2 = coefficients.T
    denominator = t*t+c1*c1
    a = 2*c1*c0/denominator
    b = (c0*c0+2*c1*cm1)/denominator
    s = (2*c1*cm2+2*c0*cm1)/denominator
    surface = np.array([a.sum(), (b-a*a/2).sum(), (s-a*b+a**3/3).sum()])
    a, b, s = (d0+ORIENTATION/WALLS)/p, d1/p, d2/p
    odd = np.array([a.sum(), (b-a*a/2).sum(), (s-a*b+a**3/3).sum()])
    return bulk_even-surface, odd


def exact_propagating_logs(ell, t, frequencies, coefficients):
    """Even and odd relative determinants with their extra mode counts removed."""
    nu = ell+.5
    rate = nu*t
    dtn = imaginary_master_dtn(ell, rate)
    mass, stiffness = boundary_forms(WALLS, ell)
    local = block_diag(*(stiffness+rate**2*mass))/nu**2
    local[np.ix_(TRACE_INDICES, TRACE_INDICES)] += dtn/nu**2
    principal = block_diag(*local_principal(t))
    relative = np.linalg.slogdet(np.linalg.solve(principal, local))[1]
    c1 = coefficients[:, 0]
    wall_log = np.log1p(((frequencies/nu)**2-c1*c1)/(t*t+c1*c1)).sum()
    robin = dtn+np.diag(ORIENTATION/WALLS)
    # Two half-oscillator references at the two wall scales remove the single
    # extra odd mode relative to Dirichlet, with no change in the log divergence.
    diagonal = np.diag(robin)
    principal_odd = nu*wall_symbol(t)[0]
    odd = (np.log1p((diagonal-principal_odd)/principal_odd).sum()
           +np.log1p(-robin[0, 1]*robin[1, 0]/np.prod(diagonal)))
    return np.array([relative-wall_log, odd])


def radial_symbol_check(coefficients, frequencies):
    # The four local root factors remove the leading log determinant in the
    # even channel. Use the same proper-time frequency before testing the remainders.
    orders = (256, 384, 512)
    errors = []
    for ell in orders:
        freq = frequencies[ell-256]
        nu = ell+.5
        discrepancy = []
        for t in (.0, .25, .5, 1., 2., 4., 12., 32.):
            even, odd = imaginary_symbol(t, coefficients)
            exact = exact_propagating_logs(ell, t, freq, coefficients)
            powers = np.array([1/nu, 1/nu**2, 1/nu**3])
            discrepancy.append(exact-np.array([even, odd]) @ powers)
        errors.append(np.max(np.abs(discrepancy), axis=0))
    errors = np.array(errors)
    assert np.all(errors[-1] < .13*errors[0])
    # Independently hold ell fixed and take large imaginary radial momentum.
    fixed = 256
    nu = fixed+.5
    high = np.array([48., 96., 192., 384.])
    extracted = np.array([nu*t*exact_propagating_logs(fixed, t, frequencies[0], coefficients) for t in high])
    radial_limit = np.polyfit(1/high, extracted, 2)[-1]
    np.testing.assert_allclose(radial_limit, RADIAL_LOG, rtol=0, atol=7e-7)
    return errors, extracted, radial_limit


def angular_propagation_check(coefficients, frequencies):
    """Check the integrated high-angular coefficients in a fixed radial scheme."""
    mu = 1/np.diff(WALLS)[0]

    def integrand(t):
        symbol = np.array(imaginary_symbol(t, coefficients))
        symbol[:, 0] -= RADIAL_LOG*t/(t*t+mu*mu)
        return symbol

    constants = np.array([[quad(lambda t: integrand(t)[channel, power], 0., np.inf,
                                epsabs=1e-9, epsrel=1e-9)[0]
                           for power in range(3)] for channel in range(2)])/(2*np.pi)
    # Compare the continuum spectral log to these independently derived
    # coefficients in the integral itself, before making an angular sum.
    nodes, weights = leggauss(20)
    errors = []
    for ell in (256, 384, 512):
        nu = ell+.5
        coeff_power = np.array([1., 1/nu, 1/nu**2])
        integrals = []
        for left, right in zip((0., .4, 1.4, 4., 16., 64.), (.4, 1.4, 4., 16., 64., 256.)):
            width = (right-left)/2
            quadrature = width*nodes+(right+left)/2
            difference = np.array([nu*exact_propagating_logs(ell, t, frequencies[ell-256], coefficients)
                                   -np.array(imaginary_symbol(t, coefficients)) @ coeff_power
                                   for t in quadrature])
            integrals.append(width*weights @ difference/(2*np.pi))
        errors.append([np.sum(integrals[:-1], axis=0), np.sum(integrals, axis=0)])
    errors = np.array(errors)
    assert np.all(np.abs(errors[-1, 1]) < .23*np.abs(errors[0, 1]))
    assert np.max(np.abs(errors[:, 1]-errors[:, 0])) < 5e-9
    return constants, errors


def radial_resolvent_check(coefficients, frequencies):
    """Recover the continuum log derivative independently from radial weak forms."""
    ell = 256
    t = .65
    nu = ell+.5
    freq = frequencies[ell-256]
    s2 = (nu*t)**2
    delta = s2*1e-4
    exact = (exact_propagating_logs(ell, np.sqrt(s2+delta)/nu, freq, coefficients)
             -exact_propagating_logs(ell, np.sqrt(s2-delta)/nu, freq, coefficients))/(2*delta)
    trace_mass, trace_stiffness = boundary_forms(WALLS, ell)
    removed = np.array([(1/(s2+freq**2)).sum(), .5*(1/(s2+(nu/WALLS)**2)).sum()])
    measured = []
    for cells in (64, 256, 1024, 4096, 16384):
        spacing = np.diff(WALLS)[0]/cells
        midpoints = WALLS[0]+spacing*(np.arange(cells)+.5)
        potential = ell*(ell+1)/midpoints**2
        m_middle = np.full(cells+1, 2*spacing/3)
        m_middle[[0, -1]] = spacing/3
        m_edges = np.full(cells, spacing/6)
        elements = 1/spacing+spacing*potential/3
        k_middle = np.r_[elements, 0.]+np.r_[0., elements]
        k_edges = -1/spacing+spacing*potential/6
        endpoints = [0, -1]
        e_mass = np.r_[trace_mass[0, 1, 1], m_middle, trace_mass[1, 1, 1]]
        e_mass[[1, -2]] += trace_mass[:, 0, 0]
        e_stiffness = np.r_[trace_stiffness[0, 1, 1], k_middle, trace_stiffness[1, 1, 1]]
        e_stiffness[[1, -2]] += trace_stiffness[:, 0, 0]
        e_mass_edges = np.r_[0., m_edges, 0.]
        e_stiffness_edges = np.r_[trace_stiffness[0, 0, 1], k_edges, trace_stiffness[1, 0, 1]]
        o_stiffness = k_middle.copy()
        o_stiffness[endpoints] += ORIENTATION/WALLS

        def trace_orbital(m, k, m_cross, k_cross):
            """Differentiate the tridiagonal Schur pivots instead of inverting a matrix."""
            diagonal = k+s2*m
            cross = k_cross+s2*m_cross
            pivot, derivative = diagonal[0], m[0]
            trace = derivative/pivot
            for diagonal_value, mass_value, cross_value, cross_mass in zip(diagonal[1:], m[1:], cross, m_cross):
                ratio = cross_value/pivot
                pivot = diagonal_value-cross_value*ratio
                derivative = mass_value-2*ratio*cross_mass+ratio**2*derivative
                trace += derivative/pivot
            return trace

        baseline = trace_orbital(m_middle[1:-1], k_middle[1:-1], m_edges[1:-1], k_edges[1:-1])
        even = trace_orbital(e_mass, e_stiffness, e_mass_edges, e_stiffness_edges)
        odd = trace_orbital(m_middle, o_stiffness, m_edges, k_edges)
        if cells == 64:
            mass, stiffness = weak_forms(WALLS, ell, cells)
            np.testing.assert_allclose(even, np.trace(solve(stiffness+s2*mass, mass, assume_a="sym")), atol=1e-14)
        measured.append(np.array([even, odd])-baseline-removed)
    measured = np.array(measured)
    error = abs(measured-exact)
    assert np.all(error[-1] < 4e-11)
    return exact, measured, error


def joint_symbol_check(coefficients):
    """One common smooth cutoff on the reduced relative contour frequency and angle."""
    # This is a contour-symbol cutoff, separate from the mode-by-mode vacuum scheme.
    mu = 1/np.diff(WALLS)[0]
    start = 256.5
    nodes, weights = leggauss(36)
    t, weight = [], []
    for left, right in zip((0., .2, .5, .8, .95), (.2, .5, .8, .95, 1.)):
        u = (right-left)*nodes/2+(left+right)/2
        t.extend(u/(1-u))
        weight.extend(weights*(right-left)/(2*(1-u)**2))
    t, weight = np.array(t), np.array(weight)
    symbol = np.array([imaginary_symbol(x, coefficients) for x in t])
    r2 = t*t+mu*mu
    symbol[:, :, 0] -= (RADIAL_LOG*t/r2)[:, None]
    a2 = (weight/r2) @ symbol[:, :, 0]/2+RADIAL_LOG/(4*mu**2)
    a1 = (weight/np.sqrt(r2)) @ symbol[:, :, 1]*np.sqrt(np.pi)/2
    # Hurwitz zeta at -1 equals -B_2(start)/2. The term is the radial
    # logarithm inherited by the high-angle block's lower endpoint.
    zeta_minus_one = -(start**2-start+1/6)/2
    alog = weight @ symbol[:, :, 2]+RADIAL_LOG*zeta_minus_one
    cutoffs = 2.**np.arange(15, 20)
    corrected = []
    for cutoff in cutoffs:
        nu = np.arange(start, 6*cutoff/mu)
        groups = []
        for block in np.array_split(r2, 32):
            gaussian = np.exp(-block[:, None]*(nu/cutoff)**2)
            groups.append(np.stack((gaussian @ nu, gaussian.sum(axis=1), gaussian @ (1/nu)), axis=1))
        sums = np.concatenate(groups)
        radial = RADIAL_LOG/2*(nu @ exp1((mu*nu/cutoff)**2))
        total = weight @ np.einsum("tcp,tp->tc", symbol, sums)+radial
        corrected.append(total-a2*cutoff**2-a1*cutoff)
    slope = np.diff(corrected, axis=0)/np.log(2.)
    np.testing.assert_allclose(slope[-1], alog, rtol=1.2e-3, atol=.1)
    # Fixed lower angular modes contribute nothing to the power terms but
    # each contributes its radial log. Restore ell=2,...,255 to cancel
    # the artificial lower endpoint of the high-angle zeta coefficient.
    low = np.arange(2., 256.)+.5
    restored_log = alog+RADIAL_LOG*low.sum()
    return np.stack((a2, a1, alog))/np.pi, slope/np.pi, restored_log/np.pi


def check():
    coefficients, physical, residual, phases, frequencies = surface_check()
    errors, extracted, radial_limit = radial_symbol_check(coefficients, frequencies)
    integrated = angular_propagation_check(coefficients, frequencies)
    weak = radial_resolvent_check(coefficients, frequencies)
    joint = joint_symbol_check(coefficients)
    return coefficients, physical, residual, phases, errors, extracted, radial_limit, integrated, weak, joint


if __name__ == '__main__':
    coefficients, physical, residual, phases, errors, extracted, radial_limit, integrated, weak, joint = check()
    print('Surface frequency coefficients:', coefficients)
    print('Signed masses, cross-wall localization and pole residuals:', physical)
    print('Real-secular residuals at ell=256,512:', residual)
    print('Individual subtracted signed phases:', phases)
    print('Even and odd imaginary-symbol discrepancies:', errors)
    print('Independent radial logarithmic coefficient:', RADIAL_LOG, 'measured:', extracted, radial_limit)
    print('Propagating energy coefficients (even and odd), integrated remainders:', integrated)
    print('Exact and weak radial resolvents, with discretization errors:', weak)
    print('Joint contour coefficients and log slopes:', joint)
