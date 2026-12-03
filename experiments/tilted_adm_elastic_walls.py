"""Two-wall constraint and energy tests for elastic conformal boundary data."""

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvals
from scipy.optimize import brentq, root
from scipy.special import ive, jv, kve, yv

from tilted_adm_york_angular import outer_branch, reconstructed_pressure, scaled_wall_pencil
from tilted_adm_charged_links import DURATION
from tilted_adm_grid import radial_rule
from tilted_adm_wall_order import wall_spectral_data
from tilted_adm_york_unswitched import (
    bordered_unswitched, free_wall_kernel, ratio_from_blocks, vacuum_mass_subtractions, wall_packet_covariance,
)
from tilted_adm_york_wall import CENTER, dirichlet_core, wall_return_covariance
from tilted_collar_angular_domain import HALF_WIDTH
from tilted_collar_cutoff import spectral_energy, stable_spectrum
from tilted_collar_packet import SECTIONS, propagate


ORIENTATION = np.array([-1., 1.])
WALLS = CENTER+HALF_WIDTH*ORIENTATION
# Each row is the kinetic, angular-gradient and spring coefficient of one wall.
MATERIAL = np.array([[16., 2., 2.], [4., 2.5, 2.]])
HIGH_ORDER = 256
INNER_INTERVAL = (.41, .46)
ENERGY_SHIFT = .02


def boundary_forms(walls, ell, material=MATERIAL):
    """Oriented mass and stiffness for (master trace, rescaled wall size)."""
    lam = ell*(ell+1)
    mass, gradient, spring = np.asarray(material).T
    m = np.zeros((2, 2, 2))
    k = np.zeros_like(m)
    m[:, 0, 0] = ORIENTATION*walls
    m[:, 1, 1] = (mass-ORIENTATION)*walls
    k[:, 0, 0] = ORIENTATION*lam/(2*walls)
    k[:, 0, 1] = k[:, 1, 0] = -ORIENTATION*np.sqrt(lam*(lam-2))/(2*walls)
    k[:, 1, 1] = (gradient*lam+spring-ORIENTATION*(3*lam-4)/2)/walls
    return m, k


def material_pressure(walls, ell, rate, material):
    """Coefficient of sigma in the material correction to the unoriented delta K."""
    mass, gradient, spring = np.asarray(material).T
    lam = ell*(ell+1)
    return -ORIENTATION*(mass*(rate*walls)**2+gradient*lam+spring)/walls


def surface_speeds(material=MATERIAL):
    """Squared speeds of the two homogeneous tangential modes on each wall."""
    result = []
    for sign, (mass, gradient, _) in zip(ORIENTATION, material):
        time = np.diag([sign, mass-sign])
        angular = np.array([[sign/2, -sign/2], [-sign/2, gradient-1.5*sign]])
        result.append(np.sort(eigvals(angular, time)))
    return np.array(result)


def vacuum_jets(r, ell, omega, value, slope):
    """TT trace, momentum divergences and radial field equation in vacuum."""
    lam = ell*(ell+1)
    second = (lam/r**2-omega**2)*value
    rr = value/r**3
    angular = -rr/2
    mix = slope/(lam*r**2)
    shear = ((lam-2*(omega*r)**2)*value+2*r*slope)/(lam*(lam-2)*r**3)
    rr_prime = slope/r**3-3*rr/r
    mix_prime = second/(lam*r**2)-2*mix/r
    return np.array([rr+2*angular, rr_prime+(2*(rr-angular)-lam*mix)/r,
                     mix_prime+(3*mix+angular+(2-lam)*shear/2)/r])


def check_geometric_row():
    """Compare with independent bare curvature and induced-metric reconstruction."""
    r = WALLS
    errors = []
    for ell in (2, 9, 256, 1024):
        lam = ell*(ell+1)
        for rate in (.19+.67j, .62j, .93):
            rate *= ell
            phi = np.array([.28, -.31])
            radial = np.array([.17, .43])*ell
            dk, sigma = reconstructed_pressure(ell, r, rate, phi, radial)
            dpressure = dk+material_pressure(r, ell, rate, MATERIAL)*sigma
            u = -rate**2*phi
            w = 2*r*np.sqrt(lam*(lam-2))*sigma
            m, k = boundary_forms(r, ell)
            rows = np.einsum('aij,aj->ai', k+rate**2*m, np.stack((u, w), axis=1))
            rows[:, 0] += -rate**2*ORIENTATION*radial
            independent = np.stack((np.zeros(2), -2*ORIENTATION*r*np.sqrt(lam*(lam-2))*dpressure), axis=1)
            errors.append(np.linalg.norm(rows-independent)/max(1., np.linalg.norm(independent)))
            assert np.linalg.norm(vacuum_jets(r, ell, -1j*rate, phi, radial)) < 4e-13
    assert max(errors) < 5e-13
    return max(errors)


def forbidden_waves(r, omega, ell, anchors):
    """Real spherical waves normalized at opposite sides of the forbidden interval."""
    r = np.asarray(r)
    nu = ell+.5
    z = omega*r
    values = np.stack((jv(nu, z), yv(nu, z)), axis=-1)/anchors
    next_values = np.stack((jv(nu+1, z), yv(nu+1, z)), axis=-1)/anchors
    return np.sqrt(r[..., None])*values, ((ell+1)*values-z[..., None]*next_values)/np.sqrt(r[..., None])


def forbidden_dirichlet_map(walls, omega, ell):
    """Exact two-wall radial DtN map below the turning point on the whole annulus."""
    nu = ell+.5
    anchors = np.array([jv(nu, omega*walls[1]), yv(nu, omega*walls[0])])
    values, slopes = forbidden_waves(walls, omega, ell, anchors)
    inverse = np.linalg.inv(values)
    dtn = ORIENTATION[:, None]*(slopes @ inverse)
    np.testing.assert_allclose(dtn, dtn.T, rtol=5e-11, atol=1e-13)
    return dtn, anchors, inverse


def schur_trace(forms):
    return forms[:, 0, 0]-forms[:, 0, 1]**2/forms[:, 1, 1]


def inner_pole(walls, ell):
    """Find the real root of the negative-mass inner wall branch."""
    lam = ell*(ell+1)
    m, k = boundary_forms(walls, ell)

    def blocks(v):
        omega = np.sqrt(v*lam)/walls[0]
        local = k-omega**2*m
        dtn, anchors, inverse = forbidden_dirichlet_map(walls, omega, ell)
        return omega, local, dtn+np.diag(schur_trace(local)), anchors, inverse

    def residual(v):
        _, _, trace, _, _ = blocks(v)
        return (trace[0, 0]-trace[0, 1]*trace[1, 0]/trace[1, 1])/lam

    v = brentq(residual, *INNER_INTERVAL, xtol=2e-14)
    return v, *blocks(v)


def inner_mode(walls, ell):
    """Measure the inner mode's separation from a null norm and its constraint defect."""
    lam = ell*(ell+1)
    m, _ = boundary_forms(walls, ell)
    v, omega, local, trace, anchors, inverse = inner_pole(walls, ell)
    values = np.array([1., -trace[1, 0]/trace[1, 1]])
    sizes = -local[:, 0, 1]*values/local[:, 1, 1]
    coefficients = inverse @ values

    def profile(r):
        wave, _ = forbidden_waves(r, omega, ell, anchors)
        return wave @ coefficients

    bulk_norm = quad(lambda r: profile(r)**2, *walls, epsabs=1e-12)[0]
    wall_weights = m[:, 0, 0]*values**2+m[:, 1, 1]*sizes**2
    signed = bulk_norm+wall_weights.sum()
    positive = signed+2*walls[0]
    pole_error = np.linalg.norm(trace @ values)/lam
    radii = np.linspace(*walls, 17)
    wave, derivative = forbidden_waves(radii, omega, ell, anchors)
    jets = vacuum_jets(radii, ell, omega, wave @ coefficients, derivative @ coefficients)
    return v, signed/positive, abs(values[1]), pole_error, np.linalg.norm(jets)


def uniform_certificate(walls):
    """Verify explicit sufficient inequalities uniform for ell >= HIGH_ORDER."""
    r0, r1 = walls
    lower, upper = INNER_INTERVAL
    lam0 = HIGH_ORDER*(HIGH_ORDER+1)
    q0 = 1/lam0
    barrier_floor = 1/r1**2-upper/r0**2
    assert barrier_floor > 0 and 2/np.sqrt(lam0) < r1-r0
    # Disjoint linear trace lifts of width 1/sqrt(lambda) bound the entire DtN map.
    dtn_bound = (1+1/(3*r0**2))/np.sqrt(lam0)
    # The + wall has gradient diagonal 1+4/lambda, and the - wall has 3.5.
    vplus = np.array(INNER_INTERVAL)*(r1/r0)**2
    outer_lower = (.5-vplus[1]+(.25-.5*q0)/(3*vplus[1]-1))/r1
    # The outer Schur function decreases in v and increases in 1/lambda.
    # Bounding the numerator below and using its largest denominator is conservative.
    assert 1+4*q0 < 3*vplus[0] and outer_lower > .07/r1
    inner_left = (lower-.5+.25/(17*lower-3.5))/r0
    inner_right = (upper-.5+(.25-.5*q0)/(17*upper-3.5))/r0
    assert inner_left+dtn_bound < 0 < inner_right
    outer_trace = dtn_bound/outer_lower
    outer_size = .5*outer_trace/(3*vplus[0]-1-4*q0)
    bulk_norm = dtn_bound*(1+outer_trace**2)/barrier_floor
    positive_mass = r0*17*(.5/(17*lower-3.5))**2 + r1*(outer_trace**2+3*outer_size**2) + bulk_norm
    assert positive_mass/r0 < .5
    # K - c lambda M has index at most one. The bulk and outer wall are
    # positive and the inner block has a strictly positive size diagonal.
    m, k = boundary_forms(walls, HIGH_ORDER)
    shifted = k/lam0-ENERGY_SHIFT*m
    outer_limit = shifted[1].copy()
    outer_limit[0, 1] = outer_limit[1, 0] = -.5/r1
    outer_limit[1, 1] -= 4*q0/r1
    assert np.linalg.eigvalsh(outer_limit)[0] > 0
    assert 3.5/r0-ENERGY_SHIFT*17*r0 > 0
    assert 1/r1**2 > ENERGY_SHIFT and lower/r0**2 > ENERGY_SHIFT
    return barrier_floor, dtn_bound, positive_mass/r0, np.linalg.eigvalsh(outer_limit)[0]


def static_even_gap(walls, ell):
    """Check the two independent harmonic potentials without dividing by frequency."""
    lam = ell*(ell+1)
    c = 2*lam-2-ORIENTATION*(MATERIAL[:, 1]*lam+MATERIAL[:, 2])
    rho = walls[0]/walls[1]
    matrix = np.stack(((ell-c)*[rho**ell, 1.], (-ell-1-c)*[1., rho**(ell+1)]), axis=1)
    return np.linalg.svd(matrix/np.linalg.norm(matrix, axis=1)[:, None], compute_uv=False)[-1]


def monopole_wall_check(walls):
    """Keep the Birkhoff mass and check the monopole fixed-size endpoint problem."""
    mass, _, spring = MATERIAL.T
    inertia = walls*(mass-ORIENTATION)
    stiffness = (spring+2*ORIENTATION)/walls
    sigma = np.array([.23, -.17])
    velocity, acceleration = np.array([.3, -.2]), np.array([-.6, .1])
    schwarzschild_mass = .34

    def curvature(epsilon):
        radius = walls*(1+epsilon*sigma)
        metric = 1-2*epsilon*schwarzschild_mass/radius
        normal = np.sqrt(metric+(epsilon*walls*velocity)**2)
        return (epsilon*walls*acceleration+epsilon*schwarzschild_mass/radius**2)/normal+2*normal/radius

    step = 1e-5
    derivative = (curvature(step)-curvature(-step))/(2*step)
    expected = walls*acceleration-2*sigma/walls-schwarzschild_mass/walls**2
    np.testing.assert_allclose(derivative, expected, atol=4e-10, rtol=0)
    # A zero-frequency inner displacement changes its area. Fixed cap
    # size data remove the constant history at both ends.
    assert stiffness[0] == 0 and np.all(inertia > 0)
    frequency = np.sqrt(stiffness[1]/inertia[1])
    drift = np.array([DURATION/inertia[0], np.sin(frequency*DURATION)/(inertia[1]*frequency)])
    assert np.all(drift > 0)
    return stiffness, drift


def detuned_york_branch(walls, ell, strain):
    """Continue the exact Airy pole while adding a derivative-free pressure spring."""
    lam = ell*(ell+1)
    omega = outer_branch(walls, ell)[0]
    for fraction in (.25, .5, .75, 1.):
        def residual(parts):
            trial = complex(*parts)
            pencil, value, slope = scaled_wall_pencil(ell, trial, walls)
            z = trial*walls
            addition = fraction*strain*((lam-2*z*z)[:, None]*value+2*walls[:, None]*slope)
            pencil += addition/np.sqrt(walls[:, None])
            scalar = (pencil[1, 0]-pencil[1, 1]*pencil[0, 0]/pencil[0, 1])/ell**3
            return [scalar.real, scalar.imag]

        result = root(residual, [omega.real, omega.imag], tol=1e-11)
        assert np.linalg.norm(result.fun) < 1e-9
        omega = complex(*result.x)
    return -omega.imag*walls[1]/(ell/2)**(1/3)


def identical_material_branch(walls, ell):
    """An inner-wall counterexample with positive, identical material on both walls."""
    lam = ell*(ell+1)
    m, k = boundary_forms(walls, ell, np.tile(MATERIAL[1], (2, 1)))
    v_limit = .65-.05j*np.sqrt(11)
    guess = np.sqrt(v_limit*lam)/walls[0]

    def residual(parts):
        omega = complex(*parts)
        _, value, slope = scaled_wall_pencil(ell, omega, walls)
        local = schur_trace(k-omega**2*m)
        pencil = ORIENTATION[:, None]*slope+local[:, None]*value
        scalar = (pencil[0, 1]-pencil[0, 0]*pencil[1, 1]/pencil[1, 0])/lam
        return [scalar.real, scalar.imag]

    answer = root(residual, [guess.real, guess.imag], tol=1e-11)
    assert np.linalg.norm(answer.fun) < 1e-9
    omega = complex(*answer.x)
    return (omega*walls[0])**2/lam, -omega.imag/np.sqrt(lam)


def wall_transfer(walls, ell, rate):
    """Real Laplace cross-wall propagation with the size equations retained."""
    r = walls
    z = rate*r
    nu = ell+.5
    scales = np.stack((np.exp(z-z[1])/ive(nu, z[1]), np.exp(z[0]-z)/kve(nu, z[0])), axis=1)
    values = np.stack((ive(nu, z), kve(nu, z)), axis=1)*scales
    next_values = np.stack((ive(nu+1, z), -kve(nu+1, z)), axis=1)*scales
    derivatives = ((ell+1)*values+z[:, None]*next_values)/np.sqrt(r[:, None])
    dtn = ORIENTATION[:, None]*derivatives @ np.linalg.inv(np.sqrt(r[:, None])*values)
    m, k = boundary_forms(r, ell)
    local = k+rate**2*m
    trace = dtn+np.diag(schur_trace(local))
    conversion = -local[:, 0, 1]/local[:, 1, 1]
    return -trace[0, 1]/np.linalg.det(trace)*np.prod(conversion)


def weak_forms(walls, ell, cells):
    """Independent linear-element mass and stiffness for the low-angular branches."""
    lam = ell*(ell+1)
    time, spatial = boundary_forms(walls, ell)
    m = np.zeros((cells+3, cells+3))
    k = np.zeros_like(m)
    h = (walls[1]-walls[0])/cells
    elem_m = h*np.array([[2., 1.], [1., 2.]])/6
    elem_k = np.array([[1., -1.], [-1., 1.]])/h
    for cell in range(cells):
        i = slice(cell, cell+2)
        r = walls[0]+(cell+.5)*h
        m[i, i] += elem_m
        k[i, i] += elem_k+lam*elem_m/r**2
    for a, edge in enumerate((0, cells)):
        indices = np.ix_([edge, cells+1+a], [edge, cells+1+a])
        m[indices] += time[a]
        k[indices] += spatial[a]
    return m, k


def weak_spectrum(walls, ell, cells):
    mass, stiffness = weak_forms(walls, ell, cells)
    return eigvals(stiffness, mass)


def low_angular_check(walls):
    """Check the remaining radiative harmonics independently of the Bessel calculation."""
    observations = {}
    for ell in range(2, HIGH_ORDER):
        bands = [weak_spectrum(walls, ell, cells) for cells in (64, 128)]
        growth = [np.max(abs(np.sqrt(band).imag)) for band in bands]
        assert np.isfinite(growth).all() and abs(growth[1]-growth[0]) < 5e-5
        if growth[1] > 1e-8:
            observations[ell] = growth[1]
    assert tuple(observations) == tuple(range(2, 15))
    assert abs(max(observations.values())-.58603) < 5e-5
    return observations


def quadrupole_oscillators(walls):
    """Masses and frequencies in the inherited wall chart w=-sqrt(6) psi."""
    m, k = boundary_forms(walls, 2)
    return list(zip(6*m[:, 1, 1], np.sqrt(k[:, 1, 1]/m[:, 1, 1])))


def packet_blocks(walls, beta, theta, steps, core, rates, traces, epsilon, companion=0.):
    """Change the two wall actions while keeping the original cap wavepacket."""
    y = np.arange(1, steps)*DURATION/steps
    cov, mean = wall_packet_covariance(y, walls, beta, theta, core, rates, traces, epsilon, companion)
    wall = wall_return_covariance(y, walls, 0., theta, quadrupole_oscillators(walls))
    product = 1j*np.exp(-1j*theta)*DURATION/steps
    return cov, mean, wall, product*np.repeat(6*ORIENTATION/walls, len(y))


def quadrupole_transfer():
    """Fixed-sector determinant and packet comparison in both existing gauge charts."""
    r, weights = radial_rule(CENTER, 48)
    walls = r[[0, -1]]
    rates = stable_spectrum(walls, False, 1024)[0]
    fields, norm = wall_spectral_data(walls, rates, False)
    traces = fields/np.sqrt(norm)
    radial_energy = spectral_energy(walls)[0]
    cutoffs, vacuum, *_ = vacuum_mass_subtractions(walls, radial_energy)
    responses, bordered = {}, {}
    beta = -.4
    for section in SECTIONS:
        core = dirichlet_core(r, weights, section)
        mass, stiffness, state, _ = core
        for theta in (0., np.pi/2):
            unit = 1. if theta else 1j
            old, _, _ = propagate(state, np.linalg.inv(mass), stiffness, DURATION, theta != 0.)
            corner = free_wall_kernel(walls, theta, quadrupole_oscillators(walls))

            def response(steps, companion=0., epsilon=0.):
                return np.array(ratio_from_blocks(*packet_blocks(walls, beta, theta, steps, core, rates, traces,
                                                                epsilon, companion)))

            links = np.array([response(steps) for steps in (24, 48, 96, 192)])
            changes = abs(np.diff(links[:, 0]))
            assert changes[-1] < changes[0]/8
            limit = (4*links[-1, :2]-links[-2, :2])/3
            cutoff = np.array([response(96, regulator) for regulator in cutoffs])
            errors = abs(cutoff[:, 0]-links[-2, 0])
            assert errors[-1] < .025*errors[0]
            bands = np.array([response(96, epsilon=((walls[1]-walls[0])/(np.pi*n))**2)
                              for n in (16, 32, 64, 128)])
            assert abs(bands[-1, 0]-links[-2, 0]) < .05*abs(bands[0, 0]-links[-2, 0])
            amplitude = old*corner*np.exp(-unit*DURATION*radial_energy+(limit[1]-limit[0])/2)
            cut_amplitude = old*corner*np.exp(
                -unit*DURATION*vacuum+(cutoff[:, 1]-cutoff[:, 0])/2)
            assert abs(cut_amplitude[-1]-amplitude) < abs(cut_amplitude[0]-amplitude)/12
            gaps = [response(48)[2].real] if theta else [
                ratio_from_blocks(*packet_blocks(walls, beta, angle, 48, core, rates, traces, 0.))[2]
                for angle in np.linspace(0., np.pi/2, 9)]
            assert min(gaps) > .98
            responses[section, theta] = (amplitude, limit[0], min(gaps), abs(cut_amplitude[-1]-amplitude))
            bordered[section, theta] = bordered_unswitched(r, weights, beta, theta, section, rates, traces,
                                                           0., 256., blocks=packet_blocks)
    for theta in (0., np.pi/2):
        pos, met = [responses[section, theta] for section in SECTIONS]
        np.testing.assert_allclose(pos, met, atol=3e-10, rtol=0)
        pos, met = [bordered[section, theta] for section in SECTIONS]
        np.testing.assert_allclose([pos[0].real, np.exp(1j*pos[0].imag), pos[1]],
                                   [met[0].real, np.exp(1j*met[0].imag), met[1]], atol=2e-9, rtol=0)
    return responses, bordered


def check():
    error = check_geometric_row()
    certificate = uniform_certificate(WALLS)
    speeds = surface_speeds()
    assert np.all(speeds.imag == 0) and np.all((speeds.real > 0) & (speeds.real < 1))
    assert np.min(speeds.real[:, 1]-speeds.real[:, 0]) > .16
    monopole_wall_check(WALLS)
    orders = (64, 128, 256, 512, 1024)
    modes = [inner_mode(WALLS, ell) for ell in orders]
    assert max(row[1] for row in modes) < -.4
    assert max(row[3] for row in modes) < 5e-12
    assert max(row[4] for row in modes) < 5e-12
    assert modes[-1][2] < modes[0][2]*1e-4
    assert abs(modes[-1][0]-(24+np.sqrt(32))/68) < .003
    static = min(static_even_gap(WALLS, ell) for ell in (2, 3, 4, *orders))
    assert static > .2
    springs = [(ell, *(detuned_york_branch(WALLS, ell, strain) for strain in (-12., 12.)))
               for ell in (192, 768, 3072)]
    assert max(abs(np.array(springs[-1][1:])-.427904905)) < .015
    identical = [identical_material_branch(WALLS, ell) for ell in (64, 128, 256, 512)]
    assert abs(identical[-1][0]-(.65-.05j*np.sqrt(11))) < .01
    assert min(row[1] for row in identical) > .06
    rates = np.array([96., 192., 384., 768.])
    transfer = np.array([[wall_transfer(WALLS, ell, rate) for rate in rates] for ell in (2, 16, 64)])
    # At fixed ell, each material propagator costs two additional time derivatives.
    normalized = transfer*np.exp(rates*np.diff(WALLS)[0])*rates**7
    assert np.all(np.diff(np.log(abs(transfer)), axis=1) < -.24*np.diff(rates))
    assert max(abs(normalized[:, -1]/normalized[:, -2]-1)) < .7
    return error, certificate, orders, modes, static, springs, identical, normalized, low_angular_check(WALLS)


if __name__ == '__main__':
    error, certificate, orders, modes, static, springs, identical, delay, low = check()
    print(f'Geometric row defect: {error:.3g}; uniform bounds: {certificate}')
    print(f'Principal squared angular speeds:\n{surface_speeds().real}')
    print(f'Monopole (stiffness, fixed-size endpoint drift): {monopole_wall_check(WALLS)}')
    print('ell        v          signed mass fraction    outer trace      pole and constraint defects')
    for ell, (v, mass, outer, pole, constraint) in zip(orders, modes):
        print(f'{ell:4d}  {v:.8f}   {mass: .8f}              {outer:.4g}          {pole:.3g}, {constraint:.3g}')
    print(f'Minimum sampled static gap: {static:.7g}; scaled spring growth: {springs}')
    print(f'Identical material (v, growth/sqrt(lambda)): {identical}')
    print(f'Cross-wall response after removing exp(-s L) s^-7:\n{delay}')
    print(f'Low-angular growth from the weak pencil: {low}')
    responses, bordered = quadrupole_transfer()
    print(f'Quadrupole (kernel, log relative determinant, history gap, massive cutoff error): {responses}')
    print(f'Bordered (log determinant, source response, reduction defect): {bordered}')
