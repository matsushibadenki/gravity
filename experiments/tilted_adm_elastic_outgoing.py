"""Outgoing normal chart on the tilted elastic packet and the signed real contour."""

import numpy as np
from scipy.linalg import eig, svdvals
from scipy.special import zeta

from tilted_adm_elastic_causality import check as causal_check
from tilted_adm_elastic_walls import WALLS, inner_mode, inner_pole, packet_blocks, quadrupole_oscillators, weak_forms
from tilted_adm_grid import DURATION, embedding_gauge_matrix, radial_rule
from tilted_adm_wall_order import wall_spectral_data
from tilted_adm_york_unswitched import bordered_unswitched, free_wall_kernel, ratio_from_blocks, vacuum_mass_subtractions
from tilted_adm_york_wall import CENTER, dirichlet_core
from tilted_collar_cutoff import spectral_energy, stable_spectrum
from tilted_collar_packet import propagate


def corner_links():
    """The initial coordinate anchor and the two matched corner traces on the same grid."""
    rng = np.random.default_rng(52)
    errors, gaps = [], []
    for beta in (.25, -.4):
        for steps in (8, 16, 32):
            n = steps+1
            position = embedding_gauge_matrix(CENTER, 3, n, beta, "position", radial_count=32)
            outgoing = embedding_gauge_matrix(CENTER, 3, n, beta, "outgoing", radial_count=32)
            anchors = np.array([-16-8*n, -16-7*n])
            np.testing.assert_allclose(outgoing[anchors], position[anchors], atol=1e-13)
            np.testing.assert_array_equal(outgoing[-16:], position[-16:])
            position_data = rng.normal(size=len(position))
            value = position @ position_data
            mapped = np.linalg.solve(outgoing, value)
            errors.append(np.linalg.norm(outgoing @ mapped-value)/np.linalg.norm(value))
            gaps.append(min(svdvals(outgoing/np.linalg.norm(outgoing, axis=1)[:, None])))

            # Interior backward differentiation has the forward transpose
            # plus the same pair of endpoint terms retained by the corner rows.
            c, antighost = rng.normal(size=(2, n))
            left = antighost[1:] @ np.diff(c)
            right = -np.diff(antighost) @ c[:-1]+antighost[-1]*c[-1]-antighost[0]*c[0]
            errors.append(abs(left-right))
    assert max(errors) < 1e-10 and min(gaps) > 1e-5
    return max(errors), min(gaps)


def packet_comparison():
    """Compare the actual old wavepacket in position and outgoing charts."""
    r, weights = radial_rule(CENTER, 36)
    rates = stable_spectrum(WALLS, False, 1024)[0]
    fields, norm = wall_spectral_data(WALLS, rates, False)
    traces = fields/np.sqrt(norm)
    core = dirichlet_core(r, weights, "position")
    errors = []
    for steps, regulator in ((12, 64.), (24, 128.), (24, 256.)):
        result = [bordered_unswitched(r, weights, -.4, 0., chart, rates, traces, 0., regulator,
                                      blocks=packet_blocks, steps=steps)
                  for chart in ("position", "outgoing")]
        (left_log, left_source, first_defect), (right_log, right_source, second_defect) = result
        ds = left_log-right_log
        defect = max(abs(ds.real), abs(np.angle(np.exp(1j*ds.imag))), abs(left_source-right_source),
                     first_defect, second_defect)
        errors.append(defect)
    assert max(errors) < 2e-9
    def response(steps, cutoff=0.):
        logdet, source, gap = ratio_from_blocks(*packet_blocks(WALLS, -.4, 0., steps, core,
                                                                rates, traces, 0., cutoff))
        return (source-logdet)/2, gap

    radial_energy = spectral_energy(WALLS)[0]
    cutoffs, vacuum, *_ = vacuum_mass_subtractions(WALLS, radial_energy)
    mass, stiffness, state, _ = core
    original, _, _ = propagate(state, np.linalg.inv(mass), stiffness, DURATION, False)
    base = original*free_wall_kernel(WALLS, 0., quadrupole_oscillators(WALLS))
    refined = np.array([response(96, regulator) for regulator in cutoffs])
    amplitudes = base*np.exp(-1j*DURATION*vacuum+refined[:, 0])
    extrapolation = (4*response(192)[0]-response(96)[0])/3
    continuum = base*np.exp(-1j*DURATION*radial_energy+extrapolation)
    differences = abs(amplitudes-continuum)
    gap = np.min(refined[:, 1].real)
    assert gap > .98 and differences[-1] < differences[0]/24 and differences[-1] < 2e-4
    return max(errors), continuum, gap, differences[-1]


def accretive_logdet(matrix):
    roots = np.linalg.eigvals(matrix)
    assert min(roots.real) > 0.
    return np.log(roots).sum()


def signed_link(mass, stiffness, width, steps, epsilon):
    """Normalize the real momentum Gaussian before taking its Abel limit."""
    dt = DURATION/steps
    identity = np.eye(len(mass))
    inverse_mass = np.linalg.inv(mass)
    drifts = epsilon*identity+1j*dt*inverse_mass/2
    diagonal = np.tile(epsilon*identity.astype(complex), (steps+1, 1, 1))
    diagonal[[0, -1]] += width/2
    spring = 1j*dt*stiffness/8
    drift = np.linalg.inv(4*drifts)
    diagonal[:-1] += spring+drift
    diagonal[1:] += spring+drift
    cross = spring-drift
    # The real part is positive for epsilon>0. Accretive principal
    # Schur complements fix the Gaussian roots from one common sheet.
    poles = diagonal.copy()
    for i in range(steps):
        poles[i+1] -= cross.T @ np.linalg.solve(poles[i], cross)
    sign, unitary_link = np.linalg.slogdet(identity+dt**2*inverse_mass @ stiffness/4)
    assert sign > 0.
    log_transfer = (np.linalg.slogdet(width)[1]-accretive_logdet(4*drifts)*steps
                    -sum(accretive_logdet(pole) for pole in poles)+steps*unitary_link)/2
    return np.exp(log_transfer)


def signed_contour_check():
    """Test the exact stable positive and negative signatures at a finite cutoff."""
    discrepancies = []
    negative_branch = []
    for ell in (256, 512, 1024):
        v, signed_fraction, *_ = inner_mode(WALLS, ell)
        omega = np.sqrt(v*ell*(ell+1))/WALLS[0]
        steps = int(omega*DURATION/.12)+1
        angle = 2*steps*np.arctan(omega*DURATION/(2*steps))
        negative_branch.append(omega/(ell+.5))
        for mass in (1., signed_fraction):
            expected = np.exp(-.5j*np.sign(mass)*angle)
            mass_block = np.array([[mass]])
            width = np.array([[abs(mass)*omega]])
            amplitudes = [signed_link(mass_block, mass_block*omega**2, width, steps, epsilon)
                          for epsilon in (1e-12, 1e-13, 1e-14)]
            error = abs(amplitudes[-1]-expected)
            discrepancies.append(error)
            assert error < abs(amplitudes[0]-expected)/25
    assert max(discrepancies) < 2e-6
    return max(discrepancies), negative_branch


def complex_branch_check():
    """Compare the same real contour to symplectic evolution on actual complex mode planes."""
    defects, gaps = [], []
    steps = 24
    width = np.eye(2)
    dt = DURATION/steps
    for ell in (2, 3, 14):
        mass, stiffness = weak_forms(WALLS, ell, 64)
        values, vectors = eig(stiffness, mass)
        mode = np.argmax(values.imag)
        assert values[mode].imag > .1
        vector = vectors[:, mode]
        basis, _ = np.linalg.qr(np.stack((vector.real, vector.imag), axis=1))
        mass = basis.T @ mass @ basis
        stiffness = basis.T @ stiffness @ basis
        assert np.linalg.det(mass) < 0.
        zero = np.zeros_like(mass)
        generator = np.block([[zero, np.linalg.inv(mass)], [-stiffness, zero]])
        identity = np.eye(4)
        link = np.linalg.solve(identity-dt*generator/2, identity+dt*generator/2)
        flow = identity.copy()
        phases = []
        for _ in range(steps):
            flow = link @ flow
            a, b, c, d = flow[:2, :2], flow[:2, 2:], flow[2:, :2], flow[2:, 2:]
            packet = (a+d+1j*(b-c))/2
            phases.append(np.angle(np.linalg.det(packet)))
        exact = np.exp(-.5j*np.unwrap([0., *phases])[-1])/np.sqrt(abs(np.linalg.det(packet)))
        actual = signed_link(mass, stiffness, width, steps, 1e-13)
        defects.append(abs(actual-exact))
        gaps.append(svdvals(packet)[-1])
    assert max(defects) < 3e-9 and min(gaps) >= 1.-1e-13
    return max(defects), min(gaps)


def negative_tower_subtractions():
    """Expand the inner forbidden branch, and recover its Lorentzian phase counterterms."""
    radius = WALLS[0]
    v = (24+np.sqrt(32))/68
    turning_distance = 1-v
    wall_denominator = 17*v-3.5
    f0_first = 1-17/(4*wall_denominator**2)
    f0_second = 17**2/(2*wall_denominator**3)
    f0_third = -3*17**3/(2*wall_denominator**4)
    f1 = np.sqrt(turning_distance)
    f1_first = -1/(2*f1)
    f1_second = -1/(4*f1**3)
    f2 = -1/(2*turning_distance)-1/(2*wall_denominator)
    f2_first = -1/(2*turning_distance**2)+17/(2*wall_denominator**2)
    f3 = (6/turning_distance-5/turning_distance**2)/(8*f1)
    v1 = -f1/f0_first
    v2 = -(f0_second*v1**2/2+f1_first*v1+f2)/f0_first
    v3 = -(f0_second*v1*v2+f0_third*v1**3/6+f1_first*v2+f1_second*v1**2/2+f2_first*v1+f3)/f0_first
    c1 = np.sqrt(v)/radius
    c0 = v1/(2*radius*np.sqrt(v))
    cm1 = c1*(v2/(2*v)-v1**2/(8*v**2))-c1/8
    cm2 = c1*(v3/(2*v)-v1*v2/(4*v**2)+v1**3/(16*v**3))
    coefficients = np.array([c1, c0, cm1, cm2])
    first = 256
    orders = np.arange(first, 1537)
    nu = orders+.5
    omega = np.array([inner_pole(WALLS, ell)[1] for ell in orders])
    remainder = omega-coefficients @ np.stack((nu, np.ones_like(nu), 1/nu, 1/nu**2))
    assert abs(remainder[1024-first]) < abs(remainder[0])/35
    total = np.cumsum(nu*remainder)
    sharp, extrapolated = [], []
    for last in (512, 768, 1024, 1536):
        last_index = last-first
        sharp.append(total[last_index])
        tail = (orders >= 3*last/4) & (orders <= last)
        b, a = np.polyfit(1/nu[tail], (nu**3*remainder)[tail], 1)
        extrapolated.append(total[last_index]+a*zeta(2, last+1.5)+b*zeta(3, last+1.5))
    assert abs(extrapolated[-1]-extrapolated[-2]) < 1e-4
    # Add back the first two summable powers analytically and independently
    # approach the same finite phase with a Gaussian angular filter.
    reference = a*zeta(2, nu[0])+b*zeta(3, nu[0])
    deviation = nu*remainder-a/nu**2-b/nu**3
    gaussian = np.array([reference+np.exp(-(nu/cutoff)**2) @ deviation for cutoff in (512., 1024., 2048.)])
    gaussian_extrapolation = (4*gaussian[-1]-gaussian[-2])/3
    assert abs(gaussian_extrapolation-extrapolated[-1]) < 1e-5
    return coefficients, DURATION*np.array(sharp), DURATION*np.array(extrapolated), DURATION*gaussian_extrapolation


def check():
    return (causal_check(), corner_links(), packet_comparison(), signed_contour_check(),
            complex_branch_check(), negative_tower_subtractions())


if __name__ == '__main__':
    causal, corner, packet, signed, complex_branch, tower = check()
    print('Causal estimates:', causal)
    print('Corner residual and minimum gauge gap:', corner)
    print('Packet comparison:', packet)
    print('Common real contour error and negative branch frequency slopes:', signed)
    print('Complex mode contour error and endpoint gap:', complex_branch)
    print('Negative tower frequency coefficients, sharp and extrapolated phases:', tower)
