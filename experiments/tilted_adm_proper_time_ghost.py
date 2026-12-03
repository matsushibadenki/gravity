"""Wick-rotated outgoing ghost, subcritical regularization and the matched packet."""

import numpy as np
from scipy.integrate import quad
from scipy.linalg import null_space
from scipy.optimize import brentq
from scipy.special import erfcx, ive, kve
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss

from curved_collar_boundary_domain import normalized_rows
from tilted_adm_elastic_domain import de_donder, even_boundary_pencils, ghost_chart, metric_dtn, wall_rows
from tilted_adm_elastic_ultraviolet import imaginary_master_dtn
from tilted_adm_elastic_walls import MATERIAL, ORIENTATION, WALLS, packet_blocks
from tilted_adm_grid import radial_rule
from tilted_adm_wall_order import wall_spectral_data
from tilted_adm_york_unswitched import bordered_unswitched
from tilted_adm_york_wall import CENTER
from tilted_collar_cutoff import stable_spectrum


SUBCRITICAL = .5


def radial_ghost_dtn(ell, kappa):
    """Real Euclidean map for the normal ghost with zero tangential trace."""
    # A radial Cartesian vector of total ell=0 has orbital degree one.
    first = imaginary_master_dtn(ell+1, kappa)
    if ell:
        low = ell/(2*ell+1)
        first = low*imaginary_master_dtn(ell-1, kappa)+(1-low)*first
    return first*WALLS[None, :]/WALLS[:, None]-np.diag(ORIENTATION/WALLS)


def wick_pole(ell, temporal, speed, face):
    """Find the shell pole of partial_n minus speed times the Euclidean momentum."""
    shift = ORIENTATION[face]/WALLS[face]
    opposite = 1-face

    def determinant(shifted):
        kappa = speed*temporal+shifted
        matrix = radial_ghost_dtn(ell, kappa)-speed*temporal*np.eye(2)
        return matrix[face, face]-matrix[face, opposite]*matrix[opposite, face]/matrix[opposite, opposite]

    displacement = brentq(determinant, shift-.35, shift+.35, xtol=1e-13)
    decay = speed*temporal+displacement
    # Difference of squares, avoiding loss of relative precision at critical speed.
    eigenvalue = ((1-speed)*temporal-displacement)*((1+speed)*temporal+displacement)
    return eigenvalue, decay


def wick_check():
    """Quantify the critical negative branch and the subcritical elliptic gap."""
    temporal = np.array([64., 128., 256., 512., 1024., 2048.])
    rows = []
    errors = []
    for ell in (0, 1, 2, 5):
        for speed in (SUBCRITICAL, .8, 1.):
            values = np.array([[wick_pole(ell, k, speed, side)[0] for side in range(2)]
                               for k in temporal])
            comparison = ((1-speed**2)*temporal[:, None]**2
                          -2*speed*temporal[:, None]*ORIENTATION/WALLS
                          +(ell*(ell+1)+1)/WALLS**2)
            defect = np.max(abs(values-comparison), axis=1)
            assert defect[-1] < .07*defect[1]
            errors.append(defect[-1])
            if speed == 1.:
                assert np.all(values[:, 1] < 0.) and np.all(np.diff(values[:, 1]) < 0.)
            else:
                assert np.all(values > 0.)
            if ell == 0:
                rows.append(values)
    return temporal, np.array(rows), max(errors)


def metric_monopole_pencil(temporal, eigenvalue):
    """Wick-rotated harmonic metric with the elastic pressure at fixed wall position."""
    present = [0, 1, 3, 5, 7, 8, 10, 12]
    dtn, _ = metric_dtn(0, -1j*np.sqrt(temporal**2-eigenvalue))
    metric = np.zeros((14, 10))
    metric[present, :8] = np.eye(8)
    sigma = np.eye(10)[8:]
    derivative = dtn.real @ metric
    rows = []
    for side, (r, sign, material) in enumerate(zip(WALLS, ORIENTATION, MATERIAL)):
        block = slice(7*side, 7*side+7)
        fields = metric[block]
        slopes = derivative[block]
        rows.extend(wall_rows(r, temporal, 0, fields, slopes, np.zeros((3, 10)),
                              sigma[side], sign, material)[[0, 2, 4]])
        rows.extend(de_donder(r, temporal, 0, fields, slopes)[:2])
    return normalized_rows(np.array(rows)), metric


def metric_wick_check():
    """Resolve the separate off-shell metric obstruction in the original position chart."""
    rates = np.array([64., 128., 256., 512., 1024., 2048.])
    predicted = (4*ORIENTATION-4/MATERIAL[:, 0])/WALLS
    branches, constraint, projected_gaps = [], [], []
    for temporal in rates:
        roots, defects = [], []
        for side, leading in enumerate(predicted):
            root = brentq(lambda x: np.linalg.det(metric_monopole_pencil(temporal, temporal*x)[0]),
                          leading-.6, leading+.6, xtol=3e-12)
            operator, map_metric = metric_monopole_pencil(temporal, temporal*root)
            _, singular, vectors = np.linalg.svd(operator)
            assert singular[-1] < 8e-13
            fields = (map_metric @ vectors[-1]).reshape(2, 7)
            a, b, _, c, _, d, _ = fields[side]
            # In harmonic gauge delta G_nn=lambda * trace_reversed(h)_nn/2.
            # Check the actual normal of each tilted Lorentzian canonical cap.
            h_trace = -a+c+2*d
            projected = [(a+2*beta*b+beta**2*c)/(1-beta**2)+h_trace/2 for beta in (.25, -.4)]
            defects.append(np.min(np.abs(projected))/np.linalg.norm(fields))
            # These are the uncontracted linear ADM normal rows in harmonic
            # gauge after removing the nonzero spectral factor lambda/2.
            for beta in (.25, -.4):
                rows = []
                for a_row, b_row, _, c_row, _, d_row, _ in map_metric.reshape(2, 7, 10):
                    trace_row = -a_row+c_row+2*d_row
                    rows.extend(((a_row+2*beta*b_row+beta**2*c_row)/(1-beta**2)+trace_row/2,
                                 (beta*(a_row+c_row)+(1+beta**2)*b_row)/(1-beta**2)))
                allowed = null_space(normalized_rows(np.array(rows)))
                projected_gaps.append(np.linalg.svd(operator @ allowed, compute_uv=False)[-1])
            roots.append(root)
        branches.append(roots)
        constraint.append(defects)
    branches = np.array(branches)
    np.testing.assert_allclose(branches[-1], predicted, atol=.035, rtol=0)
    assert max(branches[:, 0]) < 0. and min(branches[:, 1]) > 0.
    assert np.min(constraint) > .07
    assert min(projected_gaps) > 1e-4
    return predicted, branches, np.min(constraint), min(projected_gaps)


def shallow_normal_mode(kappa, wave, r):
    """Orbital degree one master value and derivative on the full annulus."""
    z = kappa*r
    ends = kappa*WALLS
    nu = 1.5
    grow = np.sqrt(r/WALLS[1])*ive(nu, z)/ive(nu, ends[1])*np.exp(z-ends[1])
    die = np.sqrt(r/WALLS[0])*kve(nu, z)/kve(nu, ends[0])*np.exp(ends[0]-z)
    slopes = np.stack((2/r+kappa*ive(nu+1, z)/ive(nu, z), 2/r-kappa*kve(nu+1, z)/kve(nu, z)))
    basis = np.stack((grow, die))
    return wave @ basis, wave @ (slopes*basis)


def localized_rayleigh(temporal):
    """A critical outer mode supported away from either tilted cap."""
    eigenvalue, kappa = wick_pole(0, temporal, 1., 1)
    boundary = radial_ghost_dtn(0, kappa)-temporal*np.eye(2)
    normal_trace = np.array([-boundary[0, 1]/boundary[0, 0], 1.])
    ends = kappa*WALLS
    r0, r1 = WALLS
    # The coefficient of the growing mode is anchored at the outer wall and
    # that of the decaying mode at the inner wall. Both columns stay bounded.
    cross = np.array([np.sqrt(r0/r1)*ive(1.5, ends[0])/ive(1.5, ends[1]),
                      np.sqrt(r1/r0)*kve(1.5, ends[1])/kve(1.5, ends[0])])*np.exp(ends[0]-ends[1])
    wave = np.linalg.solve(np.array([[cross[0], 1.], [1., cross[1]]]), WALLS*normal_trace)
    split = r1-min(30/kappa, (r1-r0)/2)
    nodes, weights = leggauss(80)
    radial = np.concatenate([(hi+lo)/2+(hi-lo)*nodes/2 for lo, hi in ((r0, split), (split, r1))])
    quadrature = np.concatenate([(hi-lo)*weights/2 for lo, hi in ((r0, split), (split, r1))])
    g, dg = shallow_normal_mode(kappa, wave, radial)
    lift = (radial-r0)*(r1-radial)/(r1-r0)
    h = lift*g
    dh = (r0+r1-2*radial)/(r1-r0)*g+lift*dg
    # The compact envelope vanishes before the earliest cap through each wall.
    # h has zero trace and partial_n h=-g, so i f' h cancels the cutoff error
    # in the boundary condition of exp(i k tau) f g.
    envelope = Polynomial([1., 0., -1.])**4
    half_width = .09
    integrals = np.array([half_width**(1-2*j)*np.dot(weights, envelope.deriv(j)(nodes)**2)
                          for j in range(3)])
    gg, gh, hh = [quadrature @ y for y in (g*g, g*h, h*h)]
    spatial_h = quadrature @ (dh**2+2*h*h/radial**2)
    stationary = (quadrature @ (dg**2+(2/radial**2+temporal**2)*g**2)
                  - ((temporal+ORIENTATION/WALLS)*(WALLS*normal_trace)**2).sum())
    np.testing.assert_allclose(stationary/gg, eigenvalue, rtol=4e-10, atol=2e-7)
    norm = integrals[0]*gg+integrals[1]*hh
    energy = (integrals[0]*stationary
              +integrals[1]*(spatial_h+gg-4*temporal*gh+temporal**2*hh)+integrals[2]*hh)
    return energy/norm


def heat_boundary_density(speed):
    """Leading four-component ghost boundary density from the planar Robin kernel."""
    # Pair +/- Euclidean tangential momenta before integrals to avoid the
    # individually growing erfcx of the attractive Robin channel.
    averaged = quad(lambda z: np.exp(-(1-speed**2)*z*z), 0., np.inf, epsabs=2e-11)[0]/np.sqrt(np.pi)
    return -1+averaged


def heat_density_check():
    speeds = np.array([0., SUBCRITICAL, .8, .95, .99])
    measured = np.array([heat_boundary_density(c) for c in speeds])
    expected = -1+1/(2*np.sqrt(1-speeds**2))
    np.testing.assert_allclose(measured, expected, atol=2e-10, rtol=0)
    # Independent sign test on the scalar normal coefficient. The continuum
    # phase derivative is supplemented by the bound state when alpha < 0.
    for alpha in (-1.2, -.3, .4, 1.7):
        scattering = quad(lambda p: alpha*np.exp(-p*p)/(p*p+alpha*alpha), 0., np.inf)[0]/np.pi
        if alpha < 0:
            scattering += np.exp(alpha*alpha)
        np.testing.assert_allclose(scattering, .5*erfcx(alpha), atol=3e-13)
    return speeds, measured


def subcritical_trace_check():
    """Dissipative Lorentzian ghost bound on the inherited shell."""
    errors = []
    for ell in (0, 1, 2, 16, 128):
        for gamma in (.1, 1., 3.):
            for factor in (.1, .65, 1., 1.4, 2.3):
                rate = gamma+1j*factor*(ell+.5)/WALLS[1]
                radial = ghost_chart(ell, -1j*rate)
                weighted = WALLS[:, None]*radial/WALLS[None, :]
                inverse_norm = 1/np.linalg.svd(weighted+SUBCRITICAL*rate*np.eye(2), compute_uv=False)[-1]
                errors.append(SUBCRITICAL*abs(rate)*inverse_norm)
    assert max(errors) <= 1.+2e-12
    return max(errors)


def same_packet_check():
    """Keep the finite ADM integration and the original quadrupole cap state."""
    r, w = radial_rule(CENTER, 36)
    rates = stable_spectrum(WALLS, False, 384)[0]
    fields, norm = wall_spectral_data(WALLS, rates, False)
    traces = fields/np.sqrt(norm)
    discrepancies = []
    for steps in (12, 24):
        for theta in (0., np.pi/2):
            (p, p_source, p_defect), (q, q_source, q_defect) = [
                bordered_unswitched(r, w, -.4, theta, chart, rates, traces, 0., 128.,
                                    blocks=packet_blocks, steps=steps, outgoing_speed=SUBCRITICAL)
                for chart in ("position", "outgoing")]
            difference = p-q
            discrepancies.append(max(abs(difference.real), abs(np.angle(np.exp(1j*difference.imag))),
                                     abs(p_source-q_source), p_defect, q_defect))
    assert max(discrepancies) < 2e-9
    return max(discrepancies)


def subcritical_wall_pencils():
    """Verify the independent outgoing chart in the unreduced Fourier rows."""
    differences = []
    for ell in (0, 1, 2, 16, 128, 512):
        for factor in (.55, 1., 1.25):
            rate = 1.+1j*factor*(ell+.5)/WALLS[1]
            _, defect, _ = even_boundary_pencils(ell, rate, outgoing_speed=SUBCRITICAL)
            differences.append(defect)
    return max(differences)


def check():
    temporal, rows, expansion_error = wick_check()
    localized = np.array([localized_rayleigh(k) for k in temporal[2:]])
    assert localized[-1] < 0 and abs(localized[-1]/temporal[-1]+2/WALLS[1]) < .15
    return (temporal, rows, expansion_error, localized, heat_density_check(),
            subcritical_trace_check(), same_packet_check(), metric_wick_check(), subcritical_wall_pencils())


if __name__ == '__main__':
    temporal, rows, error, localized, densities, bound, packet, metric, boundary = check()
    print('Euclidean normal ghost poles (speed .5, .8, 1; inner / outer):', rows.tolist())
    print('Largest high-frequency asymptotic defect:', error)
    print('Compact-cap critical ghost Rayleigh values:', localized)
    print('Oblique ghost boundary densities:', densities)
    print('Subcritical Lorentzian bound ratio and original packet discrepancy:', bound, packet)
    print('Metric asymptotic slopes, exact slopes and minimum constraint projection:', metric)
    print('Unreduced finite-frequency gauge determinant defect:', boundary)
