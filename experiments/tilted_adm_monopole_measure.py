"""Constraint-first ADM phase-space measure for the tilted spherical monopole."""

import numpy as np
from numpy.polynomial import legendre as leg
from scipy.linalg import block_diag, null_space

from tilted_adm_elastic_walls import MATERIAL, ORIENTATION, WALLS
from tilted_adm_grid import DURATION
from tilted_collar_packet import NEWTON_G


def symplectic_inverse(pairs):
    identity = np.eye(pairs)
    zero = np.zeros_like(identity)
    return np.block([[zero, identity], [-identity, zero]])


def lobatto(cells):
    """An exact polynomial derivative and its endpoint integration-by-parts rule."""
    polynomial = leg.Legendre.basis(cells)
    stationary = polynomial.deriv()
    interior = stationary.roots()
    interior -= stationary(interior)/stationary.deriv()(interior)
    x = np.r_[-1., interior, 1.]
    width = np.diff(WALLS)[0]
    radius = WALLS.mean()+width*x/2
    weights = width/(cells*(cells+1)*polynomial(x)**2)
    nodes = polynomial(x)
    separation = x[:, None]-x
    np.fill_diagonal(separation, 1.)
    derivative = np.diag(nodes) @ (1/separation) @ np.diag(1/nodes)
    diagonal = np.zeros(cells+1)
    diagonal[[0, -1]] = ORIENTATION*cells*(cells+1)/4
    np.fill_diagonal(derivative, diagonal)
    derivative *= 2/width
    endpoint = np.eye(cells+1)[[0, -1]]
    flux = endpoint.T @ np.diag(ORIENTATION) @ endpoint
    np.testing.assert_allclose(weights[:, None]*derivative+derivative.T*weights, flux, atol=1e-13)
    np.testing.assert_allclose(derivative @ (radius-WALLS.mean()), 1., atol=2e-12)
    return x, radius, weights, derivative, endpoint


def normalize(rows):
    return rows/np.linalg.norm(rows, axis=1)[:, None]


def constraint_identity():
    """Differentiate the original ADM densities and geometric corner boost."""
    errors = []
    for beta in (.25, -.4):
        r = np.linspace(*WALLS, 15)
        b = np.sqrt(1-beta**2)
        eta, a, p, q = .17*r**3, -.11*r**2, .23*r**2, -.19*r
        eta_r, eta_rr, a_r, p_r = .51*r**2, 1.02*r, -.22*r, .46*r
        m = r*(a/b**3-eta_r/b**2)-beta*p/b-beta**2*eta/b**2
        m_r = ((a+r*a_r)/b**3-(eta_r+r*eta_rr)/b**2
               -beta*p_r/b-beta**2*eta_r/b**2)
        momentum = q-beta*eta_r-b*p_r+beta*a/b

        def geometric(epsilon):
            radius = r+epsilon*eta
            radius_r = 1+epsilon*eta_r
            radius_rr = epsilon*eta_rr
            radial = b+epsilon*a
            radial_r = epsilon*a_r
            p_radial = -r*beta/b+epsilon*p
            p_radial_r = -beta/b+epsilon*p_r
            p_areal = -beta+epsilon*q
            hamiltonian = (-p_radial*p_areal/radius+radial*p_radial**2/(2*radius**2)
                           +radius*radius_rr/radial-radius*radius_r*radial_r/radial**2
                           +radius_r**2/(2*radial)-radial/2)
            shift = p_areal*radius_r-radial*p_radial_r
            boost = np.arctanh(radial*p_radial/(radius*radius_r))
            return np.array([hamiltonian, shift, boost])

        step = 2e-6
        linear = (geometric(step)-geometric(-step))/(2*step)
        expected_boost = (b*p-beta*m+beta*eta)/r
        expected = np.array([-b*m_r+beta*momentum/b, momentum, expected_boost])
        errors.append(np.max(abs(linear-expected)))
    assert max(errors) < 2e-9
    return max(errors)


def monopole_maps(cells, beta):
    """Linearize the spherical ADM mass chart without eliminating the wall pairs."""
    x, radius, w, derivative, edge = lobatto(cells)
    n = len(w)
    identity = np.eye(4*n+4)
    radial, areal, weighted_p, weighted_p_areal, size, size_momentum = np.split(
        identity, [n, 2*n, 3*n, 4*n, 4*n+2])
    p, p_areal = weighted_p/w[:, None], weighted_p_areal/w[:, None]
    r = radius[:, None]
    b = np.sqrt(1-beta**2)
    areal_derivative = derivative @ areal
    signed_edge = np.diag(ORIENTATION) @ edge

    # Spherical ADM mass variables in units where the common angular and 1/G
    # normalization has been factored out of the spherical action.
    mass = r*(radial/b**3-areal_derivative/b**2)-beta*p/b-beta**2*areal/b**2
    momentum = b*p/r-beta*radial/b+beta*areal/r-2*beta*mass/r
    radial_constraint = p_areal-beta*areal_derivative-b*(derivative @ p)+beta*radial/b
    areal_momentum = radial_constraint+beta*derivative @ mass
    wall_pair = edge @ (beta*mass-b*p)
    corrected_areal = w[:, None]*areal_momentum-signed_edge.T @ wall_pair
    darbouxs = np.vstack((mass, areal, w[:, None]*momentum, corrected_areal, size, size_momentum))
    poisson = block_diag(symplectic_inverse(2*n), symplectic_inverse(2))
    canonical_defect = np.max(abs(darbouxs @ poisson @ darbouxs.T-poisson))
    assert canonical_defect < 2e-10

    # The lapse tests vanish at the endpoints. Their bubble-weighted moment
    # matrix spans every polynomial derivative of degree <= cells-1.
    gauss, gauss_weights = leg.leggauss(cells+2)
    derivative_at_gauss = np.stack([leg.Legendre.basis(j).deriv()(gauss) for j in range(n)], axis=1)
    derivative_at_gauss = 2/np.diff(WALLS)[0]*derivative_at_gauss @ np.linalg.inv(leg.legvander(x, cells))
    lapse = (1-gauss**2)[:, None]*leg.legvander(gauss, cells-1)
    mass_rows = (lapse.T*gauss_weights) @ derivative_at_gauss
    assert np.linalg.matrix_rank(mass_rows, tol=1e-9) == cells
    np.testing.assert_allclose(mass_rows @ np.ones(n), 0., atol=2e-12)
    interior = slice(1, n-1)
    constraint = normalize(np.vstack((mass_rows @ mass, corrected_areal[interior], size-(edge @ areal)/WALLS[:, None])))
    # The same physical wall coordinate appears in the independent material
    # size and the gravitational area. Their conjugate momenta add.
    observables = np.vstack((w @ mass/w.sum(), edge @ areal, w @ momentum,
                             edge @ corrected_areal+size_momentum/WALLS[:, None]))
    reality = max(np.max(abs(constraint @ poisson @ constraint.T)),
                  np.max(abs(observables @ poisson @ constraint.T)))
    assert reality < 2e-10
    np.testing.assert_allclose(observables @ poisson @ observables.T, symplectic_inverse(3), atol=2e-10)

    # Common proper time and material-momentum gauges. The second radial
    # chart tests the original Lambda against the proper radial gauge gradients.
    time = momentum[1:]-momentum[0]
    derivative_of_proper_gauge = derivative[:, interior]
    radial_metric = (derivative_of_proper_gauge.T*w) @ radial
    gauges = [normalize(np.vstack((areal[interior], time, size_momentum))),
              normalize(np.vstack((radial_metric, time, size_momentum)))]
    no_corner = np.vstack((mass, areal, w[:, None]*momentum, w[:, None]*areal_momentum, size, size_momentum))
    missing_corner = np.max(abs(no_corner @ poisson @ no_corner.T-poisson))
    assert missing_corner > .01
    return poisson, constraint, gauges, observables, canonical_defect, missing_corner


def quotient_measure(poisson, constraint, gauge, observables, operator):
    """Faddeev–Popov weight and the orthonormal coarea reduction in the raw variables."""
    rows = np.vstack((constraint, gauge))
    quotient = null_space(rows)
    assert quotient.shape[1] == len(observables)
    fp = constraint @ poisson @ gauge.T
    log_fp = np.linalg.slogdet(fp)[1]
    log_coarea = np.log(np.linalg.svd(rows, compute_uv=False)).sum()
    coordinates = observables @ quotient
    # Both the quadratic form and the volume density must descend through
    # the same physical coordinates in each chart.
    jacobian = np.linalg.slogdet(coordinates)[1]
    # Integrate with a square root of the positive form. Forming the raw
    # congruence first would square the conditioning of coordinates.
    gaussian_factor = np.linalg.cholesky(operator).T @ coordinates
    answer = log_fp-log_coarea-np.linalg.slogdet(gaussian_factor)[1]
    return answer, log_fp-log_coarea-jacobian, np.linalg.svd(fp, compute_uv=False)[-1]


def material_wall_action():
    """Derive the fixed-mass monopole wall inertia from the geometric action."""
    nodes, weights = leg.leggauss(28)
    t = (nodes+1)/2
    # Use profiles with both jets vanishing on the caps. On this test
    # the only action variations come from the physical timelike walls.
    profile = np.polynomial.Polynomial([0., 0., 1., -2., 1.])
    size = profile(t)
    velocity = profile.deriv()(t)/DURATION
    acceleration = profile.deriv(2)(t)/DURATION**2
    weights *= DURATION/2
    errors, wall_returns = [], []
    for r, sign, (material_mass, _, spring) in zip(WALLS, ORIENTATION, MATERIAL):
        def original(epsilon):
            scale = 1+epsilon*size
            radius = r*scale
            proper_velocity = r*epsilon*velocity/scale
            proper_acceleration = (r*epsilon*acceleration/scale**2
                                   -r*epsilon**2*velocity**2/scale**3)
            normal = np.sqrt(1+proper_velocity**2)
            curvature = sign*(proper_acceleration/normal+2*normal/radius)
            density = scale*radius**2
            # Factor out the common 1/(2G) from GHY, the York pressure
            # potential and the material profile.
            pressure = 2*sign/r
            return weights @ (density*(curvature-2*pressure/3)
                              +epsilon**2*(material_mass*r**3*velocity**2-spring*r*size**2))

        step = 1e-3
        measured = (original(step)+original(-step)-2*original(0.))/(2*step**2)
        mass = (material_mass-sign)*r**3
        stiffness = (spring+2*sign)*r
        expected = weights @ (mass*velocity**2-stiffness*size**2)
        errors.append(abs(measured-expected)/expected)
        omega = np.sqrt(stiffness/mass)
        mass /= NEWTON_G
        continuous = np.sqrt(mass/(2*np.pi*DURATION*np.sinc(omega*DURATION/np.pi)))
        for steps in (4, 8, 16):
            dt = DURATION/steps
            drift_inverse = mass/(dt*np.sinc(omega*dt/np.pi))
            nodal = 2*np.cos(omega*dt)*np.eye(steps-1)
            nodal -= np.eye(steps-1, k=1)+np.eye(steps-1, k=-1)
            log_kernel = (np.log(drift_inverse/(2*np.pi))-np.linalg.slogdet(nodal)[1])/2
            np.testing.assert_allclose(np.exp(log_kernel), continuous, rtol=2e-13)
        # Both modes have positive mass and T precedes the first caustic.
        wall_returns.append(continuous*np.exp(-1j*np.pi/4))
    assert max(errors) < 2e-7
    return max(errors), np.prod(wall_returns)


def check():
    generator = np.array([[1.4, .11, -.2, .04, -.11, .01],
                          [.11, 2., .06, .1, .08, .16],
                          [-.2, .06, 1.8, -.06, .04, .12],
                          [.04, .1, -.06, 1.1, .2, .08],
                          [-.11, .08, .04, .2, 1.6, -.05],
                          [.01, .16, .12, .08, -.05, 1.9]])
    values, vectors = np.linalg.eigh(generator)
    defects, fp_gaps, raw_mismatch, symplectic, corners = [], [], [], [], []
    for beta in (.25, -.4):
        for cells in (6, 12, 24, 36):
            poisson, constraints, gauges, observables, canonical, missing = monopole_maps(cells, beta)
            symplectic.append(canonical)
            corners.append(missing)
            # Compare a heat-parameter Gaussian probe on the true quotient.
            # The probe is not a choice of physical boundary wavepacket.
            for time in (.02, .08, .32):
                operator = (vectors*np.exp(time*values)) @ vectors.T
                expectations = [quotient_measure(poisson, constraints, gauge, observables, operator)
                                for gauge in gauges]
                for value, density, fp_gap in expectations:
                    defects.append(max(abs(value+time*np.trace(generator)/2), abs(density)))
                    fp_gaps.append(fp_gap)
            raw = []
            for gauge in gauges:
                rows = np.vstack((constraints, gauge))
                weight = np.linalg.slogdet(constraints @ poisson @ gauge.T)[1]
                raw.append(weight-np.log(np.linalg.svd(rows, compute_uv=False)).sum())
            raw_mismatch.append(abs(raw[0]-raw[1]))
    assert max(defects) < 3e-9
    assert min(fp_gaps) > 1e-5
    assert min(raw_mismatch) > .005
    return (constraint_identity(), max(symplectic), min(corners), max(defects),
            min(fp_gaps), min(raw_mismatch), max(raw_mismatch), material_wall_action())


if __name__ == '__main__':
    print('ADM and boost defect, canonical defect, omitted-corner defect, measure defect, '
          'FP gap, raw norm mismatches and fixed-size wall action calibration:', check())
