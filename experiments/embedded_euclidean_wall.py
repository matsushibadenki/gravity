"""Normal embedding and displacement momentum in a Euclidean wall control."""

import numpy as np

from curved_collar_action import integrate
from euclidean_boundary_symbol import boundary_symbol


def embedded_zero_symbol(momentum):
    """Return the flat-wall symbol on h_xx, h_xi, |k| chi, and shape momentum.

    The tangential Dirichlet rows have been solved. The last row is the
    linear shape-momentum relation on the normal-displacement sector.
    """
    momentum = np.asarray(momentum)
    scale = np.linalg.norm(momentum)
    direction = momentum/scale
    metric = boundary_symbol(momentum, scale)/scale
    symbol = np.pad(metric, ((0, 1), (0, 2)))
    symbol[-1, -1] = 1.
    curvature = np.r_[0., -1j*direction, 1., 0.]
    normal_gauge = np.r_[-2., 1j*direction, -1., 0.]
    return symbol, curvature, normal_gauge


def check_embedded_symbol():
    minimum = []
    for momentum in (np.array([1., 0., 0.]), np.array([0.5, -2., 3.]), np.array([16., 0., 8.])):
        symbol, curvature, gauge = embedded_zero_symbol(momentum)
        size = len(gauge)
        np.testing.assert_allclose(symbol @ gauge, 0., rtol=0, atol=2e-15)
        np.testing.assert_allclose(curvature @ gauge, 0., rtol=0, atol=2e-15)
        assert size-np.linalg.matrix_rank(symbol) == 2

        # Unit invariant curvature in either gauge has a concrete
        # representative. Their difference is the admitted normal gauge mode.
        metric_representative = gauge.copy()
        metric_representative[-2] = 0.
        embedding_representative = np.eye(size)[-2]
        np.testing.assert_allclose(metric_representative-embedding_representative, gauge, rtol=0, atol=0)
        for row, representative, fp in ((np.eye(size)[-2], metric_representative, -1.),
                                        (np.eye(size)[0], embedding_representative, -2.)):
            assert row @ gauge == fp
            gauge_fixed = np.vstack((symbol, row))
            assert size-np.linalg.matrix_rank(gauge_fixed) == 1
            np.testing.assert_allclose(gauge_fixed @ representative, 0., rtol=0, atol=2e-15)
            np.testing.assert_allclose(curvature @ representative, 1., rtol=0, atol=2e-15)
            fixed_charge = np.vstack((gauge_fixed, curvature))
            minimum.append(np.linalg.svd(fixed_charge, compute_uv=False)[-1])
            assert minimum[-1] > 0.1
    return min(minimum)


def check_normal_canonical_pair():
    """Compare the two gauges in the normal displacement canonical sector."""
    # Coordinates are q, chi, p_q, p_chi. The induced graph displacement
    # is w=q+chi. Its conjugate is p_q and the momentum of chi in the
    # new chart is p_chi-p_q.
    transform = np.array([[1., 1., 0., 0.], [0., 1., 0., 0.],
                          [0., 0., 1., 0.], [0., 0., -1., 1.]])
    identity, zero = np.eye(2), np.zeros((2, 2))
    poisson = np.block([[zero, identity], [-identity, zero]])
    np.testing.assert_array_equal(transform @ poisson @ transform.T, poisson)
    moment_map = transform[-1]
    gauge_flow = poisson @ moment_map
    np.testing.assert_array_equal(gauge_flow, [-1., 1., 0., 0.])
    np.testing.assert_array_equal(transform[[0, 2]] @ gauge_flow, 0.)

    q_section = np.array([[0., 0.], [1., 0.], [0., 1.], [0., 1.]])
    chi_section = np.array([[1., 0.], [0., 0.], [0., 1.], [0., 1.]])
    reduced_form = np.array([[0., 1.], [-1., 0.]])
    for section, fixing in ((q_section, np.eye(4)[0]), (chi_section, np.eye(4)[1])):
        assert abs(fixing @ gauge_flow) == 1.
        np.testing.assert_array_equal(moment_map @ section, 0.)
        np.testing.assert_array_equal(section.T @ poisson @ section, reduced_form)


def check_curved_induced_data():
    """Isolate the curved wall contribution for a pure bending trial mode."""
    # Euclidean time times a sphere in flat space. The two angular
    # principal curvatures are 1/r and the time principal curvature is zero.
    radius = 1.4
    curvature = np.diag([0., 1/radius, 1/radius])
    results = []
    for direction in (np.array([1., 0., 0.]), np.array([0., 1., 0.]), np.array([1., 2., -3.])/np.sqrt(14)):
        projector = np.eye(3)-np.outer(direction, direction)
        tangent = np.column_stack([(1j*(np.outer(direction, v)+np.outer(v, direction))).ravel() for v in np.eye(3)])
        residuals = []
        for momentum in (8., 16., 32., 64.):
            # Hold the normalized normal amplitude |k| w fixed at one.
            normal = (2*curvature/momentum).ravel()
            displacement = np.linalg.lstsq(tangent, -normal, rcond=None)[0]
            residual = np.linalg.norm(normal+tangent @ displacement)
            expected = 2*np.linalg.norm(projector @ curvature @ projector)/momentum
            np.testing.assert_allclose(residual, expected, atol=1e-14, rtol=0)
            assert residual >= 2/(radius*momentum)-1e-14
            residuals.append(residual)
        np.testing.assert_allclose(np.array(residuals[1:])/residuals[:-1], 0.5, atol=1e-13, rtol=0)
        results.append(residuals)
    return np.array(results)


def graph_data(amplitudes, points=64):
    """Return a periodic wall graph and its first two tangential derivatives."""
    axis = 2*np.pi*np.arange(points)/points
    x, y = np.meshgrid(axis, axis, indexing="ij")
    momenta = np.array([[1., 0.], [0., 1.], [1., 1.]])
    phases = np.stack((x, y, x+y), axis=-1)
    weighted_cos = np.cos(phases)*amplitudes
    first = -(np.sin(phases)*amplitudes) @ momenta
    second = -np.einsum("...m,mi,mj->...ij", weighted_cos, momenta, momenta)
    return weighted_cos.sum(axis=-1), first, second


def graph_action_and_momentum(amplitudes):
    """Evaluate the GHY action and coordinate-displacement momentum density.

    The plus-x unit normal points outward in this graph calculation. Remove
    the common coupling and coordinate area. An extra flat direction merely
    contributes a zero principal curvature.
    """
    _, grad, hessian = graph_data(amplitudes)
    norm = np.sqrt(1+np.sum(grad**2, axis=-1))
    inverse = np.eye(2)-grad[..., :, None]*grad[..., None, :]/norm[..., None, None]**2
    curvature = -(inverse @ hessian)/norm[..., None, None]
    trace = np.trace(curvature, axis1=-2, axis2=-1)
    trace_square = np.einsum("...ij,...ji->...", curvature, curvature)
    action = 2*np.mean(norm*trace)
    # The proper displacement is delta w / norm. Its product with the
    # induced area factor removes norm from the Hamilton-Jacobi density.
    momentum = 2*(trace**2-trace_square)
    return action, momentum


def check_flat_wall_momentum():
    base = np.array([0.12, 0.09, 0.07])
    probe = np.array([0.04, -0.015, 0.025])
    probe_profile, _, _ = graph_data(probe)
    _, momentum = graph_action_and_momentum(base)
    expected = np.mean(momentum*probe_profile)
    step = 1e-5
    left, _ = graph_action_and_momentum(base-step*probe)
    right, _ = graph_action_and_momentum(base+step*probe)
    discrepancy = abs((right-left)/(2*step)-expected)
    assert abs(expected) > 1e-5 and discrepancy < 2e-11

    values = [graph_action_and_momentum(base*scale) for scale in (1., 0.5, 0.25, 0.125)]
    action = np.array([abs(term[0]) for term in values])
    pressure = np.array([np.linalg.norm(term[1]) for term in values])
    np.testing.assert_allclose(action[1:]/action[:-1], 1/8, atol=0.003, rtol=0)
    np.testing.assert_allclose(pressure[1:]/pressure[:-1], 1/4, atol=0.008, rtol=0)
    single_action, single_momentum = graph_action_and_momentum(np.array([0.12, 0., 0.]))
    np.testing.assert_allclose(single_action, 0., atol=1e-15, rtol=0)
    np.testing.assert_allclose(single_momentum, 0., atol=1e-15, rtol=0)
    return discrepancy, action[1:]/action[:-1], pressure[1:]/pressure[:-1]


def check_curved_wall_momentum():
    """Check the wall momentum against the on-shell Schwarzschild shell action."""
    mass, radius = 0.23, 1.4

    def lapse(r):
        return np.sqrt(1-2*mass/r)

    def face(r):
        # dN/dx = M/r**2 in outward proper distance x.
        return 2*(mass+2*r*lapse(r)**2)

    normal = lapse(radius)
    eigenvalues = np.array([mass/(radius**2*normal), normal/radius, normal/radius])
    momentum = 2*normal*radius**2*(eigenvalues.sum()**2-eigenvalues @ eigenvalues)
    errors = []
    for step in (0.04, 0.02, 0.01, 0.005):
        left, right = radius-step, radius+step
        proper_width = integrate(lambda r: 1/lapse(r), left, right)
        numerical = (face(right)-face(left))/proper_width
        errors.append(abs(numerical-momentum))
    np.testing.assert_allclose(momentum, 4*normal, atol=2e-14, rtol=0)
    np.testing.assert_allclose(np.array(errors[1:])/errors[:-1], 1/4, atol=0.001, rtol=0)
    return momentum, errors


def check_curved_bending_momentum():
    """Bend a cylinder in flat bulk and independently vary its GHY action."""
    radius, wave = 1.4, 3
    phase = 2*np.pi*wave*np.arange(128)/128
    profile = np.cos(phase)
    gradient = -wave*np.sin(phase)
    hessian = -wave**2*profile

    def action_and_momentum(amplitude):
        areal = radius+amplitude*profile
        normalizer = np.sqrt(1+(amplitude*gradient)**2)
        time_curvature = -amplitude*hessian/normalizer**3
        angular_curvature = 1/(areal*normalizer)
        action = 2*np.mean(areal**2*normalizer*(time_curvature+2*angular_curvature))
        momentum = 4*areal**2*angular_curvature*(2*time_curvature+angular_curvature)
        return action, momentum

    base, _ = action_and_momentum(0.)
    expected = -8*radius*hessian
    action_hessian = np.mean(expected*profile)
    errors = []
    for step in (0.02, 0.01, 0.005, 0.0025):
        left, left_p = action_and_momentum(-step)
        right, right_p = action_and_momentum(step)
        errors.append(abs((left+right-2*base)/step**2-action_hessian))
        assert np.linalg.norm((right_p-left_p)/(2*step)-expected)/np.linalg.norm(expected) < 8*step**2
    np.testing.assert_allclose(np.array(errors[1:])/errors[:-1], 1/4, atol=0.001, rtol=0)
    return action_hessian, errors


if __name__ == "__main__":
    minimum = check_embedded_symbol()
    check_normal_canonical_pair()
    bending = check_curved_induced_data()
    discrepancy, action_ratios, pressure_ratios = check_flat_wall_momentum()
    curved, curved_errors = check_curved_wall_momentum()
    curved_hessian, bending_errors = check_curved_bending_momentum()
    print(f"Minimum normalized singular value with gauge and curvature rows {minimum:.9f}")
    print("Curved induced-metric bending defects at |k|=64", *(f"{value:.6e}" for value in bending[:, -1]))
    print(f"Flat graph displacement variation defect {discrepancy:.3e}")
    print("Flat graph action ratios", *(f"{value:.6f}" for value in action_ratios))
    print("Flat graph momentum ratios", *(f"{value:.6f}" for value in pressure_ratios))
    print(f"Curved wall shape momentum {curved:.9f}")
    print("Curved wall variation errors", *(f"{value:.3e}" for value in curved_errors))
    print(f"Curved bending action Hessian {curved_hessian:.9f}")
    print("Curved bending Hessian errors", *(f"{value:.3e}" for value in bending_errors))
