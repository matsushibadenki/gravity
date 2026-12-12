import numpy as np
import pytest
import sympy as sp

import area_response
import curved_ball_entropy_filter
import curved_collar_action
import curved_collar_angular_domain
import curved_collar_boundary_domain
import einstein_master_seam_jets
import embedded_euclidean_wall
import euclidean_boundary_symbol
import free_boson_clock_paired_tail
import free_boson_clock_pinching_alignment
import free_boson_clock_spectral_path
import free_boson_clock_tangent
import low_energy_curved_ball
import proper_distance_collar
import static_clock_and_free_fall
import tilted_adm_charged_links
import tilted_adm_constraint_regulator
import tilted_adm_contour
import tilted_adm_corner_wedge
import tilted_adm_elastic_domain
import tilted_adm_elastic_outgoing
import tilted_adm_elastic_ultraviolet
import tilted_adm_elastic_walls
import tilted_adm_endpoints
import tilted_adm_grid
import tilted_adm_hessian
import tilted_adm_monopole_measure
import tilted_adm_proper_time_ghost
import tilted_adm_proper_time_reference
import tilted_adm_wall_order
import tilted_adm_york_angular
import tilted_adm_york_unswitched
import tilted_adm_york_wall
import tilted_collar_action
import tilted_collar_angular_domain
import tilted_collar_cutoff
import tilted_collar_packet
import tilted_wall_high_momentum


def test_reference_area_response():
    area_response.check_curved_boundaries()
    area_response.check_fixed_volume()


def test_low_energy_area_response_counterexample():
    low_energy_curved_ball.spectrum_check()
    low_energy_curved_ball.normalization_check()
    curved_ball_entropy_filter.main()


def test_moving_vacuum_collar():
    proper_distance_collar.collar_check()
    proper_distance_collar.small_ball_check()


def test_static_clock_free_fall_and_tides():
    static_clock_and_free_fall.check()


def test_curved_collar_action():
    curved_collar_action.check()


def test_tilted_collar_action():
    tilted_collar_action.check()


def test_euclidean_collar_boundary_symbol():
    euclidean_boundary_symbol.check()


def test_normal_wall_gauge_reduction():
    embedded_euclidean_wall.check_embedded_symbol()
    embedded_euclidean_wall.check_normal_canonical_pair()


def test_normal_wall_shape_momentum():
    embedded_euclidean_wall.check_flat_wall_momentum()
    embedded_euclidean_wall.check_curved_wall_momentum()
    embedded_euclidean_wall.check_curved_bending_momentum()


def test_curved_wall_bending_and_induced_metric():
    embedded_euclidean_wall.check_curved_induced_data()


def test_coupled_collar_boundary_kernel_in_both_gauges():
    curved_collar_boundary_domain.check()


def test_dipole_and_quadrupole_collar_boundary_kernels():
    curved_collar_angular_domain.check()


def test_static_and_complementary_collar_boundary_kernels():
    curved_collar_angular_domain.check_remaining_time_sectors()


def test_tilted_angular_boundary_kernels_and_dirichlet_vacuum():
    tilted_collar_angular_domain.check()


def test_tilted_packet_measure_preserves_unstable_pair_in_both_gauges():
    tilted_collar_packet.check_refinement()


def test_tilted_packet_proper_time_and_relative_ghost_determinant():
    tilted_collar_cutoff.check()


def test_tilted_wall_ward_rows_and_negative_heat_branch():
    tilted_wall_high_momentum.check()


def test_positive_logdet_preserves_accumulated_phase():
    lower = np.array([[2., 0., 0.], [.3, 1., 0.], [.1, -.5, .25]])
    modes = 1 + 1j * np.array([3., 5., 9.])
    kernel = lower @ np.diag(modes) @ lower.T
    expected = 2 * np.log(.5) + np.log(modes).sum()
    assert expected.imag > np.pi
    np.testing.assert_allclose(tilted_collar_packet.positive_logdet(kernel), expected,
                               rtol=0, atol=2e-14)
    with pytest.raises(np.linalg.LinAlgError):
        tilted_collar_packet.positive_logdet(np.diag([1., -1.]))


def test_tilted_adm_constraint_first_contour():
    tilted_adm_contour.check()


def test_tilted_adm_common_gauge_grid_and_constraint_projection():
    tilted_adm_grid.check()


def test_bare_adm_hessian_and_tilted_cap_measure():
    tilted_adm_hessian.check()


def test_tilted_cap_joint_phase_and_bordered_transfer():
    tilted_adm_endpoints.check()


def test_tilted_charged_adm_links_and_cutoff_scope():
    tilted_adm_charged_links.check()


def test_independent_wall_clocks_and_causal_charge_order():
    tilted_adm_wall_order.check()


def test_york_wall_pressure_and_relative_cutoff():
    tilted_adm_york_wall.check()


def test_unswitched_york_packet_and_mass_subtractions():
    tilted_adm_york_unswitched.check()


def test_york_annulus_high_angular_instability():
    tilted_adm_york_angular.check()


def test_elastic_two_wall_constraint_and_uniform_angular_energy():
    tilted_adm_elastic_walls.check()


def test_elastic_wall_quadrupole_packet():
    tilted_adm_elastic_walls.quadrupole_transfer()


def test_elastic_unreduced_boundary_and_tilted_exceptional_harmonics():
    tilted_adm_elastic_domain.check()


def test_elastic_outgoing_causality_packet_and_signed_contour():
    tilted_adm_elastic_outgoing.check()


def test_elastic_surface_and_propagating_ultraviolet_subtractions():
    tilted_adm_elastic_ultraviolet.check()


def test_elastic_proper_time_references_and_reduced_log():
    tilted_adm_proper_time_reference.check()


def test_elastic_proper_time_ghost_and_metric_obstructions():
    tilted_adm_proper_time_ghost.check()


def test_tilted_monopole_constraint_first_measure():
    tilted_adm_monopole_measure.check()


def test_tilted_constraint_projected_history_regulator():
    tilted_adm_constraint_regulator.check()


def test_tilted_scalar_wedge_and_subcritical_ghost_exponents():
    tilted_adm_corner_wedge.check()


def test_tilted_cap_normal_and_ghy():
    x = sp.symbols("x", real=True)
    lapse, radius, cap = [sp.Function(name)(x) for name in ("N", "f", "T")]
    velocity = lapse*cap.diff(x)
    norm = 1-velocity**2
    normal = sp.Matrix([1/(lapse*sp.sqrt(norm)), velocity/sp.sqrt(norm)])
    metric = sp.diag(-lapse**2, 1)
    tangent = sp.Matrix([cap.diff(x), 1])
    assert sp.simplify((normal.T*metric*normal)[0]+1) == 0
    assert sp.simplify((tangent.T*metric*normal)[0]) == 0
    volume = lapse*radius**2
    cap_density = -2*radius**2*sp.sqrt(norm)*(volume*normal[1]).diff(x)/volume

    profiles = (np.polynomial.Polynomial([1.2, 0.3, -0.08]), np.polynomial.Polynomial([1., 0.7, -0.2, 0.09]),
                np.polynomial.Polynomial([0.7, 0.32, -0.10, 0.06]))
    substitutions = {field: sum(c*x**i for i, c in enumerate(poly.coef))
                     for field, poly in zip((lapse, radius, cap), profiles)}
    points = np.linspace(-0.23, 0.31, 7)
    expected = sp.lambdify(x, cap_density.subs(substitutions).doit(), "numpy")(points)
    np.testing.assert_allclose(tilted_collar_action.cap_ghy_density(points, *profiles, 1), expected, atol=1e-13, rtol=0)


@pytest.mark.parametrize("time_signature", [1, -1], ids=["euclidean", "lorentzian"])
def test_curved_collar_scalar_from_metric(time_signature):
    tau, x, theta, phi = sp.symbols("tau x theta phi", real=True)
    coordinates = tau, x, theta, phi
    lapse, radius = [sp.Function(name, positive=True)(x) for name in ("N", "f")]
    metric = sp.diag(time_signature*lapse**2, 1, radius**2, radius**2*sp.sin(theta)**2)
    inverse = metric.inv()
    indices = range(4)
    connection = {
        (a, b, c): sp.simplify(sum(inverse[a, d]*(metric[d, c].diff(coordinates[b])
                                               +metric[d, b].diff(coordinates[c])
                                               -metric[b, c].diff(coordinates[d]))/2 for d in indices))
        for a in indices for b in indices for c in indices
    }
    scalar = sum(inverse[b, b]*sum(
        connection[a, b, b].diff(coordinates[a])-connection[a, b, a].diff(coordinates[b])
        +sum(connection[a, a, c]*connection[c, b, b]-connection[a, b, c]*connection[c, b, a]
             for c in indices) for a in indices) for b in indices)
    density = lapse*radius**2*sp.simplify(scalar)
    action = 2*lapse*(1+radius.diff(x)**2)+4*lapse.diff(x)*radius*radius.diff(x)
    face = 2*lapse.diff(x)*radius**2+4*lapse*radius*radius.diff(x)
    assert sp.simplify(density+face.diff(x)-action) == 0
    trace = -sum(inverse[b, b]*connection[1, b, b] for b in (0, 2, 3))
    assert sp.simplify(2*lapse*radius**2*trace-face) == 0
    lapse_variation = sp.diff(action, lapse)-sp.diff(sp.diff(action, lapse.diff(x)), x)
    assert sp.simplify(lapse_variation-density.subs(lapse, 1).doit()) == 0

    # Compare the numerical bulk density directly to the metric-derived expression.
    n_poly = np.polynomial.Polynomial([1.2, 0.3, -0.08])
    f_poly = np.polynomial.Polynomial([1.0, 0.7, -0.2, 0.09])
    numeric_density = density.subs({lapse: sum(c*x**i for i, c in enumerate(n_poly.coef)),
                                    radius: sum(c*x**i for i, c in enumerate(f_poly.coef))}).doit()
    points = np.linspace(-0.23, 0.31, 7)
    np.testing.assert_allclose(curved_collar_action.curvature_density(points, n_poly, f_poly),
                               sp.lambdify(x, numeric_density, "numpy")(points), rtol=0, atol=1e-13)


def test_vacuum_master_seam_jets():
    einstein_master_seam_jets.check()


def test_gaussian_entropy_controls():
    free_boson_clock_paired_tail.check()
    free_boson_clock_pinching_alignment.check_alignment()
    free_boson_clock_pinching_alignment.check_products()
    free_boson_clock_spectral_path.check_spectral_path()
    free_boson_clock_tangent.check_tangent()


@pytest.mark.slow
def test_gaussian_tangent_multiprecision():
    free_boson_clock_tangent.check_tangent_high_precision()


def test_compact_phase_probe_separates_reachable_state_from_reachable_flow():
    from einstein_compact_phase_audit import audit_history, bounded_correction

    eye = np.eye(4)
    poisson = np.block([[np.zeros((2, 2)), np.eye(2)],
                        [-np.eye(2), np.zeros((2, 2))]])
    constraints = eye[[1]]
    multipliers = eye[:, [3]]
    measured = eye[[0, 2]]
    references = eye[:, [0, 2]]*np.array([1., .5])
    targets = np.array([[1., .5], [.5, -2.]])
    hamiltonian = np.diag([2., 0., 1., 0.])
    consistent = audit_history([constraints], measured, targets, references,
                               poisson@hamiltonian, multipliers, poisson, 1, .5, "control", 1e-8)
    np.testing.assert_allclose(consistent[0], [0., 0., 0., 0., 0., .5, 0.], atol=1e-13)

    # The gauge velocity becomes the independent canonical momentum. Its
    # multiplier only shifts the conjugate charge and cannot fix this defect.
    hamiltonian[2, 3] = hamiltonian[3, 2] = 1.
    obstructed = audit_history([constraints], measured, targets, references,
                               poisson@hamiltonian, multipliers, poisson, 1, .5, "control", 1e-8)
    assert obstructed[0, 2] > .99
    np.testing.assert_allclose(obstructed[0, 3:], 0., atol=1e-13)

    correction = bounded_correction(np.eye(2), np.array([[3., 0.], [4., 0.]]), [1., 0.])
    np.testing.assert_allclose(correction, [[.6, 0.], [.8, 0.]], atol=1e-14)


def test_compact_spline_phase_data_belong_to_the_quartic_tensor_space():
    from einstein_compact_master_momentum import (
        compact_master_fields, compact_support, master_metric, master_velocity_shift,
    )
    from einstein_compatible_momentum_basis import R, amplitudes

    displacement, velocity, acceleration = compact_master_fields("spline")
    _, cutoff = compact_support("spline")
    phase_data = (master_metric(displacement), amplitudes(3*velocity/8, sp.S.Zero),
                  master_metric(velocity), amplitudes(3*acceleration/8, sp.S.Zero))
    for h, b, k, d in phase_data:
        chart = ((k+d)/R**2, 2*d, 2*(b-d)/R**2, (h-k+d-4*b)/R**4)
        for component in chart:
            polynomial = sp.Poly(sp.cancel(component), R)
            assert all(degree <= 8 and degree % 2 == 0 for (degree,), _ in polynomial.terms())
            assert polynomial.eval(cutoff) == 0

    pairing = sp.integrate(3*displacement*velocity/10, (R, 0, cutoff))
    assert pairing == sp.Rational(131072, 10606611015)

    symbolic_velocity = sp.Function("velocity")(R)
    shift = master_velocity_shift(symbolic_velocity)
    for component in shift:
        polynomial = sp.Poly(sp.cancel(component.subs(symbolic_velocity, velocity).doit()), R)
        assert all(degree <= 8 and degree % 2 == 0 for (degree,), _ in polynomial.terms())
        assert polynomial.eval(cutoff) == polynomial.diff().eval(cutoff) == 0


def test_compact_master_spline_lifts_preserve_bulk_constraints_and_cutoff():
    import mpmath as mp
    from einstein_compact_master_momentum import (
        compact_spline_amplitudes, compact_spline_knots, master_metric,
    )
    from einstein_compatible_momentum_basis import R, amplitudes
    from einstein_multiplier_precision import spline_values

    s = sp.Symbol("s")
    profile = sp.Function("f")(s)
    master = R**3*profile.subs(s, R**2)
    for order, expected in ((1, amplitudes(master, sp.S.Zero)), (2, master_metric(master))):
        tensor = compact_spline_amplitudes(s, *(profile.diff(s, j) for j in range(order+1)))
        assert all(sp.simplify(sp.sympify(a).subs(s, R**2)-b) == 0
                   for a, b in zip(tensor, expected))

    with mp.workdps(35):
        edges = [mp.mpf(r)/6 for r in (0, 2, 4, 5, 6)]
        for continuity, dropped in ((3, 4), (1, 2)):
            knots = compact_spline_knots(edges, continuity)
            # Check the support and the first derivative from inside, where
            # spline_values would otherwise choose the identically zero side.
            terminal = spline_values(knots, knots[-1], left_limit=True, second=True)
            assert all(not any(row[:-dropped]) for row in terminal[:min(dropped, 3)])


def test_compact_spline_momentum_projection_preserves_charge_resolvable_modes():
    from einstein_compact_phase_audit import compatible_spline_momentum

    primary = np.array([[1., 0., 1.], [0., 1., 0.]])
    momentum, error, rank = compatible_spline_momentum(primary, [2], np.eye(3)[:, :2], np.array([.6, .5]))
    assert rank == 1
    np.testing.assert_allclose(momentum, [.6, 0., 0.])
    np.testing.assert_allclose(error, .8)


def test_compact_local_refinement_retains_the_velocity_jump_cancellation():
    from scipy.interpolate import BSpline

    from einstein_compact_local_refinement import displacement_sweep, shift_sweep, velocity_jumps
    from einstein_compact_master_momentum import compact_spline_knots

    edges = [0., 1/3, 1/2, 2/3, 5/6, 1.]
    knots = compact_spline_knots(edges, 1)
    coefficients = np.r_[np.linspace(-.2, .2, len(knots)-7), 0., 0.]
    momentum = BSpline(knots, coefficients, 4, extrapolate=False)
    master, shift = velocity_jumps(momentum)
    assert np.linalg.norm(master) > .1
    np.testing.assert_allclose(master+shift, 0., atol=1e-12)
    production, matched = shift_sweep(edges, momentum, 12)
    assert production[0] > .1
    assert matched[0] < 1e-12

    coarse, refined = displacement_sweep(edges, momentum, (16, 64), 12)
    assert refined[3] < coarse[3]/20
    assert refined[5] < 1e-11
    assert abs(refined[7]) < abs(coarse[7])/20


def test_compact_adm_link_recovers_the_fixed_momentum_velocity_in_both_gauges():
    from scipy.interpolate import BSpline

    from einstein_compact_local_refinement import evaluate, radial_rule, weighted_fit
    from einstein_compact_master_momentum import compact_spline_knots
    from einstein_compact_time_link import (
        assemble_face, assemble_link, gauge_diagnostics, matched_shift_splines, smearing_lifts, spline_space,
    )

    edges = [0., 1/3, 2/3, 5/6, 1.]
    modes = spline_space(compact_spline_knots(edges, 1), 4, 2)
    radius, weights = radial_rule(edges, 20)
    coefficients = weighted_fit(evaluate(modes, radius**2), np.maximum(0., 1-(1.5*radius)**2)**3, weights)
    momentum = BSpline(modes.t, modes.c@coefficients, 4, extrapolate=False)
    shifts = matched_shift_splines(edges)
    tests = smearing_lifts(3, rational_mesh=True)
    count = tests.shift_count+sum(spline.c.shape[1] for spline in shifts)
    displacement_edges = sorted({*edges, .25, .5, .75})
    displacement = spline_space(compact_spline_knots(displacement_edges, 3), 4, 4)
    faces = (assemble_face(edges, tests, displacement, momentum, shifts, count, 16,
                           direct_mass=True, kinetic_lift=True, spatial_lift=True),
             assemble_face([2-r for r in reversed(edges)], tests, None, None, (), count, 16,
                           direct_mass=True))
    link = assemble_link(faces)
    assert np.linalg.norm(link.shift_square) < 1e-10
    for gauge in ('average', 'inner'):
        history, velocity_error, acceleration_error = gauge_diagnostics(link, faces, momentum, gauge)
        assert len(history) == 9
        assert np.linalg.norm(velocity_error) < 1e-9
        assert np.linalg.norm(acceleration_error) < 1e-8


def test_compact_link_precision_resolves_spline_jets_and_a_small_retained_direction():
    from fractions import Fraction

    import mpmath as mp

    from einstein_compact_link_precision import product, row_span, spline_jet, spline_knots, tensor_chart

    with mp.workdps(45):
        edges = [Fraction(0), Fraction(1, 3), Fraction(2, 3), Fraction(1)]
        knots = spline_knots(edges, 5, 1)
        for left in (False, True):
            jets = spline_jet(knots, mp.mpf(1)/9, 5, 4, left=left)
            assert abs(mp.fsum(jets[0])-1) < mp.mpf('1e-39')
            assert max(abs(mp.fsum(values)) for values in jets[1:]) < mp.mpf('1e-39')

        samples = mp.matrix([[1, 1, 2], [0, mp.mpf('1e-8'), mp.mpf('2e-8')], [0, 0, 0]])
        gram = product(samples.T,samples)
        cutoff = mp.mpf('1e-10')
        chart, rank, discarded, retained = tensor_chart(samples,gram,1,cutoff)
        assert rank == 1 and discarded < cutoff < retained
        assert mp.norm(product(chart.T, product(gram, chart))-mp.eye(2)) < mp.mpf('1e-28')
        span, discarded, retained = row_span(samples.T,cutoff)
        assert span.rows == 2 and discarded < cutoff < retained
        assert mp.norm(product(span,span.T)-mp.eye(2)) < mp.mpf('1e-38')
