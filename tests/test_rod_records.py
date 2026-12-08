import numpy as np
from scipy.special import ndtr

from free_boson_clock_ensemble import mixture_purity_data
from free_boson_clock_slice import clock_slice, periodic_difference
from free_boson_rod_mode_tail import (
    bounded_pair_sums, mode_tail_response, paired_mode_purities, site_sector_purities,
)
from free_boson_rod_records import (
    RATE, TIME, ClockPolynomial, bounded_log_purity, disk_rule, endpoint_disk_rule,
    endpoint_preimage, interval_mode_basis, interval_modes, mixture_log_purity, normal_panels,
    renyi_tail_bound, response,
    rod_record_axes, spacelike_certificate,
)
from free_boson_rod_repeatability import PROBE_VARIANCE, repeatability
from free_boson_rod_source_response import source_pair_log_ratio


def test_disk_rule_mass_and_truncated_gaussian_covariance():
    radius = 3.
    samples, weights = disk_rule(radius, 20, 16)
    energy = radius**2/2
    tail = np.exp(-energy)
    variance = 1-energy*tail/(1-tail)

    np.testing.assert_allclose(weights.sum(), 1., atol=2e-14, rtol=0)
    np.testing.assert_allclose(weights @ samples, 0., atol=2e-14, rtol=0)
    np.testing.assert_allclose(samples.T @ (weights[:, None]*samples),
                               variance*np.eye(2), atol=2e-14, rtol=0)


def test_nested_interval_modes_are_canonical_within_each_region():
    a = 1/32
    x = a*np.arange(128)
    t = 0.12+0.03*np.sin(np.pi*x/2)
    few = interval_modes(t, x, -0.13, a, 3, 2).reshape(2, 3, -1)
    more = interval_modes(t, x, -0.13, a, 6, 2).reshape(2, 6, -1)

    np.testing.assert_allclose(few, more[:, :3], atol=2e-14, rtol=0)
    np.testing.assert_allclose(few @ few.transpose(0, 2, 1),
                               np.broadcast_to(np.eye(3), (2, 3, 3)), atol=2e-14, rtol=0)


def test_purity_tail_bound_covers_overlapping_and_orthogonal_states():
    inside = np.array([0.7, 0.3, 0.])
    tail = 0.02
    log_purity = np.log(inside @ inside)
    for outside in (np.array([1., 0., 0.]), np.array([0., 0., 1.])):
        complete = (1-tail)*inside+tail*outside
        assert abs(np.log(complete @ complete)-log_purity) <= renyi_tail_bound(log_purity, tail)


def test_erasing_a_gaussian_readout_preserves_its_displacement_variance():
    nodes, weights = np.polynomial.hermite.hermgauss(18)
    covariance = np.broadcast_to(np.eye(2)/2, (len(nodes), 2, 2))
    variance = 0.2
    means = np.column_stack((np.sqrt(2*variance)*nodes, 0*nodes))
    log_purity, _ = mixture_purity_data(weights/np.sqrt(np.pi), covariance, means)

    np.testing.assert_allclose(-log_purity, np.log1p(2*variance)/2, atol=2e-11, rtol=0)


def test_matched_record_erasure_and_decoupling_control():
    options = dict(length=4, hermite=4, count=3)
    coupled = response(1/12, **options)
    decoupled = response(1/12, rod_coupling=0., clock_coupling=0., frames=(False,), **options)

    np.testing.assert_allclose(*coupled["responses"], atol=2e-9, rtol=0)
    np.testing.assert_allclose(decoupled["gaps"], 0, atol=2e-9, rtol=0)
    assert abs(coupled["gaps"][0, 1]) > coupled["gap_tail_bound"][1]
    assert all(d["observed_tilt"] < d["certificate"][3] < 1 for d in coupled["diagnostics"])


def test_batched_purity_reproduces_the_scalar_gaussian_overlaps():
    covariances = np.array([np.eye(2)*0.6, [[0.7, 0.15], [0.15, 0.8]], np.eye(2)*0.9])
    means = np.array([[0.2, 0.3], [-0.2, 0.], [0., 0.1]])
    weights = np.array([0.3, 0.3, 0.4])
    reference, _ = mixture_purity_data(weights, covariances, means)
    np.testing.assert_allclose(mixture_log_purity(weights, covariances, means, batch=2),
                               reference, atol=2e-15, rtol=0)


def test_weighted_overlap_bound_contains_exact_displaced_purity():
    mesh = np.linspace(-1., 1., 80)
    weights = np.exp(-mesh**2)
    weights /= weights.sum()
    covariances = np.broadcast_to(np.eye(2)/2, (len(mesh), 2, 2)).copy()
    covariances[:, 0, 0] += 0.015*(mesh+1)
    means = 0.04*np.column_stack((mesh, mesh**2))
    direct = mixture_log_purity(weights, covariances, means)
    approx, half_span, count = bounded_log_purity(weights, covariances, means, 5e-12)

    assert abs(approx-direct) <= half_span < 5e-12
    assert count < len(mesh)*(len(mesh)+1)//4


def test_overlap_bound_falls_back_when_components_are_far_apart():
    count = 20
    weights = np.full(count, 1/count)
    covariances = np.broadcast_to(np.eye(2)/2, (count, 2, 2))
    means = np.column_stack((5*np.arange(count), np.zeros(count)))
    exact = mixture_log_purity(weights, covariances, means)
    observed, half_span, evaluated = bounded_log_purity(weights, covariances, means, 5e-12)

    assert half_span == 0.
    assert evaluated == count*(count+1)//2+count
    np.testing.assert_allclose(observed, exact, atol=2e-15, rtol=0)


def test_polar_interval_map_preserves_the_branch_subspace():
    a = 1/24
    x = a*np.arange(96)
    t = 0.12+0.025*np.sin(np.pi*x/2)
    cholesky = interval_modes(t, x, -0.13, a, 14, 0).reshape(2, 14, -1)
    polar = interval_modes(t, x, -0.13, a, 14, 0, "polar").reshape(2, 14, -1)
    rotate = polar @ cholesky.transpose(0, 2, 1)
    np.testing.assert_allclose(rotate @ cholesky, polar, atol=2e-14, rtol=0)
    np.testing.assert_allclose(rotate @ rotate.transpose(0, 2, 1),
                               np.broadcast_to(np.eye(14), (2, 14, 14)), atol=2e-14, rtol=0)


def test_full_interval_qr_preserves_modes_close_to_an_endpoint_crossing():
    a = 1/16
    x = a*np.arange(64)
    t = np.full(64, 0.12)
    options = (t, x, 1e-7*a, a, 16, 0)
    cholesky, factors = interval_mode_basis(*options, "cholesky")
    assert all(np.linalg.cond(factor) > 1e5 for factor in factors)
    assert abs(cholesky[15, 16]) > 1-1e-12
    assert abs(cholesky[31, 24]) > 1-1e-12
    for rows in (cholesky, interval_modes(*options, "polar")):
        rows = rows.reshape(2, 16, -1)
        np.testing.assert_allclose(rows @ rows.transpose(0, 2, 1),
                                   np.broadcast_to(np.eye(16), (2, 16, 16)), atol=4e-15, rtol=0)


def test_endpoint_panels_resolve_proper_distance_and_preserve_normal_mass():
    a = 1/16
    # A monotone stretch of the clock surface covers the first half of the ring.
    x = a*np.arange(64)
    t = 0.1+0.6*np.minimum(x, x[-1]+a-x)
    np.testing.assert_allclose(endpoint_preimage(t, a, 24, 1.), 0.25, atol=1e-14, rtol=0)
    points, weights, defect = endpoint_disk_rule(8., 6, 3, 2, np.diag([0.4, 0.15]),
                                               lambda _: np.full(64, 0.12), a)
    assert defect < 1e-14
    assert np.max(np.linalg.norm(points, axis=1)) < 8.
    np.testing.assert_allclose(weights.sum(), 1., atol=3e-13, rtol=0)
    np.testing.assert_allclose(weights @ points, 0., atol=2e-14, rtol=0)


def test_union_of_source_crossings_preserves_shared_record_measure():
    a = 1/16
    x = a*np.arange(64)
    root = np.diag([0.4, 0.15])
    other = np.array([[0.4, 0.], [0.05, 0.1501]])

    def flat(_):
        return np.full(len(x), 0.12)

    def tilted(_):
        return 0.12+0.02*np.sin(np.pi*x/2)

    args = (8., 4, 2, 1, root, flat, a)
    points, weights, _ = endpoint_disk_rule(*args)
    union, union_weights, defect = endpoint_disk_rule(*args, additional_surfaces=((other, tilted),))
    assert len(union) > len(points)
    assert defect < 1e-12
    np.testing.assert_allclose(union_weights.sum(), weights.sum(), atol=2e-14, rtol=0)
    normalized = union @ rod_record_axes(root)
    alternate = normalized @ rod_record_axes(other).T
    np.testing.assert_allclose(np.linalg.norm(alternate, axis=1), np.linalg.norm(union, axis=1),
                               atol=2e-15, rtol=0)


def test_exterior_panel_order_leaves_the_central_rule_unchanged():
    args = (8., 6, 3, 2, np.diag([0.4, 0.15]), lambda _: np.full(64, 0.12), 1/16)
    left, left_weights, _ = endpoint_disk_rule(*args)
    right, right_weights, _ = endpoint_disk_rule(*args, exterior_order=4)
    inside_left = abs(left[:, 1]) < 4.5
    inside_right = abs(right[:, 1]) < 4.5

    np.testing.assert_array_equal(left[inside_left], right[inside_right])
    np.testing.assert_array_equal(left_weights[inside_left], right_weights[inside_right])
    assert np.count_nonzero(~inside_left) < np.count_nonzero(~inside_right)
    np.testing.assert_allclose(left_weights[~inside_left].sum(), right_weights[~inside_right].sum(),
                               atol=1e-17, rtol=0)


def test_subdivision_preserves_exterior_narrow_panels_and_normal_mass():
    edges = [-3., -1., -0.025, 0.025, 1., 3.]
    rule = np.polynomial.legendre.leggauss(2)
    narrow_rule = np.polynomial.legendre.leggauss(1)
    exterior_rule = np.polynomial.legendre.leggauss(4)
    controls = (edges, rule, narrow_rule, 0.06, 1., exterior_rule)
    coarse, coarse_weights = normal_panels(*controls)
    fine, fine_weights = normal_panels(*controls, central_parts=3)
    unchanged_coarse = (abs(coarse) > 1.) | (abs(coarse) < 0.025)
    unchanged_fine = (abs(fine) > 1.) | (abs(fine) < 0.025)
    np.testing.assert_array_equal(coarse[unchanged_coarse], fine[unchanged_fine])
    np.testing.assert_array_equal(coarse_weights[unchanged_coarse], fine_weights[unchanged_fine])
    for left, right in zip(edges[:-1], edges[1:]):
        assert abs(fine_weights[(fine > left) & (fine < right)].sum()
                   -(ndtr(right)-ndtr(left))) < 2e-16
    assert len(fine)-len(coarse) == 8


def test_shared_record_axes_preserve_disk_and_normalized_rod_coordinate():
    latent = np.array([[0.2, 0.7], [-0.4, -1.5], [1.3, 0.2]])
    for root in (np.array([[0.4, 0.], [0.07, 0.18]]),
                 np.array([[0.5, 0.], [-0.12, 0.22]])):
        axes = rod_record_axes(root)
        points = latent @ axes.T
        records = points @ root.T
        np.testing.assert_allclose(points @ axes, latent, atol=3e-16, rtol=0.)
        np.testing.assert_allclose(records[:, 1]/np.linalg.norm(root[1]), latent[:, 1],
                                   atol=3e-16, rtol=0.)


def test_nested_responses_match_direct_lower_rank():
    options = dict(length=4., hermite=4, frames=(False,))
    nested = response(1/12, count=4, ranks=(2,), **options)
    direct = response(1/12, count=2, **options)
    np.testing.assert_allclose(nested["nested_gaps"][2], direct["gaps"], atol=2e-10, rtol=0)


def test_polar_replay_matches_direct_polar_in_each_rank():
    options = dict(length=4., hermite=4, frames=(False,))
    paired = response(1/12, count=4, ranks=(2,), compare_polar=True, **options)
    for rank in (2, 4):
        direct = response(1/12, count=rank, interval_map="polar", **options)
        np.testing.assert_allclose(paired["polar_gaps"][rank], direct["gaps"],
                                   atol=2e-10, rtol=0)


def test_paired_mode_prefixes_match_independent_purities():
    rng = np.random.default_rng(302)
    weights = rng.dirichlet(np.ones(9))
    root = 0.3*rng.normal(size=(9, 8, 8))
    covariances = np.eye(8)/2+root @ root.transpose(0, 2, 1)
    means = 0.15*rng.normal(size=(9, 8))
    factors = np.eye(4)+np.tril(0.35*rng.normal(size=(9, 4, 4)), -1)
    ranks = (1, 2, 4)
    logs, increments = paired_mode_purities(weights, covariances, means, factors, ranks, batch=5)
    direct = np.empty_like(logs)
    for column, rank in enumerate(ranks):
        keep = np.r_[0:rank, 4:4+rank]
        cov, mu = covariances[:, keep[:, None], keep], means[:, keep]
        factor = factors[:, :rank, :rank]
        values, vectors = np.linalg.eigh(factor @ factor.transpose(0, 2, 1))
        rotation = ((vectors/np.sqrt(values[:, None, :])) @ vectors.transpose(0, 2, 1)) @ factor
        canonical = np.zeros_like(cov)
        canonical[:, :rank, :rank] = canonical[:, rank:, rank:] = rotation
        direct[0, column] = mixture_log_purity(weights, cov, mu, batch=7)
        direct[1, column] = mixture_log_purity(
            weights, canonical @ cov @ canonical.transpose(0, 2, 1),
            (canonical @ mu[..., None])[..., 0], batch=7)
    # The independent polar factorization and different batch reductions each
    # contribute rounding error. An increment subtracts two log purities.
    log_roundoff = 32*np.spacing(np.max(np.abs(direct)))
    np.testing.assert_allclose(logs, direct, atol=log_roundoff, rtol=0)
    np.testing.assert_allclose(increments, -np.diff(direct, axis=1), atol=2*log_roundoff, rtol=0)
    assert abs(increments[1, -1]-increments[0, -1]) > 1e-4


def test_paired_mode_response_preserves_source_and_region_signs():
    options = dict(length=4., hermite=4)
    paired = mode_tail_response(1/12, (2, 4), **options)
    direct = response(1/12, count=4, ranks=(2,), taper=0, compare_polar=True,
                      frames=(False,), **options)
    expected = [[direct["nested_gaps"][2][0, 1], direct["gaps"][0, 1]],
                [direct["polar_gaps"][2][0, 1], direct["polar_gaps"][4][0, 1]]]
    np.testing.assert_allclose(paired["gaps"], expected, atol=3e-12, rtol=0)
    np.testing.assert_allclose(paired["increments"], np.diff(expected, axis=1), atol=3e-12, rtol=0)


def test_record_checkpoint_reuses_the_same_source_states(tmp_path, monkeypatch):
    options = dict(length=4., hermite=4, record_cache=tmp_path)
    fresh = mode_tail_response(1/12, (2, 4), **options)
    assert len(list(tmp_path.glob("*.npz"))) == 2

    def unexpected_propagation(*args, **kwargs):
        raise AssertionError("matching record states should already be cached")

    monkeypatch.setattr("free_boson_rod_mode_tail.propagate_records", unexpected_propagation)
    cached = mode_tail_response(1/12, (2, 4), **options)
    np.testing.assert_array_equal(cached["increments"], fresh["increments"])


def test_quadrature_checkpoint_reuses_only_identical_readings(tmp_path, monkeypatch):
    from free_boson_rod_mode_tail import nominal_record_states

    calls = []

    def propagate(_chain, readings, _steps, rank, _taper, _reference, _chart, *, collect_factors):
        assert collect_factors
        calls.append(readings.copy())
        size = len(readings)
        tag = readings[:, 0]+2*readings[:, 1]
        covariances = np.broadcast_to(tag[:, None, None, None, None], (size, 2, 2, 2*rank, 2*rank))
        means = np.broadcast_to(tag[:, None, None, None], (size, 2, 2, 2*rank))
        factors = np.broadcast_to(tag[:, None, None, None], (size, 2, rank, rank))
        return covariances, means, factors, 0.

    monkeypatch.setattr("free_boson_rod_mode_tail.propagate_records", propagate)
    initial = np.array([[0., 1.], [2., 3.], [4., 5.]])
    changed = np.array([[4., 5.], [6., 7.], [0., 1.]])
    nominal_record_states(None, None, initial, 2, 2, tmp_path, (12,), None)
    actual = nominal_record_states(None, None, changed, 2, 2, tmp_path, (12,), None)
    assert len(calls) == 2
    np.testing.assert_array_equal(calls[1], changed[1:2])
    expected = propagate(None, changed, 2, 2, 0, None, False, collect_factors=True)
    for state, reference in zip(actual, expected[:3]):
        np.testing.assert_array_equal(state, reference)


def test_shared_pair_bound_contains_all_kernels_and_exact_fallback():
    x = np.linspace(-1., 1., 80)
    weights = np.exp(-x*x/2)
    weights /= weights.sum()

    def kernel(i, j):
        return -np.array([0.03, 0.11, 0.20, 0.04])[:, None]*(x[i]-x[j])**2

    exact, _, full_count = bounded_pair_sums(kernel, weights, 4, 0., batch=32)
    logs, bounds, used = bounded_pair_sums(kernel, weights, 4, 5e-11, batch=32)
    assert np.all(np.abs(logs-exact) <= bounds)
    assert used < full_count
    fallback, bounds, _ = bounded_pair_sums(kernel, weights, 4, 5e-11, batch=32, max_pivots=1)
    np.testing.assert_allclose(fallback, exact, atol=2e-15, rtol=0)
    np.testing.assert_array_equal(bounds, 0.)
    pilot, pilot_bounds, _ = bounded_pair_sums(kernel, weights, 4, 5e-11, batch=32,
                                              max_pivots=1, bound_only=True)
    assert np.all(np.abs(pilot-exact) <= pilot_bounds)


def test_cross_source_overlap_bound_contains_log_purity_ratios():
    positions = np.linspace(-1., 1., 45)
    records = np.r_[positions, 1.0003*positions+0.0001]
    weights = np.exp(-positions**2/2)
    weights /= weights.sum()
    width = np.array([0.08, 0.2, 0.5])[:, None]

    def log_kernel(i, j):
        return -width*(records[i]-records[j])**2

    exact = []
    for grid in (positions, records[len(positions):]):
        exact.append(np.log(np.exp(-width[:, :, None]*(grid[:, None]-grid)**2) @ weights @ weights))
    estimate, errors, _, lower = source_pair_log_ratio(log_kernel, weights, 3, 1e-12, 32, batch=16)
    np.testing.assert_array_less(abs(estimate-(exact[1]-exact[0])), errors+1e-15)
    assert np.all(lower <= np.exp(exact))


def test_difference_pivots_bound_small_source_contrasts():
    positions = np.linspace(-2., 2., 60)
    records = np.r_[positions, positions+0.0002*np.sin(3*positions)]
    weights = np.exp(-positions**2/2)
    weights /= weights.sum()
    width = np.array([5., 12.])[:, None]

    def log_kernel(i, j):
        return -width*(records[i]-records[j])**2

    size = len(weights)
    index = np.arange(size)
    a, b = np.meshgrid(index, index, indexing="ij")
    log_purities = [np.log(np.exp(log_kernel(a.ravel()+shift, b.ravel()+shift))
                           @ np.outer(weights, weights).ravel()) for shift in (0, size)]
    estimate, error, used, _ = source_pair_log_ratio(log_kernel, weights, len(width), 1e-14, 45,
                                                    contrast_pivots=True)
    assert used > 2*size*16
    np.testing.assert_array_less(abs(estimate-(log_purities[1]-log_purities[0])), error+1e-14)
    grouped, grouped_error, _, _ = source_pair_log_ratio(log_kernel, weights, len(width), 1e-14, 45,
                                                         contrast_pivots=True, group_size=8)
    np.testing.assert_array_less(abs(grouped-(log_purities[1]-log_purities[0])), grouped_error+1e-14)
    assert grouped_error.max() <= error.max()


def test_narrow_panel_subdivision_preserves_regular_and_exterior_rules():
    rule = np.polynomial.legendre.leggauss(2)
    edges = [-3., -1., -0.025, 0.025, 1., 3.]
    options = (edges, rule, rule, 0.06, 1., rule)
    coarse, mass = normal_panels(*options)
    fine, fine_mass = normal_panels(*options, narrow_parts=2)
    np.testing.assert_array_equal(fine[abs(fine) > 0.025], coarse[abs(coarse) > 0.025])
    np.testing.assert_array_equal(fine_mass[abs(fine) > 0.025], mass[abs(coarse) > 0.025])
    np.testing.assert_allclose(fine_mass[abs(fine) < 0.025].sum(), ndtr(0.025)-ndtr(-0.025),
                               atol=2e-16, rtol=0)


def test_full_site_sector_purity_squares_the_sector_masses():
    weights = np.array([0.3, 0.7])
    one_mode = np.eye(2)/2
    two_modes = np.diag([0.5, 0.8, 0.5, 0.8])
    blocks = {rank: [(rank-1, np.stack((cov, cov)), np.zeros((2, 2*rank)), np.eye(rank))]
              for rank, cov in enumerate((one_mode, two_modes), start=1)}
    logs, masses = site_sector_purities(weights, [blocks, blocks], rank=1)
    expected = np.log([0.3**2+0.7**2, 0.3**2+0.7**2/1.6])
    np.testing.assert_allclose(logs, np.broadcast_to(expected, logs.shape), atol=2e-15, rtol=0)
    assert masses == [{1: 0.3, 2: 0.7}, {1: 0.3, 2: 0.7}]


def test_repeatability_includes_the_first_readouts_momentum_disturbance():
    intrinsic, lab = repeatability(1/16, length=4, delays=(0., 0.05))
    _, rod = repeatability(1/16, length=4, delays=(0., 0.05), chart_shift=-0.13)
    expected = PROBE_VARIANCE*(1.+intrinsic/(intrinsic+PROBE_VARIANCE))
    np.testing.assert_allclose(lab[0], [expected, np.sqrt(2*PROBE_VARIANCE), 0.],
                               atol=2e-14, rtol=0)
    np.testing.assert_allclose(lab, rod, atol=2e-14, rtol=0)
    assert lab[1, 2] > 0
    assert lab[1, 0] > intrinsic


def test_clock_polynomial_reproduces_exact_spectral_roots():
    modes, omega = np.eye(4), np.array([1., 3., 8., 20.])
    posterior = np.array([[0.02, 0.01], [0.04, 0.], [0.03, 0.05], [0.002, 0.002]])
    a, radius = 0.25, 8.
    certificate = spacelike_certificate(modes, omega, posterior, a, radius)
    polynomial = ClockPolynomial.build(modes, omega, posterior, a, certificate, RATE)
    for record in ([0., 0.], [-5., 5.], [7., -1.]):
        exact = clock_slice(modes, omega, posterior @ record, a, periodic_difference(4, a),
                            rate=RATE, target=RATE*TIME)
        np.testing.assert_allclose(polynomial.surface(record), exact, atol=3e-14, rtol=0)
    assert polynomial.remainder < 1e-14


def test_direct_quadrature_contrast_matches_independent_purities():
    from free_boson_rod_quadrature_contrast import merge_rules, source_contrast

    records = np.arange(6.)
    indices, weights = merge_rules((
        (records[:4, None], np.array([1., 2., 3., 4.])),
        (records[2:, None], np.array([3., 2., 3., 2.])),
    ))
    np.testing.assert_array_equal(indices, [[0, 1, 2, 3], [2, 3, 4, 5]])
    coordinates = np.stack((records, 1.0003*records+0.002*records**2))
    widths = np.array([0.2, 0.7])
    log_gram = -widths[None, :, None, None]*(coordinates[:, None, :, None]
                                            -coordinates[:, None, None, :])**2

    def kernel(i, j):
        return log_gram[:, :, i, j], np.zeros((2, 2, len(i)))

    logs, delta, error, lower, pairs = source_contrast(kernel, weights, batch=3)
    purities = np.einsum("qi,sfij,qj->qsf", weights, np.exp(log_gram), weights)
    exact = np.log(purities[:, 1])-np.log(purities[:, 0])
    np.testing.assert_allclose(logs, exact, atol=4e-16, rtol=0)
    np.testing.assert_array_less(np.abs(delta-(exact[1]-exact[0])), error)
    assert np.all(lower <= purities)
    assert pairs == 17


def test_equilibrated_direct_overlaps_agree_with_prefix_and_polar_kernels():
    from free_boson_rod_mode_tail import mode_pair_kernel
    from free_boson_rod_quadrature_contrast import factor_pair, overlap_kernel

    rng = np.random.default_rng(24)
    block = rng.normal(size=(2, 7, 6, 6))
    scale = np.geomspace(.08, 12., 6)
    covariances = (block @ block.swapaxes(-1, -2)+np.eye(6))*scale[:, None]*scale
    means = rng.normal(size=(2, 7, 6))*scale
    factors = np.tril(rng.normal(scale=.2, size=(2, 7, 3, 3)))+np.eye(3)
    left, right = np.array([1, 4, 2, 6]), np.array([0, 4, 2, 3])
    kernel = overlap_kernel(covariances, means, factors, (2, 3), factor_pair)
    actual, allowance = kernel(left, right)
    expected = np.stack([mode_pair_kernel(cov, mu, factor, (2, 3))(left, right)
                         for cov, mu, factor in zip(covariances, means, factors)])
    np.testing.assert_array_less(np.abs(actual-expected), allowance)
