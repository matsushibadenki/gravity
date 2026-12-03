import numpy as np

from free_boson_clock_ensemble import mixture_purity_data
from free_boson_clock_slice import clock_slice, periodic_difference
from free_boson_rod_records import (
    RATE, TIME, ClockPolynomial, disk_rule, endpoint_disk_rule, endpoint_preimage, interval_modes,
    mixture_log_purity, renyi_tail_bound, response, spacelike_certificate,
)
from free_boson_rod_repeatability import PROBE_VARIANCE, repeatability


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


def test_nested_responses_match_direct_lower_rank():
    options = dict(length=4., hermite=4, frames=(False,))
    nested = response(1/12, count=4, ranks=(2,), **options)
    direct = response(1/12, count=2, **options)
    np.testing.assert_allclose(nested["nested_gaps"][2], direct["gaps"], atol=2e-10, rtol=0)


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
