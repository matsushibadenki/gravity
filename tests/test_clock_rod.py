import numpy as np

from free_boson_clock_rod import compare, erased_renyi


def test_same_measurement_and_moving_interval_in_both_frames():
    result = compare(1/16, length=4, marker_coupling=0, erase=True)

    assert result["cdf_error"] < 2e-13
    assert result["record_error"] < 2e-13
    assert result["clock_error"] < 2e-13
    assert result["branch_error"] < 2e-9
    np.testing.assert_allclose(result["response"][0], result["response"][1], atol=2e-9, rtol=0)
    np.testing.assert_allclose(result["erased"][0], result["erased"][1], atol=2e-9, rtol=0)
    assert abs(result["response"][0]-result["fixed"]) > 1e-3


def test_erasing_record_includes_off_diagonal_gaussian_overlaps():
    weights = np.array([0.25, 0.75])
    states = np.array([[[[0.5]], [[0.5]]], [[[1.]], [[0.25]]]])
    overlap = 1/np.sqrt(1.5*0.75)
    expected = -np.log(weights @ weights+2*weights[0]*weights[1]*overlap)

    np.testing.assert_allclose(erased_renyi(weights, states), expected, atol=1e-15, rtol=0)
