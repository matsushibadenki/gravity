import numpy as np
from scipy.linalg import expm

from free_boson_clock_slice import slice_observables
from free_boson_dynamical_rod import SPEEDS, preparation, regions, response
from free_boson_rod_entanglement import scan, two_mode_diagnostics


def test_two_mode_witness_distinguishes_entanglement_from_classical_correlations():
    r = 0.4
    diagonal = np.cosh(2*r)*np.eye(2)/2
    cross = np.sinh(2*r)*np.fliplr(np.eye(2))/2
    entangled = two_mode_diagnostics(diagonal-cross, diagonal+cross, (1., 1.))
    np.testing.assert_allclose(entangled["witness"], np.exp(-4*r))
    np.testing.assert_allclose(entangled["ppt_min"], np.exp(-2*r)/2)
    np.testing.assert_allclose(entangled["log_negativity"], 2*r)

    # A common random displacement of independent vacua gives classical correlations.
    classical = two_mode_diagnostics(np.eye(2)/2+0.2*np.ones((2,2)), np.eye(2)/2, (1., 1.))
    assert classical["mutual_information"] > 0
    assert classical["witness"] >= 1
    assert classical["log_negativity"] < 1e-14


def test_rod_vacuum_witness_depends_on_smearing_at_fixed_grid():
    cases = scan(16, 8., (0.5,))
    for case in cases:
        if case["width"] is None:
            assert case["witness"] < 1 and case["ppt_min"] < 0.5
        else:
            assert case["ppt_min"] > 0.5
            assert case["mutual_information"] > 0


def test_erasing_a_readout_preserves_modes_in_the_unmeasured_fields():
    cases = scan(16, 8., (4.,), readout="rod")
    wide = {(case["pair"], case.get("record")): case for case in cases if case["width"] == 4}
    assert wide["clock", "retained"]["log_negativity"] > wide["clock", None]["log_negativity"]
    for key in ("witness", "ppt_min", "log_negativity", "mutual_information"):
        np.testing.assert_allclose(wide["clock", "erased"][key], wide["clock", None][key],
                                   atol=1e-13, rtol=0)
    assert wide["rod", None]["log_negativity"] > 0
    assert wide["rod", "erased"]["log_negativity"] == 0


def test_three_field_transport_against_constant_time_propagator():
    a, length, time = 0.25, 2., 0.12
    stiffness, _, _ = preparation(a, length, 0., 0.55, 0.6)
    identity = np.eye(len(stiffness))
    generator = np.block([[0*identity, identity], [-stiffness, 0*identity]])
    selected = np.array([0, 3, 6])
    expected = expm(time*generator).T[:, np.r_[selected, len(stiffness)+selected]]

    transported = slice_observables(stiffness, a, np.full(round(length/a), time),
                                   selected, 3, SPEEDS)
    np.testing.assert_allclose(transported, expected, atol=2e-14, rtol=0)


def test_canonical_frequency_balancing_preserves_tilted_transport():
    a, length = 1/16, 4.
    stiffness, _, _ = preparation(a, length, 0., 0.55, 0.6)
    time = 0.12+0.03*np.sin(2*np.pi*a*np.arange(round(length/a))/length)
    original = slice_observables(stiffness, a, time, 6, 3, SPEEDS)
    balanced = slice_observables(stiffness, a, time, 6, 3, SPEEDS, frequency_scale=1/a)
    np.testing.assert_allclose(balanced, original, atol=5e-13, rtol=0)


def test_interacting_rod_and_clock_pullback():
    result = response(1/16, length=4, steps=4)

    assert result["slice_span"] > 1e-3
    assert result["backaction"] > 0
    assert result["cdf_error"] < 1e-12
    assert result["time_error"] < 1e-12
    assert result["canonical_error"] < 1e-11
    assert result["response_error"] < 5e-9
    assert abs(result["gap"][0]) > 1e-4
    assert result["repeat_variance"] < result["variance"]


def test_proper_width_and_continuous_cut_interpolation():
    a, length = 1/16, 4.
    x = a*np.arange(round(length/a))
    time = 0.2+0.6*np.minimum(x, length-x)
    origin = 3.5*a

    hard, interpolated = regions(x, time, origin, a)
    # The slope is 0.6 across the initial interval, so its coordinate width
    # is 1/sqrt(1-0.6**2) = 1.25.
    np.testing.assert_array_equal(hard[0], np.arange(4, 24))
    assert interpolated[0][0][0] == 1.
    for displacement in (-1e-4, 1e-4):
        _, adjacent = regions(x, time, origin+displacement, a)
        mean_first = sum(weight*sites[0] for weight, sites in adjacent[0])
        np.testing.assert_allclose(mean_first, 4+displacement/a, atol=2e-13, rtol=0)


def test_decoupled_clocks_leave_matter_unchanged_on_matched_slice():
    result = response(1/16, length=4, steps=4, rod_coupling=0, clock_coupling=0)

    np.testing.assert_allclose(result["gap"], 0, atol=1e-9, rtol=0)
