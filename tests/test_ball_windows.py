"""Keep the small-ball curvature signal resolved in independent controls."""

from math import pi

import mpmath as mp
import pytest

import cft_ball_balance
import curvature_squared_ball
import moving_clock_ball
import spacetime_ricci_balance
import static_ball
from ball_windows import ball_minus_one, ball_minus_surface, surface_minus_one
from curved_ball_entropy_filter import cosine_profile_responses


@pytest.mark.parametrize("phase", [1e-12, -1e-8, 1e-5, 0.04, 0.5, 3.2, 8.0])
def test_cosine_windows_against_high_precision(phase):
    with mp.workdps(80):
        x = mp.mpf(phase)
        surface = mp.sin(x) / x
        body = 3 * (mp.sin(x) - x * mp.cos(x)) / x**3
        for actual, exact in (
            (ball_minus_surface(phase), body - surface),
            (surface_minus_one(phase), surface - 1),
            (ball_minus_one(phase), body - 1),
        ):
            assert actual == pytest.approx(float(exact), rel=2e-13, abs=0)


def test_zero_mode_has_no_response():
    assert ball_minus_surface(0) == surface_minus_one(0) == ball_minus_one(0) == 0
    assert cosine_profile_responses(1, 0) == (0, 0)
    assert moving_clock_ball.tracked_shifts(1, 1e-3, 0) == (0, 0)


@pytest.mark.parametrize("radius", [1e-4, 1e-8, 1e-12])
def test_independent_area_filter_and_moving_cut(radius):
    area, residual = cosine_profile_responses(radius, 1)
    assert area / radius**4 == pytest.approx(4 * pi / 15, rel=2e-8)
    assert residual / area == pytest.approx(-5, rel=2e-8)
    # The clock metric perturbation is +2 f, opposite to the bond metric -f.
    step = 1e-3
    plus = moving_clock_ball.tracked_shifts(radius, step, 1)
    minus = moving_clock_ball.tracked_shifts(radius, -step, 1)
    dr, da = ((a - b) / (2 * step) for a, b in zip(plus, minus))
    assert dr / radius**3 == pytest.approx(0.1, rel=5e-7)
    assert da / area == pytest.approx(-2, rel=5e-7)


@pytest.mark.parametrize("control", [
    static_ball, cft_ball_balance, curvature_squared_ball, spacetime_ricci_balance,
    moving_clock_ball,
])
def test_ball_response_controls(control):
    control.main()
