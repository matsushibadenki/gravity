"""Check the displacement and intrinsic area of a moving clock-aligned ball."""

from math import expm1, fsum, isclose, pi

from scipy.optimize import brentq

from ball_windows import ball_minus_one, ball_minus_surface, surface_minus_one


def profile(radius, wave_number):
    return surface_minus_one(radius * wave_number)


def volume_correction(coordinate_radius, amplitude, wave_number, samples=2048):
    """Curved volume minus flat volume at the same coordinate radius."""
    step = coordinate_radius / samples
    return 4 * pi * step * fsum(
        radius**2 * expm1(3 * amplitude * profile(radius, wave_number))
        for index in range(samples)
        for radius in ((index + 0.5) * step,)
    )


def volume(coordinate_radius, amplitude, wave_number, samples=2048):
    return (4 * pi * coordinate_radius**3 / 3
            + volume_correction(coordinate_radius, amplitude, wave_number, samples))


def tracked_shifts(radius, amplitude, wave_number):
    """Solve for the fractional displacement before adding the flat background."""
    def volume_defect(d):
        flat = 4 * pi * radius**3 * d * (1 + d + d**2 / 3)
        return flat + volume_correction(radius * (1 + d), amplitude, wave_number)

    d = brentq(volume_defect, -0.01, 0.01, xtol=1e-100)
    exponent = 2 * amplitude * profile(radius * (1 + d), wave_number)
    area_shift = 4 * pi * radius**2 * (d * (2 + d) + (1 + d)**2 * expm1(exponent))
    return radius * d, area_shift


def tracked_ball(radius, amplitude, wave_number):
    shift, area_shift = tracked_shifts(radius, amplitude, wave_number)
    return radius + shift, 4 * pi * radius**2 + area_shift


def main():
    wave_number, hubble, mp_squared = 0.8, 0.3, 1.0
    center_laplacian = -wave_number**2
    center_curvature = -4 * center_laplacian
    center_expansion = center_laplacian / hubble
    assert isclose(center_curvature + 4 * hubble * center_expansion, 0, abs_tol=1e-14)
    area_limit = -8 * pi * wave_number**2 / 15
    amplitude = 1e-3
    previous_error = float("inf")
    for radius in (0.5, 0.25, 0.125, 0.0625):
        plus = tracked_shifts(radius, amplitude, wave_number)
        minus = tracked_shifts(radius, -amplitude, wave_number)
        moving_radius, area_change = ((left - right) / (2 * amplitude)
                                      for left, right in zip(plus, minus))
        argument = wave_number * radius
        volume_mean = ball_minus_one(argument)
        assert isclose(moving_radius, -radius * volume_mean, rel_tol=1e-5)
        assert isclose(area_change, -8 * pi * radius**2 * ball_minus_surface(argument), rel_tol=1e-5)
        error = abs(area_change / radius**4 - area_limit)
        assert error < previous_error
        previous_error = error

        # This is the expansion contribution to the intrinsic area identity.
        count = 12000
        weighted = sum(
            x**2 * (1 - x**2) * (profile(radius * x, wave_number) + 1)
            for index in range(count)
            for x in ((index + 0.5) / count,)
        )
        expansion_energy = 2 * mp_squared * center_laplacian * 4 * pi**2 * radius**4 * weighted / count
        area_entropy = 2 * pi * mp_squared * area_change
        assert isclose(area_entropy, expansion_energy, rel_tol=1e-5)
        print(f"r={radius:.4f}: coordinate shift/r^3={moving_radius/radius**3:+.8f}, "
              f"area shift/r^4={area_change/radius**4:+.8f}")
    assert previous_error < 0.001


if __name__ == "__main__":
    main()
