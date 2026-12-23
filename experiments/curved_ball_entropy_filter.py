"""Check the first-variation filter on a nonuniform bond-entropy profile."""

from argparse import ArgumentParser
from math import fsum, isclose, pi, sin


def cosine_profile_responses(radius, wave_number, samples=12000):
    """Return fixed-volume area variation and normalized entropy residual."""
    x = wave_number * radius
    # Integrate over |z|/r. The sphere has uniform marginal density and
    # the ball has density 3*(1-u**2)/2 from its cross-sectional area.
    # Keep this independent of the spherical Bessel evaluation in ball_windows.
    if samples < 1:
        raise ValueError("at least one quadrature node is required")
    nodes = [(index + 0.5) / samples for index in range(samples)]
    values = [-2 * sin(x * u / 2)**2 for u in nodes]
    surface_mean = fsum(values) / samples
    volume_mean = 1.5 * fsum((1 - u**2) * f for u, f in zip(nodes, values)) / samples
    # Physical volume is kept fixed in h=(1-epsilon*f) I.
    reference_area = 4 * pi * radius**2
    area_variation = reference_area * (volume_mean - surface_mean)
    residual_over_eta = 2 * reference_area * surface_mean
    return area_variation, residual_over_eta


def plot_responses(output, wave_number):
    """Save the dimensionless responses and their analytic small-ball limits."""
    from matplotlib.figure import Figure

    sizes = [10 ** (-2 + index / 24) for index in range(57)]
    radii = [size / wave_number for size in sizes]
    responses = [cosine_profile_responses(radius, wave_number) for radius in radii]
    area_coefficients = [
        area / (wave_number**2 * radius**4)
        for radius, (area, _) in zip(radii, responses)
    ]
    residual_ratios = [residual / area for area, residual in responses]

    figure = Figure(figsize=(7.5, 2.8), layout="constrained")
    area_axis, residual_axis = figure.subplots(1, 2)
    for axis, values, limit, label in (
        (area_axis, area_coefficients, 4 * pi / 15, r"$\delta A/(q^2r^4)$"),
        (residual_axis, residual_ratios, -5, r"$R_{\mathrm{UV}}/(\eta_0\delta A)$"),
    ):
        axis.set_xscale("log")
        axis.plot(sizes, values, color="#176a9e", label="Ball quadrature")
        axis.axhline(limit, color="#8e482d", linestyle="--", label="Small-ball limit")
        axis.set(xlabel=r"$qr$", ylabel=label)
        axis.grid(alpha=0.2)
    area_axis.legend(loc="lower left", frameon=False, fontsize="small")
    figure.savefig(output, dpi=150)


def main(plot_path=None):
    wave_number = 0.8
    expected_area = 4 * pi * wave_number**2 / 15
    expected_residual = -4 * pi * wave_number**2 / 3
    differences = []
    for radius in (0.4, 0.2, 0.1, 0.05):
        area, residual = cosine_profile_responses(radius, wave_number)
        area_scale, residual_scale = area / radius**4, residual / radius**4
        differences.append(abs(residual / area + 5))
        print(f"r={radius:.2f}  area/r^4={area_scale:.9f}  "
              f"residual/(eta*r^4)={residual_scale:.9f}  ratio={residual/area:.9f}")
    assert all(right < left for left, right in zip(differences, differences[1:]))
    assert isclose(area_scale, expected_area, rel_tol=0.0002)
    assert isclose(residual_scale, expected_residual, rel_tol=0.0002)
    if plot_path is not None:
        plot_responses(plot_path, wave_number)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--plot", metavar="PATH", help="save a figure using Matplotlib")
    main(parser.parse_args().plot)
