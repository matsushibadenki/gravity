"""Evaluate the winding-curvature heat derivative at fixed physical wave number."""

import argparse
from collections import Counter
from functools import cache
from math import comb, factorial, gamma, pi, sqrt
from pathlib import Path

import numpy as np

from curvature_band_matching import LENGTH
from mixed_local_expansion import local_rows, vertex_polynomials
from mixed_transverse_continuum import (
    BANDS, GRIDS, LENGTH_SEQUENCE, LOWEST_REFINEMENT, MATCHED_GRIDS, SHORTEST_REFINEMENT, TIMES,
    integrals, matched_trace, refined_integrals, trace_rows,
)
from pure_curvature_form_factor import longitudinal_rule, unit_rule
from short_mixed_quadrature import project_mixed_densities


def closed_paths(vertices):
    """Count cyclic orbits of ordered insertions at degree (curvature, winding) = (2, 2)."""
    def extend(path, curvature, winding, momentum):
        if curvature == winding == 0:
            if momentum == 0:
                yield min(path[index:] + path[:index] for index in range(len(path)))
            return
        for vertex in vertices:
            b, w, transfer = vertex
            if b <= curvature and w <= winding:
                yield from extend(path + (vertex,), curvature - b, winding - w, momentum + transfer)

    return Counter(extend((), 2, 2, 0))


def shifted_vertex(vertex, offset):
    """Expand only the finite vertex polynomial at k + offset * Q."""
    powers, coefficients = vertex
    shifted = {}
    for (longitudinal, radial, _), matrix in zip(powers, coefficients):
        if np.any(matrix):
            for power in range(longitudinal + 1) if offset else (longitudinal,):
                key = power, radial
                term = comb(longitudinal, power) * offset**(longitudinal - power) * matrix
                shifted[key] = shifted.get(key, 0) + term
    return shifted


@cache
def path_polynomials(axis):
    """Contract vertex products by insertion count and visits to the shifted momentum."""
    vertices = {key: vertex for key, vertex in vertex_polynomials(axis).items()
                if key[:2] != (0, 0) and np.any(vertex[1])}
    grouped = {}
    for path, multiplicity in closed_paths(vertices).items():
        count = len(path)
        positions = np.cumsum([0, *(vertex[2] for vertex in path[:-1])])
        positions -= positions.min()
        assert positions.max() <= 1
        visits = int(positions.sum())
        factors = [shifted_vertex(vertices[vertex], offset) for vertex, offset in zip(path, positions)]
        product = factors[0]
        for factor in factors[1:]:
            updated = {}
            for (longitudinal, radial), matrix in factor.items():
                for (previous_k, previous_p), previous in product.items():
                    key = longitudinal + previous_k, radial + previous_p
                    updated[key] = updated.get(key, 0) + matrix @ previous
            product = updated

        # Cyclicity merges the two end heat intervals of the Duhamel integral.
        weight = (-1)**count * multiplicity / count
        group = grouped.setdefault((count, visits), {})
        for powers, matrix in product.items():
            group[powers] = group.get(powers, 0) + weight * np.trace(matrix)

    result = []
    for (count, visits), group in sorted(grouped.items()):
        powers = np.array(list(group))
        coefficients = np.array(list(group.values()))
        np.testing.assert_allclose(coefficients.imag, 0, rtol=0, atol=1e-10)
        np.testing.assert_allclose(coefficients.real[powers[:, 1] % 2 == 1], 0, rtol=0, atol=1e-10)
        result.append((count, visits, powers.T, coefficients.real))
    return result


@cache
def simplex_rule(count, visits, order):
    if visits == 0:
        return np.zeros(1), np.array([1 / factorial(count - 1)])
    # All propagators carry either k or k+Q. Integrating the simplex at fixed
    # total duration u of the shifted propagators gives a beta weight.
    u, weight = unit_rule(order)
    unshifted = count - visits
    beta = u**(visits - 1) * (1 - u)**(unshifted - 1)
    return u, weight * beta / (factorial(visits - 1) * factorial(unshifted - 1))


RADIAL_MOMENTS = np.array([gamma((degree + 3) / 2) if degree % 2 == 0 else 0.
                           for degree in range(7)]) / (4 * pi**2)


def heat_density(time, wave, axis, order, *, length=None):
    """Return the flat-X-subtracted mixed trace per physical volume."""
    q = sqrt(time) * wave
    # Two powers of the winding leave at most a rank-two transverse angular
    # dependence. vertex_polynomials samples at its angular mean.
    radial = RADIAL_MOMENTS / time**1.5
    trace = 0.
    for count, visits, (power_k, power_p), coefficients in path_polynomials(axis):
        u, weight = simplex_rule(count, visits, order)
        k, gaussian = longitudinal_rule(time, -u * q, length, gaussian_order=4)
        moments = (gaussian[..., None] * k[..., None]**power_k).sum(axis=-2)
        external = 2 * count - 2 - power_k - power_p
        trace += (weight * np.exp(-u * (1 - u) * q**2)) @ (
            moments @ (coefficients * radial[power_p] * q**external))

    k, gaussian = longitudinal_rule(time, np.zeros(1), length, gaussian_order=4)
    flat = (gaussian * (radial[0] * k**2 + radial[2])).sum()
    # Two amplitude derivatives each, divided by the two real Fourier phases.
    # Winding has one power of sqrt(time) per insertion in scaled variables.
    return time * (2 * trace - 4 * flat)


def band_densities(wave, cutoff, time_order, parameter_order, *, length=None):
    nodes, weights = unit_rule(time_order)
    times = cutoff * (1 + nodes)
    kernels = [[heat_density(time, wave, axis, parameter_order, length=length) for time in times]
               for axis in (0, 1)]
    return np.asarray(kernels) @ (cutoff * weights / (times * wave**2))


def subtracted_bands(previous, trace, local_kernel, times):
    """Subtract the independent local term on the same quadrature nodes."""
    fine = integrals(trace - local_kernel, times=times)
    coarse = integrals(previous - local_kernel, times=times)
    fewer = integrals(trace - local_kernel, times=times, stride=2)
    return fine, abs(fine - coarse) + abs(fine - fewer)


def precision_allowance(wave, cutoff):
    """Budget roundoff on the scale of the integrated flat-X term."""
    flat_x_band = 1 / (4 * pi**2 * cutoff * wave**2)
    return 64 * np.finfo(float).eps * flat_x_band


def compare_matched_boxes(directory, local):
    """Check an equal-wave volume change and the most refined shortest band."""
    refined_size, _ = LOWEST_REFINEMENT
    deepest_size, shortest = SHORTEST_REFINEMENT
    cases = ((0, MATCHED_GRIDS[0], tuple(range(len(BANDS)))),
             (3, (refined_size, deepest_size), (shortest,)))
    for index, sizes, bands in cases:
        length = 2 * LENGTH_SEQUENCE[index]
        wave = 4 * pi / length
        times = TIMES[list(bands)]
        values, variations = [], []
        for axis in (0, 1):
            if len(bands) == len(BANDS):
                previous, trace = (matched_trace(directory, index, size, axis, cached_only=True)
                                   for size in sizes)
            else:
                # The intermediate grid stored the shortest band together with the first one.
                _, stored_bands = LOWEST_REFINEMENT
                previous = matched_trace(directory, index, sizes[0], axis, cached_only=True,
                                         bands=stored_bands)[[stored_bands.index(shortest)]]
                trace = matched_trace(directory, index, sizes[1], axis, cached_only=True, bands=bands)
            normalization = LENGTH**3 * length * wave**2
            value, variation = subtracted_bands(previous / normalization, trace / normalization,
                                                local[axis, 0], times)
            values.append(value)
            variations.append(variation)
        prediction = np.array([band_densities(wave, BANDS[band], 32, 16, length=length)
                               for band in bands]).T - local[:, :1] * np.log(2)
        difference = np.asarray(values) - prediction
        allowance = precision_allowance(wave, BANDS[list(bands)])
        np.testing.assert_array_less(abs(difference), np.array(variations) + allowance, err_msg=f"Matched Lx={length:g}")
        print(f"Matched Lx={length:g}, h=2, grids={sizes}: local-subtracted data-fixed={difference.T}, "
              f"variation={np.asarray(variations).T}",
              flush=True)


def compare(directory):
    local = local_rows(directory, 12, cached_only=True)
    np.testing.assert_allclose(local[:, 0], 1 / (4 * pi**2), rtol=0, atol=1e-12)
    for axis in (0, 1):
        np.testing.assert_allclose(heat_density(1., 0., axis, 16), 0., rtol=0, atol=1e-12)
        wave = .25
        expected = np.polynomial.polynomial.polyval(wave**2, local[axis])
        np.testing.assert_allclose(heat_density(1., wave, axis, 16) / wave**2, expected,
                                   rtol=0, atol=1e-11)
    projected = np.array(project_mixed_densities(*local))
    constant = projected[:, 0] * np.log(2)
    print(f"Independent local coefficients [RX, Ricci-clock]: {projected[:, 0]}", flush=True)
    measured_residuals, tails, remainders, measured_remainders = [], [], [], []
    differences, subtracted_differences, ratios, subtracted_ratios, quadratures = [], [], [], [], []
    for index, (length, (coarse, fine)) in enumerate(zip(LENGTH_SEQUENCE, GRIDS)):
        wave = 2 * pi / length
        reference, variations = [], []
        subtracted, subtracted_variation, extended_subtraction = [], [], []
        for axis in (0, 1):
            previous, trace = (trace_rows(directory, index, size, axis, cached_only=True)[0]
                               for size in (coarse, fine))
            normalization = LENGTH**3 * length * wave**2
            value, changes, _ = refined_integrals(previous, trace, length, axis)
            reference.append(value / normalization)
            variations.append(abs(changes).sum(axis=-1) / normalization)
            value, variation = subtracted_bands(previous / normalization, trace / normalization,
                                                local[axis, 0], TIMES)
            subtracted.append(value)
            subtracted_variation.append(variation)
            series = np.polynomial.polynomial.polyval(TIMES * wave**2, local[axis])
            extended_subtraction.append(integrals(trace / normalization - series))

        reference, variations = np.array(reference), np.array(variations)
        subtracted, subtracted_variation = np.array(subtracted), np.array(subtracted_variation)
        extended_subtraction = np.array(extended_subtraction)

        for band, cutoff in enumerate(BANDS):
            label = f"Lx={length:g}, sigma={cutoff:g}"
            periodic, infinite = [np.array([band_densities(wave, cutoff, *order, length=box)
                                           for order in ((32, 16), (16, 16), (32, 8))])
                                  for box in (length, None)]
            quadrature = abs(periodic[1:] - periodic[0]).sum(axis=0)
            allowance = precision_allowance(wave, cutoff)
            quadratures.append(max(quadrature.max(), abs(infinite[1:] - infinite[0]).sum(axis=0).max()))
            observed = variations[:, band]
            difference = reference[:, band] - periodic[0]
            differences.append(difference)
            ratios.append(abs(difference) / observed)
            np.testing.assert_array_less(abs(difference), observed + quadrature + allowance, err_msg=label)

            band_local_subtracted = periodic[0] - local[:, 0] * np.log(2)
            difference_sub = subtracted[:, band] - band_local_subtracted
            variation_sub = subtracted_variation[:, band]
            subtracted_differences.append(difference_sub)
            subtracted_limit = variation_sub + quadrature + allowance
            subtracted_ratios.append(abs(difference_sub) / subtracted_limit)
            np.testing.assert_array_less(abs(difference_sub), subtracted_limit, err_msg=label)
            subtracted_projection = np.array(project_mixed_densities(*subtracted[:, band]))
            extended_projection = np.array(project_mixed_densities(*extended_subtraction[:, band]))
            fixed = np.array(project_mixed_densities(*periodic[0]))
            continuum = np.array(project_mixed_densities(*infinite[0]))
            degree = np.arange(1, local.shape[1])
            local_tail = projected[:, 1:] @ ((2.**degree - 1) / degree * (cutoff * wave**2)**degree)
            remainder = continuum - constant - local_tail
            data_error = np.array(project_mixed_densities(*difference_sub))
            volume_effect = fixed - continuum
            np.testing.assert_allclose(extended_projection, data_error + volume_effect + remainder,
                                       rtol=0, atol=2e-14, err_msg=label)
            measured_residuals.append(subtracted_projection)
            tails.append(continuum - constant)
            remainders.append(remainder)
            measured_remainders.append(extended_projection)
            print(f"{label}: data-fixed={difference}, observed={observed}, "
                  f"local-subtracted data-fixed={difference_sub}, variation={variation_sub}, "
                  f"after local subtraction={subtracted_projection}, "
                  f"data minus series={extended_projection}, "
                  f"fixed minus infinite={volume_effect}, infinite minus series={remainder}",
                  flush=True)

    print("Largest band mismatch / observed [spatial, temporal]:", np.max(ratios, axis=0))
    print("Largest local-subtracted mismatch / combined variation [spatial, temporal]:",
          np.max(subtracted_ratios, axis=0))
    print("Largest absolute band mismatch [spatial, temporal]:", np.max(abs(np.array(differences)), axis=0))
    print("Largest absolute local-subtracted mismatch [spatial, temporal]:",
          np.max(abs(np.array(subtracted_differences)), axis=0))
    print("Largest sum of the two quadrature variations:", np.max(quadratures))
    for label, rows in (("Data after local subtraction", measured_residuals),
                        ("Continuum after local subtraction", tails), ("Continuum minus local series", remainders),
                        ("Data minus local series", measured_remainders)):
        print(f"{label} [RX, Ricci-clock]: range {np.min(rows, axis=0)} to {np.max(rows, axis=0)}")
    compare_matched_boxes(directory, local)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint-dir", type=Path, default=Path(__file__).with_name("checkpoints"))
    compare(parser.parse_args().checkpoint_dir)
