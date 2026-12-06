"""Integrate the pure-curvature heat response at fixed physical momentum."""

import argparse
from functools import cache
import json
from math import gamma, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss

from curvature_band_matching import LENGTH
from curvature_four_wave import collect
from curvature_momentum_validation import LENGTH_X
from mixed_transverse_continuum import BANDS, TIMES, integrals
from pure_local_expansion import GRIDS, SHORTEST_GRID, local_actions, production, vertices
from pure_local_expansion import LENGTH_X as LONG_BOX
from pure_transverse_insertion_sum import zero_projection_trace_shift


CUTOFFS = (0.035, 0.028, 0.024, 0.021)
CHECKPOINTS = ("fixed-box", "low-wave", "third-wave", "fourth-wave")
CHANNEL_WEIGHTS = np.array([1., -2., -1.])


@cache
def contractions(shear):
    diagonal_direction = np.ones(3) / sqrt(3)
    directions = (*np.eye(3)[:2], diagonal_direction) if shear else (diagonal_direction,)
    diagonal, pairs = [], []
    for direction in directions:
        powers, blocks = vertices(shear, direction)
        diagonal.append([np.trace(block[2, 0], axis1=1, axis2=2) for block in blocks])
        pairs.append([[np.einsum("iab,jba->ij", block[1, sign], block[1, -sign])
                       for block in blocks] for sign in (-1, 1)])
    return np.array(powers).T, np.array(diagonal), np.array(pairs).swapaxes(0, 1)


def transverse_weights(time, shear, cap):
    """Moments of the scaled transverse momenta per physical volume."""
    if cap is None:
        zero, second, fourth = [gamma(j + .5) / (2 * pi * sqrt(time)) for j in range(3)]
    else:
        momentum = (2 * pi * sqrt(time) / LENGTH) * np.arange(-cap, cap + 1)
        square = momentum**2
        zero, second, fourth = np.exp(-square) @ square[:, None]**np.arange(3) / LENGTH

    mixed = second**2 * zero
    single = fourth * zero**2
    radial = np.array([zero**3, 0., 3 * second * zero**2, 0., 3 * single + 6 * mixed])
    if not shear:
        return radial[None, :]

    # Symmetry fixes the zeroth and second moments. At degree four choose
    # the weights of the axes and body diagonal to match p_i^4 and p_i^2 p_j^2.
    weights = np.array([2/15, 4/15, 3/5])[:, None] * radial
    weights[:, 4] = (single - mixed, 2 * (single - mixed), 9 * mixed)
    return weights


@cache
def hermite_rule(order):
    return hermgauss(order)


def longitudinal_rule(time, centers, length, *, gaussian_order=3):
    """Integrate the Gaussian about each center over a line or periodic box."""
    if length is None:
        nodes, weights = hermite_rule(gaussian_order)
        return centers[:, None] + nodes, weights / (2 * pi * sqrt(time))

    spacing = 2 * pi * sqrt(time) / length
    limit = int(np.ceil((abs(centers).max() + sqrt(52)) / spacing))
    momentum = spacing * np.arange(-limit, limit + 1)
    weights = np.exp(-(momentum - centers[:, None])**2) / length
    return momentum[None, :], weights


def heat_channels(time, wave, shear, rule, *, length=None, cap=None):
    """Return the metric-clock, ghost, and conformal volume heat densities."""
    (longitudinal, radial, external), diagonal, transfers = contractions(shear)
    q = sqrt(time) * wave
    transverse = transverse_weights(time, shear, cap)
    powers = q**external
    k, weights = longitudinal_rule(time, np.zeros(1), length)
    longitudinal_mass = weights.sum()
    moments = (weights * k**longitudinal[:, None]).sum(axis=-1) * powers
    traces = -np.einsum("dci,di,i->c", diagonal, transverse[:, radial], moments)
    u, quadrature = rule
    radial_pair = transverse[:, radial[:, None] + radial[None, :]]
    form_factor = quadrature * np.exp(-u * (1 - u) * q**2)
    for sign, pair in zip((-1, 1), transfers):
        # Complete the square in (1-u) k^2 + u(k+sign*q)^2 first.
        k, weights = longitudinal_rule(time, -u * sign * q, length)
        incoming = k[..., None]**longitudinal * powers
        outgoing = (k + sign * q)[..., None]**longitudinal * powers
        moments = np.einsum("u,um,umi,umj->ij", form_factor, np.atleast_2d(weights), incoming, outgoing)
        traces += np.einsum("dcij,dij,ij->c", pair, radial_pair, moments)

    np.testing.assert_allclose(traces.imag, 0, atol=2e-10, rtol=0)
    volume = 0. if shear else 24 * transverse[:, 0].sum() * longitudinal_mass
    # The Fourier matrices include both real phases for each transverse momentum.
    return np.r_[traces.real / 2, volume]


@cache
def unit_rule(order):
    nodes, weights = leggauss(order)
    return (nodes + 1) / 2, weights / 2


def band_channels(shear, wave, cutoff, time_order, parameter_order=32, *, length=None, cap=None):
    nodes, weights = unit_rule(time_order)
    times = cutoff * (1 + nodes)
    rule = unit_rule(parameter_order)
    values = [heat_channels(time, wave, shear, rule, length=length, cap=cap)
              for time in times]
    return -cutoff / 4 * ((weights / times) @ values)


def projected_band_shifts(shear, harmonic, size):
    # Use the original moving ghost projector in the transverse zero sector only.
    nodes, weights = unit_rule(16)
    cutoffs = np.array(CUTOFFS)
    times = cutoffs[:, None] * (1 + nodes)
    shifts = zero_projection_trace_shift(size, shear, times.ravel(), harmonic, LENGTH_X)
    return -cutoffs * ((shifts.reshape(times.shape) / times) @ weights) / (4 * LENGTH**3 * LENGTH_X)


def validate_periodic(directory):
    stored = {}
    for name in CHECKPOINTS:
        stored.update(json.loads((directory / f"curvature-{name}.json").read_text()))
    references, variations = map(np.asarray, zip(*(collect(stored, cutoff, (37, 41))
                                                  for cutoff in CUTOFFS)))
    ratios = np.empty_like(references)
    largest_quadrature_change = 0.
    largest_projector_change = 0.
    for row, shear in enumerate((False, True)):
        for index, harmonic in enumerate(range(1, 5)):
            wave = 2 * pi * harmonic / LENGTH_X
            projected = projected_band_shifts(shear, harmonic, 21)
            project_error = abs(projected - projected_band_shifts(shear, harmonic, 17))
            np.testing.assert_array_less(project_error, 2e-10)
            largest_projector_change = max(largest_projector_change, project_error.max())
            for band, cutoff in enumerate(CUTOFFS):
                shape = f"{'shear' if shear else 'conformal':9s} h={harmonic} sigma={cutoff:.3f}"
                orders = ((32, 32), (16, 32), (32, 16))
                periodic = np.array([band_channels(shear, wave, cutoff, *order, length=LENGTH_X, cap=12)
                                     for order in orders])
                infinite = np.array([band_channels(shear, wave, cutoff, *order) for order in orders])
                periodic_change = abs(periodic[1:] - periodic[0])
                infinite_change = abs(infinite[1:] - infinite[0])
                integration_error = periodic_change.sum(axis=0) @ abs(CHANNEL_WEIGHTS)
                np.testing.assert_array_less(periodic_change, 2e-11, err_msg=shape)
                np.testing.assert_array_less(infinite_change, 2e-11, err_msg=shape)
                largest_quadrature_change = max(largest_quadrature_change,
                                                periodic_change.max(), infinite_change.max())
                value = periodic[0] @ CHANNEL_WEIGHTS + projected[band]
                reference = references[band, row, index]
                budget = variations[band, row, index]
                residual = value - reference
                ratios[band, row, index] = abs(residual) / budget
                limit = budget + integration_error + project_error[band] + 1e-10
                print(f"{shape}: integral={value:+.11e} reference={reference:+.11e} "
                      f"residual={residual:+.3e} variation={budget:.3e} "
                      f"periodic-to-infinite={(infinite[0] - periodic[0]) @ CHANNEL_WEIGHTS:+.3e}", flush=True)
                np.testing.assert_array_less(abs(residual), limit, err_msg=shape)
    print("Largest residual / observed variation (conformal, shear):", ratios.max(axis=(0, 2)))
    print(f"Largest separate changes from quadrature={largest_quadrature_change:.3e}, "
          f"zero-sector grid={largest_projector_change:.3e}")


def validate_transverse_continuum(directory):
    for shear, action in zip((False, True), local_actions(directory)):
        channels = heat_channels(1., 0., shear, unit_rule(16))
        np.testing.assert_allclose(channels @ CHANNEL_WEIGHTS, 0., atol=1e-12, rtol=0)
        for harmonic in (1, 2):
            wave = 2 * pi * harmonic / LONG_BOX
            coarse, fine = (production(directory, shear, size, harmonic, cached_only=True) for size in GRIDS)
            shortest = production(directory, shear, SHORTEST_GRID, harmonic, cached_only=True, shortest=True)
            coarse[-1], fine[-1] = fine[-1].copy(), shortest[0]
            normalization = -1 / (4 * LENGTH**3 * LONG_BOX)
            einstein_density = action[1] * wave**2 / TIMES
            full, coarser, fewer = (integrals(normalization * trace - einstein_density, stride=stride)
                                     for trace, stride in ((fine, 1), (coarse, 1), (fine, 2)))
            prediction = np.array([band_channels(shear, wave, cutoff, 32) @ CHANNEL_WEIGHTS for cutoff in BANDS])
            residual = prediction - action[1] * wave**2 / (2 * BANDS) - full
            observed = abs(full - coarser) + abs(full - fewer)
            print(f"Lx={LONG_BOX} shear={shear} h={harmonic}: transverse continuum residual={residual}, "
                  f"variation={observed}", flush=True)
            np.testing.assert_array_less(abs(residual), observed + 1e-10)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint-dir", type=Path, default=Path(__file__).with_name("checkpoints"))
    args = parser.parse_args()
    validate_periodic(args.checkpoint_dir)
    validate_transverse_continuum(args.checkpoint_dir)
