"""Resolve the added-mode Rényi-2 response on shared Gaussian record pairs."""

import argparse
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import tempfile

import numpy as np
from scipy.special import logsumexp

from free_boson_rod_records import (
    RATE, endpoint_disk_rule, gaussian_log_overlap_terms,
    prepare_record_chain, propagate_records, record_quadrature, renyi_tail_bound,
    rod_record_axes, rotate_to_polar, shared_endpoint_grid,
)
from free_boson_rod_source_response import source_pair_log_ratio


def accelerate_cholesky(njit):
    """Use the macOS LAPACK factorization in place on the pair scratch matrix."""
    from ctypes import CDLL, c_void_p

    library = "/System/Library/Frameworks/Accelerate.framework/Accelerate"
    potrf = CDLL(library).dpotrf_
    potrf.argtypes = [c_void_p]*5
    potrf.restype = None

    @njit
    def factor(matrix):
        dimension = np.full(1, len(matrix), dtype=np.int32)
        # The column-major upper factor is the row-major lower factor.
        upper = np.full(1, 85, dtype=np.int8)
        status = np.empty(1, dtype=np.int32)
        potrf(upper.ctypes, dimension.ctypes, matrix.ctypes, dimension.ctypes, status.ctypes)
        if status[0] != 0:
            raise ValueError("Accelerate could not factor the pair covariance")
        return matrix

    return factor


def lapack_pair_terms(covariances, means, left_indices, right_indices, displaced,
                      cholesky=np.linalg.cholesky):
    """Factor the Gaussian covariance and whiten the displacement in one loop."""
    size = covariances.shape[-1]
    terms = np.empty((len(left_indices), size))
    whitened = np.empty(size)
    for pair in range(len(left_indices)):
        left, right = left_indices[pair], right_indices[pair]
        lower = cholesky(covariances[left]+covariances[right])
        for k in range(size):
            pivot = lower[k, k]
            result = -np.log(pivot)
            if displaced:
                component = means[left, k]-means[right, k]
                for p in range(k):
                    component -= lower[k, p]*whitened[p]
                whitened[k] = component/pivot
                result -= 0.5*whitened[k]**2
            terms[pair, k] = result
    return terms


@lru_cache(maxsize=4)
def compiled_pair_terms(workers=1, accelerate=False):
    try:
        from numba import njit, prange, set_num_threads
    except ImportError as error:
        raise RuntimeError("Compiled pair evaluation needs optional Numba") from error
    factor_terms = njit(lapack_pair_terms, cache=not accelerate)
    if accelerate:
        cholesky = accelerate_cholesky(njit)

        @njit
        def serial(cov, mu, left, right, displaced):
            return factor_terms(cov, mu, left, right, displaced, cholesky)
    else:
        serial = factor_terms

    if workers == 1:
        return serial
    set_num_threads(workers)

    @njit(parallel=True)
    def parallel(covariances, means, left, right, displaced):
        terms = np.empty((len(left), covariances.shape[-1]))
        for tile in prange((len(left)+15)//16):
            start = 16*tile
            end = min(start+16, len(left))
            terms[start:end] = serial(covariances, means, left[start:end], right[start:end], displaced)
        return terms

    return parallel


def mode_pair_kernel(covariances, means, factors, ranks, *, compiled=False, workers=1, accelerate=False):
    count = covariances.shape[-1]//2
    retained = np.arange(ranks[-1])
    indices = np.column_stack((retained, count+retained)).ravel()
    covariances = covariances[:, indices[:, None], indices]
    means = means[:, indices]
    polar = []
    for rank in ranks:
        # The polar rotation uses grouped positions and momenta.
        grouped = np.r_[0:2*rank:2, 1:2*rank:2]
        rotated_cov = np.empty((len(covariances), 2*rank, 2*rank),
                               dtype=np.result_type(covariances, factors))
        rotated_mean = np.empty((len(covariances), 2*rank), dtype=np.result_type(means, factors))
        for start in range(0, len(covariances), 512):
            block = slice(start, start+512)
            cov, mean = rotate_to_polar(covariances[block][:, grouped[:, None], grouped][:, None, None],
                                        means[block][:, grouped][:, None, None],
                                        factors[block, None, :rank, :rank])
            rotated_cov[block], rotated_mean[block] = cov[:, 0, 0], mean[:, 0, 0]
        polar.append((rotated_cov, rotated_mean))

    segment_starts = 2*np.asarray((0, *ranks[:-1]), dtype=int)
    displaced = np.any(means)
    if compiled:
        backend = compiled_pair_terms(workers, accelerate)
        covariances = np.ascontiguousarray(covariances)
        means = np.ascontiguousarray(means)
        polar = [(np.ascontiguousarray(cov), np.ascontiguousarray(mu)) for cov, mu in polar]

        def terms_at(cov, mu, i, j):
            return backend(cov, mu, i, j, displaced)
    else:
        def terms_at(cov, mu, i, j):
            difference = mu[i]-mu[j] if displaced else None
            return gaussian_log_overlap_terms(cov[i]+cov[j], difference)

    def log_overlaps(i, j):
        terms = terms_at(covariances, means, i, j)
        # Each segment is the log of the added-mode overlap factor after
        # whitening against all earlier modes in the very same pair.
        segments = np.add.reduceat(terms, segment_starts, axis=1)
        cholesky_log = np.cumsum(segments, axis=1)
        polar_log = np.column_stack([terms_at(cov, mu, i, j).sum(axis=1) for cov, mu in polar])
        # Polar coordinates change in the retained block when the rank changes.
        # The ratio of endpoint overlap corrections supplies that contribution.
        correction = polar_log-cholesky_log
        polar_segments = segments+np.diff(correction, axis=1, prepend=0.)
        return np.concatenate((cholesky_log.T, np.cumsum(polar_segments, axis=1).T))

    return log_overlaps


def exact_pair_sums(kernel, log_weights, active, family, batch):
    """Sum the lower triangle in row tiles without allocating the pair grid."""
    total = np.full(family, -np.inf)
    for row in range(0, len(active), 8):
        stop = min(row+8, len(active))
        lengths = np.arange(row+1, stop+1)
        i = np.repeat(active[row:stop], lengths)
        j = active[np.concatenate([np.arange(length) for length in lengths])]
        for start in range(0, len(i), batch):
            p, q = i[start:start+batch], j[start:start+batch]
            mass = log_weights[p]+log_weights[q]+(p != q)*np.log(2)
            total = np.logaddexp(total, logsumexp(mass+kernel(p, q), axis=1))
    return total, len(active)*(len(active)+1)//2


def pair_sum_interval(lower, remainder, weights, allowance):
    diagonal = np.maximum(remainder, 0.)+allowance[:, None]
    missing = (np.sqrt(diagonal) @ weights)**2
    low = np.full_like(lower, -np.inf)
    np.log(lower-allowance, out=low, where=lower > allowance)
    high = np.log(lower+missing+allowance)
    return (low+high)/2, (high-low)/2


def bounded_pair_sums(kernel, weights, family, tolerance, batch, max_pivots=160,
                      *, bound_only=False):
    """Use common Gaussian record pairs for all positive overlap kernels."""
    count = len(weights)
    active = np.arange(count)
    log_weights = np.log(weights)
    limit = min(count//4, max_pivots) if tolerance else 0
    if not limit:
        logs, pairs = exact_pair_sums(kernel, log_weights, active, family, batch)
        return logs, np.zeros(family), pairs

    diagonal = np.empty((family, count))
    for start in range(0, count, batch):
        block = active[start:start+batch]
        diagonal[:, block] = np.exp(kernel(block, block))
    remainder = diagonal.copy()
    basis = np.zeros((family, count, limit))
    resolved = np.zeros(count, dtype=bool)
    known = np.zeros(family)
    lower = np.zeros(family)
    column = np.empty_like(diagonal)
    evaluated = count
    roundoff = 32*np.finfo(float).eps*np.maximum(1., diagonal.max(axis=1))
    healthy = True
    for rank in range(limit):
        allowance = (rank+1)*roundoff
        midpoint, half_width = pair_sum_interval(lower, remainder, weights, allowance)
        if np.all(half_width <= tolerance):
            return midpoint, half_width, evaluated

        priority = np.max(np.maximum(remainder, 0.)*weights**2, axis=0)
        priority[resolved] = -np.inf
        pivot = np.argmax(priority)
        usable = remainder[:, pivot] > allowance
        if not usable.any():
            break
        for start in range(0, count, batch):
            block = active[start:start+batch]
            column[:, block] = np.exp(kernel(block, np.full(len(block), pivot)))
        evaluated += count
        remaining = ~resolved
        known += weights[pivot]*(2*(column[:, remaining] @ weights[remaining])
                                 -weights[pivot]*column[:, pivot])
        resolved[pivot] = True
        projection = np.einsum("fij,fj->fi", basis[:, :, :rank], basis[:, pivot, :rank])
        update = column[usable]-projection[usable]
        update /= np.sqrt(remainder[usable, pivot])[:, None]
        basis[usable, :, rank] = update
        remainder[usable] -= update**2
        remainder[usable, pivot] = 0.
        lower[usable] += (update @ weights)**2
        healthy = not np.any(remainder < -(rank+2)*roundoff[:, None])
        if not healthy:
            break

    if bound_only and healthy and np.all(lower > (rank+2)*roundoff):
        midpoint, half_width = pair_sum_interval(lower, remainder, weights, (rank+2)*roundoff)
        return midpoint, half_width, evaluated
    logs, pairs = exact_pair_sums(kernel, log_weights, active[~resolved], family, batch)
    if resolved.any():
        logs = np.logaddexp(np.log(known), logs)
    return logs, np.zeros(family), evaluated+pairs


def paired_mode_purities(weights, covariances, means, factors, ranks, batch=128):
    """Return exact log purities and same-pair entropy increments."""
    kernel = mode_pair_kernel(covariances, means, factors, ranks)
    logs, _ = exact_pair_sums(kernel, np.log(weights), np.arange(len(weights)), 2*len(ranks), batch)
    log_purities = logs.reshape(2, len(ranks))

    # The weighted overlap factor is P_new/P_old, with the old overlap as
    # the measure. Both logs use the complete and identical set of pairs.
    increments = -np.diff(log_purities, axis=1)
    return log_purities, increments


def propagate_site_sectors(chain, readings, steps, reference, rank):
    """Keep every site mode and extract the common-rank states from it."""
    sectors = [defaultdict(list), defaultdict(list)]
    covariances = np.empty((len(readings), 2, 2, 2*rank, 2*rank))
    means = np.empty((len(readings), 2, 2, 2*rank))
    common_factors = np.empty((len(readings), 2, rank, rank))
    for i, record in enumerate(readings):
        states, _, factors = chain.branch(record, steps, None, 0, reference, False,
                                          return_factors=True)
        for region, ((cov, mean), factor) in enumerate(zip(states, factors)):
            count = len(factor)
            if count < rank:
                raise ValueError(f"Site sector with {count} modes is below common rank {rank}")
            keep = np.r_[0:rank, count:count+rank]
            covariances[i, region] = cov[:, keep[:, None], keep]
            means[i, region] = mean[:, keep]
            common_factors[i, region] = factor[:rank, :rank]
            sectors[region][count].append((i, cov, mean, factor))
    return covariances, means, common_factors, sectors


def site_sector_purities(weights, sectors, rank):
    """Combine orthogonal site-count sectors at common and full rank."""
    logs = np.full((2, 2, 2, 2), -np.inf)
    masses = []
    for region, blocks in enumerate(sectors):
        region_masses = {}
        for count, entries in sorted(blocks.items()):
            indices, cov, mean, factors = zip(*entries)
            sector_weights = weights[list(indices)]
            mass = sector_weights.sum()
            region_masses[count] = mass
            selected = (rank, count) if count > rank else (rank,)
            cov, mean, factors = np.asarray(cov), np.asarray(mean), np.asarray(factors)
            for state in range(2):
                block, _ = paired_mode_purities(sector_weights/mass, cov[:, state], mean[:, state],
                                                factors, selected)
                logs[region, state] = np.logaddexp(logs[region, state],
                                                  2*np.log(mass)+block[:, [0, -1]])
        masses.append(region_masses)
    return logs, masses


def moving_gap(entropy):
    return (entropy[1, 0]-entropy[1, 1])-(entropy[0, 0]-entropy[0, 1])


@lru_cache(maxsize=1)
def record_model_fingerprint():
    modules = ("free_boson_rod_records.py", "free_boson_dynamical_rod.py", "free_boson_clock_rod.py",
               "free_boson_clock_slice.py", "free_boson_clock_field.py", "free_boson_moving_cut.py")
    digest = hashlib.sha256()
    for name in modules:
        digest.update((Path(__file__).parent/name).read_bytes())
    return digest.digest()


def save_record_grid(path, readings):
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".npy", delete=False) as handle:
            temporary = Path(handle.name)
        try:
            np.save(temporary, readings, allow_pickle=False)
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def load_record_states(path, count, rank):
    try:
        with np.load(path, allow_pickle=False) as saved:
            states = saved["covariances"], saved["means"], saved["factors"]
    except (OSError, ValueError, KeyError):
        return None
    shapes = ((count, 2, 2, 2*rank, 2*rank), (count, 2, 2, 2*rank), (count, 2, rank, rank))
    return states if tuple(state.shape for state in states) == shapes else None


def overlapping_record_states(cache, model_key, readings, rank):
    """Find an existing quadrature with exactly shared physical readings."""
    signatures = [point.tobytes() for point in readings]
    best = None
    for grid_path in sorted(cache.glob(f"grid-{model_key}-*.npy")):
        try:
            grid = np.load(grid_path, allow_pickle=False)
        except (OSError, ValueError):
            continue
        if grid.ndim != 2 or grid.shape[1:] != readings.shape[1:] or grid.dtype != readings.dtype:
            continue
        previous = {point.tobytes(): index for index, point in enumerate(grid)}
        indices = np.array([previous.get(key, -1) for key in signatures])
        match = indices >= 0
        overlap = np.count_nonzero(match)
        if overlap and (best is None or overlap > best[0]):
            record_key = grid_path.stem.removeprefix(f"grid-{model_key}-")
            best = overlap, match, indices[match], cache/f"records-{record_key}.npz", len(grid)
    if best is not None:
        _, match, indices, path, count = best
        states = load_record_states(path, count, rank)
        if states is not None:
            return match, tuple(state[indices] for state in states)
    return None


def nominal_record_states(chain, reference, readings, steps, rank, cache, settings, progress):
    def propagate(sample):
        covariances, means, factors, _ = propagate_records(
            chain, sample, steps, rank, 0, reference, False, collect_factors=True)
        return covariances, means, factors

    if cache is None:
        return propagate(readings)
    digest = hashlib.sha256(record_model_fingerprint())
    digest.update(json.dumps((*settings, np.__version__), separators=(",", ":")).encode())
    model_key = digest.hexdigest()
    digest.update(np.ascontiguousarray(readings).tobytes())
    record_key = digest.hexdigest()
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    path = cache/f"records-{record_key}.npz"
    grid_path = cache/f"grid-{model_key}-{record_key}.npy"
    if path.is_file():
        states = load_record_states(path, len(readings), rank)
        if states is not None:
            save_record_grid(grid_path, readings)
            if progress is not None:
                progress(f"Reusing {len(readings)} propagated records from {path.name}")
            return states

    overlap = overlapping_record_states(cache, model_key, readings, rank)
    if overlap is None:
        states = propagate(readings)
    else:
        match, reused = overlap
        if progress is not None:
            progress(f"Reusing {np.count_nonzero(match)}/{len(match)} records across quadratures")
        if np.all(match):
            states = reused
        else:
            fresh = propagate(readings[~match])
            states = tuple(np.empty((len(readings), *state.shape[1:]), dtype=state.dtype)
                           for state in reused)
            for state, previous, new in zip(states, reused, fresh):
                state[match] = previous
                state[~match] = new
    with tempfile.NamedTemporaryFile(dir=cache, suffix=".npz", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        np.savez(temporary, covariances=states[0], means=states[1], factors=states[2])
        os.replace(temporary, path)
        save_record_grid(grid_path, readings)
    finally:
        temporary.unlink(missing_ok=True)
    return states


def joint_source_response(states, ranks, amplitude, omitted, tolerance, max_pivots,
                          compiled, progress, contrast_pivots=False, pair_workers=1, group_size=1,
                          accelerate=False):
    (weights, cov_minus, mu_minus, factors_minus), (plus_weights, cov_plus, mu_plus, factors_plus) = states
    np.testing.assert_array_equal(weights, plus_weights)
    entropies = np.empty((2, 2, 2, len(ranks)))
    pair_error = np.zeros((2, len(ranks)))
    tail_error = np.zeros_like(pair_error)
    evaluations = 0
    for region in range(2):
        factors = np.concatenate((factors_minus[:, region], factors_plus[:, region]))
        for state in range(2):
            covariances = np.concatenate((cov_minus[:, region, state], cov_plus[:, region, state]))
            means = np.concatenate((mu_minus[:, region, state], mu_plus[:, region, state]))
            kernel = mode_pair_kernel(covariances, means, factors, ranks, compiled=compiled,
                                      workers=pair_workers, accelerate=accelerate)
            ratio, error, count, lower = source_pair_log_ratio(
                kernel, weights, 2*len(ranks), tolerance, max_pivots,
                batch=512 if accelerate else 128,
                contrast_pivots=contrast_pivots, group_size=group_size)
            entropies[region, state] = -ratio.reshape(2, len(ranks))/(2*amplitude)
            pair_error += error.reshape(2, len(ranks))/(2*amplitude)
            tail_error += (renyi_tail_bound(np.log(lower), omitted).sum(axis=0)
                           .reshape(2, len(ranks)))/(2*amplitude)
            evaluations += count
            if progress is not None:
                progress(f"Joint interval {region+1}, ensemble {state+1}, {count} pairs, "
                         f"largest log-ratio bound {error.max():.3g}")
            del kernel, covariances, means
    gaps = moving_gap(entropies)
    increments = np.diff(gaps, axis=1)
    return {"ranks": ranks, "gaps": gaps, "increments": increments,
            "remapping_increments": increments[1]-increments[0],
            "record_nodes": [len(weights)]*2, "pair_evaluations": [evaluations],
            "pair_gap_bound": pair_error, "pair_increment_bound": pair_error[:, 1:]+pair_error[:, :-1],
            "omitted_record_bound": tail_error}


def mode_tail_response(a, ranks, *, length=8, amplitude=0.005, radius=8., steps=2,
                       hermite=10, split=(), shared_grid=False, rate=RATE,
                       rod_coupling=0.55, clock_coupling=0.6, site_sectors=False,
                       pair_tolerance=0., split_source_crossings=False, max_pivots=160,
                       bound_only=False, progress=None, compiled_pairs=False, joint_sources=False,
                       contrast_pivots=False, pair_workers=1, record_cache=None, group_size=1,
                       accelerate=False):
    ranks = tuple(ranks)
    if not ranks or ranks[0] < 1 or any(lo >= hi for lo, hi in zip(ranks, ranks[1:])):
        raise ValueError("Retained ranks must be strictly increasing positive integers")
    if shared_grid and not split:
        raise ValueError("Shared endpoint nodes require endpoint panels")
    if split_source_crossings and not shared_grid:
        raise ValueError("Source-specific crossings require shared endpoint nodes")
    if not np.isfinite(amplitude) or amplitude <= 0:
        raise ValueError("Source half-step must be finite and positive")
    if not np.isfinite(pair_tolerance) or pair_tolerance < 0:
        raise ValueError("Pair tolerance must be finite and nonnegative")
    if max_pivots < 1 or (bound_only and not pair_tolerance):
        raise ValueError("A pivot budget needs positive size and a pilot bound needs positive tolerance")
    if joint_sources and (not shared_grid or site_sectors or not pair_tolerance):
        raise ValueError("Joint source bounds require shared nodes, fixed ranks and positive tolerance")
    if contrast_pivots and not joint_sources:
        raise ValueError("Contrast pivots require a joint source bound")
    if group_size < 1 or (group_size != 1 and not joint_sources):
        raise ValueError("Grouped residuals require positive group size and a joint source bound")
    if pair_workers < 1 or (pair_workers > 1 and not compiled_pairs):
        raise ValueError("Multiple pair workers require compiled pair evaluation")
    if accelerate and not compiled_pairs:
        raise ValueError("Accelerate requires compiled pair evaluation")
    if record_cache is not None and site_sectors:
        raise ValueError("The record cache supports common-rank states")

    def prepare_sources():
        for sign in (-1, 1):
            yield prepare_record_chain(a, length, sign*amplitude, radius, rate,
                                       rod_coupling, clock_coupling)

    sources = prepare_sources()
    shared_rule = None
    if split_source_crossings:
        sources = tuple(sources)
        (minus, (_, root, _), _), (plus, (_, plus_root, _), _) = sources
        points, weights, residual = endpoint_disk_rule(
            radius, *split[:3], root, minus.clock_polynomial.surface, a, *split[3:],
            additional_surfaces=((plus_root, plus.clock_polynomial.surface),))
        shared_rule = points @ rod_record_axes(root), weights, residual
    elif shared_grid:
        shared_rule = shared_endpoint_grid(a, length, radius, rate, rod_coupling,
                                           clock_coupling, split)
    gap_endpoints, delta_endpoints, tail_bounds, records = [], [], [], []
    pair_errors, pair_counts = [], []
    stored_states = []
    sector_endpoints, sector_masses, sector_tail_bounds = [], [], []
    for source_index, (chain, reference, _) in enumerate(sources):
        root = reference[1]
        points, weights, _ = record_quadrature(root, chain.clock_polynomial.surface, a, radius,
                                              12, 24, hermite, split, shared_rule)
        weights = weights/weights.sum()
        records.append(len(weights))
        if progress is not None:
            progress(f"Source {source_index+1}/2, propagating {len(weights)} records")
        if site_sectors:
            cov, mu, factors, sectors = propagate_site_sectors(
                chain, points @ root.T, steps, reference, ranks[-1])
            logs, masses = site_sector_purities(weights, sectors, ranks[-1])
            sector_endpoints.append(moving_gap(-logs))
            sector_masses.append(masses)
            sector_tail_bounds.append(renyi_tail_bound(logs, np.exp(-radius**2/2)).sum(axis=(0, 1)))
            del sectors
        else:
            settings = (a, length, amplitude, radius, rate, rod_coupling, clock_coupling,
                        steps, ranks[-1], source_index)
            cov, mu, factors = nominal_record_states(
                chain, reference, points @ root.T, steps, ranks[-1], record_cache, settings, progress)
        if joint_sources:
            stored_states.append((weights, cov, mu, factors))
            continue
        entropies = np.empty((2, 2, 2, len(ranks)))
        increments = np.empty((2, 2, 2, len(ranks)-1))
        omitted = np.exp(-radius**2/2)
        tail_error = np.zeros((2, len(ranks)))
        pair_error = np.zeros_like(tail_error)
        pair_count = 0
        for region in range(2):
            for state in range(2):
                kernel = mode_pair_kernel(cov[:, region, state], mu[:, region, state],
                                          factors[:, region], ranks, compiled=compiled_pairs,
                                          workers=pair_workers, accelerate=accelerate)
                logs, errors, count = bounded_pair_sums(
                    kernel, weights, 2*len(ranks), pair_tolerance, batch=128,
                    max_pivots=max_pivots, bound_only=bound_only)
                if progress is not None:
                    progress(f"Source {source_index+1}/2, interval {region+1}, ensemble {state+1}, "
                             f"{count} pairs, largest log-purity bound {errors.max():.3g}")
                logs = logs.reshape(2, len(ranks))
                increments[region, state] = -np.diff(logs, axis=1)
                entropies[region, state] = -logs
                pair_count += count
                errors = errors.reshape(2, len(ranks))
                pair_error += errors
                tail_error += renyi_tail_bound(logs-errors, omitted)
        gap_endpoints.append(moving_gap(entropies))
        delta_endpoints.append(moving_gap(increments))
        tail_bounds.append(tail_error)
        pair_errors.append(pair_error)
        pair_counts.append(pair_count)
        del cov, mu, factors
    if joint_sources:
        return joint_source_response(stored_states, ranks, amplitude, np.exp(-radius**2/2),
                                     pair_tolerance, max_pivots, compiled_pairs, progress,
                                     contrast_pivots=contrast_pivots, pair_workers=pair_workers,
                                     group_size=group_size, accelerate=accelerate)
    gaps = (gap_endpoints[1]-gap_endpoints[0])/(2*amplitude)
    increments = (delta_endpoints[1]-delta_endpoints[0])/(2*amplitude)
    pair_error = (pair_errors[0]+pair_errors[1])/(2*amplitude)
    result = {
        "ranks": ranks,
        "gaps": gaps,
        "increments": increments,
        "remapping_increments": increments[1]-increments[0],
        "record_nodes": records,
        "pair_evaluations": pair_counts,
        "pair_gap_bound": pair_error,
        "pair_increment_bound": pair_error[:, 1:]+pair_error[:, :-1],
        "omitted_record_bound": (tail_bounds[0]+tail_bounds[1])/(2*amplitude),
    }
    if site_sectors:
        result["sector_gaps"] = (sector_endpoints[1]-sector_endpoints[0])/(2*amplitude)
        result["sector_masses"] = sector_masses
        result["sector_omitted_record_bound"] = ((sector_tail_bounds[0]+sector_tail_bounds[1])
                                                 /(2*amplitude))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacings", type=int, nargs="+", required=True)
    cutoffs = parser.add_mutually_exclusive_group(required=True)
    cutoffs.add_argument("--count", type=int, help="fixed maximum mode count")
    cutoffs.add_argument("--near-cutoff", type=int, help="subtract this many modes from 1/a")
    parser.add_argument("--ranks", type=int, nargs="*", default=())
    parser.add_argument("--hermite", type=int, default=10)
    parser.add_argument("--split", type=int, nargs=3, metavar=("CLOCK", "ROD", "NARROW"))
    parser.add_argument("--central-parts", type=int, default=1)
    parser.add_argument("--narrow-parts", type=int, default=1)
    parser.add_argument("--exterior-order", type=int)
    parser.add_argument("--shared-record-grid", action="store_true")
    parser.add_argument("--split-source-crossings", action="store_true",
                        help="resolve the endpoint crossings at both source signs on the shared nodes")
    parser.add_argument("--length", type=float, default=8.)
    parser.add_argument("--steps", type=int, default=2)
    parser.add_argument("--amplitude", type=float, default=0.005)
    parser.add_argument("--pair-tolerance", type=float, default=0.,
                        help="allow a bounded omission of Gaussian pair overlaps")
    parser.add_argument("--max-pivots", type=int, default=160)
    parser.add_argument("--bound-only", action="store_true",
                        help="report the pair bound at the pivot budget without a direct fallback")
    parser.add_argument("--progress", action="store_true")
    parser.add_argument("--compiled-pairs", action="store_true", help="use optional Numba for pair sums")
    parser.add_argument("--pair-workers", type=int, default=1)
    parser.add_argument("--accelerate", action="store_true", help="use macOS Accelerate for pair factorizations")
    parser.add_argument("--record-cache", type=Path, help="directory for optional propagated-record checkpoints")
    parser.add_argument("--joint-sources", action="store_true",
                        help="bound the source contrast using cross-source Gaussian overlaps")
    parser.add_argument("--contrast-pivots", action="store_true",
                        help="include pair differences when pivoting the joint source kernel")
    parser.add_argument("--residual-group-size", type=int, default=1,
                        help="contract adjacent shared records before bounding the joint residual")
    parser.add_argument("--site-sectors", action="store_true",
                        help="also keep the site count as an orthogonal sector and fill every mode")
    args = parser.parse_args()
    if args.progress:
        from sys import stderr

        def progress(message):
            print(message, file=stderr, flush=True)
    else:
        progress = None
    split = args.split
    if split:
        split = (*split, 4.5, args.exterior_order, args.central_parts, args.narrow_parts)
    elif args.shared_record_grid or args.central_parts != 1 or args.narrow_parts != 1 or args.exterior_order:
        parser.error("Shared nodes and endpoint panel controls require --split")
    for n in args.spacings:
        count = args.count if args.count is not None else n-args.near_cutoff
        if any(rank > count for rank in args.ranks):
            parser.error(f"At a=1/{n}, all ranks must be at most {count}")
        ranks = sorted(set((*args.ranks, count)))
        result = mode_tail_response(1/n, ranks, length=args.length, amplitude=args.amplitude,
                                    steps=args.steps, hermite=args.hermite, split=split,
                                    shared_grid=args.shared_record_grid, site_sectors=args.site_sectors,
                                    pair_tolerance=args.pair_tolerance,
                                    split_source_crossings=args.split_source_crossings,
                                    max_pivots=args.max_pivots, bound_only=args.bound_only,
                                    progress=progress, compiled_pairs=args.compiled_pairs,
                                    joint_sources=args.joint_sources, contrast_pivots=args.contrast_pivots,
                                    pair_workers=args.pair_workers, record_cache=args.record_cache,
                                    group_size=args.residual_group_size, accelerate=args.accelerate)
        result = {key: value.tolist() if isinstance(value, np.ndarray) else value
                  for key, value in result.items()}
        print(json.dumps({"denominator": n, **result}), flush=True)


if __name__ == "__main__":
    main()
