"""Directly contract two moving-interval quadratures on common record pairs."""

import argparse
from math import fsum
from pathlib import Path
from sys import stderr

import numpy as np

from free_boson_rod_mode_tail import accelerate_cholesky, nominal_record_states
from free_boson_rod_records import (
    RATE, prepare_record_chain, record_quadrature, renyi_tail_bound,
    rotate_to_polar, shared_endpoint_grid,
)


def merge_rules(rules):
    """Return indices and normalized weights on the union of physical records."""
    union = {}
    indices = []
    for coordinates, weights in rules:
        indices.append(np.array([union.setdefault(tuple(point), len(union)) for point in coordinates]))
    weights = np.zeros((2, len(union)))
    for row, (index, (_, mass)) in enumerate(zip(indices, rules)):
        np.add.at(weights[row], index, mass/mass.sum())
    return indices, weights


def pair_tiles(weights, batch):
    """Emit each pair with nonzero weight in at least one rule exactly once."""
    active = [np.flatnonzero(row) for row in weights]
    shared = np.all(weights > 0, axis=0)
    for rule, support in enumerate(active):
        for start in range(0, len(support), 16):
            lengths = np.arange(start+1, min(start+16, len(support))+1)
            left = np.repeat(support[lengths-1], lengths)
            right = np.concatenate([support[:length] for length in lengths])
            if rule:
                keep = ~(shared[left] & shared[right])
                left, right = left[keep], right[keep]
            for start_pair in range(0, len(left), batch):
                yield left[start_pair:start_pair+batch], right[start_pair:start_pair+batch]


def source_contrast(log_kernel, weights, batch=1024, progress=None):
    """Contract purity differences in the source and quadrature weights before logs."""
    partials = []
    pairs = 0
    for left, right in pair_tiles(weights, batch):
        mass = weights[:, left]*weights[:, right]*(1+(left != right))
        low = mass[0]
        change = mass[1]-mass[0]
        logs, log_errors = log_kernel(left, right)
        if not np.all(np.isfinite(logs)) or not np.all(np.isfinite(log_errors)):
            raise ArithmeticError("The pair factorization did not give finite error bounds")
        minus, plus = np.exp(logs)
        source = minus*np.expm1(logs[1]-logs[0])
        error = np.exp(logs)*np.expm1(log_errors)
        magnitude = np.abs(change)
        partials.append(np.stack(tuple(np.sum(values*mass, axis=-1) for values, mass in (
            (minus, low), (minus, change), (source, low), (source, change),
            (error[0], low), (error[0], magnitude), (error[1], low), (error[1], magnitude),
        ))))
        pairs += len(left)
        if progress is not None and pairs//500_000 != (pairs-len(left))//500_000:
            progress(f"{pairs:,} pairs")
    partials = np.asarray(partials)
    totals = np.array([fsum(component) for component in partials.reshape(len(partials), -1).T])
    totals = totals.reshape(partials.shape[1:])
    low_minus, change_minus, source_low, source_change = totals[:4]
    low_plus = low_minus+source_low
    change_plus = change_minus+source_change
    high_minus = low_minus+change_minus
    high_plus = low_plus+change_plus

    # Derivative of log(A+D)-log(A) is -D/[A(A+D)] in A and 1/(A+D) in D.
    low = np.stack((low_minus, low_plus))
    difference = np.stack((change_minus, change_plus))
    high = np.stack((high_minus, high_plus))
    rounding = 128*np.finfo(float).eps*np.maximum(low, high)
    low_error = totals[[4, 6]]+rounding
    change_error = totals[[5, 7]]+rounding
    low_floor = low-low_error
    high_floor = high-low_error-change_error
    if np.any(low_floor <= 0) or np.any(high_floor <= 0):
        raise ArithmeticError("Purity lower bounds must be positive")
    contrast_error = ((np.abs(difference)+change_error)*low_error/(low_floor*high_floor)
                      +change_error/high_floor).sum(axis=0)
    # Same-pair source and rule contrast, with all normalizations retained.
    contrast = np.log1p((source_change-change_minus*source_low/low_minus)
                        /(low_plus*(1+change_minus/low_minus)))
    source_logs = np.stack((np.log1p(source_low/low_minus),
                            np.log1p((source_low+source_change)/high_minus)))
    purity_floor = np.stack((low_floor, high_floor))
    return source_logs, contrast, contrast_error, purity_floor, pairs


def norm_bounds(matrices):
    """Enclose the matrix norm and lowest eigenvalue using spectral residuals."""
    dimension = matrices.shape[-1]
    unit = np.finfo(float).eps/2
    gamma = (dimension+2)*unit/(1-(dimension+2)*unit)
    matrix_norm = np.abs(matrices).sum(axis=-1).max(axis=-1)*(1+gamma)
    values, vectors = np.linalg.eigh(matrices)
    orthogonal_residual = vectors.swapaxes(-1, -2) @ vectors-np.eye(dimension)
    vector_norm = np.linalg.norm(vectors, axis=(-2, -1))
    orthogonal_error = (np.linalg.norm(orthogonal_residual, axis=(-2, -1))
                        +gamma*(1+vector_norm**2))
    eigen_residual = matrices @ vectors-vectors*values[..., None, :]
    eigen_error = (np.linalg.norm(eigen_residual, axis=(-2, -1))
                   +gamma*(np.linalg.norm(matrices, axis=(-2, -1))+np.linalg.norm(values, axis=-1))
                   *vector_norm)
    if np.any(orthogonal_error >= 1):
        raise ArithmeticError("Could not certify the computed eigenvector frame")
    lower = values[..., 0]-eigen_error/np.sqrt(1-orthogonal_error)-4*unit*matrix_norm
    if np.any(lower <= 0):
        raise ArithmeticError("Could not bound the record covariance from below")
    return matrix_norm, lower


def factor_pair(cov, mu, matrix_norm, eigen_lower, mean_norm, left, right, first,
                cholesky=np.linalg.cholesky):
    """Evaluate the overlap and a floating-point allowance for each Cholesky prefix."""
    count = len(left)
    dimension = cov.shape[-1]
    levels = 1+(first < dimension)
    logs = np.empty((levels, count))
    bounds = np.empty_like(logs)
    column_norms = np.empty(dimension)
    z = np.empty(dimension)
    unit = np.finfo(np.float64).eps/2
    for pair in range(count):
        i, j = left[pair], right[pair]
        factor = cholesky(cov[i]+cov[j])
        lower = eigen_lower[i]+eigen_lower[j]
        input_norm = matrix_norm[i]+matrix_norm[j]
        means = mean_norm[i]+mean_norm[j]
        column_norms[:] = 0.
        logdet = 0.
        absolute_logdet = 0.
        quadratic = 0.
        for k in range(dimension):
            value = mu[i, k]-mu[j, k]
            for p in range(k):
                entry = factor[k, p]
                value -= entry*z[p]
                column_norms[p] += abs(entry)
            diagonal = factor[k, k]
            column_norms[k] += diagonal
            z[k] = value/diagonal
            quadratic += z[k]**2
            log_pivot = np.log(diagonal)
            logdet += log_pivot
            absolute_logdet += abs(log_pivot)
            if k+1 == first or k+1 == dimension:
                level = int(k+1 > first)
                gamma = (k+3)*unit/(1-(k+3)*unit)
                # Standard componentwise Cholesky and forward-solve backward errors.
                absolute_factor_norm_sq = 0.
                for row in range(k+1):
                    row_sum = 0.
                    for column in range(row+1):
                        row_sum += abs(factor[row, column])*column_norms[column]
                    absolute_factor_norm_sq = max(absolute_factor_norm_sq, row_sum)
                absolute_factor_norm_sq *= 1+4*gamma
                defect = gamma*absolute_factor_norm_sq+5*unit*input_norm
                eta = defect/lower
                solve = (gamma*np.sqrt(absolute_factor_norm_sq*quadratic)+4*unit*means)/np.sqrt(lower-defect)
                exact_norm = np.sqrt(quadratic)+solve
                logs[level, pair] = -logdet-.5*quadratic
                bounds[level, pair] = (
                    -.5*(k+1)*np.log1p(-eta)
                    +.5*(eta*exact_norm**2+solve*(2*np.sqrt(quadratic)+solve))
                    +4*gamma*(1+absolute_logdet+quadratic)
                )
    return logs, bounds


def pair_backend(workers, accelerate=False):
    if workers == 0:
        return factor_pair
    from numba import njit, prange, set_num_threads
    set_num_threads(workers)

    @njit
    def lapack_cholesky(matrix):
        return np.linalg.cholesky(matrix)

    cholesky = accelerate_cholesky(njit) if accelerate else lapack_cholesky
    serial = njit(factor_pair, cache=not accelerate)

    @njit(parallel=True)
    def parallel(cov, mu, norm, lower, mean_norm, left, right, first):
        levels = 1+(first < cov.shape[-1])
        logs = np.empty((levels, len(left)))
        bounds = np.empty_like(logs)
        for tile in prange((len(left)+31)//32):
            start = 32*tile
            stop = min(start+32, len(left))
            t, b = serial(cov, mu, norm, lower, mean_norm, left[start:stop], right[start:stop],
                          first, cholesky)
            logs[:, start:stop] = t
            bounds[:, start:stop] = b
        return logs, bounds

    return parallel


def overlap_kernel(covariance, mean, factors, ranks, backend):
    """Use one equilibration per coordinate for both source signs and rules."""
    interleaved = np.column_stack((np.arange(ranks[-1]), ranks[-1]+np.arange(ranks[-1]))).ravel()
    common = [(covariance[:, :, interleaved][:, :, :, interleaved], mean[:, :, interleaved], 2*ranks[0])]
    for rank in ranks:
        block = np.r_[0:rank, ranks[-1]:ranks[-1]+rank]
        matrices, vectors = [], []
        for cov, mu, factor in zip(covariance, mean, factors):
            rotated, displacement = rotate_to_polar(cov[:, block[:, None], block][:, None, None],
                                                     mu[:, block][:, None, None],
                                                     factor[:, None, :rank, :rank])
            matrices.append(rotated[:, 0, 0])
            vectors.append(displacement[:, 0, 0])
        common.append((np.asarray(matrices), np.asarray(vectors), 2*rank))

    blocks = []
    for cov, mu, first in common:
        scale = 1/np.sqrt(np.median(np.diagonal(cov, axis1=-2, axis2=-1), axis=(0, 1)))
        cov = np.ascontiguousarray(cov*scale[:, None]*scale)
        mu = np.ascontiguousarray(mu*scale)
        norm, lower = norm_bounds(cov)
        log_scale = np.cumsum(np.log(scale))
        scales = log_scale[[first-1, -1]] if first < cov.shape[-1] else log_scale[-1:]
        blocks.append((cov, mu, norm, lower, np.linalg.norm(mu, axis=-1), first, scales))

    def evaluate(left, right):
        logs, errors = [], []
        for cov, mu, norm, lower, mu_norm, first, scales in blocks:
            block = [backend(c, m, n, l, v, left, right, first)
                     for c, m, n, l, v in zip(cov, mu, norm, lower, mu_norm)]
            logs.append(np.stack([log for log, _ in block])+scales[None, :, None])
            errors.append(np.stack([error for _, error in block]))
        return np.concatenate(logs, axis=1), np.concatenate(errors, axis=1)

    return evaluate


def quadrature_contrast(a, orders, ranks, *, length=8., steps=2, amplitude=.005, radius=8.,
                        workers=0, record_cache=None, progress=None, accelerate=False):
    if len(orders) != 2 or len(ranks) != 2 or not 0 < ranks[0] < ranks[1]:
        raise ValueError("Compare two rules at two strictly increasing positive ranks")
    if workers < 0 or (accelerate and workers == 0):
        raise ValueError("Accelerate needs at least one Numba worker")
    if not np.isfinite(amplitude) or amplitude <= 0:
        raise ValueError("The source half-step must be finite and positive")
    rate, rod, clock = RATE, .55, .6
    splits = [(*rule, 4.5, 2, 1, 1) for rule in orders]
    rules = [shared_endpoint_grid(a, length, radius, rate, rod, clock, split) for split in splits]
    indices, weights = merge_rules([(coords, mass) for coords, mass, _ in rules])
    first, second = indices
    extra = second >= len(first)
    if len(np.unique(first)) != len(first) or len(np.unique(second)) != len(second):
        raise ValueError("Duplicate nodes within a rule require an explicit state remapping")
    sources = []
    for index, sign in enumerate((-1, 1)):
        chain, reference, _ = prepare_record_chain(a, length, sign*amplitude, radius, rate, rod, clock)
        _, root, _ = reference
        settings = (a, length, amplitude, radius, rate, rod, clock, steps, ranks[-1], index)
        readings = [record_quadrature(root, chain.clock_polynomial.surface, a, radius,
                                     12, 24, 10, split, rule)[0] @ root.T
                    for split, rule in zip(splits, rules)]
        np.testing.assert_array_equal(readings[0][second[~extra]], readings[1][~extra])
        if progress:
            progress(f"Source {sign:+d}, {len(first)} and {len(second)} records, {np.count_nonzero(~extra)} shared")
        states = [nominal_record_states(chain, reference, nodes, steps, ranks[-1], record_cache,
                                        settings, progress) for nodes in readings]
        sources.append(tuple(np.concatenate((low, high[extra])) for low, high in zip(*states)))
    cov, mu, factors = (np.stack(values) for values in zip(*sources))
    del sources, states
    backend = pair_backend(workers, accelerate)
    gaps = np.zeros((2, 4))
    difference = np.zeros(4)
    error = np.zeros(4)
    tail = np.zeros(4)
    counts = []
    for region in range(2):
        for state in range(2):
            if progress:
                progress(f"Interval {region+1}, state {state+1}")
            kernel = overlap_kernel(cov[:, :, region, state], mu[:, :, region, state],
                                    factors[:, :, region], ranks, backend)
            logs, delta, allowance, purity, count = source_contrast(kernel, weights, progress=progress)
            sign = (-1)**(region+state)
            gaps += sign*logs/(2*amplitude)
            difference += sign*delta/(2*amplitude)
            error += allowance/(2*amplitude)
            tail += renyi_tail_bound(np.log(purity), np.exp(-radius**2/2)).sum(axis=(0, 1))/(2*amplitude)
            counts.append(count)
    by_rank = difference.reshape(2, 2)
    increment = by_rank[:, 1]-by_rank[:, 0]
    allowance = (error+tail).reshape(2, 2).sum(axis=1)
    return {
        "orders": orders, "ranks": ranks, "records": [len(first), len(second)],
        "shared_records": int(np.count_nonzero(~extra)), "pair_counts": counts,
        "gaps": gaps.reshape(2, 2, 2).tolist(),
        "rank_change": by_rank.tolist(),
        "increment_change": increment.tolist(),
        "pair_bound": error.reshape(2, 2).sum(axis=1).tolist(),
        "record_tail_bound": tail.reshape(2, 2).sum(axis=1).tolist(),
        "change_upper": (np.abs(increment)+allowance).tolist(),
        "map_change_upper": float(abs(increment[1]-increment[0])+allowance.sum()),
    }


def main():
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacing", type=int, required=True, help="inverse lattice spacing")
    parser.add_argument("--low", type=int, nargs=3, required=True, metavar=("CLOCK", "ROD", "NARROW"))
    parser.add_argument("--high", type=int, nargs=3, required=True, metavar=("CLOCK", "ROD", "NARROW"))
    parser.add_argument("--workers", type=int, default=2, help="Numba workers, or zero for NumPy")
    parser.add_argument("--accelerate", action="store_true", help="use macOS Accelerate for pair factorizations")
    parser.add_argument("--record-cache", type=Path)
    args = parser.parse_args()
    result = quadrature_contrast(1/args.spacing, [args.low, args.high], [args.spacing-1, args.spacing],
                                 workers=args.workers, record_cache=args.record_cache, accelerate=args.accelerate,
                                 progress=lambda message: print(message, file=stderr, flush=True))
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
