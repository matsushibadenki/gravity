"""Bound a log-purity contrast using overlapping states at both source signs."""

import numpy as np


def grouped_source_norms(kernel, weights, family, group_size, batch):
    """Norms of weighted source differences, sums and minus states in record blocks."""
    size = len(weights)
    starts = np.arange(0, size, group_size)
    group_masses = np.add.reduceat(weights, starts)
    blocks = [np.tril_indices(min(group_size, size-start)) for start in starts]
    left = np.concatenate([start+block[0] for start, block in zip(starts, blocks)])
    right = np.concatenate([start+block[1] for start, block in zip(starts, blocks)])
    norms = np.zeros((family, 3, len(starts)))
    for start in range(0, len(left), batch):
        i, j = left[start:start+batch], right[start:start+batch]
        mass = weights[i]*weights[j]
        off = i != j
        minus = np.exp(kernel(i, j))*(1+off)
        plus = np.exp(kernel(size+i, size+j))*(1+off)
        cross = np.exp(kernel(i, size+j))+off*np.exp(kernel(j, size+i))
        for k, values in enumerate((minus+plus-2*cross, minus+plus+2*cross, minus)):
            for f in range(family):
                norms[f, k] += np.bincount(i//group_size, weights=mass*values[f], minlength=len(starts))
    return starts, group_masses**2, norms, 4*len(left)


def source_pair_log_ratio(kernel, weights, family, tolerance, max_pivots, batch=128,
                          *, contrast_pivots=False, group_size=1):
    """Bound log(P_plus/P_minus) on the joint Hilbert–Schmidt Gram matrix."""
    size = len(weights)
    records = np.arange(2*size)
    active = np.arange(size)
    log_diagonal = np.empty((family, 2*size))
    log_cross = np.empty((family, size))
    for start in range(0, size, batch):
        block = active[start:start+batch]
        log_diagonal[:, block] = kernel(block, block)
        log_diagonal[:, size+block] = kernel(size+block, size+block)
        log_cross[:, block] = kernel(block, size+block)
    diagonal = np.exp(log_diagonal)
    cross = np.exp(log_cross)
    diagonal_sum = diagonal[:, :size]+diagonal[:, size:]
    diff_diagonal = diagonal_sum-2*cross
    sum_diagonal = diagonal_sum+2*cross
    close = np.isfinite(log_cross) & (np.abs(log_diagonal[:, :size]-log_cross) < 0.5)
    close &= np.abs(log_diagonal[:, size:]-log_cross) < 0.5
    diff_diagonal[close] = cross[close]*(np.expm1(log_diagonal[:, :size][close]-log_cross[close])
                                       +np.expm1(log_diagonal[:, size:][close]-log_cross[close]))
    remainder = diagonal.copy()
    basis = np.zeros((family, 2*size, max_pivots))
    contracted = np.zeros((family, 2, max_pivots))
    resolved = np.zeros(2*size, dtype=bool)
    resolved_differences = np.zeros(size, dtype=bool)
    cached_columns = {}
    roundoff = 32*np.finfo(float).eps*np.maximum(1., diagonal.max(axis=1))
    weight_squares = np.tile(weights**2, 2)
    evaluations = 3*size
    best_interval = None
    grouped = None
    if group_size > 1:
        group_starts, group_masses_squared, grouped, count = grouped_source_norms(
            kernel, weights, family, group_size, batch)
        evaluations += count

    def log_column(pivot):
        nonlocal evaluations
        if pivot in cached_columns:
            return cached_columns[pivot]
        values = np.empty_like(diagonal)
        for start in range(0, len(records), batch):
            block = records[start:start+batch]
            values[:, block] = kernel(block, np.full(len(block), pivot))
        evaluations += len(records)
        if contrast_pivots:
            cached_columns[pivot] = values
        return values

    for used in range(max_pivots+1):
        allowance = (used+1)*roundoff
        minus = contracted[:, 0, :used]
        plus = contracted[:, 1, :used]
        approx_minus = (minus**2).sum(axis=1)
        approx_contrast = ((plus-minus)*(plus+minus)).sum(axis=1)
        support = allowance[:, None]
        diff_norm = np.sqrt(np.maximum(diff_diagonal, 0.)+4*support) @ weights
        sum_norm = np.sqrt(np.maximum(sum_diagonal, 0.)+4*support) @ weights
        minus_error = (np.sqrt(np.maximum(remainder[:, :size], 0.)+support) @ weights)**2
        if grouped is not None:
            group_margin = 8*support[:, None, :]*group_masses_squared
            valid = np.all(grouped >= -group_margin, axis=(1, 2))
            group_bounds = np.sqrt(np.maximum(grouped, 0.)+group_margin).sum(axis=2)
            group_bounds[~valid] = np.inf
            diff_norm = np.minimum(diff_norm, group_bounds[:, 0])
            sum_norm = np.minimum(sum_norm, group_bounds[:, 1])
            minus_error = np.minimum(minus_error, group_bounds[:, 2]**2)
        contrast_error = diff_norm*sum_norm+2*allowance
        minus_lo, minus_hi = approx_minus-allowance, approx_minus+minus_error+allowance
        if np.all(minus_lo > 0.):
            contrast_lo, contrast_hi = approx_contrast-contrast_error, approx_contrast+contrast_error
            ratio_lo = np.minimum(contrast_lo/minus_lo, contrast_lo/minus_hi)
            ratio_hi = np.maximum(contrast_hi/minus_lo, contrast_hi/minus_hi)
            if np.all(ratio_lo > -1.):
                lo, hi = np.log1p(ratio_lo), np.log1p(ratio_hi)
                width = (hi-lo)/2
                plus_lo = (plus**2).sum(axis=1)-allowance
                if np.all(plus_lo > 0.):
                    if best_interval is None or width.max() < best_interval[1].max():
                        best_interval = ((hi+lo)/2, width, np.stack((minus_lo, plus_lo)))
                    if np.all(width <= tolerance):
                        break
        if used == max_pivots:
            break

        difference = False
        if contrast_pivots and used >= 16 and used % 2 == 0:
            score = np.max(np.where(diff_diagonal > 32*support, diff_diagonal, 0.)*weights**2, axis=0)
            score[resolved_differences] = 0.
            pivot = np.argmax(score)
            difference = score[pivot] > 0.
        if difference:
            variance = diff_diagonal[:, pivot]
            usable = variance > 32*allowance
            minus_column, plus_column = log_column(pivot), log_column(size+pivot)
            factor = basis[:, size+pivot, :used]-basis[:, pivot, :used]
            log_difference = plus_column-minus_column
            column = np.where(log_difference >= 0., 1., -1.)*np.exp(
                np.maximum(plus_column, minus_column))*(-np.expm1(-np.abs(log_difference)))
            resolved_differences[pivot] = True
        else:
            priority = np.max(np.maximum(remainder, 0.)*weight_squares, axis=0)
            priority[resolved] = -np.inf
            pivot = np.argmax(priority)
            variance = remainder[:, pivot]
            usable = variance > allowance
            if not usable.any():
                break
            column = np.exp(log_column(pivot))
            resolved[pivot] = True
            factor = basis[:, pivot, :used]
        projection = np.einsum("fij,fj->fi", basis[:, :, :used], factor)
        update = column[usable]-projection[usable]
        update /= np.sqrt(variance[usable])[:, None]
        basis[usable, :, used] = update
        remainder[usable] -= update**2
        update_minus, update_plus = update[:, :size], update[:, size:]
        diff_diagonal[usable] -= (update_plus-update_minus)**2
        sum_diagonal[usable] -= (update_plus+update_minus)**2
        if grouped is not None:
            group_minus = np.add.reduceat(update_minus*weights, group_starts, axis=1)
            group_plus = np.add.reduceat(update_plus*weights, group_starts, axis=1)
            grouped[usable] -= np.stack((group_plus-group_minus, group_plus+group_minus, group_minus),
                                        axis=1)**2
        if difference:
            diff_diagonal[usable, pivot] = 0.
        else:
            remainder[usable, pivot] = 0.
        contracted[usable, 0, used] = update[:, :size] @ weights
        contracted[usable, 1, used] = update[:, size:] @ weights
        margin = (used+2)*roundoff[:, None]
        if (np.any(remainder < -margin) or np.any(diff_diagonal < -4*margin)
                or np.any(sum_diagonal < -4*margin)):
            break
    if best_interval is None:
        raise ArithmeticError("No finite joint-source contrast bound at the given pivot budget")
    midpoint, width, purity_lower = best_interval
    return midpoint, width, evaluations, purity_lower
