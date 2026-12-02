"""Erase the clock record after identifying intervals by canonical rod labels."""

import argparse
from functools import cache
from itertools import combinations_with_replacement, product

import numpy as np
from scipy.linalg import block_diag, cholesky, expm, null_space, solve_triangular
from scipy.special import logsumexp, ndtr, ndtri, xlogy

from free_boson_clock_fluctuations import calibrated_noise, model, sample
from free_boson_clock_modes import mode_profiles, outcome_rule
from free_boson_clock_slice import general_entropy


def bivariate_bins(means, covariance, edges, nodes, weights, with_variation=False):
    """Integrate a bivariate normal over rectangular homodyne bins."""
    sigma = np.sqrt(covariance[0, 0])
    conditional_sd = np.sqrt(covariance[1, 1]-covariance[1, 0]**2/covariance[0, 0])
    cdf = ndtr((edges-means[0])/sigma)
    masses = np.diff(cdf)
    probability_nodes = cdf[:-1, None]+masses[:, None]*nodes
    z = ndtri(np.clip(probability_nodes, np.finfo(float).tiny, np.nextafter(1., 0.)))
    conditional_mean = means[1]+(covariance[1, 0]/sigma)*z
    conditional_bins = np.diff(ndtr((edges[None, None, :]-conditional_mean[:, :, None])
                                    /conditional_sd), axis=2)
    probabilities = masses[:, None]*(weights @ conditional_bins)
    if not with_variation:
        return probabilities
    correlation_factor = covariance[1, 0]/sigma
    if correlation_factor == 0:
        variation = np.zeros((len(masses), len(edges)-2))
    else:
        endpoint_means = means[1]+correlation_factor*ndtri(cdf)
        endpoint_values = ndtr((edges[None, 1:-1]-endpoint_means[:, None])/conditional_sd)
        variation = masses[:, None]*abs(np.diff(endpoint_values, axis=0))
    return probabilities, variation


def commuting_information(weights, covariances, centered, total, bins=24, order=32):
    """Information from simultaneous measurements of commuting quadratures."""
    width = centered.shape[1]//2
    root = cholesky(total[:width, :width], lower=True)
    whitened_means = solve_triangular(root, centered[:, :width].T*np.sqrt(weights), lower=True)
    directions = np.linalg.svd(whitened_means, full_matrices=False)[0][:, :2]
    optimal = solve_triangular(root.T, directions, lower=False).T
    local = np.eye(width)[[0, width//2]]
    local_root = cholesky(local @ total[:width, :width] @ local.T, lower=True)
    local = solve_triangular(local_root, local, lower=True)
    # Allow position-momentum mixtures, projecting out the direction that
    # fails to commute with the first quadrature in the whitened chart.
    full_root = cholesky(total, lower=True)
    full_means = solve_triangular(full_root, centered.T*np.sqrt(weights), lower=True)
    first = np.linalg.svd(full_means, full_matrices=False)[0][:, 0]
    first_probe = solve_triangular(full_root.T, first, lower=False)
    conjugate = solve_triangular(full_root, np.r_[first_probe[width:], -first_probe[:width]],
                                  lower=True)
    excluded = np.linalg.qr(np.column_stack((first, conjugate)), mode="complete")[0]
    allowed = excluded[:, 2:]
    if np.linalg.norm(allowed.T @ full_means) > 1e-12:
        second = allowed @ np.linalg.svd(allowed.T @ full_means, full_matrices=False)[0][:, 0]
    else:
        second = allowed[:, 0]
    mixed = solve_triangular(full_root.T, np.column_stack((first, second)), lower=False).T
    assert abs(mixed[0, :width] @ mixed[1, width:]
               - mixed[0, width:] @ mixed[1, :width]) < 1e-9
    edges = ndtri(np.arange(bins+1)/bins)
    nodes, integration_weights = np.polynomial.legendre.leggauss(order)
    nodes, integration_weights = (nodes+1)/2, integration_weights/2
    cumulative = np.r_[0., np.cumsum(integration_weights)]
    discrepancy = max(np.max(abs(cumulative[:-1]-nodes)), np.max(abs(cumulative[1:]-nodes)))
    ens_info, rel_info = 0., 0.
    for probes in (np.pad(optimal, ((0, 0), (0, width))),
                   np.pad(local, ((0, 0), (0, width))), mixed):
        centers = centered @ probes.T
        distributions = probes @ covariances @ probes.T
        tables = [bivariate_bins(center, covariance, edges, nodes, integration_weights,
                                 with_variation=True)
                  for center, covariance in zip(centers, distributions)]
        binned, variation = map(np.asarray, zip(*tables))
        np.testing.assert_allclose(binned.sum(axis=(1, 2)), 1, atol=1e-12)
        marginal = np.einsum("i,ijk->jk", weights, binned)
        likelihood_ratio = np.divide(binned, marginal, out=np.ones_like(binned), where=marginal > 0)
        floor = 1e-5
        # Evaluate variational lower bounds with a finite log-score. Subtract
        # the quadrature discrepancy times the score integrand's variation.
        scores = np.log((1-floor)*likelihood_ratio+floor)
        relative_scores = np.broadcast_to(np.log((1-floor)*bins**2*marginal+floor), scores.shape)
        for score, target in ((scores, "ensemble"), (relative_scores, "relative")):
            expected = np.einsum("i,ijk,ijk->", weights, binned, score)
            error = discrepancy*np.einsum("i,ijk,ijk->", weights, variation,
                                          abs(np.diff(score, axis=2)))
            if target == "ensemble":
                ens_info = max(ens_info, expected-error)
            else:
                rel_info = max(rel_info, expected-error)
    return ens_info, rel_info


def quadrature_information(weights, covariances, means, within, total, bins=128):
    """Classical information and relative entropy from binned homodyne tests."""
    root = cholesky(within, lower=True)
    centered = means-weights @ means
    whitened = solve_triangular(root, centered.T*np.sqrt(weights), lower=True)
    directions, singular, _ = np.linalg.svd(whitened, full_matrices=False)
    directions = directions[:, :min(3, np.count_nonzero(singular > 1e-10))]
    probes = list(solve_triangular(root.T, directions, lower=False).T)
    # Include local probes even if the means vanish and only the covariances vary.
    size = means.shape[1]
    probes.extend(np.eye(size)[[0, size//4, size//2, 3*size//4]])
    quantiles = ndtri(np.arange(bins+1)/bins)
    ensemble_information, non_gaussian_information = 0.0, 0.0
    for probe in probes:
        centers = centered @ probe
        scales = np.sqrt(np.einsum("i,kij,j->k", probe, covariances, probe))
        edges = np.sqrt(probe @ total @ probe)*quantiles
        binned = np.diff(ndtr((edges[None, :]-centers[:, None])/scales[:, None]), axis=1)
        marginal = weights @ binned
        information = np.sum(weights @ xlogy(binned, binned)-xlogy(marginal, marginal))
        relative_entropy = np.sum(xlogy(marginal, bins*marginal))
        ensemble_information = max(ensemble_information, information)
        non_gaussian_information = max(non_gaussian_information, relative_entropy)
    return ensemble_information, non_gaussian_information


def coherent_kernel(covariance, mean, amplitudes):
    """Matrix elements of a one-mode Gaussian in a coherent-state basis."""
    left, right = amplitudes.conj()[:, None], amplitudes[None, :]
    phase = left*right
    coordinates = np.stack(np.broadcast_arrays((right+left)/np.sqrt(2),
                                                (right-left)/(1j*np.sqrt(2))), axis=-1)
    difference = coordinates-mean
    q_covariance = covariance+np.eye(2)/2
    exponent = -0.5*np.einsum("...i,ij,...j->...", difference,
                              np.linalg.inv(q_covariance), difference)
    envelope = -0.5*(abs(amplitudes[:, None])**2+abs(amplitudes[None, :])**2)
    return np.exp(exponent+phase+envelope)/np.sqrt(np.linalg.det(q_covariance))


def filtered_information(weights, states, reference):
    average = np.einsum("i,ijk->jk", weights, states)
    spectra = np.linalg.eigvalsh(np.concatenate((states, average[None])))
    assert np.min(spectra) > -1e-7
    spectra = np.maximum(spectra, 0)
    entropies = -np.sum(xlogy(spectra, spectra), axis=1)
    information = entropies[-1]-weights @ entropies[:-1]
    spectrum, eigenvectors = np.linalg.eigh(reference)
    diagonal = (eigenvectors.conj().T @ average @ eigenvectors).diagonal().real
    relative = -entropies[-1]-diagonal @ np.log(np.maximum(spectrum, 1e-12))
    return max(information, 0.), max(relative, 0.)


def finite_mode_information(weights, covariances, centered, total, extended_grid=False):
    """Data-processing bounds after a finite-rank filter on one canonical mode."""
    width = centered.shape[1]//2
    root = cholesky(total, lower=True)
    signal = solve_triangular(root, centered.T*np.sqrt(weights), lower=True)
    direction = np.linalg.svd(signal, full_matrices=False)[0][:, 0]
    q = solve_triangular(root.T, direction, lower=False)
    dual = np.r_[-q[width:], q[:width]]
    p = np.linalg.solve(total, dual)
    p /= dual @ p
    squeeze = ((p @ total @ p)/(q @ total @ q))**0.25
    transform = np.stack((squeeze*q, p/squeeze))
    assert abs(q[:width] @ p[width:]-q[width:] @ p[:width]-1) < 1e-10
    amplitudes = np.array([x+1j*y for x,y in product((-0.8, 0, 0.8), (-0.6, 0, 0.6))])
    if extended_grid:
        amplitudes = np.r_[amplitudes, [-1.4, 1.4, -1.2j, 1.2j]]
    coherent_gram = np.exp(amplitudes.conj()[:, None]*amplitudes[None, :]
                           -0.5*(abs(amplitudes[:, None])**2+abs(amplitudes[None, :])**2))
    values, vectors = np.linalg.eigh(coherent_gram)
    use = values > 1e-8
    basis = vectors[:, use]/np.sqrt(values[use])

    def filter_state(covariance, mean):
        matrix = coherent_kernel(covariance, mean, amplitudes)
        projected = basis.conj().T @ matrix @ basis
        projected = (projected+projected.conj().T)/2
        # Keep the in-subspace matrix and replace its complement by a flag.
        return block_diag(projected, 1-np.trace(projected).real)

    projected_states = np.stack([filter_state(transform @ covariance @ transform.T, transform @ mean)
                                 for covariance, mean in zip(covariances, centered)])
    reference = filter_state(transform @ total @ transform.T, np.zeros(2))
    return filtered_information(weights, projected_states, reference)


def effective_modes(weights, covariances, centered, total, count):
    """Select symplectically orthogonal pairs in reference-whitened coordinates."""
    width = len(total)//2
    root = cholesky(total, lower=True)
    inverse = solve_triangular(root, np.eye(len(total)), lower=True)
    symplectic = inverse[:, :width] @ inverse[:, width:].T
    symplectic -= symplectic.T.copy()
    means = centered @ inverse.T
    changes = inverse @ covariances @ inverse.T
    changes -= np.einsum("i,ijk->jk", weights, changes)
    # The two scores compare dimensionless mean and covariance variations.
    score = (means.T*weights) @ means
    score += np.einsum("i,ijk,ilk->jl", weights, changes, changes)/2
    available = np.eye(len(total))
    positions, momenta = [], []
    for _ in range(min(count, width)):
        _, directions = np.linalg.eigh(available.T @ score @ available)
        q = directions[:, -1]
        restricted = available.T @ symplectic @ available
        p = q @ restricted
        scale = np.sqrt(np.linalg.norm(p))
        p /= scale**3
        q /= scale
        positions.append(q @ available.T @ inverse)
        momenta.append(p @ available.T @ inverse)
        available = available @ null_space((restricted @ np.column_stack((q, p))).T)
    transform = np.array(positions+momenta)
    commutator = transform[:, :width] @ transform[:, width:].T
    identity = np.eye(len(positions))
    np.testing.assert_allclose(commutator-commutator.T, np.kron([[0, 1], [-1, 0]], identity),
                               atol=1e-10)
    return transform


@cache
def fock_recurrence(modes, cutoff):
    """Index the Gaussian recurrence on pairs of total-occupation states."""
    occupations = [tuple(np.bincount(indices, minlength=modes))
                   for degree in range(cutoff+1)
                   for indices in combinations_with_replacement(range(modes), degree)]
    return np.array(occupations).sum(axis=1), occupation_recurrence(occupations)


def occupation_recurrence(occupations):
    """Index a downward-closed occupation basis beginning in the vacuum."""
    size, modes = len(occupations), len(occupations[0])
    lookup = {state: index for index, state in enumerate(occupations)}
    numbers = np.asarray(occupations)
    rows, columns = np.indices((size, size)).reshape(2, -1)
    totals = numbers.sum(axis=1)
    degrees = totals[rows]+totals[columns]
    maximum_degree = int(degrees.max())
    if maximum_degree == 0:
        return []
    occupied_counts = np.count_nonzero(numbers, axis=1)
    occupied_modes = np.zeros((size, occupied_counts.max()), dtype=int)
    largest_mode = numbers.argmax(axis=1)
    largest_occupation = numbers[np.arange(size), largest_mode]
    lower = np.zeros((size, modes), dtype=int)
    for state, number in enumerate(numbers):
        occupied = np.flatnonzero(number)
        occupied_modes[state, :len(occupied)] = occupied
        for mode in occupied:
            parent = number.copy()
            parent[mode] -= 1
            lower[state, mode] = lookup[tuple(parent)]
    steps = []
    for degree in range(1, maximum_degree+1):
        children = np.flatnonzero(degrees == degree)
        left, right = rows[children].copy(), columns[children].copy()
        left_pivot = largest_occupation[left] >= largest_occupation[right]
        pivots = np.where(left_pivot, largest_mode[left], modes+largest_mode[right])
        normalization = np.maximum(largest_occupation[left], largest_occupation[right])
        left[left_pivot] = lower[left[left_pivot], pivots[left_pivot]]
        right[~left_pivot] = lower[right[~left_pivot], pivots[~left_pivot]-modes]
        parents = size*left+right
        # Most joint energy states excite only a few modes. Store only the
        # nonzero terms, without constructing a dense array of all mode pairs.
        left_counts = occupied_counts[left]
        counts = left_counts+occupied_counts[right]
        term_rows = np.repeat(np.arange(len(children)), counts)
        slots = np.arange(len(term_rows))-np.repeat(np.cumsum(counts)-counts, counts)
        recurrence_columns = np.zeros((len(children), counts.max()), dtype=int)
        grandparents = np.zeros_like(recurrence_columns)
        second = np.zeros_like(recurrence_columns, dtype=float)
        left_terms = slots < left_counts[term_rows]
        term_left = left[term_rows].copy()
        term_right = right[term_rows].copy()
        left_modes = occupied_modes[term_left[left_terms], slots[left_terms]]
        right_slots = slots[~left_terms]-left_counts[term_rows[~left_terms]]
        right_modes = occupied_modes[term_right[~left_terms], right_slots]
        term_columns = np.empty_like(slots)
        term_columns[left_terms] = left_modes
        term_columns[~left_terms] = modes+right_modes
        term_occupations = np.empty_like(slots)
        term_occupations[left_terms] = numbers[term_left[left_terms], left_modes]
        term_occupations[~left_terms] = numbers[term_right[~left_terms], right_modes]
        term_left[left_terms] = lower[term_left[left_terms], left_modes]
        term_right[~left_terms] = lower[term_right[~left_terms], right_modes]
        recurrence_columns[term_rows, slots] = term_columns
        grandparents[term_rows, slots] = size*term_left+term_right
        second[term_rows, slots] = np.sqrt(term_occupations/normalization[term_rows])
        steps.append((children, pivots, parents, grandparents, recurrence_columns,
                      1/np.sqrt(normalization), second))
    return steps


def fock_filter(covariances, means, cutoff):
    """Project Gaussian density matrices and retain the discarded trace as a flag."""
    modes = means.shape[1]//2
    occupations, steps = fock_recurrence(modes, cutoff)
    return gaussian_fock_projection(covariances, means, len(occupations), steps, np.arange(modes))


def gaussian_fock_projection(covariances, means, size, steps, active):
    """Project in a Fock basis with vacuum occupation in all inactive modes."""
    modes = means.shape[1]//2
    identity = np.eye(modes)[:, active]
    # The analytic coherent-state coordinates are ordered as (bra, ket).
    coordinates = np.block([[identity, identity], [1j*identity, -1j*identity]])/np.sqrt(2)
    exchange = np.kron([[0, 1], [1, 0]], np.eye(len(active)))
    husimi = covariances+np.eye(2*modes)/2
    kernels = np.broadcast_to(coordinates, (len(means), *coordinates.shape))
    solved = np.linalg.solve(husimi, np.concatenate((kernels, means[:, :, None]), axis=2))
    quadratic = exchange-coordinates.T @ solved[:, :, :-1]
    linear = solved[:, :, -1] @ coordinates
    vacuum = np.exp(-0.5*(np.linalg.slogdet(husimi)[1]
                         + np.einsum("ij,ij->i", means, solved[:, :, -1]).real))
    projected = gaussian_fock_coefficients(quadratic, linear, vacuum, size, steps)
    states = np.zeros((len(means), size+1, size+1), dtype=complex)
    states[:, :size, :size] = (projected+projected.conj().transpose(0, 2, 1))/2
    states[:, -1, -1] = 1-np.trace(projected, axis1=1, axis2=2).real
    return states


def gaussian_fock_coefficients(quadratic, linear, vacuum, size, steps):
    """Expand Gaussian Bargmann kernels in a common occupation basis."""
    elements = np.zeros((len(vacuum), size**2), dtype=complex)
    elements[:, 0] = vacuum
    # Differentiate the exponential once at the pivot and normalize by Fock factorials.
    for children, pivots, parents, grandparents, columns, first, second in steps:
        elements[:, children] = (linear[:, pivots]*elements[:, parents]*first
                                 + np.sum(quadratic[:, pivots[:, None], columns]*elements[:, grandparents]
                                          *second, axis=-1))
    return elements.reshape(len(vacuum), size, size)


def multimode_information(weights, covariances, centered, total, transform, cutoff):
    covariances = transform @ np.concatenate((covariances, total[None])) @ transform.T
    means = np.vstack((centered, np.zeros(len(total)))) @ transform.T
    states = fock_filter(covariances, means, cutoff)
    return filtered_information(weights, states[:-1], states[-1])


def mixture_purity_data(weights, covariances, means):
    """Log mixture purity and average component Renyi-2 entropy."""
    contributions = []
    retained_renyi = 0.0
    for i, (covariance, mean) in enumerate(zip(covariances, means)):
        for j in range(i+1):
            root = cholesky(covariance+covariances[j], lower=True, check_finite=False)
            difference = solve_triangular(root, mean-means[j], lower=True, check_finite=False)
            overlap = -np.sum(np.log(np.diag(root)))-0.5*(difference @ difference)
            if i == j:
                retained_renyi -= weights[i]*overlap
            pair_weight = weights[i]*weights[j]*(1 if i == j else 2)
            contributions.append(np.log(pair_weight)+overlap)
    return logsumexp(contributions), retained_renyi


def mixture_entropies(weights, covariances, means, tighten=False, joint_order=0, fock=None):
    """Exact Renyi-2 entropy and concavity/Gaussian bounds for von Neumann entropy."""
    size = covariances.shape[1]
    log_purity, retained_renyi = mixture_purity_data(weights, covariances, means)
    renyi = -log_purity
    lower = weights @ np.array([general_entropy(v, 0, size//2) for v in covariances])
    centered = means-weights @ means
    within = np.einsum("i,ijk->jk", weights, covariances)
    total_cov = within+(centered.T*weights) @ centered
    upper = general_entropy(total_cov, 0, size//2)
    old_bounds = (max(lower, renyi), upper)
    if tighten:
        information, relative_entropy = quadrature_information(weights, covariances, means,
                                                                within, total_cov)
        if joint_order:
            joint_info, joint_relative = commuting_information(weights, covariances, centered,
                                                               total_cov, order=joint_order)
            information = max(information, joint_info)
            relative_entropy = max(relative_entropy, joint_relative)
        if joint_order or fock:
            quantum_info, quantum_relative = finite_mode_information(weights, covariances, centered,
                                                                     total_cov)
            information = max(information, quantum_info)
            relative_entropy = max(relative_entropy, quantum_relative)
        if fock:
            modes, cutoff = fock
            modes = min(modes, size//2)
            transform = effective_modes(weights, covariances, centered, total_cov, modes)
            for count in range(1, modes+1):
                subset = np.r_[0:count, modes:modes+count]
                quantum_info, quantum_relative = multimode_information(
                    weights, covariances, centered, total_cov, transform[subset], cutoff,
                )
                information = max(information, quantum_info)
                relative_entropy = max(relative_entropy, quantum_relative)
        upper = min(upper-relative_entropy, lower-np.sum(xlogy(weights, weights)))
        lower += information
    assert renyi <= upper+1e-9 and lower <= upper+1e-9
    estimate = [renyi, max(lower, renyi), upper, retained_renyi]
    return np.r_[estimate, old_bounds] if tighten else np.array(estimate)


def arclength_map(surface, start, width, spacing, steps=2):
    """Canonical pullback to equal fractions of the slice's proper length."""
    edges = np.arange(width+1)*spacing
    points = (np.arange(width)+0.5)*spacing
    slope = np.diff(surface[start:start+width+1])/spacing
    assert np.max(abs(slope)) < 1
    proper_edges = np.r_[0., np.cumsum(spacing*np.sqrt(1-slope**2))]
    deformation = np.interp(proper_edges[-1]*points/edges[-1], proper_edges, edges)-points
    derivative = np.gradient(np.eye(width), spacing, axis=0)
    deformation_derivative = derivative @ deformation
    transform = np.eye(width)
    for index in range(steps):
        midpoint = (index+0.5)/steps
        velocity = deformation/(1+midpoint*deformation_derivative)
        transform = expm(velocity[:, None]*derivative/steps) @ transform
    dual = np.linalg.solve(transform.T, np.eye(width))
    np.testing.assert_allclose(transform @ dual.T, np.eye(width), atol=1e-12)
    return block_diag(transform, dual)


def regional_components(ensemble, spacing=None, map_steps=2):
    weights, states, (shift, width) = ensemble
    traced, conditioned, means, surfaces = map(np.asarray, zip(*states))
    keep = traced.shape[1]//2
    # The canonical transport supplies a common q,p label for every outcome.
    # Average density operators in this algebra, preserving the means.
    for start in (0, shift):
        region = np.r_[np.arange(start, start+width), np.arange(keep+start, keep+start+width)]
        selections = np.ix_(np.arange(len(weights)), region, region)
        trace_region, conditioned_region, region_means = traced[selections], conditioned[selections], means[:, region]
        if spacing is not None:
            transforms = np.stack([arclength_map(t, start, width, spacing, map_steps) for t in surfaces])
            transposes = transforms.transpose(0, 2, 1)
            trace_region = transforms @ trace_region @ transposes
            conditioned_region = transforms @ conditioned_region @ transposes
            region_means = (transforms @ region_means[:, :, None])[:, :, 0]
        yield weights, np.stack((trace_region, conditioned_region)), np.stack((
            np.zeros_like(region_means), region_means,
        ))


def regional_gap(ensemble, spacing=None, tighten=False, map_steps=2, joint_order=0, fock=None):
    estimates = []
    for weights, (trace_region, conditioned_region), means in regional_components(ensemble, spacing,
                                                                                  map_steps):
        trace_entropy = mixture_entropies(weights, trace_region, means[0],
                                          tighten, joint_order, fock)
        conditioned_entropy = mixture_entropies(weights, conditioned_region, means[1],
                                                tighten, joint_order, fock)
        gaussian_upper = 5 if tighten else 2
        estimate = [conditioned_entropy[0]-trace_entropy[0],
                    conditioned_entropy[1]-trace_entropy[2],
                    conditioned_entropy[2]-trace_entropy[1],
                    conditioned_entropy[gaussian_upper]-trace_entropy[gaussian_upper],
                    conditioned_entropy[3]-trace_entropy[3]]
        if tighten:
            estimate.extend((conditioned_entropy[4]-trace_entropy[5],
                             conditioned_entropy[5]-trace_entropy[4]))
        estimates.append(estimate)
    before, after = estimates
    gap = [after[0]-before[0], after[1]-before[2], after[2]-before[1],
           after[3]-before[3], after[4]-before[4]]
    return np.r_[gap, after[5]-before[6], after[6]-before[5]] if tighten else np.array(gap)


def dense_outcome_rule(count):
    """Five-node Gaussian quadrature for the truncated marginal, tensorized."""
    nodes, weights = np.polynomial.legendre.leggauss(48)
    nodes *= 3
    weights *= np.exp(-nodes**2/2)
    weights /= weights.sum()
    moments = np.array([weights @ nodes**order for order in range(10)])
    powers = np.add.outer(np.arange(5), np.arange(5))
    root = cholesky(moments[powers], lower=True)
    left = solve_triangular(root, moments[powers+1], lower=True)
    jacobi = solve_triangular(root, left.T, lower=True).T
    nodes, modes = np.linalg.eigh(jacobi)
    selections = np.array(list(product(range(5), repeat=count)))
    return nodes[selections], np.prod((modes[0]**2)[selections], axis=1)


def response_ensembles(a, length, counts, coupling=0.6, steps=4, amplitude=0.005,
                       tensor=False, high_order=False):
    """Sample both source amplitudes with the same calibrated instrument."""
    _, x, omega, modes = model(a, length, 0, coupling)
    profiles = [mode_profiles(x, 5, count) for count in counts]
    noises = [calibrated_noise(omega, modes, weights, count)
              for weights, count in zip(profiles, counts)]
    rules = [dense_outcome_rule(count) if high_order else outcome_rule(count, tensor)
             for count in counts]
    del modes
    for epsilon in (-amplitude, amplitude):
        data = model(a, length, epsilon, coupling)
        yield [sample(data, a, weights, noise, 7, steps, count, rule,
                      return_ensemble=True, clock_rate=48)
               for weights, noise, count, rule in zip(profiles, noises, counts, rules)]


def ensemble_response(preparations, a, amplitude=0.005, compare_identifications=False,
                      map_steps=2, joint_order=0, fock=None):
    """Evaluate the signed centered difference for an existing preparation pair."""
    estimates = []
    for ensembles in preparations:
        if compare_identifications:
            estimates.append(np.array([[regional_gap(ensemble, spacing, tighten=True,
                                                       map_steps=map_steps, joint_order=joint_order,
                                                       fock=fock)
                                        for spacing in (None, a)] for ensemble in ensembles]))
        else:
            estimates.append(np.stack([regional_gap(ensemble) for ensemble in ensembles]))
    before, after = estimates
    derivative = (after-before)/(2*amplitude)
    derivative[..., 1] = (after[..., 1]-before[..., 2])/(2*amplitude)
    derivative[..., 2] = (after[..., 2]-before[..., 1])/(2*amplitude)
    if compare_identifications:
        derivative[..., 5] = (after[..., 5]-before[..., 6])/(2*amplitude)
        derivative[..., 6] = (after[..., 6]-before[..., 5])/(2*amplitude)
    return derivative


def response(a, length, counts, coupling=0.6, steps=4, amplitude=0.005, tensor=False,
             high_order=False, compare_identifications=False, map_steps=2, joint_order=0,
             fock=None):
    preparations = response_ensembles(a, length, counts, coupling, steps, amplitude, tensor, high_order)
    return ensemble_response(preparations, a, amplitude, compare_identifications, map_steps,
                             joint_order, fock)


def check():
    np.set_printoptions(precision=10)
    # One-component and repeated-component cases must give the same purity.
    v = np.eye(2)*0.7
    single = mixture_entropies(np.array([1.]), v[None], np.zeros((1, 2)))
    repeated = mixture_entropies(np.array([0.4, 0.6]), np.stack((v, v)), np.zeros((2, 2)))
    np.testing.assert_allclose(single, repeated, atol=1e-13)
    np.testing.assert_allclose(single[0], np.log(1.4), atol=1e-13)
    displaced = mixture_entropies(np.array([0.5, 0.5]), np.stack((np.eye(2)/2,)*2),
                                  np.array([[0., 0.], [1., 0.]]))
    np.testing.assert_allclose(displaced[0], -np.log((1+np.exp(-0.5))/2), atol=1e-13)

    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    counts = (1, 3)
    grid = []
    for a in spacings:
        values = response(a, 8, counts)
        grid.append(values)
        print(f"a={a:g} [Renyi-2 response, vN lower, vN upper, vN Gaussian proxy, "
              f"retained Renyi-2]\n{values}", flush=True)
    grid = np.asarray(grid)
    # Extrapolate the exact purity response and the Gaussian proxy. Finite
    # spacing entropy bounds are kept at their evaluated spacings.
    for degree, start in ((1, 1), (2, 0)):
        fit = np.polynomial.polynomial.polyfit(
            spacings[start:], grid[start:, :, [0, 3, 4]].reshape(len(spacings)-start, -1), degree,
        )[0].reshape(2, 3)
        print(f"degree={degree} [Renyi-2, vN proxy, retained Renyi-2] intercepts\n{fit}", flush=True)
    for label, a, length, index, options in (
        ("box", 1/64, 12, 2, {}),
        ("slice integration", 1/64, 8, 2, {"steps": 8}),
        ("outcome cubature", 1/64, 8, 2, {"tensor": True}),
        ("higher-order outcome cubature", 1/16, 8, 0, {"high_order": True}),
        ("amplitude", 1/32, 8, 1, {"amplitude": 0.0025}),
        ("uncoupled", 1/16, 8, 0, {"coupling": 0}),
    ):
        values = response(a, length, counts, **options)
        print(f"{label} values\n{values}", flush=True)
        if label == "uncoupled":
            assert np.max(abs(values[:, [0, 3]])) < 1e-8
        else:
            print(f"{label} changes (exact purity response, vN proxy)\n"
                  f"{(values-grid[index])[:, [0, 3]]}", flush=True)


def check_identifications():
    np.set_printoptions(precision=10)
    flat = arclength_map(np.full(24, 0.18), 0, 16, 1/16)
    np.testing.assert_allclose(flat, np.eye(32), atol=1e-13)
    # A mixture of two pure displaced vacua has a known rank-two entropy.
    displaced = mixture_entropies(np.array([0.5, 0.5]), np.stack((np.eye(2)/2,)*2),
                                  np.array([[0., 0.], [1., 0.]]), tighten=True)
    probabilities = (1+np.array([-1, 1])*np.exp(-0.25))/2
    exact = -np.sum(xlogy(probabilities, probabilities))
    assert displaced[4] <= displaced[1] <= exact <= displaced[2] <= displaced[5]
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    counts = (1, 3)
    grid = []
    print("columns: Renyi-2, vN lower/upper, Gaussian proxy, retained Renyi-2, "
          "old vN lower/upper", flush=True)
    for a in spacings:
        values = response(a, 8, counts, compare_identifications=True)
        np.testing.assert_allclose(values[:, 0, 4], values[:, 1, 4], atol=1e-8)
        assert np.all(values[..., 2]-values[..., 1] <= values[..., 6]-values[..., 5]+1e-10)
        grid.append(values)
        print(f"a={a:g} rows by mode count and [rod, arclength]\n{values}", flush=True)
    grid = np.asarray(grid)
    for degree, start in ((1, 1), (2, 0)):
        fitted = np.polynomial.polynomial.polyfit(
            spacings[start:], grid[start:, :, :, 0].reshape(len(spacings)-start, -1), degree,
        )[0].reshape(2, 2)
        print(f"degree={degree} Renyi-2 intercepts\n{fitted}", flush=True)
    for label, a, length, index, options in (
        ("box", 1/64, 12, 2, {}),
        ("slice integration", 1/64, 8, 2, {"steps": 8}),
        ("canonical map integration", 1/64, 8, 2, {"map_steps": 4}),
        ("outcome cubature", 1/64, 8, 2, {"tensor": True}),
        ("amplitude", 1/32, 8, 1, {"amplitude": 0.0025}),
        ("uncoupled", 1/16, 8, 0, {"coupling": 0}),
    ):
        values = response(a, length, counts, compare_identifications=True, **options)
        if label == "uncoupled":
            assert np.max(abs(values[..., 0])) < 1e-8
            print("uncoupled Renyi-2 gaps", values[..., 0], flush=True)
        else:
            print(f"{label} Renyi-2 changes\n{values[..., 0]-grid[index, ..., 0]}", flush=True)


def check_joint_bounds():
    np.set_printoptions(precision=10)
    # With zero correlation, rectangle probabilities factor exactly.
    edges = ndtri(np.arange(25)/24)
    nodes, weights = np.polynomial.legendre.leggauss(32)
    independent = bivariate_bins(np.zeros(2), np.eye(2), edges, (nodes+1)/2, weights/2)
    np.testing.assert_allclose(independent, np.full((24, 24), 1/24**2), atol=1e-14)
    correlation = 0.7
    bins = bivariate_bins(np.zeros(2), np.array([[1, correlation], [correlation, 1]]),
                          np.array([-np.inf, 0, np.inf]), (nodes+1)/2, weights/2)
    quadrant = 0.25+np.arcsin(correlation)/(2*np.pi)
    np.testing.assert_allclose(bins, [[quadrant, 0.5-quadrant],
                                      [0.5-quadrant, quadrant]], atol=1e-6)
    test = np.array([-0.2, 0.3j])
    np.testing.assert_allclose(coherent_kernel(np.eye(2)/2, np.zeros(2), test),
                              np.exp(-0.5*np.add.outer(abs(test)**2, abs(test)**2)),
                              atol=1e-13)
    mixture = mixture_entropies(np.array([0.5, 0.5]), np.stack((np.eye(4)/2,)*2),
                                np.array([[0., 0., 0., 0.], [1., 0., 0., 0.]]),
                                tighten=True, joint_order=64)
    spectrum = (1+np.array([-1, 1])*np.exp(-0.25))/2
    exact = -np.sum(xlogy(spectrum, spectrum))
    assert mixture[1] <= exact <= mixture[2]
    assert mixture[2]-mixture[1] < 1e-6
    for a in (1/32, 1/64, 1/128):
        result = response(a, 8, (1, 3), compare_identifications=True, joint_order=64)
        print(f"a={a:g} [Renyi-2, tightened vN bracket, Gaussian proxy, retained Renyi-2, "
              f"old vN bracket]\n{result}", flush=True)
    result = response(1/32, 8, (1, 3), compare_identifications=True, joint_order=32)
    print(f"order=32 vN brackets\n{result[..., 1:3]}", flush=True)


def check_fock_filter():
    # Two-mode squeezed vacuum has amplitudes only on |n,n>.
    squeeze = 0.35
    diagonal, cross = np.cosh(2*squeeze)/2, np.sinh(2*squeeze)/2
    correlation = np.array([[0, 1], [1, 0]])*cross
    covariance = np.eye(4)*diagonal+block_diag(correlation, -correlation)
    squeezed = fock_filter(covariance[None], np.zeros((1, 4)), 2)[0]
    state = np.zeros(6)
    state[[0, 4]] = [1/np.cosh(squeeze), np.tanh(squeeze)/np.cosh(squeeze)]
    np.testing.assert_allclose(squeezed, block_diag(np.outer(state, state), 1-state @ state),
                               atol=1e-13)

    weights = np.array([0.4, 0.6])
    means = np.array([[0, 0, 0, 0], [0.3, -0.7, 0.8, 0.4]])
    vacua = np.stack([np.eye(4)/2]*2)
    centered = means-weights @ means
    total = vacua[0]+(centered.T*weights) @ centered
    amplitudes = (means[1, :2]+1j*means[1, 2:])/np.sqrt(2)
    coherent = np.exp(-(abs(amplitudes)**2).sum()/2)*np.r_[
        1, amplitudes, amplitudes[0]**2/np.sqrt(2), amplitudes.prod(),
        amplitudes[1]**2/np.sqrt(2),
    ]
    displaced = fock_filter(vacua, means, 2)[1]
    np.testing.assert_allclose(displaced, block_diag(np.outer(coherent, coherent.conj()),
                                                   1-np.vdot(coherent, coherent)), atol=1e-13)
    overlap_squared = np.exp(-abs(amplitudes @ amplitudes.conj()))
    spectrum = (1+np.array([-1, 1])*np.sqrt(1-4*weights.prod()*(1-overlap_squared)))/2
    entropy = -np.sum(xlogy(spectrum, spectrum))
    reference_entropy = general_entropy(total, 0, 2)
    previous = np.zeros(2)
    for cutoff in (2, 4, 8, 10):
        information, relative = multimode_information(weights, vacua, centered, total,
                                                        np.eye(4), cutoff)
        assert information <= entropy+1e-12 <= reference_entropy-relative+2e-12
        assert np.all(np.array([information, relative]) >= previous-1e-12)
        previous = np.array([information, relative])
    assert reference_entropy-relative-information < 1e-8


def check_multimode_bounds():
    np.set_printoptions(precision=10)
    check_fock_filter()
    grids = {
        1/32: ((1, 8), (2, 8), (3, 6), (3, 8), (3, 10), (4, 6)),
        1/64: ((3, 6), (3, 8)),
        1/128: ((3, 6), (3, 8), (4, 6)),
    }
    for a, filters in grids.items():
        preparations = list(response_ensembles(a, 8, (1, 3)))
        results = {}
        for modes, cutoff in filters:
            result = ensemble_response(preparations, a, compare_identifications=True,
                                       fock=(modes, cutoff))
            for (earlier_modes, earlier_cutoff), previous in results.items():
                np.testing.assert_allclose(result[..., 0], previous[..., 0], atol=1e-11)
                if modes >= earlier_modes and cutoff >= earlier_cutoff:
                    assert np.all(result[..., 1] >= previous[..., 1]-1e-10)
                    assert np.all(result[..., 2] <= previous[..., 2]+1e-10)
            results[modes, cutoff] = result
            print(f"a={a:g}, modes={modes}, cutoff={cutoff} [Renyi-2, vN lower, upper]"
                  f"\n{result[..., :3]}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-identifications", action="store_true")
    parser.add_argument("--joint-bounds", action="store_true")
    parser.add_argument("--multimode-bounds", action="store_true")
    args = parser.parse_args()
    if args.multimode_bounds:
        check_multimode_bounds()
    elif args.joint_bounds:
        check_joint_bounds()
    elif args.compare_identifications:
        check_identifications()
    else:
        check()
