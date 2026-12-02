"""Enclose the head log-gradient along the aligned purification path."""

import numpy as np
from scipy.linalg import eigh

from free_boson_clock_pinching_alignment import head_gram


def logarithm_constants(exponents):
    """Upper-bound (v/sinh(v))**2 * exp(2*delta*v) on the half line."""
    edges = np.linspace(0., 32., 16385)
    ratio = np.ones_like(edges)
    ratio[1:] = edges[1:]/np.sinh(edges[1:])
    # The ratio decreases and the exponential increases on every panel.
    # Beyond 32, bound 1-exp(-2*v) below by its endpoint value and use
    # monotonicity of v**2*exp(-2*(1-delta)*v) for the chosen exponents.
    caps = ratio[:-1]**2*np.exp(2*exponents[:, None]*edges[1:])
    return caps.max(axis=1)+2e-12


HEAD_EXPONENTS = np.arange(1, 8)/8
LOGARITHM_CONSTANTS = logarithm_constants(HEAD_EXPONENTS)


def ridge_offsets(regularizers, slopes, tail_norm):
    """Bound alpha*a/(a+gamma) minus the saved log-gradient weight."""
    onset = np.min(LOGARITHM_CONSTANTS**(1/HEAD_EXPONENTS))
    threshold = min(onset*tail_norm, 1.)
    edges = np.r_[0., np.geomspace(threshold, 1., 257)]
    ratio = tail_norm/np.maximum(edges[:-1], tail_norm)
    factors = LOGARITHM_CONSTANTS[:, None]*ratio**HEAD_EXPONENTS[:, None]
    lower_weight = np.maximum(1-factors.min(axis=0), 0.)
    upper_ridge = edges[1:]/(edges[1:]+regularizers[:, None])
    return np.max(slopes[:, None, None]*upper_ridge-lower_weight, axis=-1)


def interpolate_compression(matrix, fraction):
    """Compress a two-endpoint Gram matrix into the aligned head columns."""
    first, second = np.split(matrix, 2, axis=0)
    left, mixed = np.split(first, 2, axis=1)
    _, right = np.split(second, 2, axis=1)
    blend = 1-fraction
    return blend**2*left+fraction**2*right+blend*fraction*(mixed+mixed.conj().T)


def spectral_head_path(endpoint_states, cross, products, purities, distances, tail, gram_margin,
                       product_margins, purity_margins, support_rank=192, grids=(1, 4, 16)):
    """Return squared head-radius coefficients for enclosed midpoint partitions.

    The bounds are conditional on the supplied kernel, Gram and purity error
    allowances and the upper bounds on the two aligned vector distances.
    """
    norm_caps = np.full(len(purity_margins), tail)
    result = np.full((len(grids), len(product_margins)), tail)
    sampled_saving = np.zeros_like(norm_caps)
    if tail == 0.:
        return result, norm_caps, sampled_saving
    upper_purities = max(purities)+purity_margins
    resolved = upper_purities > 0.
    norm_caps[resolved] = np.minimum(tail, np.sqrt(upper_purities[resolved]))
    left, _, right = np.linalg.svd(cross, full_matrices=False)
    rotation = left @ right
    rank = len(cross)
    gram = head_gram(endpoint_states, cross, rank)
    # An arbitrary isometry gives a valid lower witness by operator monotonicity.
    midpoint = (endpoint_states[0]+rotation.conj().T @ endpoint_states[1] @ rotation
                +cross.conj().T @ rotation+rotation.conj().T @ cross)/4
    _, vectors = eigh((midpoint+midpoint.conj().T)/2, subset_by_index=(max(0, rank-support_rank), rank-1))
    zero = np.zeros_like(vectors)
    columns = np.block([[vectors, zero], [zero, rotation @ vectors]])
    gram = columns.conj().T @ gram @ columns
    products = tuple(columns.conj().T @ product @ columns for product in products)
    regularizers = np.unique(np.clip(tail*2.**np.linspace(-6., 14., 41), 1e-12, 1.))
    slopes = np.linspace(0.25, 2., 8)
    offsets = np.stack([ridge_offsets(regularizers, slopes, cap) for cap in norm_caps])
    head_distance, tail_distance = distances
    lipschitz = tail*head_distance/np.sqrt(regularizers)+2*np.sqrt(tail)*tail_distance

    for grid_index, parts in enumerate(grids):
        radii = []
        for position in range(parts):
            fraction = (position+0.5)/parts
            compressed = interpolate_compression(gram, fraction)
            eigenvalues, frame = np.linalg.eigh((compressed+compressed.conj().T)/2)
            inverse = 1/(np.maximum(eigenvalues+gram_margin, 0.)+regularizers[:, None])
            lower_product = ((1-fraction)*interpolate_compression(products[0], fraction)
                             +fraction*interpolate_compression(products[1], fraction))
            diagonals = np.einsum("ij,ij->j", frame.conj(), lower_product @ frame).real
            lower = (diagonals @ inverse.T-product_margins[:, None]*np.linalg.norm(inverse, axis=1)
                     -fraction*(1-fraction)*tail_distance**2)
            lower = np.clip(lower, 0., tail)
            pointwise = slopes[None, :, None]*lower[:, None, :]-tail*offsets
            sampled_saving = np.maximum(sampled_saving, pointwise.max(axis=(1, 2)))
            # The mean distance to a midpoint is one quarter of its panel width.
            average = pointwise-slopes[None, :, None]*lipschitz/(4*parts)
            saved = np.clip(average.max(axis=(1, 2)), 0., tail)
            radii.append(np.sqrt(tail-saved))
        result[grid_index] = np.mean(radii, axis=0)**2
    return np.minimum.accumulate(result, axis=0), norm_caps, sampled_saving


def check_spectral_path():
    """Check continuous enclosure against explicit noncommuting purifications."""
    random = np.random.default_rng(218)
    heads = random.normal(size=(2, 6, 2))+1j*random.normal(size=(2, 6, 2))
    heads[1] = heads[0]+0.007*heads[1]
    change_of_basis, _ = np.linalg.qr(heads[1, :2])
    heads[1] = heads[1] @ change_of_basis
    tails = random.normal(size=(2, 6, 2))+1j*random.normal(size=(2, 6, 2))
    tails[1] = tails[0]+0.025*tails[1]
    mass = 2e-6
    heads *= np.sqrt(1-mass)/np.linalg.norm(heads, axis=(1, 2), keepdims=True)
    tails *= np.sqrt(mass)/np.linalg.norm(tails, axis=(1, 2), keepdims=True)
    cross = heads[1].conj().T @ heads[0]
    left, _, right = np.linalg.svd(cross)
    aligned = heads.copy()
    aligned[1] = heads[1] @ (left @ right)
    states = heads.conj().swapaxes(1, 2) @ heads
    columns = np.concatenate(tuple(heads), axis=1)
    tail_states = tails.conj().swapaxes(1, 2) @ tails
    residual = columns.conj().T @ tails
    products = residual @ residual.conj().swapaxes(1, 2)
    purities = np.linalg.norm(tail_states, axis=(1, 2))**2
    distances = np.array([np.linalg.norm(aligned[1]-aligned[0]), np.linalg.norm(tails[1]-tails[0])])
    bounds, caps, _ = spectral_head_path(states, cross, products, purities, distances, mass, 2e-14,
                                         np.array([2e-15, 2e-13]), np.array([2e-15, 2e-13]))
    assert np.all(np.diff(bounds, axis=0) <= 0.) and np.all(np.diff(bounds, axis=1) >= 0.)
    assert bounds[-1, 0] < 0.9*mass
    ratios = np.geomspace(1e-20, 1e20, 20001)
    ratios = ratios[abs(ratios-1.) > 1e-6]
    scalar = ratios**(1-HEAD_EXPONENTS[:, None])*(np.log(ratios)/(ratios-1))**2
    assert np.all(scalar <= LOGARITHM_CONSTANTS[:, None])
    exact = []
    for fraction in (np.arange(256)+0.5)/256:
        head = (1-fraction)*aligned[0]+fraction*aligned[1]
        tail = (1-fraction)*tails[0]+fraction*tails[1]
        a, u = np.linalg.eigh(head @ head.conj().T)
        m, v = np.linalg.eigh(head @ head.conj().T+tail @ tail.conj().T)
        log_a = (u[:, -2:]*np.log(a[-2:])) @ u[:, -2:].conj().T
        log_m = (v[:, -4:]*np.log(m[-4:])) @ v[:, -4:].conj().T
        exact.append(np.linalg.norm((log_m-log_a) @ head))
        assert np.linalg.norm(tail, ord=2)**2 <= caps[0]+2e-14
        weights = np.linalg.norm(u[:, -2:].conj().T @ tail, axis=1)**2
        fractions = (caps[0]/a[-2:])**HEAD_EXPONENTS[:, None]
        coefficients = np.minimum(1., (LOGARITHM_CONSTANTS[:, None]*fractions).min(axis=0))
        assert exact[-1]**2 <= coefficients @ weights+2e-14
    assert np.mean(exact)**2 <= bounds[-1, 0]
