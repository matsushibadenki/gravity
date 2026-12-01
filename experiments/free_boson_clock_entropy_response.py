"""Evaluate the signed erased-record entropy response in a common Fock space."""

import argparse

import numpy as np
from scipy.linalg import schur
from scipy.special import xlogy

from free_boson_clock_ensemble import (
    check_fock_filter, effective_modes, fock_filter, fock_recurrence, regional_components,
    response_ensembles,
)
from free_boson_clock_slice import general_entropy


def thermal_coordinates(covariance):
    """Put the common Gaussian reference in canonical thermal coordinates."""
    modes = len(covariance)//2
    eigenvalues, vectors = np.linalg.eigh(covariance)
    root = (vectors*np.sqrt(eigenvalues)) @ vectors.T
    inverse = (vectors/np.sqrt(eigenvalues)) @ vectors.T
    skew = root[:, :modes] @ root[:, modes:].T
    blocks, frame = schur(skew-skew.T, output="real")
    even = np.arange(0, 2*modes, 2)
    frequencies = blocks[even, even+1]
    frame[:, even+1] *= np.sign(frequencies)
    ordering = np.r_[even, even+1]
    diagonal = np.tile(abs(frequencies), 2)
    transform = np.sqrt(diagonal)[:, None]*(frame[:, ordering].T @ inverse)
    bracket = transform[:, :modes] @ transform[:, modes:].T
    np.testing.assert_allclose(bracket-bracket.T, np.kron([[0, 1], [-1, 0]], np.eye(modes)),
                               atol=1e-11)
    np.testing.assert_allclose(transform @ covariance @ transform.T, np.diag(diagonal), atol=1e-11)
    return transform


def signed_entropy(negative, positive, floor=1e-14):
    """Return the common-midpoint log term and the exact signed remainder."""
    midpoint = (negative+positive)/2
    values, basis = np.linalg.eigh(midpoint)
    assert min(values) > -1e-10
    endpoints = np.stack((negative, positive))
    diagonals = np.einsum("ij,kij->kj", basis.conj(), endpoints @ basis).real
    logarithm = np.log(np.maximum(values, floor))
    linear = -(diagonals[1]-diagonals[0]) @ logarithm
    spectra = np.linalg.eigvalsh(endpoints)
    assert np.min(spectra) > -1e-10
    spectra = np.maximum(spectra, 0)
    entropies = -np.sum(xlogy(spectra, spectra), axis=1)
    # Relative entropies to the common midpoint yield the nonlinear term.
    divergences = -entropies-diagonals @ logarithm
    remainder = divergences[0]-divergences[1]
    np.testing.assert_allclose(linear+remainder, entropies[1]-entropies[0], atol=5e-12, rtol=0)
    # On the exact midpoint support |<j|Delta rho|j>| <= 2 lambda_j.
    log_error = 2*floor/np.e*np.count_nonzero(values < floor)
    return linear, remainder, log_error


def occupation_tail(state, mean_occupation, occupations, modes):
    """Bound S(rho)-S(flagged rho) with a binary pinching and a Gibbs bound."""
    probabilities = state.diagonal().real
    tail = max(probabilities[-1], 0.)
    energy = max(mean_occupation-probabilities[:-1] @ occupations, 0.)
    # Treat cancellation at machine precision conservatively in the tail bounds.
    tolerance = 64*np.finfo(float).eps
    assert probabilities[-1] >= -tolerance
    assert mean_occupation-probabilities[:-1] @ occupations >= -tolerance*max(mean_occupation, 1.)
    tail = min(tail+tolerance, 1.)
    energy += tolerance*max(mean_occupation, 1.)
    binary_probability = min(tail, 0.5)
    binary_entropy = -xlogy(binary_probability, binary_probability)
    binary_entropy -= xlogy(1-binary_probability, 1-binary_probability)
    occupation = energy/(modes*tail)
    gibbs = np.log1p(occupation)+occupation*np.log1p(1/occupation)
    return np.array([-binary_entropy, modes*tail*gibbs]), tail


def entropy_with_mode_loss(weights, covariances, reduced, total, reduced_total):
    """Gaussian conditional entropy and the conditional non-Gaussianity bound."""
    full_modes, kept_modes = len(total)//2, len(reduced_total)//2
    gaussian = general_entropy(total, 0, full_modes)
    if kept_modes == full_modes:
        return gaussian, 0., 0.
    gaussian_conditional = gaussian-general_entropy(reduced_total, 0, kept_modes)
    component_conditional = np.array([
        general_entropy(covariance, 0, full_modes)-general_entropy(projected, 0, kept_modes)
        for covariance, projected in zip(covariances, reduced)
    ])
    loss = gaussian_conditional-weights @ component_conditional
    assert loss > -1e-9
    return gaussian, gaussian_conditional, max(loss, 0.)


def gaussian_purification(covariance):
    """Purify with a fixed auxiliary mirror of the canonical coordinates."""
    modes = len(covariance)//2
    values, basis = np.linalg.eigh(covariance)
    root = (basis*np.sqrt(values)) @ basis.T
    skew = root[:, :modes] @ root[:, modes:].T
    frequencies, frame = np.linalg.eigh(1j*(skew-skew.T))
    assert np.min(abs(frequencies)) > 0.5-1e-9
    thermal = np.sqrt(np.maximum(1-(0.5/frequencies)**2, 0.))
    kernel = ((frame*thermal) @ frame.conj().T).real
    mirror = np.repeat([1., -1.], modes)
    cross = (root @ kernel @ root)*mirror
    return np.block([[covariance, cross], [cross.T, covariance*np.outer(mirror, mirror)]])


def gaussian_pair_distance(covariances, means):
    """Upper bound on trace distance from a specified pair of purifications."""
    full = gaussian_purification(covariances[0])+gaussian_purification(covariances[1])
    root = np.linalg.cholesky(full)
    displacement = means[1]-means[0]
    # The auxiliary displacement is minimized in the Gaussian overlap.
    cost = displacement @ np.linalg.solve(covariances[0]+covariances[1], displacement)
    log_overlap = -np.log(root.diagonal()).sum()-cost/2
    assert log_overlap < 1e-8
    return np.sqrt(-np.expm1(min(log_overlap, 0.)-1e-11))


def omitted_response_interval(weights, covariances, means, reduced, reduced_means, losses):
    """Intersect pointwise loss bounds with signed conditional-entropy continuity."""
    if reduced.shape[-1] == covariances.shape[-1]:
        return np.zeros(2)
    distances = []
    for data, displacements in ((covariances, means), (reduced, reduced_means)):
        distances.append(weights @ np.array([
            gaussian_pair_distance(pair, displacement)
            for pair, displacement in zip(data.swapaxes(0, 1), displacements.swapaxes(0, 1))
        ]))
    # Trace distance contracts under restriction to the retained modes.
    full, kept = distances
    distances = np.array([full, min(kept, full)])
    continuity = distances*np.log(len(weights))+np.log1p(distances)
    continuity += distances*np.log1p(1/distances)
    radius = continuity.sum()
    offset = losses[0]-losses[1]
    return np.array([max(-losses[1], offset-radius), min(losses[0], offset+radius)])


def fock_mixture(weights, covariances, means, cutoff):
    # Limit the temporary Gaussian matrices independently of the outcome count.
    mixed = 0.
    for start in range(0, len(weights), 4):
        batch = slice(start, start+4)
        states = fock_filter(covariances[batch], means[batch], cutoff)
        mixed = mixed+np.einsum("i,ijk->jk", weights[batch], states)
    return mixed


def interval_response(preparations, spacing, amplitude, modes, cutoff, continuity=False):
    """Use a common transform and midpoint for both amplitudes on each interval."""
    regions = zip(*(regional_components(ensemble, spacing) for ensemble in preparations))
    signs = np.array([-1, 1])
    projected, gaussian, conditional, linear, log_error, max_tail = 0., 0., 0., 0., 0., 0.
    occupation_error, mode_error = np.zeros(2), np.zeros(2)
    for interval_sign, endpoints in zip(signs, regions):
        weights = endpoints[0][0]
        np.testing.assert_array_equal(weights, endpoints[1][0])
        covariances, means = (np.stack(parts) for parts in zip(*(item[1:] for item in endpoints)))
        width = covariances.shape[-1]
        modes = min(modes, width//2)
        mean = np.einsum("i,...ij->...j", weights, means)
        centered = means-mean[..., None, :]
        totals = np.einsum("i,...ijk->...jk", weights, covariances)
        totals += np.einsum("i,...ij,...ik->...jk", weights, centered, centered)
        # Use the same subsystem and the same displacement origin for both branches and amplitudes.
        origin = mean.mean(axis=(0, 1))
        pooled = means-origin
        reference = np.einsum("i,abij,abik->jk", weights, pooled, pooled)/4
        reference += np.einsum("i,abijk->jk", weights, covariances)/4
        transform = effective_modes(np.tile(weights/4, 4), covariances.reshape(-1, width, width),
                                    pooled.reshape(-1, width), reference, modes)
        transform = thermal_coordinates(transform @ reference @ transform.T) @ transform
        kept_covariances = transform @ covariances @ transform.T
        kept_totals = transform @ totals @ transform.T
        kept_means = pooled @ transform.T
        mixtures = np.array([[fock_mixture(weights, kept_covariances[endpoint, branch],
                                            kept_means[endpoint, branch], cutoff)
                              for branch in range(2)] for endpoint in range(2)])
        energies = (np.trace(kept_covariances, axis1=-2, axis2=-1)+(kept_means**2).sum(axis=-1)-modes)/2
        energies = energies @ weights
        occupations, _ = fock_recurrence(modes, cutoff)
        for branch, branch_sign in enumerate(signs):
            sign = interval_sign*branch_sign
            value, remainder, regularization = signed_entropy(*mixtures[:, branch])
            linear += sign*value
            projected += sign*(value+remainder)
            log_error += regularization
            losses = []
            for endpoint, source_sign in enumerate(signs):
                index = endpoint, branch
                parity = sign*source_sign
                tail_interval, tail = occupation_tail(mixtures[index], energies[index], occupations, modes)
                max_tail = max(max_tail, tail)
                occupation_error += parity*(tail_interval if parity > 0 else tail_interval[::-1])
                baseline, offset, loss = entropy_with_mode_loss(
                    weights, covariances[index], kept_covariances[index], totals[index], kept_totals[index],
                )
                gaussian += parity*baseline
                conditional += parity*offset
                losses.append(loss)
            branch_error = np.array([-losses[1], losses[0]])
            if continuity:
                branch_error = omitted_response_interval(weights, covariances[:, branch], means[:, branch],
                                                          kept_covariances[:, branch], kept_means[:, branch],
                                                          losses)
            mode_error += sign*(branch_error if sign > 0 else branch_error[::-1])
    scale = 2*amplitude
    return np.r_[np.array([gaussian, linear, projected, projected+conditional])/scale,
                 occupation_error/scale, mode_error/scale, max_tail, log_error/scale]


def check_signed_entropy():
    negative = np.diag([0.3, 0.7, 0.])
    positive = np.diag([0.31, 0.69, 0.])
    exact = np.sum(xlogy(negative.diagonal(), negative.diagonal())
                   -xlogy(positive.diagonal(), positive.diagonal()))
    first, remainder, _ = signed_entropy(negative, positive)
    np.testing.assert_allclose(first+remainder, exact, atol=1e-14)
    rotated = np.array([[0.61, 0.2j, 0], [-0.2j, 0.39, 0], [0, 0, 0]])
    first, remainder, _ = signed_entropy(negative, rotated)
    reflected = signed_entropy(rotated, negative)
    np.testing.assert_allclose([first, remainder], -np.asarray(reflected[:2]), atol=1e-14)
    occupation = 0.42
    covariance = np.eye(2)[None]*(occupation+0.5)
    exact = (occupation+1)*np.log1p(occupation)-xlogy(occupation, occupation)
    for cutoff in (4, 10):
        state = fock_filter(covariance, np.zeros((1, 2)), cutoff)[0]
        occupations, _ = fock_recurrence(1, cutoff)
        bounds, tail = occupation_tail(state, occupation, occupations, 1)
        flagged = -np.sum(xlogy(state.diagonal().real, state.diagonal().real))
        np.testing.assert_allclose(tail, (occupation/(1+occupation))**(cutoff+1), atol=2e-14)
        assert flagged+bounds[0] < exact < flagged+bounds[1]

    # Pinching a coherent state saturates the lower occupation-entropy bound.
    coherent = fock_filter(np.eye(2)[None]/2, np.array([[1.2, 0.]]), 3)[0]
    occupations, _ = fock_recurrence(1, 3)
    bounds, _ = occupation_tail(coherent, 1.2**2/2, occupations, 1)
    spectrum = np.maximum(np.linalg.eigvalsh(coherent), 0.)
    np.testing.assert_allclose(-np.sum(xlogy(spectrum, spectrum))+bounds[0], 0., atol=5e-13)

    # One thermal retained mode and a binary displaced-vacuum omitted mode.
    weights = np.array([0.4, 0.6])
    full = np.diag([0.8, 0.5, 0.8, 0.5])
    total = full.copy()
    total[1, 1] += weights.prod()
    kept = full[np.ix_([0, 2], [0, 2])]
    _, gaussian_conditional, loss = entropy_with_mode_loss(
        weights, np.stack((full, full)), np.stack((kept, kept)), total, kept,
    )
    eigenvalues = (1+np.array([-1, 1])*np.sqrt(1-4*weights.prod()*(1-np.exp(-0.5))))/2
    exact_conditional = -np.sum(xlogy(eigenvalues, eigenvalues))
    assert gaussian_conditional-loss <= exact_conditional <= gaussian_conditional

    displaced_total = full.copy()
    displaced_total[1, 1] += weights.prod()*1.1**2
    _, shifted_conditional, shifted_loss = entropy_with_mode_loss(
        weights, np.stack((full, full)), np.stack((kept, kept)), displaced_total, kept,
    )
    displacements = np.zeros((2, 2, 4))
    displacements[:, 1, 1] = [1., 1.1]
    signed_bounds = omitted_response_interval(
        weights, np.broadcast_to(full, (2, 2, 4, 4)), displacements,
        np.broadcast_to(kept, (2, 2, 2, 2)), np.zeros((2, 2, 2)), [loss, shifted_loss],
    )
    eigenvalues = (1+np.array([-1, 1])*np.sqrt(1-4*weights.prod()*(1-np.exp(-1.1**2/2))))/2
    exact_shift = -np.sum(xlogy(eigenvalues, eigenvalues))-exact_conditional
    exact_shift -= shifted_conditional-gaussian_conditional
    assert signed_bounds[0] <= exact_shift <= signed_bounds[1]

    vacuum = np.eye(2)/2
    means = np.array([[0., 0.], [1., 0.]])
    same = gaussian_pair_distance(np.stack((vacuum, vacuum)), means)
    np.testing.assert_allclose(same, np.sqrt(1-np.exp(-0.5)), atol=2e-11)
    thermal = np.eye(2)*0.92
    identical = gaussian_pair_distance(np.stack((thermal, thermal)), np.zeros((2, 2)))
    np.testing.assert_allclose(identical**2, 1e-11, atol=2e-14)
    shear = np.block([[np.eye(2), np.array([[0., 0.4], [0.4, 0.]])],
                      [np.zeros((2, 2)), np.eye(2)]])
    correlated = shear @ np.diag([0.8, 0.6, 0.8, 0.6]) @ shear.T
    purified = gaussian_purification(correlated)
    bracket = np.kron(np.eye(2), np.kron([[0, 1], [-1, 0]], np.eye(2)))
    np.testing.assert_allclose(purified @ bracket @ purified, bracket/4, atol=1e-13)


def check(selected_spacing=None):
    np.set_printoptions(precision=9)
    check_fock_filter()
    check_signed_entropy()
    print("Columns: Gaussian proxy, projected midpoint, projected secant, Gaussian-completed secant, "
          "occupation error lower/upper, omitted mode error lower/upper, max tail, log floor error",
          flush=True)
    for spacing, amplitude, filters in (
        (1/32, 0.005, ((2, 10), (3, 8), (3, 10), (4, 6))),
        (1/32, 0.0025, ((3, 10),)),
        (1/64, 0.005, ((3, 10), (3, 14), (4, 6))),
        (1/128, 0.005, ((3, 10), (3, 14), (4, 6))),
    ):
        if selected_spacing is not None and selected_spacing != spacing:
            continue
        print(f"Sampling common preparations at a={spacing:g}, epsilon={amplitude:g}", flush=True)
        preparations = zip(*response_ensembles(spacing, 8, (1, 3), amplitude=amplitude))
        for count, ends in zip((1, 3), preparations):
            for modes, cutoff in filters:
                result = np.array([interval_response(ends, mapping, amplitude, modes, cutoff)
                                   for mapping in (None, spacing)])
                print(f"a={spacing:g}, epsilon={amplitude:g}, auxiliary={count}, "
                      f"matter={modes}, cutoff={cutoff} [rod, arclength]\n{result}", flush=True)
                retained = result[:, 2:3]+result[:, 4:6]
                full = result[:, 3:4]+result[:, 4:6]+result[:, 6:8]
                print(f"Retained entropy response intervals\n{retained}\n"
                      f"Full entropy response intervals\n{full}", flush=True)
            if spacing in (1/32, 1/64):
                result = interval_response(ends, spacing, amplitude, 3, 6, continuity=True)
                print(f"Signed conditional-entropy omission interval, a={spacing:g}, "
                      f"epsilon={amplitude:g}, auxiliary={count} {result[6:8]}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacing", choices=("1/32", "1/64", "1/128"),
                        help="Run one lattice spacing instead of all refinements.")
    args = parser.parse_args()
    check(None if args.spacing is None else 1/int(args.spacing.split("/")[1]))
