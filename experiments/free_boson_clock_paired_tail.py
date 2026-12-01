"""Pair source endpoints before bounding the entropy outside a common projection."""

import argparse

import numpy as np
from scipy.special import xlogy

from free_boson_clock_ensemble import regional_components, response_ensembles
from free_boson_clock_entropy_response import gaussian_pair_distance
from free_boson_clock_joint_loss import (
    binary_entropy, interval_energy_basis, omitted_partition, projected_mixture, projection_basis,
    projection_error,
)
from free_boson_clock_slice import general_entropy


def mixing_entropy(first, second):
    total = first+second
    return xlogy(total, total)-xlogy(first, first)-xlogy(second, second)


def gibbs_entropy(mass, energy, beta, log_partition):
    if mass == 0:
        return 0.
    return max(np.min(beta*energy+mass*log_partition), 0.)


def paired_complement_entropy(masses, energies, distance, beta, log_partition):
    """Bound the difference of homogeneous entropies of two positive operators."""
    # Sort both spectra and compare their classical positive and negative
    # differences. Passivity bounds each difference spectrum's energy.
    change = masses[1]-masses[0]
    distance = np.clip(distance, abs(change), masses.sum())
    removed, added = (distance-change)/2, (distance+change)/2
    lower = -gibbs_entropy(removed, energies[0], beta, log_partition)
    lower -= mixing_entropy(masses[1], removed)
    upper = gibbs_entropy(added, energies[1], beta, log_partition)
    upper += mixing_entropy(masses[0], added)
    independent = np.array([gibbs_entropy(p, e, beta, log_partition) for p, e in zip(masses, energies)])
    return np.array([max(lower, -independent[0]), min(upper, independent[1])]), independent


def paired_pinching_loss(losses, distance):
    """Bound C(rho_minus)-C(rho_plus) with the binary flag conditional entropy."""
    radius = 2*distance*np.log(2)+mixing_entropy(1., distance)
    return np.array([-min(losses[1], radius), min(losses[0], radius)])


def component_pinching_cap(masses, energies, projected_entropy, full_entropy, beta, log_partition):
    """Use exact Gaussian entropy to tighten the component's pinching cap."""
    tail_entropy = [gibbs_entropy(p, e, beta, log_partition) for p, e in zip(masses, energies)]
    upper = np.maximum(projected_entropy-full_entropy+tail_entropy+1e-9, 0.)
    return np.minimum(binary_entropy(np.minimum(masses, 0.5)), upper)


def pair_distances(weights, covariances, means, component_tails, diagonals):
    """Bound the full trace distance and the complementary trace norm."""
    distances = np.zeros(len(weights))
    for index, (pair, displacement) in enumerate(zip(covariances.swapaxes(0, 1), means.swapaxes(0, 1))):
        if not (np.array_equal(pair[0], pair[1]) and np.array_equal(displacement[0], displacement[1])):
            distances[index] = min(gaussian_pair_distance(pair, displacement), 1.)
    fidelity = np.sqrt((1-distances)*(1+distances))
    vector_distance_squared = distances**2*2/(1+fidelity)
    # Subtract a lower bound on ||C(psi_plus-psi_minus)||^2 obtained from the
    # trace distance of the measured diagonal of the two candidate states.
    inside_mass = diagonals.sum(axis=(0, 2))+4e-12
    diagonal_distance = np.maximum(abs(diagonals[1]-diagonals[0]).sum(axis=1)-4e-12, 0.)
    inside_overlap = np.sqrt(np.maximum(inside_mass**2-diagonal_distance**2, 0.))
    inside_distance_squared = diagonal_distance**2/(inside_mass+inside_overlap)
    vector_distances = np.sqrt(np.maximum(vector_distance_squared-inside_distance_squared, 0.))
    maximum = np.sqrt(component_tails).sum(axis=0)*vector_distances
    return weights @ distances, weights @ np.minimum(maximum, component_tails.sum(axis=0))


def matrix_entropy(matrix):
    values = np.linalg.eigvalsh(matrix)
    assert values.min() > -1e-9
    values = np.maximum(values, 0.)
    return -np.sum(xlogy(values, values))


def resolved_correction(matrix, kept, complement, outside):
    """Resolve the complement entropy and pinching within the computed basis."""
    retained = kept.conj().T @ matrix @ kept
    omitted = complement.conj().T @ matrix @ complement
    outer_entropy = -xlogy(outside, outside)
    inside_entropy = matrix_entropy(matrix)
    retained_entropy = matrix_entropy(retained)
    omitted_entropy = matrix_entropy(omitted) if len(omitted) else 0.
    tail_mass = omitted.trace().real+outside
    projected = retained_entropy-xlogy(tail_mass, tail_mass)
    candidate = inside_entropy+outer_entropy
    conditional = omitted_entropy+outer_entropy+xlogy(tail_mass, tail_mass)
    pinching = retained_entropy+omitted_entropy-inside_entropy
    np.testing.assert_allclose(projected+conditional-pinching, candidate, atol=2e-11, rtol=0)
    return np.array([projected, conditional, -pinching, candidate])


def response(preparations, spacing, retained_rank, candidate_rank, amplitude, component_pinching=False):
    signs = (-1, 1)
    resolved = np.zeros(4)
    pointwise, paired = np.zeros((2, 2)), np.zeros((2, 2))
    legacy = np.zeros(2)
    max_tail = 0.
    max_relative_distance = 0.
    tighter = np.zeros(2, dtype=int)
    raw_pinching_width = 0.
    beta = 2.**np.linspace(-12, 3, 61)
    for interval_sign, endpoints in zip(signs, zip(*(regional_components(e, spacing) for e in preparations))):
        weights = endpoints[0][0]
        np.testing.assert_array_equal(weights, endpoints[1][0])
        covariance, means = (np.stack(parts) for parts in zip(*(item[1:] for item in endpoints)))
        covariance, means, frequencies, basis, energies, component_energy = interval_energy_basis(
            weights, covariance, means, candidate_rank,
        )
        projection = projection_basis(basis)
        states = np.empty((2, 2, candidate_rank, candidate_rank), dtype=complex)
        component_tails = np.empty((2, 2, len(weights)))
        diagonals_by_state = np.empty((2, 2, len(weights), candidate_rank))
        shifted_energies = np.empty((2, 2))
        pinching_caps = np.empty((2, 2))
        # Every uncomputed state has energy at least the largest retained energy.
        energy_floor = energies[-1]
        log_partition = np.array([omitted_partition(t*frequencies, t*energies)+t*energy_floor for t in beta])
        log_partition = np.maximum(log_partition, 0.)
        for index in np.ndindex((2, 2)):
            entropy = np.empty(len(weights)) if component_pinching else None
            matrix, diagonals, _ = projected_mixture(weights, covariance[index], means[index], projection,
                                                      entropy_output=entropy)
            states[index] = matrix
            diagonals_by_state[index] = diagonals
            raw_tail = 1-diagonals.sum(axis=1)
            assert raw_tail.min() > -2e-12
            component_tails[index] = np.maximum(raw_tail, 0.)
            np.testing.assert_allclose(weights @ component_tails[index], 1-matrix.trace().real,
                                       atol=2e-11, rtol=0)
            # Subtract the energy floor before taking the difference, which
            # preserves the small complementary excitation energy.
            shifted = component_energy[index]-energy_floor-diagonals @ (energies-energy_floor)
            assert shifted.min() > -2e-10
            shifted_energies[index] = weights @ np.maximum(shifted, 0.)+2e-12
            tails = component_tails[index]+2e-12
            pinching_caps[index] = weights @ binary_entropy(np.minimum(tails, 0.5))
            if component_pinching:
                modes = len(covariance[index][0])//2
                full_entropy = np.array([general_entropy(component, 0, modes) for component in covariance[index]])
                pinching_caps[index] = weights @ component_pinching_cap(
                    tails, np.maximum(shifted, 0.)+2e-12, entropy, full_entropy, beta, log_partition,
                )
        _, frame = np.linalg.eigh(states.mean(axis=(0, 1)))
        kept, complement = frame[:, -retained_rank:], frame[:, :-retained_rank]
        for branch, clock_sign in enumerate(signs):
            sign = interval_sign*clock_sign
            tails = component_tails[:, branch]
            masses = tails @ weights
            max_tail = max(max_tail, masses.max())
            corrections = [resolved_correction(matrix, kept, complement, mass)
                           for matrix, mass in zip(states[:, branch], masses)]
            resolved += sign*(corrections[1]-corrections[0])
            distance, tail_distance = pair_distances(weights, covariance[:, branch], means[:, branch],
                                                     tails+2e-12, diagonals_by_state[:, branch])
            max_relative_distance = max(max_relative_distance, min(tail_distance/max(masses.sum(), 1e-30), 1.))
            # Pad each mass and the distance outward to cover trace subtraction.
            entropy, independent = paired_complement_entropy(
                masses+2e-12, shifted_energies[:, branch], tail_distance+4e-12, beta, log_partition,
            )
            raw_pinching_width += np.sum(binary_entropy(np.minimum(tails+2e-12, 0.5)) @ weights)
            h = pinching_caps[:, branch]
            coherence = paired_pinching_loss(h, distance)
            baseline = np.array([[-independent[0], independent[1]], [-h[1], h[0]]])
            coupled = np.stack((entropy, coherence))
            tighter += np.diff(coupled, axis=1).ravel()+1e-12 < np.diff(baseline, axis=1).ravel()
            pointwise += sign*(baseline if sign > 0 else baseline[:, ::-1])
            paired += sign*(coupled if sign > 0 else coupled[:, ::-1])
            unit_errors, _ = zip(*(projection_error(
                weights, diagonals_by_state[endpoint, branch], weights @ component_energy[endpoint, branch],
                energies, omitted_partition(frequencies, energies),
            ) for endpoint in range(2)))
            bounds = unit_errors[1]-unit_errors[0][::-1]
            legacy += sign*(bounds if sign > 0 else bounds[::-1])
    scale = 2*amplitude
    np.testing.assert_allclose(resolved[:3].sum(), resolved[-1], atol=1e-10, rtol=0)
    return {
        "retained_response": resolved[0]/scale,
        "resolved_complement_response": resolved[1]/scale,
        "resolved_neg_pinching_response": resolved[2]/scale,
        "candidate_response": resolved[3]/scale,
        "unit_temperature_bounds": ((resolved[3]+legacy)/scale).tolist(),
        "pointwise_bounds": ((resolved[3]+pointwise.sum(axis=0))/scale).tolist(),
        "paired_bounds": ((resolved[3]+paired.sum(axis=0))/scale).tolist(),
        "pointwise_width_parts": (np.diff(pointwise, axis=1).ravel()/scale).tolist(),
        "paired_width_parts": (np.diff(paired, axis=1).ravel()/scale).tolist(),
        "tightened_pairs": tighter.tolist(),
        "max_outside_probability": max_tail,
        "max_relative_tail_distance": max_relative_distance,
        "raw_pinching_width": raw_pinching_width/scale,
    }


def check():
    beta = np.array([0.25, 0.5, 1., 2.])
    hamiltonian = np.array([0., 1., 2.])
    partition = np.log(np.exp(-beta[:, None]*hamiltonian).sum(axis=1))
    masses = np.array([0.12, 0.12])
    energies = np.array([0.09, 0.09])
    bounds, _ = paired_complement_entropy(masses, energies, 0., beta, partition)
    np.testing.assert_array_equal(bounds, np.zeros(2))
    np.testing.assert_array_equal(paired_pinching_loss(np.array([0.1, 0.1]), 0.), np.zeros(2))

    # Exact cancellation with a shared tail and a changed head. The same
    # block-diagonal unitary relates both states and preserves pinching loss.
    matrix = np.array([[0.51, 0.05, 0.03, 0.], [0.05, 0.37, 0., -0.02],
                       [0.03, 0., 0.07, 0.], [0., -0.02, 0., 0.05]])
    rotate = np.eye(4)
    rotate[:2, :2] = [[0.8, -0.6], [0.6, 0.8]]
    other = rotate @ matrix @ rotate.T
    frame = np.eye(4)
    first = resolved_correction(matrix, frame[:, :2], frame[:, 2:], 0.)
    last = resolved_correction(other, frame[:, :2], frame[:, 2:], 0.)
    np.testing.assert_allclose(first[1:3], last[1:3], atol=2e-14, rtol=0)

    mass = np.exp(-hamiltonian)
    mass /= mass.sum()
    full_entropy = -np.sum(xlogy(mass, mass))
    projected = np.array([mass[0], mass[1:].sum()])
    projected_entropy = -np.sum(xlogy(projected, projected))
    shifted_tail = hamiltonian[1:]-1
    tail_partition = np.log(np.exp(-beta[:, None]*shifted_tail).sum(axis=1))
    cap = component_pinching_cap(projected[1:], np.array([mass[1:] @ shifted_tail]),
                                  np.array([projected_entropy]), np.array([full_entropy]), beta, tail_partition)
    assert cap[0] < 2e-9

    means = np.array([[[0.2, 0.]], [[0.26, 0.]]])
    diagonals = np.exp(-means[..., :1]**2/2)
    tails = (1-diagonals).reshape(2, 1)
    _, bound = pair_distances(np.ones(1), np.broadcast_to(np.eye(2)/2, (2, 1, 2, 2)), means,
                              tails, diagonals)
    overlap = np.exp(-(0.26-0.2)**2/4)-np.exp(-(0.2**2+0.26**2)/4)
    exact = np.sqrt(tails.sum()**2-4*overlap**2)
    assert bound >= exact-1e-13

    rng = np.random.default_rng(4321)
    for _ in range(24):
        left = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))
        right = left+0.01*rng.normal(size=(3, 3))
        pair = np.stack([m @ m.conj().T for m in (left, right)])
        pair *= 0.12/pair[0].trace().real
        masses = pair.trace(axis1=-2, axis2=-1).real
        energies = pair.diagonal(axis1=-2, axis2=-1).real @ hamiltonian
        distance = abs(np.linalg.eigvalsh(pair[1]-pair[0])).sum()
        bounds, _ = paired_complement_entropy(masses, energies, distance, beta, partition)
        exact = np.diff([matrix_entropy(m)+xlogy(p, p) for m, p in zip(pair, masses)])[0]
        assert bounds[0] <= exact <= bounds[1]

    # A single Gaussian per branch gives an independent exact full response
    # and exercises the physical sign ordering through both moving intervals.
    preparations, exact_gaps = [], []
    traced = np.diag([0.7, 0.8, 0.75]*2)
    for amplitude in (-0.005, 0.005):
        variances = np.array([0.69, 0.77, 0.72])+amplitude*np.array([0.6, 0., -0.2])
        conditioned = np.diag(np.tile(variances, 2))
        preparations.append((np.ones(1), [(traced, conditioned, np.zeros(6), np.zeros(4))], (1, 2)))
        exact_gaps.append(sum(sign*(general_entropy(conditioned, start, 2)-general_entropy(traced, start, 2))
                              for sign, start in ((-1, 0), (1, 1))))
    exact = (exact_gaps[1]-exact_gaps[0])/0.01
    calculated = response(preparations, None, 8, 16, 0.005, component_pinching=True)
    lower, upper = calculated["paired_bounds"]
    assert lower <= exact <= upper


if __name__ == "__main__":
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacing", type=int, choices=(16, 32, 64, 128), default=32)
    parser.add_argument("--retained-rank", type=int, default=512)
    parser.add_argument("--candidate-rank", type=int, default=768)
    parser.add_argument("--amplitude", type=float, default=0.005)
    parser.add_argument("--component-pinching", action="store_true",
                        help="Tighten the pinching cap with the analytic entropy of each Gaussian component.")
    args = parser.parse_args()
    if not 0 < args.retained_rank <= args.candidate_rank or not 0 < args.amplitude < np.inf:
        parser.error("Use positive ranks and source half-step, with the candidate at least as large as the retained rank.")
    check()
    a = 1/args.spacing
    print(f"Analytic controls passed. Sampling at a={a:g}, source half-step={args.amplitude:g}", flush=True)
    preparations = zip(*response_ensembles(a, 8, (1, 3), amplitude=args.amplitude))
    for count, ends in zip((1, 3), preparations):
        values = response(ends, a, args.retained_rank, args.candidate_rank, args.amplitude,
                          component_pinching=args.component_pinching)
        print(json.dumps(dict(spacing=a, auxiliaries=count, **values)), flush=True)
