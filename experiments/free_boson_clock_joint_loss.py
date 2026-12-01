"""Bound the signed entropy response by projecting all interval modes jointly."""

import argparse
from heapq import heappop, heappush

import numpy as np
from scipy.special import xlogy

from free_boson_clock_ensemble import (
    gaussian_fock_projection, occupation_recurrence, regional_components, response_ensembles,
)
from free_boson_clock_entropy_response import signed_entropy, thermal_coordinates
from free_boson_clock_slice import general_entropy


def low_energy_basis(frequencies, rank):
    """Enumerate a nested downward-closed set for a positive quadratic energy."""
    assert np.all(np.asarray(frequencies) > 0)
    vacuum = (0,)*len(frequencies)
    queue = [(0., vacuum)]
    queued = {vacuum}
    occupations, energies = [], []
    for _ in range(rank):
        energy, number = heappop(queue)
        occupations.append(number)
        energies.append(energy)
        for mode, frequency in enumerate(frequencies):
            child = number[:mode]+(number[mode]+1,)+number[mode+1:]
            if child not in queued:
                queued.add(child)
                heappush(queue, (energy+frequency, child))
    return np.array(occupations), np.array(energies)


def binary_entropy(probability):
    return -xlogy(probability, probability)-xlogy(1-probability, 1-probability)


def omitted_partition(frequencies, energies):
    """Return the log partition function on the complement of the projection."""
    total = -np.log(-np.expm1(-frequencies)).sum()
    probability = -np.expm1(np.log(np.exp(-energies).sum())-total)
    # Protect the small residual of the two independently evaluated sums.
    return total+np.log(max(probability, 0.)+2e-12)


def component_spectral_tail(weights, covariance, means, rank):
    """Screen a sum of Gaussian spectral truncations before computing its Gram matrix."""
    distinct = {}
    for weight, matrix, mean in zip(weights, covariance, means):
        key = matrix.tobytes(), mean.tobytes()
        if key in distinct:
            distinct[key][0] += weight
        else:
            distinct[key] = [weight, matrix]
    queue, spectra = [], []
    for index, (weight, matrix) in enumerate(distinct.values()):
        modes = len(matrix)//2
        root = np.linalg.cholesky(matrix)
        skew = root[:modes].T @ root[modes:]
        occupation = np.linalg.eigvalsh(1j*(skew-skew.T))[modes:]-0.5
        assert min(occupation) > -1e-9
        # Slightly inflate very small thermal occupations for the mass screen.
        occupation = np.maximum(occupation, 1e-13)
        frequencies = np.log1p(1/occupation)
        vacuum = (0,)*modes
        spectra.append((frequencies, {vacuum}))
        heappush(queue, (np.log1p(occupation).sum()-np.log(weight), index, vacuum))
    selected = []
    for _ in range(rank):
        cost, index, number = heappop(queue)
        selected.append(np.exp(-cost))
        frequencies, queued = spectra[index]
        for mode, frequency in enumerate(frequencies):
            child = number[:mode]+(number[mode]+1,)+number[mode+1:]
            if child not in queued:
                queued.add(child)
                heappush(queue, (cost+frequency, index, child))
    return max(1-np.sum(selected), 0.)


def projection_error(weights, component_diagonals, total_energy, energies, log_partition):
    """Bound the entropy correction to a flagged projection on all modes."""
    masses = component_diagonals.sum(axis=1)
    raw_energy = total_energy-(weights @ component_diagonals) @ energies
    return tail_error(weights, masses, raw_energy, total_energy, log_partition)


def tail_error(weights, component_masses, raw_energy, total_energy, log_partition):
    raw_tail = 1-weights @ component_masses
    tolerance = 2e-12*max(1., total_energy)
    assert raw_tail >= -tolerance and raw_energy >= -tolerance
    tail = max(raw_tail, 0.)
    component_tails = np.clip(1-component_masses+tolerance, 0., 0.5)
    # Relative entropy of coherence for the pinching is convex in the state.
    lower = -weights @ binary_entropy(component_tails)
    # Apply the Gibbs inequality to the normalized state on the complement.
    tail_for_bound = max(tail-tolerance, 0.) if log_partition < 0 else min(tail+tolerance, 1.)
    upper = max(raw_energy+tolerance+tail_for_bound*log_partition, 0.)
    return np.array([lower, upper]), tail


def projection_basis(occupation):
    active = np.flatnonzero(occupation.any(axis=0))
    steps = occupation_recurrence([tuple(number) for number in occupation[:, active]])
    return len(occupation), steps, active


def projected_mixture(weights, covariance, means, projection, component_entropy=False,
                      component_output=None, entropy_output=None):
    rank, steps, active = projection
    mixture = np.zeros((rank, rank), complex)
    diagonals = []
    entropy_mean = 0.
    for start in range(0, len(weights), 3):
        batch = slice(start, start+3)
        states = gaussian_fock_projection(covariance[batch], means[batch], rank, steps, active)
        block = states[:, :-1, :-1]
        mixture += np.einsum("i,ijk->jk", weights[batch], block)
        diagonals.extend(block.diagonal(axis1=1, axis2=2).real)
        if component_output is not None:
            component_output[batch] = block
        if component_entropy or entropy_output is not None:
            spectrum = np.linalg.eigvalsh(states)
            assert np.min(spectrum) > -1e-9
            spectrum = np.maximum(spectrum, 0.)
            entropies = -np.sum(xlogy(spectrum, spectrum), axis=1)
            entropy_mean += weights[batch] @ entropies
            if entropy_output is not None:
                entropy_output[batch] = entropies
    return mixture, np.array(diagonals), entropy_mean


def flagged(matrix, rank):
    result = np.zeros((rank+1, rank+1), dtype=complex)
    result[:-1, :-1] = matrix[:rank, :rank]
    result[-1, -1] = max(1-np.trace(result).real, 0.)
    return result


def gaussian_projection_upper(projected, reference, gaussian_entropy):
    values, eigenvectors = np.linalg.eigh(reference)
    assert min(values) > -1e-9
    diagonal = np.einsum("ij,ij->j", eigenvectors.conj(), projected @ eigenvectors).real
    # The projected entropy cancels in the relative-entropy bound. Increasing
    # very small reference eigenvalues raises the upper bound.
    return gaussian_entropy+diagonal @ np.log(np.maximum(values, 1e-13))


def compressed_partition(complement, energies, log_outer_partition):
    """Partition function of the compressed Hamiltonian on the full complement."""
    if not complement.shape[1]:
        return log_outer_partition, np.empty((0, 0))
    hamiltonian = complement.conj().T @ (energies[:, None]*complement)
    inner = np.exp(-np.linalg.eigvalsh(hamiltonian)).sum()
    jensen = np.exp(-energies) @ (abs(complement)**2).sum(axis=1)
    assert inner <= jensen+2e-12
    return np.logaddexp(log_outer_partition, np.log(inner+2e-12)), hamiltonian


def adaptive_intervals(weights, states, components, mean_energies, frequencies, energies, ranks):
    """Compare pooled eigenspaces of several ranks inside one energy projection."""
    _, basis = np.linalg.eigh(states.mean(axis=(0, 1)))
    log_outer = omitted_partition(frequencies, energies)
    retained, intervals, tails = [], [], []
    inside_energy = states.diagonal(axis1=-2, axis2=-1).real @ energies
    for rank in ranks:
        frame, complement = basis[:, -rank:], basis[:, :-rank]
        projector = frame @ frame.conj().T
        matrices = frame.conj().T @ states @ frame
        component_masses = np.einsum("ij,abkji->abk", projector, components).real
        np.testing.assert_allclose(component_masses @ weights, matrices.trace(axis1=-2, axis2=-1).real,
                                   atol=2e-11, rtol=0)
        log_partition, hamiltonian = compressed_partition(complement, energies, log_outer)
        omitted = complement.conj().T @ states @ complement
        complement_energy = np.einsum("abij,ji->ab", omitted, hamiltonian).real
        errors = [tail_error(weights, component_masses[index],
                             mean_energies[index]-inside_energy[index]+complement_energy[index],
                             mean_energies[index], log_partition) for index in np.ndindex((2, 2))]
        retained.append(matrices)
        intervals.append(np.array([error for error, _ in errors]).reshape(2, 2, 2))
        tails.append(np.array([tail for _, tail in errors]))
        expected = states.mean(axis=(0, 1)).diagonal()[:rank].real.sum()
        assert matrices.trace(axis1=-2, axis2=-1).real.mean() >= expected-2e-12
    return retained, np.array(intervals), np.array(tails)


def interval_energy_basis(weights, covariance, means, rank):
    """Use the same canonical frame and energy ordering for all four interval states."""
    modes = means.shape[-1]//2
    means = means-np.einsum("i,abij->j", weights, means)/4
    reference = (np.einsum("i,abijk->jk", weights, covariance)
                 + np.einsum("i,abij,abik->jk", weights, means, means))/4
    transform = thermal_coordinates(reference)
    occupations = np.diag(transform @ reference @ transform.T)[:modes]-0.5
    assert min(occupations) > -1e-9
    # The comparison Gibbs state has a positive frequency in every mode.
    frequencies = np.log1p(1/np.maximum(occupations, 1e-13))
    basis, energies = low_energy_basis(frequencies, rank)
    covariance = transform @ covariance @ transform.T
    means = means @ transform.T
    numbers = covariance.diagonal(axis1=-2, axis2=-1)+means**2
    component_energy = ((numbers[..., :modes]+numbers[..., modes:]-1)/2) @ frequencies
    return covariance, means, frequencies, basis, energies, component_energy


def signed_intervals(preparations, spacing, ranks, amplitude, refine=False, candidate_rank=None):
    """Evaluate the complete signed combination before adding analytic tail intervals."""
    signs = np.array([-1, 1])
    projected = np.zeros(len(ranks))
    corrections = np.zeros((len(ranks), 2))
    refined = np.zeros(2)
    signed_components = 0.
    max_tail = np.zeros(len(ranks))
    max_active = np.zeros(len(ranks), dtype=int)
    base_tail_sum, adaptive_tail_sum, adaptive_tail_max = np.zeros((3, len(ranks)))
    adaptive_projected = np.zeros(len(ranks))
    adaptive_corrections = np.zeros((len(ranks), 2))
    base_width_parts = np.zeros((len(ranks), 2))
    adaptive_width_parts = np.zeros((len(ranks), 2))
    candidate_max_tail = 0.
    gaussian = 0.
    max_rank = max(ranks)
    for interval_sign, endpoints in zip(signs, zip(*(regional_components(e, spacing) for e in preparations))):
        weights = endpoints[0][0]
        np.testing.assert_array_equal(weights, endpoints[1][0])
        covariance, means = (np.stack(parts) for parts in zip(*(e[1:] for e in endpoints)))
        modes = means.shape[-1]//2
        covariance, means, frequencies, basis, energies, component_energy = interval_energy_basis(
            weights, covariance, means, candidate_rank or max_rank,
        )
        projection = projection_basis(basis)
        partitions = [omitted_partition(frequencies, energies[:rank]) for rank in ranks]
        branch_states = []
        component_blocks = None
        if candidate_rank is not None:
            component_blocks = np.empty((2, 2, len(weights), len(basis), len(basis)), dtype=complex)
        for endpoint, source_sign in enumerate(signs):
            states = []
            for branch, clock_sign in enumerate(signs):
                index = endpoint, branch
                parity = interval_sign*source_sign*clock_sign
                mean = weights @ means[index]
                centered = means[index]-mean
                moments = np.einsum("i,ijk->jk", weights, covariance[index])
                moments += (centered.T*weights) @ centered
                gaussian_entropy = general_entropy(moments, 0, modes)
                gaussian += parity*gaussian_entropy
                mixture, diagonals, component_entropy = projected_mixture(
                    weights, covariance[index], means[index], projection, component_entropy=refine,
                    component_output=None if component_blocks is None else component_blocks[index],
                )
                states.append(mixture)
                for ri, rank in enumerate(ranks):
                    tail_interval, tail = projection_error(weights, diagonals[:, :rank],
                                                          weights @ component_energy[index],
                                                          energies[:rank], partitions[ri])
                    corrections[ri] += parity*(tail_interval if parity > 0 else tail_interval[::-1])
                    base_width_parts[ri] += tail_interval*signs
                    max_tail[ri] = max(max_tail[ri], tail)
                    base_tail_sum[ri] += tail
                    max_active[ri] = max(max_active[ri], np.count_nonzero(basis[:rank].any(axis=0)))
                    if refine and rank == max_rank:
                        gaussian_mixture, _, _ = projected_mixture(
                            np.ones(1), moments[None], mean[None], projection,
                        )
                        upper = gaussian_projection_upper(flagged(mixture, rank),
                                                          flagged(gaussian_mixture, rank), gaussian_entropy)
                        full_components = weights @ np.array([
                            general_entropy(component, 0, modes) for component in covariance[index]
                        ])
                        lower = full_components-component_entropy
                        signed_components += parity*lower
                        intersection = np.array([max(tail_interval[0], lower-1e-9),
                                                 min(tail_interval[1], upper+1e-9)])
                        assert intersection[0] <= intersection[1]
                        refined += parity*(intersection if parity > 0 else intersection[::-1])
            branch_states.append(states)
        for branch, clock_sign in enumerate(signs):
            negative, positive = (state[branch] for state in branch_states)
            for ri, rank in enumerate(ranks):
                linear, remainder, _ = signed_entropy(flagged(negative, rank), flagged(positive, rank))
                projected[ri] += interval_sign*clock_sign*(linear+remainder)
        if component_blocks is not None:
            states = np.asarray(branch_states)
            candidate_max_tail = max(candidate_max_tail, (1-states.trace(axis1=-2, axis2=-1).real).max())
            adapted, errors, tails = adaptive_intervals(weights, states, component_blocks, component_energy @ weights,
                                                         frequencies, energies, ranks)
            for ri, rank in enumerate(ranks):
                for branch, clock_sign in enumerate(signs):
                    negative, positive = adapted[ri][:, branch]
                    linear, remainder, _ = signed_entropy(flagged(negative, rank), flagged(positive, rank))
                    adaptive_projected[ri] += interval_sign*clock_sign*(linear+remainder)
                    for endpoint, source_sign in enumerate(signs):
                        parity = interval_sign*source_sign*clock_sign
                        bound = errors[ri, endpoint, branch]
                        adaptive_corrections[ri] += parity*(bound if parity > 0 else bound[::-1])
                        adaptive_width_parts[ri] += bound*signs
                adaptive_tail_sum[ri] += tails[ri].sum()
                adaptive_tail_max[ri] = max(adaptive_tail_max[ri], tails[ri].max())
    scale = 2*amplitude
    summary = np.column_stack((projected/scale, (projected[:, None]+corrections)/scale, max_tail,
                               max_active, np.full(len(ranks), gaussian/scale)))
    if candidate_rank is not None:
        np.testing.assert_allclose(np.diff(corrections, axis=1).ravel(), base_width_parts.sum(axis=1),
                                   atol=2e-12, rtol=0)
        np.testing.assert_allclose(np.diff(adaptive_corrections, axis=1).ravel(),
                                   adaptive_width_parts.sum(axis=1), atol=2e-12, rtol=0)
        adaptive = np.column_stack((adaptive_projected/scale,
                                    (adaptive_projected[:, None]+adaptive_corrections)/scale,
                                    base_tail_sum/8, adaptive_tail_sum/8, adaptive_tail_max,
                                    base_width_parts/scale, adaptive_width_parts/scale,
                                    np.full(len(ranks), candidate_max_tail)))
        return summary, None, None, adaptive
    if not refine:
        return summary, None, None, None
    index = np.argmax(ranks)
    return summary, (projected[index]+refined)/scale, (refined-signed_components)/scale, None


def check():
    # A thermal spectator in the joint Hilbert space changes the projected mass.
    rank = 9
    frequency = np.array([0.7, 6.4])
    basis, energy = low_energy_basis(frequency, rank)
    np.testing.assert_array_equal(basis[:, 0], np.arange(rank))
    assert np.all(basis[:, 1] == 0)
    occupation = 1/np.expm1(frequency)
    covariance = np.diag(np.tile(occupation+0.5, 2))
    projected, diagonal, _ = projected_mixture(np.ones(1), covariance[None], np.zeros((1, 4)),
                                               projection_basis(basis))
    partition = np.prod(1+occupation)
    expected = np.exp(-energy)/partition
    np.testing.assert_allclose(projected, np.diag(expected), atol=1e-13)
    bounds, _ = projection_error(np.ones(1), diagonal, occupation @ frequency, energy,
                                 omitted_partition(frequency, energy))
    flagged_diagonal = np.r_[expected, 1-expected.sum()]
    entropy = np.sum(xlogy(1+occupation, 1+occupation)-xlogy(occupation, occupation))
    correction = entropy+np.sum(xlogy(flagged_diagonal, flagged_diagonal))
    assert bounds[0] < correction < bounds[1]
    projected_thermal = flagged(projected, rank)
    np.testing.assert_allclose(gaussian_projection_upper(projected_thermal, projected_thermal, entropy),
                               correction, atol=1e-13)
    screened = component_spectral_tail(np.array([0.3, 0.7]), np.stack((covariance, covariance)),
                                       np.zeros((2, 4)), rank)
    np.testing.assert_allclose(screened, flagged_diagonal[-1], atol=1e-13)

    # Vacuum projection on the second member of a squeezed pair leaves only
    # the first member's vacuum, with the joint vacuum probability.
    squeezing = 0.35
    cross = np.array([[0., 1.], [1., 0.]])*np.sinh(2*squeezing)/2
    squeezed = np.eye(4)*np.cosh(2*squeezing)/2
    squeezed[:2, :2] += cross
    squeezed[2:, 2:] -= cross
    projected, _, _ = projected_mixture(np.ones(1), squeezed[None], np.zeros((1, 4)),
                                        projection_basis(basis))
    exact_projection = np.zeros_like(projected)
    exact_projection[0, 0] = 1/np.cosh(squeezing)**2
    np.testing.assert_allclose(projected, exact_projection, atol=1e-13)

    # A binary coherent mixture has an analytic two-eigenvalue entropy. A
    # label-independent thermal factor can differ between the intervals and
    # preparation branches. Its entropy cancels exactly between source endpoints.
    weights = np.array([0.4, 0.6])
    signs = (-1, 1)
    signed, exact_signed, errors = 0., 0., np.zeros(2)
    for x, interval_sign in enumerate(signs):
        for branch, clock_sign in enumerate(signs):
            thermal = 0.03+0.025*x+0.017*branch
            covariance = np.diag([0.5, thermal+0.5]*2)
            frequency = np.log1p(1/np.array([0.18, thermal]))
            basis, energies = low_energy_basis(frequency, 128)
            projection = projection_basis(basis)
            partition = omitted_partition(frequency, energies)
            endpoints = []
            for endpoint, source_sign in enumerate(signs):
                amplitude = 0.5+0.12*x+0.08*branch+0.045*endpoint*(1+x*branch)
                means = np.array([[0., 0., 0., 0.], [amplitude, 0., 0., 0.]])
                mixture, diagonal, _ = projected_mixture(weights, np.stack((covariance, covariance)),
                                                         means, projection)
                endpoints.append(flagged(mixture, len(basis)))
                parity = interval_sign*clock_sign*source_sign
                energy = frequency @ [weights[1]*amplitude**2/2, thermal]
                tail_interval, _ = projection_error(weights, diagonal, energy, energies, partition)
                errors += parity*(tail_interval if parity > 0 else tail_interval[::-1])
                purity_overlap = np.exp(-amplitude**2/2)
                eigenvalues = (1+np.array([-1, 1])*np.sqrt(1-4*weights.prod()*(1-purity_overlap)))/2
                exact_signed -= parity*np.sum(xlogy(eigenvalues, eigenvalues))
            linear, remainder, _ = signed_entropy(*endpoints)
            signed += interval_sign*clock_sign*(linear+remainder)
    assert signed+errors[0] < exact_signed < signed+errors[1]
    assert np.diff(errors)[0] < 1e-7
    print(f"Factorized control exact={exact_signed:.10g}, projected={signed:.10g}, "
          f"bound width={np.diff(errors)[0]:.3g}", flush=True)


def check_adaptive():
    ratio = 0.22
    frequency = -np.log(ratio)
    energies = np.arange(4)*frequency
    probabilities = (1-ratio)*ratio**np.arange(4)
    matrices = []
    for angle in (0.55, 0.69, 0.72, 0.84):
        rotate = np.eye(4, dtype=complex)
        rotate[np.ix_([0, 3], [0, 3])] = [[np.cos(angle), 1j*np.sin(angle)],
                                         [1j*np.sin(angle), np.cos(angle)]]
        matrices.append((rotate*probabilities) @ rotate.conj().T)
    states = np.array(matrices).reshape(2, 2, 4, 4)
    mean_number = ratio/(1-ratio)
    mean_energies = (states.diagonal(axis1=-2, axis2=-1).real-probabilities) @ energies
    mean_energies += frequency*mean_number
    projected, errors, tails = adaptive_intervals(np.ones(1), states, states[:, :, None],
                                                   mean_energies, np.array([frequency]), energies, (2, 4))
    entropy = -np.log1p(-ratio)-mean_number*np.log(ratio)
    for index in np.ndindex((2, 2)):
        for row, rank in enumerate((2, 4)):
            eig = np.linalg.eigvalsh(flagged(projected[row][index], rank))
            difference = entropy+np.sum(xlogy(eig, eig))
            assert errors[row][index][0] <= difference <= errors[row][index][1]
    assert tails[0].max() < (1-states.diagonal(axis1=-2, axis2=-1).real[..., :2].sum(axis=-1)).max()
    np.testing.assert_allclose(tails[1], ratio**4, atol=1e-14)

    # The integration path must reduce to the energy projection when it keeps
    # the entire candidate basis, regardless of rotation within that basis.
    covariance = np.diag([0.69, 0.61, 0.65]*2)
    preparations = []
    for amplitude in (-0.005, 0.005):
        shift = np.array([0.2+amplitude, 0.1, -0.17-amplitude, 0., 0., 0.])
        preparations.append((np.array([0.4, 0.6]), [
            (covariance, covariance, mean, np.zeros(4)) for mean in (np.zeros(6), shift)
        ], (1, 2)))
    baseline, _, _, _ = signed_intervals(preparations, None, (8, 16), 0.005)
    energy, _, _, adaptive = signed_intervals(preparations, None, (8, 16), 0.005, candidate_rank=16)
    np.testing.assert_allclose(energy, baseline, atol=2e-11, rtol=0)
    np.testing.assert_allclose(adaptive[-1, :3], energy[-1, :3], atol=1e-9, rtol=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacing", type=int, choices=(16, 32, 64, 128), default=32,
                        help="Reciprocal lattice spacing in the fixed physical box.")
    parser.add_argument("--ranks", type=int, nargs="+", default=(64, 192, 512))
    parser.add_argument("--identification", choices=("both", "rod", "arclength"), default="both")
    parser.add_argument("--amplitude", type=float, default=0.005)
    method = parser.add_mutually_exclusive_group()
    method.add_argument("--refine", action="store_true",
                        help="Compute component and Gaussian data-processing bounds at the largest rank.")
    method.add_argument("--screen", action="store_true",
                        help="Screen the omitted mass of separate Gaussian spectral truncations.")
    method.add_argument("--candidate-rank", type=int,
                        help="Larger energy basis for the shared pooled-density projection.")
    args = parser.parse_args()
    if min(args.ranks) < 1 or not np.isfinite(args.amplitude) or args.amplitude <= 0:
        parser.error("Projection ranks and the source half-step must be positive.")
    ranks = tuple(sorted(set(args.ranks)))
    if args.candidate_rank is not None and args.candidate_rank < max(ranks):
        parser.error("The candidate rank must be at least the largest comparison rank.")
    check()
    if args.candidate_rank is not None:
        check_adaptive()
    a = 1/args.spacing
    amplitude = args.amplitude
    print(f"Sampling at a={a:g}, source half-step={amplitude:g}", flush=True)
    preparations = zip(*response_ensembles(a, 8, (1, 3), amplitude=amplitude))
    np.set_printoptions(precision=10)
    mappings = {"both": (None, a), "rod": (None,), "arclength": (a,)}
    for count, ends in zip((1, 3), preparations):
        for mapping in mappings[args.identification]:
            print(f"a={a:g}, auxiliary={count}, identification={'rod' if mapping is None else 'arclength'}",
                  flush=True)
            if args.screen:
                maximum = np.zeros(len(ranks))
                for ensemble in ends:
                    for weights, covariances, means in regional_components(ensemble, mapping):
                        for covariance, displacement in zip(covariances, means):
                            tails = [component_spectral_tail(weights, covariance, displacement, rank)
                                     for rank in ranks]
                            maximum = np.maximum(maximum, tails)
                print("rank, maximum omitted mass of component spectra", flush=True)
                print(np.column_stack((ranks, maximum)), flush=True)
                continue
            output, corrected, information_loss, adaptive = signed_intervals(
                ends, mapping, ranks, amplitude, refine=args.refine, candidate_rank=args.candidate_rank,
            )
            print("rank, signed response, lower, upper, max tail, max active modes, Gaussian proxy", flush=True)
            print(np.column_stack((ranks, output)), flush=True)
            if args.refine:
                print(f"Refined full response interval {corrected}\n"
                      f"Signed record-information loss interval {information_loss}", flush=True)
            if args.candidate_rank is not None:
                print("rank, adaptive response, lower, upper, baseline mean tail, adaptive mean tail, "
                      "adaptive max tail, baseline pinching/Gibbs widths, adaptive pinching/Gibbs widths, "
                      "candidate max tail", flush=True)
                print(np.column_stack((ranks, adaptive)), flush=True)
