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
from free_boson_clock_pinching_alignment import (
    aligned_distances, block_pinching_radii, check_alignment, check_products, complement_products,
    head_band_columns, head_gradient_bound, product_head_gradient_bounds,
)
from free_boson_clock_slice import general_entropy
from free_boson_clock_spectral_path import check_spectral_path, spectral_head_path
from free_boson_clock_tangent import check_tangent, tangent_tail_profile, trace_recurrence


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


def response(preparations, spacing, retained_rank, candidate_rank, amplitude, component_pinching=False,
             align_pinching=False, audit_rank=None, head_product=False, spectral_path=False,
             tangent_tail=False):
    signs = (-1, 1)
    resolved = np.zeros(4)
    pointwise = np.zeros((2, 2))
    legacy = np.zeros(2)
    max_tail = 0.
    max_relative_distance = 0.
    tighter = np.zeros(2, dtype=int)
    raw_pinching_width = 0.
    unaligned_pinching_width = 0.
    global_aligned_pinching_width = 0.
    original_paired_tail_width = 0.
    alignment_ratios = []
    block_radii = []
    margin_factors = np.array([1., 4., 16.]) if align_pinching else np.ones(1)
    paired = np.zeros((len(margin_factors), 2, 2))
    audited_paired = np.zeros_like(paired)
    head_audits = []
    product_margins = np.array([0., 1e-17, 1e-15, 2e-13])
    product_paired = np.zeros((len(product_margins), 2))
    product_audits = []
    purity_margins = np.array([0., 2e-15, 2e-14, 2e-13])
    path_grids = (1, 4, 16)
    path_paired = np.zeros((len(path_grids), len(product_margins), 2))
    path_audits = []
    tangent_panels = (1, 4, 16)
    tangent_margins = np.array([2e-12, 2e-10, 2e-8])
    tangent_paired = np.zeros((len(tangent_panels), len(tangent_margins), 2, 2))
    tangent_overlap = np.zeros((len(margin_factors), 2))
    tangent_audits = []
    beta = 2.**np.linspace(-12, 3, 61)
    for interval_sign, endpoints in zip(signs, zip(*(regional_components(e, spacing) for e in preparations))):
        weights = endpoints[0][0]
        np.testing.assert_array_equal(weights, endpoints[1][0])
        covariance, means = (np.stack(parts) for parts in zip(*(item[1:] for item in endpoints)))
        covariance, means, frequencies, basis, energies, component_energy = interval_energy_basis(
            weights, covariance, means, audit_rank or candidate_rank,
        )
        projection = projection_basis(basis)
        candidate_projection = (projection_basis(basis[:candidate_rank])
                                if (head_product or tangent_tail) and audit_rank is not None else projection)
        if tangent_tail:
            tangent_recurrence = trace_recurrence(candidate_projection)
        energies = energies[:candidate_rank]
        full_size = projection[0]
        audit_states = np.empty((2, 2, full_size, full_size), dtype=complex)
        states = audit_states[:, :, :candidate_rank, :candidate_rank]
        deep_masses = np.empty((2, 2))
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
            audit_states[index] = matrix
            if audit_rank is not None:
                deep_masses[index] = weights @ np.maximum(1-diagonals.sum(axis=1), 0.)+2e-12
            diagonals = diagonals[:, :candidate_rank]
            diagonals_by_state[index] = diagonals
            raw_tail = 1-diagonals.sum(axis=1)
            assert raw_tail.min() > -2e-12
            component_tails[index] = np.maximum(raw_tail, 0.)
            np.testing.assert_allclose(weights @ component_tails[index], 1-states[index].trace().real,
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
            aligned_profile = np.array([distance])
            tail_profile = np.array([tail_distance])
            radii = np.array([np.inf])
            audited_radii = radii
            if align_pinching:
                aligned_profile, vector_profile, tail_profile, cross = aligned_distances(
                    weights, covariance[:, branch], means[:, branch], projection, tails, margin_factors,
                    head_rank=candidate_rank, include_cross=head_product,
                )
                aligned_profile = np.minimum(aligned_profile, distance)
                tail_profile = np.minimum(tail_profile, tail_distance)
                tail_mass = min(masses.max()+2e-12, 1.)
                block_bounds = block_pinching_radii(vector_profile, tail_mass)
                radii = block_bounds.sum(axis=1)
                audited_radii = radii
                block_radii.append(block_bounds[0].tolist())
                alignment_ratios.append(aligned_profile[0]/distance if distance else 1.)
                if audit_rank is not None:
                    head_bounds = head_gradient_bound(
                        audit_states[:, branch], cross, candidate_rank, deep_masses[:, branch], tail_mass,
                        gram_margin=2e-13, cross_margin=2e-13,
                    )
                    audited_radii = block_pinching_radii(vector_profile, tail_mass, head_bounds).sum(axis=1)
                    head_audits.append(dict(tail=tail_mass, deep=deep_masses[:, branch].tolist(),
                                            squared_head_bound=head_bounds))
                if head_product:
                    candidate_cross = cross[:candidate_rank, :candidate_rank]
                    products = complement_products(weights, covariance[:, branch], means[:, branch],
                                                   candidate_projection, states[:, branch], candidate_cross,
                                                   with_tail_purity=spectral_path)
                    if spectral_path:
                        products, purities = zip(*products)
                    band = (head_band_columns(audit_states[:, branch], cross, candidate_rank)
                            if audit_rank is not None else None)
                    head_bounds, diagnostics = product_head_gradient_bounds(
                        states[:, branch], candidate_cross, products, tail_mass, 2e-13, product_margins, band,
                    )
                    head_dist, tail_dist = vector_profile[0]
                    product_radii = 2*head_dist*np.sqrt(head_bounds)+block_pinching_radii(
                        np.array([0., tail_dist]), tail_mass,
                    )[1]
                    product_audits.append(dict(tail=tail_mass, squared_head_bounds=head_bounds.tolist(), **diagnostics))
                    if spectral_path:
                        path_bounds, norm_caps, saved = spectral_head_path(
                            states[:, branch], candidate_cross, products, np.array(purities), vector_profile[0],
                            tail_mass, 2e-13, product_margins, purity_margins, grids=path_grids,
                        )
                        path_radii = 2*head_dist*np.sqrt(path_bounds)+block_pinching_radii(
                            np.array([0., tail_dist]), tail_mass,
                        )[1]
                        path_radii = np.minimum(path_radii, product_radii)
                        path_details = dict(tail=tail_mass, purities=list(purities), norm_caps=norm_caps.tolist(),
                                            squared_head_bounds=path_bounds.tolist(), sampled_saving=saved.tolist())
                        if audit_rank is not None:
                            band_states = audit_states[:, branch, candidate_rank:, candidate_rank:]
                            path_details["band_purities"] = (np.linalg.norm(band_states, axis=(1, 2))**2).tolist()
                            path_details["band_norms"] = np.linalg.eigvalsh(band_states)[:, -1].tolist()
                        path_audits.append(path_details)
            if tangent_tail:
                tangent_profile, tangent_vector = tangent_tail_profile(
                    weights, covariance[:, branch], means[:, branch], tails+2e-12,
                    tangent_recurrence, tangent_panels, tangent_margins, align=align_pinching,
                )
                tangent_distances = np.minimum(tangent_profile, tail_profile[0])
                tangent_details = dict(reference_norm=tail_profile[0], tangent_norms=tangent_profile.tolist(),
                                       trace_coefficients=int(tangent_recurrence[0]))
                if align_pinching:
                    tangent_details.update(reference_vector=vector_profile[0, 1], tangent_vectors=tangent_vector.tolist())
                    vectors = np.stack((np.broadcast_to(vector_profile[0, 0], tangent_vector.shape),
                                        np.minimum(vector_profile[0, 1], tangent_vector)), axis=-1)
                    tangent_radii = block_pinching_radii(vectors, tail_mass).sum(axis=-1)
                else:
                    tangent_radii = np.full(tangent_distances.shape, np.inf)
                tangent_audits.append(tangent_details)
            max_relative_distance = max(max_relative_distance, min(tail_profile[0]/max(masses.sum(), 1e-30), 1.))
            # Pad each mass and the distance outward to cover trace subtraction.
            tail_args = masses+2e-12, shifted_energies[:, branch]
            original_entropy, independent = paired_complement_entropy(
                *tail_args, tail_distance+4e-12, beta, log_partition,
            )
            original_paired_tail_width += original_entropy[1]-original_entropy[0]
            raw_pinching_width += np.sum(binary_entropy(np.minimum(tails+2e-12, 0.5)) @ weights)
            h = pinching_caps[:, branch]
            unaligned = paired_pinching_loss(h, distance)
            unaligned_pinching_width += unaligned[1]-unaligned[0]
            baseline = np.array([[-independent[0], independent[1]], [-h[1], h[0]]])
            for index, (aligned, tail, radius) in enumerate(zip(aligned_profile, tail_profile, radii)):
                entropy = original_entropy
                if tail < tail_distance:
                    entropy, _ = paired_complement_entropy(*tail_args, tail+4e-12, beta, log_partition)
                coherence = paired_pinching_loss(h, aligned)
                coupled = np.stack((entropy, np.clip(coherence, -radius, radius)))
                if index == 0:
                    global_aligned_pinching_width += coherence[1]-coherence[0]
                    tighter += np.diff(coupled, axis=1).ravel()+1e-12 < np.diff(baseline, axis=1).ravel()
                    if head_product:
                        total = entropy+np.clip(coherence, -product_radii[:, None], product_radii[:, None])
                        product_paired += sign*(total if sign > 0 else total[:, ::-1])
                    if spectral_path:
                        path_total = entropy+np.clip(coherence, -path_radii[..., None], path_radii[..., None])
                        path_paired += sign*(path_total if sign > 0 else path_total[..., ::-1])
                    if tangent_tail:
                        tangent_radius = radius
                        if spectral_path:
                            tangent_radius = path_radii[-1, -1]
                        elif head_product:
                            tangent_radius = product_radii[-1]
                        for panel, margin in np.ndindex(tangent_distances.shape):
                            tangent_entropy, _ = paired_complement_entropy(
                                *tail_args, tangent_distances[panel, margin]+4e-12, beta, log_partition,
                            )
                            cap = min(tangent_radius, tangent_radii[panel, margin])
                            terms = np.stack((tangent_entropy, np.clip(coherence, -cap, cap)))
                            tangent_paired[panel, margin] += sign*(terms if sign > 0 else terms[:, ::-1])
                paired[index] += sign*(coupled if sign > 0 else coupled[:, ::-1])
                if tangent_tail and align_pinching and not head_product:
                    trace_bound = min(tail, tangent_profile[-1, -1])
                    tail_bound = min(vector_profile[index, 1], tangent_vector[-1, -1])
                    cap = block_pinching_radii(np.array([vector_profile[index, 0], tail_bound]), tail_mass).sum()
                    bounded, _ = paired_complement_entropy(*tail_args, trace_bound+4e-12, beta, log_partition)
                    total = bounded+np.clip(coherence, -cap, cap)
                    tangent_overlap[index] += sign*(total if sign > 0 else total[::-1])
                if audit_rank is not None:
                    audited = np.stack((entropy, np.clip(coherence, -audited_radii[index], audited_radii[index])))
                    audited_paired[index] += sign*(audited if sign > 0 else audited[:, ::-1])
            pointwise += sign*(baseline if sign > 0 else baseline[:, ::-1])
            unit_errors, _ = zip(*(projection_error(
                weights, diagonals_by_state[endpoint, branch], weights @ component_energy[endpoint, branch],
                energies, omitted_partition(frequencies, energies),
            ) for endpoint in range(2)))
            bounds = unit_errors[1]-unit_errors[0][::-1]
            legacy += sign*(bounds if sign > 0 else bounds[::-1])
    scale = 2*amplitude
    np.testing.assert_allclose(resolved[:3].sum(), resolved[-1], atol=1e-10, rtol=0)
    margin_bounds = (resolved[3]+paired.sum(axis=1))/scale
    assert np.all(np.diff(margin_bounds[:, 0]) <= 1e-12) and np.all(np.diff(margin_bounds[:, 1]) >= -1e-12)
    return {
        "retained_response": resolved[0]/scale,
        "resolved_complement_response": resolved[1]/scale,
        "resolved_neg_pinching_response": resolved[2]/scale,
        "candidate_response": resolved[3]/scale,
        "unit_temperature_bounds": ((resolved[3]+legacy)/scale).tolist(),
        "pointwise_bounds": ((resolved[3]+pointwise.sum(axis=0))/scale).tolist(),
        "paired_bounds": margin_bounds[0].tolist(),
        "pointwise_width_parts": (np.diff(pointwise, axis=1).ravel()/scale).tolist(),
        "paired_width_parts": (np.diff(paired[0], axis=1).ravel()/scale).tolist(),
        "tightened_pairs": tighter.tolist(),
        "max_outside_probability": max_tail,
        "max_relative_tail_distance": max_relative_distance,
        "raw_pinching_width": raw_pinching_width/scale,
        "unaligned_pinching_width": unaligned_pinching_width/scale,
        "global_aligned_pinching_width": global_aligned_pinching_width/scale,
        "original_paired_tail_width": original_paired_tail_width/scale,
        "alignment_ratios": alignment_ratios,
        "block_radii": block_radii,
        "overlap_margin_factors": margin_factors.tolist() if align_pinching else [],
        "overlap_margin_bounds": margin_bounds.tolist() if align_pinching else [],
        "head_audits": head_audits,
        "audited_head_bounds": ((resolved[3]+audited_paired.sum(axis=1))/scale).tolist() if head_audits else [],
        "head_product_audits": product_audits,
        "head_product_margins": product_margins.tolist() if product_audits else [],
        "head_product_bounds": ((resolved[3]+product_paired)/scale).tolist() if product_audits else [],
        "spectral_path_audits": path_audits,
        "spectral_path_grids": list(path_grids) if path_audits else [],
        "spectral_path_purity_margins": purity_margins.tolist() if path_audits else [],
        "spectral_path_bounds": ((resolved[3]+path_paired)/scale).tolist() if path_audits else [],
        "tangent_tail_audits": tangent_audits,
        "tangent_tail_panels": list(tangent_panels) if tangent_audits else [],
        "tangent_tail_margins": tangent_margins.tolist() if tangent_audits else [],
        "tangent_tail_bounds": ((resolved[3]+tangent_paired.sum(axis=2))/scale).tolist() if tangent_audits else [],
        "tangent_tail_width_parts": (np.ptp(tangent_paired, axis=-1)/scale).tolist() if tangent_audits else [],
        "tangent_overlap_margin_bounds": ((resolved[3]+tangent_overlap)/scale).tolist()
        if tangent_audits and align_pinching and not head_product else [],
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
    for align, audit_rank, head_product in ((False, None, False), (True, None, False), (True, 20, True)):
        calculated = response(preparations, None, 8, 16, 0.005, component_pinching=True,
                              align_pinching=align, audit_rank=audit_rank, head_product=head_product,
                              spectral_path=head_product, tangent_tail=head_product)
        lower, upper = calculated["paired_bounds"]
        assert lower <= exact <= upper
        if audit_rank is not None:
            audited_lower, audited_upper = calculated["audited_head_bounds"][0]
            assert lower <= audited_lower <= exact <= audited_upper <= upper
        if head_product:
            for product_lower, product_upper in calculated["head_product_bounds"]:
                assert lower-2e-14 <= product_lower <= exact <= product_upper <= upper+2e-14
            for path_lower, path_upper in calculated["spectral_path_bounds"][-1]:
                assert lower-2e-14 <= path_lower <= exact <= path_upper <= upper+2e-14
            for tangent_lower, tangent_upper in calculated["tangent_tail_bounds"][-1]:
                assert lower-2e-14 <= tangent_lower <= exact <= tangent_upper <= upper+2e-14


if __name__ == "__main__":
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacing", type=int, choices=(16, 32, 64, 128), default=32)
    parser.add_argument("--retained-rank", type=int, default=512)
    parser.add_argument("--candidate-rank", type=int, default=768)
    parser.add_argument("--amplitude", type=float, default=0.005)
    parser.add_argument("--auxiliaries", type=int, nargs="+", choices=(1, 3), default=(1, 3))
    parser.add_argument("--component-pinching", action="store_true",
                        help="Tighten the pinching cap with the analytic entropy of each Gaussian component.")
    parser.add_argument("--align-pinching", action="store_true",
                        help="Align the candidate block with one common unitary before the pinching comparison.")
    parser.add_argument("--head-audit-rank", type=int,
                        help="Evaluate the head correction with this larger Fock basis and a regularized Gram matrix.")
    parser.add_argument("--head-product", action="store_true",
                        help="Profile the head correction using full Gaussian operator products.")
    parser.add_argument("--spectral-path", action="store_true",
                        help="Enclose the weighted head gradient on partitions of the aligned path.")
    parser.add_argument("--tangent-tail", action="store_true",
                        help="Bound complementary trace distances by differentiating the Gaussian kernel.")
    args = parser.parse_args()
    if not 0 < args.retained_rank <= args.candidate_rank or not 0 < args.amplitude < np.inf:
        parser.error("Use positive ranks and source half-step, with the candidate at least as large as the retained rank.")
    if args.head_audit_rank is not None and (not args.align_pinching or args.head_audit_rank <= args.candidate_rank):
        parser.error("The head audit requires alignment and a rank larger than the candidate rank.")
    if args.head_product and not args.align_pinching:
        parser.error("The head product requires alignment.")
    if args.spectral_path and not args.head_product:
        parser.error("The spectral path requires the head product.")
    check()
    if args.align_pinching:
        check_alignment()
    if args.head_product:
        check_products()
    if args.spectral_path:
        check_spectral_path()
    if args.tangent_tail:
        check_tangent()
    a = 1/args.spacing
    counts = tuple(dict.fromkeys(args.auxiliaries))
    print(f"Analytic controls passed. Sampling at a={a:g}, source half-step={args.amplitude:g}", flush=True)
    preparations = zip(*response_ensembles(a, 8, counts, amplitude=args.amplitude))
    for count, ends in zip(counts, preparations):
        values = response(ends, a, args.retained_rank, args.candidate_rank, args.amplitude,
                          component_pinching=args.component_pinching, align_pinching=args.align_pinching,
                          audit_rank=args.head_audit_rank, head_product=args.head_product,
                          spectral_path=args.spectral_path, tangent_tail=args.tangent_tail)
        print(json.dumps(dict(spacing=a, auxiliaries=count, **values)), flush=True)
