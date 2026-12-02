"""Align the retained blocks of paired Gaussian mixtures before comparing pinching losses."""

from math import fsum

import numpy as np
from scipy.linalg import solve, solve_triangular

from free_boson_clock_ensemble import gaussian_fock_coefficients, gaussian_fock_projection, mixture_purity_data
from free_boson_clock_entropy_response import gaussian_pair_distance, gaussian_purification
from free_boson_clock_joint_loss import low_energy_basis, projection_basis


def complex_logdet(matrix):
    """Use the continuous determinant branch for an accretive Gaussian form."""
    root = np.linalg.cholesky(matrix.real)
    scaled = solve_triangular(root, matrix.imag, lower=True)
    scaled = solve_triangular(root, scaled.T, lower=True)
    return 2*np.log(root.diagonal()).sum()+np.log1p(1j*np.linalg.eigvalsh(scaled)).sum()


def wave_parameters(covariance, mean):
    """Position-space Gaussian wavefunction of the chosen pure purification."""
    # The covariance uses system q,p followed by auxiliary q,p.
    modes = len(covariance)//4
    positions = np.r_[0:modes, 2*modes:3*modes]
    momenta = np.r_[modes:2*modes, 3*modes:4*modes]
    position_cov = covariance[np.ix_(positions, positions)]
    mixed = covariance[np.ix_(positions, momenta)]
    quadratic = solve(position_cov, np.eye(2*modes)/2-1j*mixed, assume_a="pos")
    np.testing.assert_allclose(quadratic, quadratic.T, atol=2e-9, rtol=0)
    quadratic = (quadratic+quadratic.T)/2
    q, p = mean[positions], mean[momenta]
    linear = quadratic @ q+1j*p
    normalization = (np.linalg.slogdet(quadratic.real)[1]-2*modes*np.log(np.pi))/4
    constant = normalization-q @ quadratic @ q/2-1j*p @ q
    return quadratic, linear, constant


def purification_waves(covariances, means):
    modes = means.shape[1]//2
    purified = np.array([gaussian_purification(covariance) for covariance in covariances])
    total = purified.sum(axis=0)
    # Choose the auxiliary mean difference that maximizes the full overlap
    # for these fixed purification covariances.
    shift = total[2*modes:, :2*modes] @ solve(total[:2*modes, :2*modes],
                                            means[1]-means[0], assume_a="pos")
    full_means = np.column_stack((means, np.array([-shift, shift])/2))
    return tuple(wave_parameters(covariance, mean) for covariance, mean in zip(purified, full_means))


def wave_overlap(left, right):
    quadratic = left[0]+right[0].conj()
    linear = left[1]+right[1].conj()
    constant = left[2]+right[2].conjugate()
    return np.exp(len(linear)*np.log(2*np.pi)/2-complex_logdet(quadratic)/2+constant
                  +linear @ solve(quadratic, linear, assume_a="sym")/2)


def cross_positions(left, right):
    """Position integrand with separate system positions and shared auxiliary positions."""
    modes = len(left[1])//2
    left_indices = np.r_[0:modes, 2*modes:3*modes]
    right_indices = np.r_[modes:2*modes, 2*modes:3*modes]
    quadratic = np.zeros((3*modes, 3*modes), complex)
    linear = np.zeros(3*modes, complex)
    quadratic[np.ix_(left_indices, left_indices)] += left[0]
    quadratic[np.ix_(right_indices, right_indices)] += right[0].conj()
    linear[left_indices] += left[1]
    linear[right_indices] += right[1].conj()
    return quadratic, linear, left[2]+right[2].conjugate()


def project_position_kernel(kernel, active, modes):
    """Bargmann kernel with vacuum occupations on inactive system modes."""
    quadratic, linear, constant = kernel
    # The coherent-state position kernel adds sqrt(2) z q - z^2/2 for
    # each system coordinate. Remaining positions are integrated as given.
    quadratic = quadratic.copy()
    positions = np.arange(2*modes)
    quadratic[positions, positions] += 1.
    coherent = np.eye(len(linear))[:, np.r_[active, modes+active]]*np.sqrt(2)
    solved = solve(quadratic, np.column_stack((linear, coherent)), assume_a="sym")
    bargmann_quad = coherent.T @ solved[:, 1:]-np.eye(coherent.shape[1])
    bargmann_linear = coherent.T @ solved[:, 0]
    vacuum = np.exp(len(linear)*np.log(2*np.pi)/2-0.5*modes*np.log(np.pi)
                    -complex_logdet(quadratic)/2+constant+linear @ solved[:, 0]/2)
    return bargmann_quad, bargmann_linear, vacuum


def projected_cross(covariances, means, projection):
    size, steps, active = projection
    minus, plus = purification_waves(covariances, means)
    quadratic, linear, vacuum = project_position_kernel(cross_positions(plus, minus), active, means.shape[1]//2)
    cross = gaussian_fock_coefficients(quadratic[None], linear[None], np.array([vacuum]), size, steps)[0]
    return cross, wave_overlap(plus, minus)


def integrate_positions(kernel, kept):
    """Integrate the final positions on the continuous Gaussian branch."""
    quadratic, linear, constant = kernel
    block = quadratic[kept:, kept:]
    coupling = quadratic[:kept, kept:]
    internal = linear[kept:]
    solved = solve(block, np.column_stack((coupling.T, internal)), assume_a="sym")
    reduced = quadratic[:kept, :kept]-coupling @ solved[:, :-1]
    return ((reduced+reduced.T)/2, linear[:kept]-coupling @ solved[:, -1],
            constant+len(internal)*np.log(2*np.pi)/2-complex_logdet(block)/2+internal @ solved[:, -1]/2)


def product_position_kernel(left, right):
    """Compose two system kernels by integrating the shared system position."""
    modes = len(left[1])//2
    left_indices = np.r_[0:modes, 2*modes:3*modes]
    right_indices = np.r_[2*modes:3*modes, modes:2*modes]
    quadratic = np.zeros((3*modes, 3*modes), complex)
    linear = np.zeros(3*modes, complex)
    for indices, kernel in ((left_indices, left), (right_indices, right)):
        quadratic[np.ix_(indices, indices)] += kernel[0]
        linear[indices] += kernel[1]
    return integrate_positions((quadratic, linear, left[2]+right[2]), 2*modes)


def product_projection(left, right, projection):
    size, steps, active = projection
    kernel = product_position_kernel(left, right)
    quadratic, linear, vacuum = project_position_kernel(kernel, active, len(kernel[1])//2)
    return gaussian_fock_coefficients(quadratic[None], linear[None], np.array([vacuum]), size, steps)[0]


def complement_products(weights, covariances, means, projection, endpoint_states, cross, with_tail_purity=False):
    """Build the two endpoint matrices Z Z^dagger with every complement mode included."""
    size = projection[0]
    kernels = []
    for pair, displacement in zip(covariances.swapaxes(0, 1), means.swapaxes(0, 1)):
        waves = purification_waves(pair, displacement)
        phase = np.angle(wave_overlap(waves[1], waves[0]))
        phases = (0., -phase)
        entries = []
        for s in range(2):
            row = []
            for t in range(2):
                q, l, c = integrate_positions(cross_positions(waves[s], waves[t]), means.shape[-1])
                row.append((q, l, c+1j*(phases[s]-phases[t])))
            entries.append(row)
        kernels.append(entries)
    projected = ((endpoint_states[0], cross.conj().T), (cross, endpoint_states[1]))
    for t in range(2):
        full = np.empty((2*size, 2*size), complex)
        for s, u in ((0, 0), (0, 1), (1, 1)):
            block = np.zeros((size, size), complex)
            for i, first in enumerate(kernels):
                for j, second in enumerate(kernels):
                    if s == u and j < i:
                        continue
                    term = weights[i]*weights[j]*product_projection(first[s][t], second[t][u], projection)
                    block += term+term.conj().T if s == u and i != j else term
            rows, columns = slice(s*size, (s+1)*size), slice(u*size, (u+1)*size)
            full[rows, columns] = (block+block.conj().T)/2 if s == u else block
            if s != u:
                full[columns, rows] = block.conj().T
        inside = np.vstack((projected[0][t], projected[1][t]))
        if with_tail_purity:
            head_slice = slice(t*size, (t+1)*size)
            mixed_trace = fsum(full[head_slice, head_slice].diagonal().real)
            head_purity = np.vdot(endpoint_states[t], endpoint_states[t]).real
            log_purity, _ = mixture_purity_data(weights, covariances[t], means[t])
            tail_purity = fsum((np.exp(log_purity), -2*mixed_trace, head_purity))
        residual = full-inside @ inside.conj().T
        yield (residual, tail_purity) if with_tail_purity else residual


def aligned_overlap(cross, overlap):
    """Optimize one common block-diagonal unitary on the retained system."""
    outside = overlap-cross.trace()
    return np.linalg.svd(cross, compute_uv=False).sum()+abs(outside), outside


def aligned_distances(weights, covariances, means, projection, component_tails, margin_factors,
                      head_rank=None, include_cross=False):
    """Evaluate outward overlap margins using the same cross operators."""
    rank = projection[0] if head_rank is None else head_rank
    weighted_cross = np.zeros((projection[0], projection[0]), complex)
    weighted_overlap = 0.
    square_margins = 6e-11*margin_factors
    tail_trace_bound = np.zeros_like(square_margins)
    for weight, pair, displacement, tails in zip(weights, covariances.swapaxes(0, 1),
                                                  means.swapaxes(0, 1), component_tails.T):
        cross, overlap = projected_cross(pair, displacement, projection)
        # The invisible phase may be fixed independently in each auxiliary
        # label. The physical block rotation is the same for all labels.
        phase = overlap.conjugate()/abs(overlap) if overlap else 1.
        weighted_cross += weight*phase*cross
        weighted_overlap += weight*abs(overlap)
        # For the tail trace distance alone, each pair can choose its own
        # invisible phase to maximize the complementary vector overlap.
        outside = abs(overlap-cross[:rank, :rank].trace())
        assert outside <= np.sqrt(np.prod(tails))+2e-10
        vector_distance = np.sqrt(np.maximum(tails.sum()-2*outside+square_margins, 0.))
        tail_trace_bound += weight*np.minimum(tails.sum()+4e-12, np.sqrt(tails+2e-12).sum()*vector_distance)
    overlap, outside = aligned_overlap(weighted_cross[:rank, :rank], weighted_overlap)
    assert overlap <= 1+2e-9 and overlap >= weighted_overlap-2e-10
    # Use a common outward margin for the Gaussian quadrature, the cross
    # recurrence and the trace subtraction forming the complementary overlap.
    lower = np.clip(overlap-2e-11*margin_factors, 0., 1.)
    tail_overlap = abs(outside)
    head_overlap = overlap-tail_overlap
    tail_masses = component_tails @ weights
    assert tail_overlap <= np.sqrt(np.prod(tail_masses))+2e-10
    assert head_overlap <= np.sqrt(np.prod(1-tail_masses))+2e-10
    masses = np.array([2-tail_masses.sum(), tail_masses.sum()])
    distance_squared = masses-2*np.array([head_overlap, tail_overlap])
    distances = np.sqrt(np.maximum(distance_squared+square_margins[:, None], 0.))
    cross_for_audit = weighted_cross if rank < projection[0] or include_cross else None
    return np.sqrt((1-lower)*(1+lower)), distances, tail_trace_bound, cross_for_audit


def head_gram(endpoint_states, cross, rank):
    lower, upper = endpoint_states
    # System matrix elements give the conjugate environmental Gram. The
    # alignment unitaries only change head and tail column coordinates.
    return np.block([[lower[:rank, :rank], cross[:rank, :rank].conj().T],
                     [cross[:rank, :rank], upper[:rank, :rank]]])


def head_gradient_search(eigenvalues, rank, tail, gram_margin, weighted_masses, count):
    """Minimize the spectral split bound over thresholds and regularizers."""
    # Weyl monotonicity gives lambda_j(A(t)) <= lambda_j(J J^dagger).
    thresholds = np.geomspace(1e-16, 1e-5, 89)
    low = np.minimum(thresholds[:, None], np.maximum(eigenvalues[-rank:]+gram_margin, 0.))
    low_terms = np.zeros_like(low)
    positive = low > 0.
    low_terms[positive] = low[positive]*(np.log(low[positive])**2+4/np.e**2)
    low_bounds = low_terms.sum(axis=1)
    result = np.full(count, tail)
    for regularizer in np.geomspace(1e-16, 1e-6, 81):
        denominators = eigenvalues+regularizer-gram_margin
        if min(regularizer-gram_margin, denominators[0]) <= 0.:
            continue
        large_bound = weighted_masses(denominators)
        squared = (1+regularizer/thresholds)*large_bound[:, None]+low_bounds
        result = np.minimum(result, squared.min(axis=1))
    return result


def head_band_columns(endpoint_states, cross, rank):
    lower, upper = endpoint_states
    return np.stack((np.vstack((lower[:rank, rank:], cross[:rank, rank:])),
                     np.vstack((cross[rank:, :rank].conj().T, upper[:rank, rank:]))))


def head_gradient_bound(endpoint_states, cross, rank, deep_masses, tail, gram_margin, cross_margin):
    """Bound the squared head gradient using a computed band of the complement."""
    eigenvalues, frame = np.linalg.eigh(head_gram(endpoint_states, cross, rank))
    row_norms = np.linalg.norm(frame.conj().T @ head_band_columns(endpoint_states, cross, rank), axis=2)**2

    def weighted_masses(denominators):
        observed = np.sqrt(np.sum(row_norms/denominators, axis=1))
        observed += cross_margin/np.sqrt(denominators[0])
        return np.array([max(observed**2+deep_masses)])

    return head_gradient_search(eigenvalues, rank, tail, gram_margin, weighted_masses, 1)[0]


def ridge_product_masses(positive_diagonals, eigenvalue_caps, denominators, tail, product_margins):
    """Upper-bound the inverse-weighted product trace with a weak-mode split."""
    inverse = 1/denominators
    strong_masses = np.r_[np.max(np.cumsum((positive_diagonals*inverse)[:, ::-1], axis=1), axis=0)[::-1], 0.]
    strong_errors = np.r_[np.sqrt(np.cumsum(inverse[::-1]**2))[::-1], 0.]
    weak_masses = np.r_[0., tail*np.maximum.accumulate(eigenvalue_caps*inverse)]
    # For the weak columns, ||J P H^-1 P J^dagger|| is bounded by the
    # largest (lambda_estimate + gram_margin) / denominator in that block.
    return np.min(strong_masses+product_margins[:, None]*strong_errors+weak_masses, axis=1)


def product_head_gradient_bounds(endpoint_states, cross, products, tail, gram_margin, product_margins,
                                 band_columns=None):
    """Profile conditional full-complement bounds for Frobenius error allowances."""
    rank = len(cross)
    eigenvalues, frame = np.linalg.eigh(head_gram(endpoint_states, cross, rank))
    diagonals = np.stack([np.einsum("ij,ij->j", frame.conj(), product @ frame).real for product in products])
    positive = np.maximum(diagonals, 0.)
    eigenvalue_caps = np.maximum(eigenvalues+gram_margin, 0.)

    def weighted_masses(denominators):
        return ridge_product_masses(positive, eigenvalue_caps, denominators, tail, product_margins)

    bounds = head_gradient_search(eigenvalues, rank, tail, gram_margin, weighted_masses, len(product_margins))
    thresholds = np.array([1e-6, 1e-8, 1e-10, 1e-12])
    resolved_support = np.stack([np.sum(diagonals[:, eigenvalues > limit]/eigenvalues[eigenvalues > limit], axis=1)
                                 for limit in thresholds])
    diagnostics = dict(negative_diagonal_norm=np.linalg.norm(np.minimum(diagonals, 0.), axis=1).tolist(),
                       support_thresholds=thresholds.tolist(), support_masses=resolved_support.tolist())
    if band_columns is not None:
        band_diagonals = np.linalg.norm(frame.conj().T @ band_columns, axis=2)**2
        diagnostics["outside_band_negative_diagonal_norm"] = np.linalg.norm(
            np.minimum(diagonals-band_diagonals, 0.), axis=1,
        ).tolist()
    return bounds, diagnostics


def check_products():
    basis, _ = low_energy_basis(np.array([1.]), 48)
    candidate, audit = projection_basis(basis[:6]), projection_basis(basis)
    pure = np.broadcast_to(np.eye(2)/2, (2, 2, 2))
    offsets = np.array([[0.3, -0.2], [-0.18, 0.41]])
    minus, plus = purification_waves(pure, offsets)
    forward = integrate_positions(cross_positions(plus, minus), 2)
    backward = integrate_positions(cross_positions(minus, plus), 2)
    expected = gaussian_fock_projection(pure[1:], offsets[1:], *candidate)[0, :-1, :-1]
    np.testing.assert_allclose(product_projection(forward, backward, candidate), expected, atol=2e-14, rtol=0)

    occupation = 0.4
    ratio = occupation/(1+occupation)
    thermal = purification_waves(np.broadcast_to((occupation+0.5)*np.eye(2), pure.shape), np.zeros_like(offsets))[0]
    position = integrate_positions(cross_positions(thermal, thermal), 2)
    exact = np.diag((1-ratio)**2*ratio**(2*np.arange(candidate[0])))
    np.testing.assert_allclose(product_projection(position, position, candidate), exact, atol=2e-14, rtol=0)

    weights = np.array([0.35, 0.65])
    covariance = np.array([[[[0.8, 0.23], [0.23, 0.9]], [[0.74, -0.03], [-0.03, 0.65]]],
                           [[[0.71, -0.08], [-0.08, 0.64]], [[0.91, 0.12], [0.12, 0.79]]]])
    means = np.stack((offsets, -0.6*offsets), axis=1)
    density = np.stack([np.einsum("i,ijk->jk", weights, gaussian_fock_projection(v, m, *audit)[:, :-1, :-1])
                        for v, m in zip(covariance, means)])
    weighted_cross = np.zeros_like(density[0])
    for weight, pair, displacement in zip(weights, covariance.swapaxes(0, 1), means.swapaxes(0, 1)):
        cross, overlap = projected_cross(pair, displacement, audit)
        weighted_cross += weight*cross*overlap.conjugate()/abs(overlap)
    rank = candidate[0]
    block = weighted_cross[:rank, :rank]
    states = density[:, :rank, :rank]
    products, purities = zip(*complement_products(weights, covariance, means, candidate, states, block,
                                                 with_tail_purity=True))
    np.testing.assert_allclose(purities, np.linalg.norm(density[:, rank:, rank:], axis=(1, 2))**2,
                               atol=3e-14, rtol=0)
    band = (np.vstack((density[0, :rank, rank:], weighted_cross[:rank, rank:])),
            np.vstack((weighted_cross[rank:, :rank].conj().T, density[1, :rank, rank:])))
    for product, columns in zip(products, band):
        np.testing.assert_allclose(product, columns @ columns.conj().T, atol=3e-14, rtol=0)
    margins = np.array([0., 1e-17, 1e-15, 2e-13])
    bounds, _ = product_head_gradient_bounds(states, block, products, 1-np.min(states.trace(axis1=1, axis2=2).real),
                                              2e-13, margins)
    assert np.all(np.diff(bounds) >= 0.)

    # Verify the weak-column estimate with an independently computed trace
    # and known Gram and product errors, including near-zero Gram eigenvalues.
    random = np.random.default_rng(331)
    frame, _ = np.linalg.qr(random.normal(size=(8, 8)))
    gram_spectrum = np.geomspace(1e-15, 0.8, 8)
    head = np.sqrt(gram_spectrum)[:, None]*frame.T
    tails = random.normal(size=(2, 8, 3))
    tails *= np.sqrt(1e-5)/np.linalg.norm(tails, axis=(1, 2), keepdims=True)
    exact_gram = head.T @ head
    exact_cross = head.T @ tails
    exact_products = exact_cross @ exact_cross.transpose(0, 2, 1)
    approximate_gram = exact_gram-1e-13*np.eye(8)
    approximate_products = exact_products-2e-15*np.eye(8)
    eigenvalues, vectors = np.linalg.eigh(approximate_gram)
    diagonals = np.maximum(np.einsum("ij,kij->kj", vectors, approximate_products @ vectors), 0.)
    for regularizer in (1e-10, 1e-8, 1e-6):
        upper = ridge_product_masses(diagonals, np.maximum(eigenvalues+2e-13, 0.),
                                     eigenvalues+regularizer-2e-13, 1e-5, np.array([6e-15]))[0]
        factor = gram_spectrum/(gram_spectrum+regularizer)
        exact = max(np.sum(factor*np.linalg.norm(tails, axis=2)**2, axis=1))
        assert exact <= upper <= 1e-5


def block_pinching_radii(distances, tail, head_bound=None):
    """Bound the pinching change along a linear interpolation of purifications."""
    if tail == 0:
        return np.zeros_like(distances)
    # The head log derivative has squared norm at most the tail mass. For
    # the tail derivative a logarithmic estimate is much tighter at small mass.
    rare = np.sqrt(tail)*np.hypot(np.log(np.e+1/tail), 2/np.e)
    head = tail if head_bound is None else min(head_bound, tail)
    return 2*distances*np.array([np.sqrt(head), min(1., rare)])


def check_alignment():
    basis, _ = low_energy_basis(np.array([1.]), 6)
    projection = projection_basis(basis)
    pure = np.eye(2)/2
    means = np.array([[0.3, -0.1], [-0.2, 0.4]])
    cross, overlap = projected_cross(np.stack((pure, pure)), means, projection)
    alpha = (means[:, 0]+1j*means[:, 1])/np.sqrt(2)
    coeffs = np.exp(-abs(alpha[:, None])**2/2)*alpha[:, None]**np.arange(6)/np.sqrt([1, 1, 2, 6, 24, 120])
    direct = np.outer(coeffs[1], coeffs[0].conj())
    phase = overlap/np.exp(-np.sum(abs(alpha)**2)/2+alpha[0].conj()*alpha[1])
    np.testing.assert_allclose(abs(phase), 1., atol=2e-13)
    np.testing.assert_allclose(cross, phase*direct, atol=2e-13, rtol=0)
    vacuum_basis, _ = low_energy_basis(np.array([1.]), 1)
    tails = -np.expm1(-abs(alpha)**2)
    full_distance, block_distances, tail_bound, _ = aligned_distances(
        np.ones(1), np.broadcast_to(pure, (2, 1, 2, 2)), means[:, None],
        projection_basis(vacuum_basis), tails[:, None], np.array([1., 4., 16.]),
    )
    tail_overlap = overlap-cross[0, 0]
    exact_tail_trace = np.sqrt(tails.sum()**2-4*abs(tail_overlap)**2)
    assert np.all((exact_tail_trace-2e-13 <= tail_bound) & (tail_bound <= tails.sum()+5e-12))
    assert np.all(np.diff(full_distance) >= 0.)
    assert np.all(np.diff(block_distances, axis=0) >= 0.)
    assert np.all(np.diff(tail_bound) >= 0.)

    thermal = np.array([[0.8, 0.23], [0.23, 0.9]])
    pair = np.stack((thermal, thermal))
    repeated_means = np.stack((means[0], means[0]))
    cross, overlap = projected_cross(pair, repeated_means, projection)
    rho = gaussian_fock_projection(pair, repeated_means, *projection)[0, :-1, :-1]
    np.testing.assert_allclose(cross, rho, atol=2e-13, rtol=0)
    np.testing.assert_allclose(overlap, 1., atol=2e-13, rtol=0)
    different = np.array([thermal, [[0.71, -0.08], [-0.08, 0.64]]])
    cross, overlap = projected_cross(different, means, projection)
    expected = 1-gaussian_pair_distance(different, means)**2
    np.testing.assert_allclose(abs(overlap)**2, expected, atol=2e-11, rtol=0)

    # The head-only rotation control has nonzero head-tail coherence. The
    # single optimal block unitary restores overlap one without touching the tail.
    purification = np.linalg.cholesky(np.array([[0.51, 0.05, 0.03, 0.], [0.05, 0.37, 0., -0.02],
                                               [0.03, 0., 0.07, 0.], [0., -0.02, 0., 0.05]]))
    rotate = np.eye(4)
    rotate[:2, :2] = [[0.8, -0.6], [0.6, 0.8]]
    cross = rotate @ purification @ purification.T
    overlap, outside = aligned_overlap(cross[:2, :2], cross.trace())
    np.testing.assert_allclose(overlap, 1., atol=2e-14, rtol=0)
    np.testing.assert_allclose(outside, 0.12, atol=2e-14, rtol=0)
    np.testing.assert_array_equal(block_pinching_radii(np.zeros(2), 0.12), np.zeros(2))

    # The differential bound includes noncommuting head and tail spectra.
    from scipy.special import xlogy

    def entropy(matrix):
        eigenvalues = np.maximum(np.linalg.eigvalsh(matrix), 0.)
        return -np.sum(xlogy(eigenvalues, eigenvalues))

    random = np.random.default_rng(224)
    for tail in (1e-6, 0.002, 0.2):
        for _ in range(12):
            vectors = random.normal(size=(2, 2, 3, 3))+1j*random.normal(size=(2, 2, 3, 3))
            vectors[1] = vectors[0]+0.18*vectors[1]
            vectors *= np.sqrt([1-tail, tail])[None, :, None, None]/np.linalg.norm(
                vectors, axis=(-2, -1), keepdims=True,
            )
            matrices = vectors @ vectors.conj().swapaxes(-2, -1)
            conditional = [entropy(head)+entropy(tail_block)-entropy(head+tail_block)
                           for head, tail_block in matrices]
            radius = block_pinching_radii(np.linalg.norm(vectors[1]-vectors[0], axis=(-2, -1)), tail).sum()
            assert abs(conditional[1]-conditional[0]) <= radius+2e-14

    # The head logarithm only samples the tail projected onto its support.
    # A common support from both endpoint heads bounds the entire path.
    vectors = random.normal(size=(2, 2, 6, 2))+1j*random.normal(size=(2, 2, 6, 2))
    vectors[:, 0, 4:] = 0.
    vectors[:, 1, :4] *= 0.02
    tail = 0.01
    vectors *= np.sqrt([1-tail, tail])[None, :, None, None]/np.linalg.norm(
        vectors, axis=(-2, -1), keepdims=True,
    )
    heads = np.concatenate(tuple(vectors[:, 0]), axis=1)
    gram = heads.conj().T @ heads
    cross = heads.conj().T @ vectors[:, 1]
    projected_mass = np.einsum("ijk,ijk->i", cross.conj(), np.linalg.solve(gram, cross)).real
    np.testing.assert_allclose(projected_mass, np.linalg.norm(vectors[:, 1, :4], axis=(1, 2))**2)
    assert projected_mass.max() < 0.01*tail
    full_vectors = np.concatenate(tuple(vectors.swapaxes(0, 1)), axis=2)
    states = full_vectors.conj().swapaxes(1, 2) @ full_vectors
    cross_state = full_vectors[1].conj().T @ full_vectors[0]
    full_bound = head_gradient_bound(states, cross_state, 2, np.zeros(2), tail, 2e-15, 2e-15)
    deep = np.linalg.norm(full_vectors[:, :, -1], axis=1)**2
    band_bound = head_gradient_bound(states[:, :3, :3], cross_state[:3, :3], 2, deep, tail, 2e-15, 2e-15)
    padded_bound = head_gradient_bound(states, cross_state, 2, np.zeros(2), tail, 2e-13, 2e-13)
    assert full_bound < 0.01*tail and full_bound <= min(band_bound, padded_bound) <= tail
    for fraction in (0., 0.25, 0.5, 0.75, 1.):
        head, other = (1-fraction)*vectors[0]+fraction*vectors[1]
        head_matrix = head @ head.conj().T
        combined = head_matrix+other @ other.conj().T
        ah, uh = np.linalg.eigh(head_matrix)
        am, um = np.linalg.eigh(combined)
        log_head = (uh[:, -2:]*np.log(ah[-2:])) @ uh[:, -2:].conj().T
        log_combined = (um[:, -4:]*np.log(am[-4:])) @ um[:, -4:].conj().T
        gradient_squared = np.linalg.norm((log_combined-log_head) @ head)**2
        assert gradient_squared <= min(projected_mass.max(), full_bound)+2e-14
        tail_weights = np.linalg.norm(uh[:, -2:].conj().T @ other, axis=1)**2
        tail_norm = np.linalg.norm(other, ord=2)**2
        factors = np.minimum(1., 4*np.sqrt(tail_norm/ah[-2:]))
        assert gradient_squared <= factors @ tail_weights+2e-14

    # At deficient Gram rank, regularization preserves the bound even when
    # the supplied matrix has a small negative eigenvalue within its allowance.
    states = np.repeat(states[:1], 2, axis=0)
    exact_cross = states[0]
    error = np.eye(len(exact_cross))*1e-14
    clean = head_gradient_bound(states, exact_cross, 2, np.zeros(2), tail, 2e-15, 2e-15)
    perturbed = head_gradient_bound(states, exact_cross+error, 2, np.zeros(2), tail, 2e-14, 2e-15)
    assert 0. < clean <= perturbed <= tail
