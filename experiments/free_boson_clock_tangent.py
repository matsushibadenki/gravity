"""Differentiate Gaussian purifications before removing the retained Fock block."""

import numpy as np
from scipy.linalg import solve, solve_triangular

from free_boson_clock_pinching_alignment import cross_positions, project_position_kernel, purification_waves, wave_overlap


def trace_recurrence(projection):
    """Keep only Fock coefficients on which the projected trace depends."""
    rank, steps, active = projection
    diagonal = np.arange(rank)*(rank+1)
    needed = np.zeros(rank**2, dtype=bool)
    needed[diagonal] = True
    selected_steps = []
    for children, pivots, parents, grandparents, columns, first, second in reversed(steps):
        selected = needed[children]
        if not np.any(selected):
            continue
        step = tuple(array[selected] for array in (children, pivots, parents, grandparents, columns, first, second))
        needed[step[2]] = True
        needed[step[3]] = True  # Zero slots point to the vacuum.
        selected_steps.append(step)
    lookup = np.cumsum(needed)-1
    compact = [(lookup[c], p, lookup[a], lookup[b], k, f, s)
               for c, p, a, b, k, f, s in reversed(selected_steps)]
    return needed.sum(), lookup[diagonal], compact, active


def product_jet(left, right):
    """Product rule in the order value, left, right, mixed."""
    a, a_left, a_right, a_mixed = left
    b, b_left, b_right, b_mixed = right
    return np.stack((a*b, a_left*b+a*b_left, a_right*b+a*b_right,
                     a_mixed*b+a_left*b_right+a_right*b_left+a*b_mixed))


def mixed_fock_trace(quadratic, linear, vacuum, recurrence):
    count, diagonal, steps, _ = recurrence
    coefficients = np.empty((4, count), complex)
    coefficients[:, 0] = vacuum
    for children, pivots, parents, grandparents, columns, first, second in steps:
        paired = product_jet(quadratic[:, pivots[:, None], columns], coefficients[:, grandparents])
        coefficients[:, children] = (product_jet(linear[:, pivots], coefficients[:, parents])*first
                                     + (paired*second).sum(axis=2))
    return coefficients[3, diagonal].sum()


def tangent_projection(wave, slope, recurrence):
    """Trace the analytic mixed derivative of the projected Gaussian kernel."""
    _, _, _, active = recurrence
    modes = len(wave[1])//2
    kernel = cross_positions(wave, wave)
    base_quad, base_linear, vacuum = project_position_kernel(kernel, active, modes)
    quadratic, linear, _ = kernel
    indices = np.arange(2*modes)
    quadratic[indices, indices] += 1.
    coherent = np.eye(len(linear))[:, np.r_[active, modes+active]]*np.sqrt(2)
    inverse = solve(quadratic, np.eye(len(linear)), assume_a="sym")
    center, directions = inverse @ linear, inverse @ coherent
    zero = (np.zeros_like(slope[0]), np.zeros_like(slope[1]), 0.)
    partials = []
    for direction in (cross_positions(slope, zero), cross_positions(zero, slope)):
        a, b, c = direction
        shifted_linear = b-a @ center
        shifted_directions = -a @ directions
        constant = c+b @ center-(center @ a @ center+np.einsum("ij,ji->", inverse, a))/2
        partials.append((directions.T @ shifted_directions, directions.T @ shifted_linear,
                         constant, shifted_linear, shifted_directions, inverse @ a))
    left, right = partials
    mixed_directions = left[4].T @ inverse @ right[4]
    mixed_linear = left[4].T @ inverse @ right[3]+right[4].T @ inverse @ left[3]
    mixed_constant = np.einsum("ij,ji->", left[5], right[5])/2+left[3] @ inverse @ right[3]
    return mixed_fock_trace(
        np.stack((base_quad, left[0], right[0], mixed_directions+mixed_directions.T)),
        np.stack((base_linear, left[1], right[1], mixed_linear)),
        vacuum*np.array([1., left[2], right[2], mixed_constant+left[2]*right[2]]), recurrence,
    )


def gaussian_tangent(left, right, fraction):
    """Normalized affine Gaussian and horizontal tangent at one point."""
    a_slope, b_slope = right[0]-left[0], right[1]-left[1]
    a, b = left[0]+fraction*a_slope, left[1]+fraction*b_slope
    root = np.linalg.cholesky(a.real)
    covariance = solve(a.real, np.eye(len(b))/2, assume_a="pos")
    center = 2*covariance @ b.real
    constant = (2*np.log(root.diagonal()).sum()-len(b)*np.log(np.pi))/4-center @ b.real/2
    c_slope = (center @ a_slope @ center+np.einsum("ij,ji->", a_slope, covariance))/2-b_slope @ center
    centered_linear = b_slope-a_slope @ center
    quadratic = a_slope @ covariance
    speed_squared = (centered_linear.conj() @ covariance @ centered_linear
                     +np.einsum("ij,ji->", quadratic.conj(), quadratic)/2).real
    return (a, b, constant), (a_slope, b_slope, c_slope), speed_squared


def speed_cap(left, right):
    """Uniform bound on the squared horizontal speed in midpoint-whitened coordinates."""
    midpoint = (left[0].real+right[0].real)/2
    root = np.linalg.cholesky(midpoint)
    center = solve(midpoint, (left[1].real+right[1].real)/2, assume_a="pos")
    a_slope = right[0]-left[0]
    b_slope = solve_triangular(root, right[1]-left[1]-a_slope @ center, lower=True)
    whitened = solve_triangular(root, a_slope, lower=True)
    whitened = solve_triangular(root, whitened.T, lower=True).T
    floor = 1-np.max(abs(np.linalg.eigvalsh(whitened.real)))/2
    assert floor > 0.
    quadratic_norm = np.linalg.norm(whitened)
    linear_cap = np.linalg.norm(b_slope)+quadratic_norm*np.linalg.norm(b_slope.real)/(2*floor)
    return linear_cap**2/(2*floor)+quadratic_norm**2/(8*floor**2)


def tail_tangent_distances(left, right, recurrence, panels, margins, target_phase=None):
    """Bound the complement distance along the horizontal Gaussian path."""
    maximum_speed_squared = speed_cap(left, right)
    # The tangent polynomial is centered and quadratic. Wick's formula bounds
    # its fourth moment by 15 times the squared second moment (also for complex
    # polynomials by the triangle inequality). The gauge derivative adds 2.
    acceleration = (np.sqrt(15)+2)*maximum_speed_squared
    distances = []
    phase_errors = []
    for count in panels:
        speeds = []
        horizontal_phases = []
        for midpoint in (np.arange(count)+0.5)/count:
            wave, slope, full = gaussian_tangent(left, right, midpoint)
            assert -2e-14 <= full <= maximum_speed_squared*(1+1e-10)+2e-14
            projected = tangent_projection(wave, slope, recurrence)
            assert abs(projected.imag) <= 2e-10*max(maximum_speed_squared, 1e-15)
            squared = full-projected.real
            assert squared >= -2e-9*max(maximum_speed_squared, 1e-15)
            speeds.append(np.sqrt(np.clip(squared+margins*maximum_speed_squared, 0., maximum_speed_squared)))
            horizontal_phases.append(slope[2].imag)
        distances.append(np.minimum(np.mean(speeds, axis=0)+acceleration/(4*count), np.sqrt(maximum_speed_squared)))
        if target_phase is not None:
            angle = abs(np.angle(np.exp(1j*(target_phase-np.mean(horizontal_phases)))))
            phase_errors.append(min(angle+maximum_speed_squared/(2*count)+2e-12, 2.))
    return np.minimum.accumulate(distances, axis=0), np.minimum.accumulate(phase_errors)


def tangent_tail_profile(weights, covariances, means, component_tails, recurrence, panels, margins, align=False):
    """Sum per-label trace bounds and optionally keep the shared block alignment."""
    bound = np.zeros((len(panels), len(margins)))
    vector_squared = np.zeros_like(bound)
    for weight, pair, displacement, tails in zip(weights, covariances.swapaxes(0, 1),
                                                  means.swapaxes(0, 1), component_tails.T):
        left, right = purification_waves(pair, displacement)
        real_left, real_right = (*left[:2], left[2].real), (*right[:2], right[2].real)
        phase = -np.angle(wave_overlap(real_right, real_left)) if align else None
        distance, phase_error = tail_tangent_distances(left, right, recurrence, panels, margins, phase)
        bound += weight*np.minimum(tails.sum(), np.sqrt(tails).sum()*distance)
        if align:
            # A phase chosen from the full overlap matches the common head
            # alignment. The tail rotation can be the identity for all labels.
            fixed_phase = np.minimum(distance+np.sqrt(tails[1])*phase_error[:, None], np.sqrt(tails).sum())
            vector_squared += weight*fixed_phase**2
    return bound, np.sqrt(vector_squared) if align else None


def check_tangent():
    """Compare with a coherent-state derivative and an exact endpoint distance."""
    from scipy.special import factorial

    from free_boson_clock_joint_loss import low_energy_basis, projection_basis
    from free_boson_clock_pinching_alignment import projected_cross

    basis, _ = low_energy_basis(np.array([1.]), 6)
    projection = projection_basis(basis)
    recurrence = trace_recurrence(projection)
    alpha = np.array([0.497, 0.503])
    means = np.column_stack((np.sqrt(2)*alpha, np.zeros(2)))
    pure = np.broadcast_to(np.eye(2)/2, (2, 2, 2))
    left, right = purification_waves(pure, means)
    numbers = np.arange(len(basis))
    fraction = 0.31
    wave, slope, full = gaussian_tangent(left, right, fraction)
    point = (1-fraction)*alpha[0]+fraction*alpha[1]
    coefficients = np.exp(-point**2/2)*point**numbers/np.sqrt(factorial(numbers))
    expected = np.sum((np.diff(alpha)[0]*(numbers/point-point)*coefficients)**2)
    np.testing.assert_allclose(full, np.diff(alpha)[0]**2, atol=1e-15, rtol=0)
    np.testing.assert_allclose(tangent_projection(wave, slope, recurrence), expected, atol=2e-15, rtol=0)
    cross, overlap = projected_cross(pure, means, projection)
    amplitudes = np.exp(-alpha[:, None]**2/2)*alpha[:, None]**numbers/np.sqrt(factorial(numbers))
    masses = 1-(amplitudes**2).sum(axis=1)
    exact = np.sqrt(masses.sum()-2*abs(overlap-cross.trace()))
    bounds, phases = tail_tangent_distances(left, right, recurrence, (1, 4, 16, 128), np.array([2e-12, 2e-10]), 0.)
    assert np.all(bounds >= exact-2e-12)
    assert bounds[-1, 0] < 1.02*exact
    assert phases[-1] <= phases[0]

    means[:, 1] = [0.23, 0.24]
    alpha = (means[:, 0]+1j*means[:, 1])/np.sqrt(2)
    amplitudes = np.exp(-abs(alpha[:, None])**2/2)*alpha[:, None]**numbers/np.sqrt(factorial(numbers))
    masses = 1-(abs(amplitudes)**2).sum(axis=1)
    cross, overlap = projected_cross(pure, means, projection)
    fixed = ((overlap-cross.trace())*overlap.conjugate()/abs(overlap)).real
    exact = np.sqrt(masses.sum()-2*fixed)
    _, vectors = tangent_tail_profile(np.ones(1), pure[:, None], means[:, None], masses[:, None],
                                      recurrence, (4, 16, 32), np.array([2e-12]), align=True)
    assert np.all(vectors >= exact-2e-12)


def check_tangent_high_precision():
    """Independent mixed-overlap derivatives in a correlated complex Gaussian."""
    import mpmath as mp

    from free_boson_clock_joint_loss import low_energy_basis, projection_basis

    left = (np.array([[1.2+0.21j, 0.17-0.11j], [0.17-0.11j, 0.8-0.31j]]),
            np.array([0.13+0.30j, -0.23+0.17j]), 0.)
    right = (left[0]+np.array([[0.02-0.08j, -0.03+0.02j], [-0.03+0.02j, 0.06j]]),
             left[1]+np.array([-0.08+0.015j, 0.05-0.02j]), 0.)
    wave, slope, full = gaussian_tangent(left, right, 0.37)
    with mp.workdps(65):
        a, b = mp.matrix(wave[0].tolist()), mp.matrix(wave[1].tolist())
        da, db = mp.matrix(slope[0].tolist()), mp.matrix(slope[1].tolist())

        def parameters(t):
            quadratic, linear = a+t*da, b+t*db
            real = mp.matrix([[mp.re(quadratic[i, j]) for j in range(2)] for i in range(2)])
            shift = mp.matrix([mp.re(x) for x in linear])
            constant = (mp.log(mp.det(real))-2*mp.log(mp.pi))/4-(shift.T*mp.lu_solve(real, shift))[0]/2
            return quadratic, linear, constant+mp.j*t*mp.mpf(slope[2].imag)

        def gaussian_integral(matrix, vector, constant):
            return (2*mp.pi)**(mp.mpf(len(vector))/2)*mp.exp(
                constant+(vector.T*mp.lu_solve(matrix, vector))[0]/2,
            )/mp.sqrt(mp.det(matrix))

        def overlap(s, t, external=None):
            l, r = parameters(s), parameters(t)
            if external is None:
                return gaussian_integral(l[0]+r[0].conjugate(), l[1]+r[1].conjugate(), l[2]+mp.conj(r[2]))
            matrix, vector = mp.diag([1, 1, 0]), mp.matrix(3, 1)
            for indices, q, p in (((0, 2), l[0], l[1]), ((1, 2), r[0].conjugate(), r[1].conjugate())):
                for i, row in enumerate(indices):
                    vector[row] += p[i]
                    for j, column in enumerate(indices):
                        matrix[row, column] += q[i, j]
            z, w = external
            vector[0] += mp.sqrt(2)*z
            vector[1] += mp.sqrt(2)*w
            return gaussian_integral(matrix, vector, l[2]+mp.conj(r[2])-(z*z+w*w+mp.log(mp.pi))/2)

        full_reference = mp.diff(overlap, (mp.mpf(0),)*2, (1, 1))
        projected_reference = 0.
        for occupation in range(3):
            projected_reference += mp.diff(lambda s, t, z, w: overlap(s, t, (z, w)), (mp.mpf(0),)*4,
                                           (1, 1, occupation, occupation))/mp.factorial(occupation)
            basis, _ = low_energy_basis(np.array([1.]), occupation+1)
            projected = tangent_projection(wave, slope, trace_recurrence(projection_basis(basis))).real
            np.testing.assert_allclose([full, projected, full-projected], [
                float(mp.re(full_reference)), float(mp.re(projected_reference)),
                float(mp.re(full_reference-projected_reference)),
            ], atol=3e-16, rtol=0)
