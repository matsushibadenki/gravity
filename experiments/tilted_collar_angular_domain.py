"""Tilted spherical cap constraints and a vacuum test for the Dirichlet annulus."""

import numpy as np
from numpy.polynomial.chebyshev import chebder, chebfit, chebval
from scipy.linalg import eig, null_space
from scipy.optimize import root, brentq
from scipy.special import spherical_jn, spherical_yn

from curved_collar_angular_domain import orbital_basis
from curved_collar_boundary_domain import normalized_rows, radial_basis


HALF_WIDTH = 1 / 8
CAP_TIMES = (-0.175, 0.175)


def radial_pair(r, omega, degree):
    """Radial wave functions for a Cartesian component, with their derivatives."""
    z = omega * np.asarray(r)
    functions = (spherical_jn, spherical_yn)
    values = np.stack([fn(degree, z) for fn in functions], axis=-1)
    slopes = omega * np.stack([fn(degree, z, True) for fn in functions], axis=-1)
    return values, slopes


def master_pencil(walls, omega, odd):
    r = np.asarray(walls)
    value, slope = radial_pair(r, omega, 2)
    boundary = 2 if odd else (4 - (omega * r)**2)[:, None]
    return r[:, None] * slope + boundary * value


def wall_spectrum_fem(walls, cells):
    """Independent weak pencil for the even quadrupole, including signed wall terms."""
    nodes = np.linspace(*walls, cells + 1)
    h = nodes[1] - nodes[0]
    mass = np.zeros((cells + 1, cells + 1))
    stiffness = np.zeros_like(mass)
    element_mass = h * np.array([[2., 1.], [1., 2.]]) / 6
    element_gradient = np.array([[1., -1.], [-1., 1.]]) / h
    for i, midpoint in enumerate((nodes[1:] + nodes[:-1]) / 2):
        cell = slice(i, i + 2)
        mass[cell, cell] += element_mass
        stiffness[cell, cell] += element_gradient + 6 * element_mass / midpoint**2
    for i, sign, radius in ((0, -1, walls[0]), (-1, 1, walls[1])):
        mass[i, i] += sign * radius
        stiffness[i, i] += sign * 3 / radius
    return eig(stiffness, mass, right=False), np.linalg.eigvalsh(mass)[0]


def unstable_frequency(walls):
    eigenvalues, min_mass = wall_spectrum_fem(walls, 48)
    candidates = eigenvalues[eigenvalues.imag > 1e-6]
    assert len(candidates) == 1 and min_mass < 0
    guess = np.sqrt(candidates[0])

    def determinant(x):
        value = np.linalg.det(master_pencil(walls, complex(*x), False))
        return [value.real, value.imag]

    answer = root(determinant, [guess.real, guess.imag], tol=1e-10)
    np.testing.assert_allclose(answer.fun, 0., rtol=0, atol=1e-9)
    omega = complex(*answer.x)
    assert omega.real > 0 and omega.imag > 1e-3
    errors = []
    for cells in (24, 48, 96):
        values, min_mass = wall_spectrum_fem(walls, cells)
        assert min_mass < 0
        errors.append(np.min(np.abs(values - omega**2)))
    assert errors[2] < errors[1] / 3 and errors[1] < errors[0] / 3
    return omega


def stable_frequencies(walls, odd, count):
    width = walls[1] - walls[0]
    return [brentq(lambda w: np.linalg.det(master_pencil(walls, w, odd)),
                   (j - .4) * np.pi / width, (j + .4) * np.pi / width, xtol=1e-12)
            for j in range(1, count + 1)]


def master_solution(walls, omega, odd):
    row = master_pencil(walls, omega, odd)[0]
    coeff = np.array([-row[1], row[0]]) / np.linalg.norm(row)
    np.testing.assert_allclose(master_pencil(walls, omega, odd) @ coeff, 0., rtol=0, atol=1e-10)

    def trace(r):
        value, slope = radial_pair(r, omega, 2)
        phi = r * (value @ coeff)
        phi_prime = (value + r[:, None] * slope) @ coeff
        phi_second = (6 / r**2 - omega**2) * phi
        if odd:
            radial = np.zeros_like(phi)
            mixed = phi / r**2
            shear = (phi_prime / r + phi / r**2) / 2
        else:
            radial = phi / r**3
            mixed = phi_prime / (6 * r**2)
            shear = ((phi_second / r + phi_prime / r**2) / 6 - radial / 2) / 2
        return radial, mixed, shear

    return trace


def cap_derivative(values):
    """Differentiate along a cap, whose nodes are in increasing radial order."""
    x = -np.cos(np.pi * np.arange(len(values)) / (len(values) - 1))
    coeff = chebfit(x, values, len(x) - 1)
    return chebval(x, chebder(coeff)).T / HALF_WIDTH


def quadrupole_cap_rows(radius, beta, metric, chi_dot, odd):
    """Eliminate the independent tangential and normal cap maps from its pullback."""
    a, b, e, radial, mixed, angular, shear = metric
    tangent = -radius * shear / 2
    z = tangent - radius * (mixed + beta * e + cap_derivative(tangent))
    if odd:
        return z / radius
    displacement = (-radius * angular + 6 * tangent) / 2
    radial_row = radial + 2 * beta * b + beta**2 * a + 2 * cap_derivative(z)
    cap_slope = (cap_derivative(z) - (1 + beta**2) * cap_derivative(displacement)) / beta
    joint = cap_slope + (1 + beta**2) * chi_dot + b + beta * (a - radial) / 2
    return np.r_[radial_row, joint[[0, -1]]]


def spatial_ghost_basis(radius, ell, omega=None):
    """Harmonic spatial polars with the time dependence exp(omega*t)."""
    radius = np.asarray(radius)
    walls = (radius[0], radius[-1])
    degrees, directions = orbital_basis(ell, 1, False, 8)
    blocks, derivatives = [], []
    for i, degree in enumerate(degrees):
        if omega is None:
            value, slope = (np.stack(v) for v in zip(*(radial_basis(r, walls, 0., degree) for r in radius)))
        else:
            value, slope = radial_pair(radius, omega, degree)
        blocks.append(value[:, None, :] * directions[None, :, i, None])
        derivatives.append(slope[:, None, :] * directions[None, :, i, None])
    return np.concatenate(blocks, axis=2), np.concatenate(derivatives, axis=2)


def spatial_ghost_for_section(radius, ell, omega, wall_values, section):
    radial_frequency = -omega if omega is not None and omega.real < 0 else omega
    basis, slopes = spatial_ghost_basis(radius, ell, radial_frequency)
    normal = basis if section == "position" else 2 * slopes
    boundary = np.vstack((normal[[0, -1], 0], basis[[0, -1], 1]))
    rhs = np.r_[wall_values, 0, 0]
    assert np.linalg.svd(normalized_rows(boundary), compute_uv=False)[-1] > 1e-8
    coefficients = np.linalg.solve(boundary, rhs)
    np.testing.assert_allclose(boundary @ coefficients, rhs, rtol=0, atol=1e-10)
    return basis @ coefficients, slopes @ coefficients


def quadrupole_cap_column(radius, center, beta, odd, omega, modes, section):
    radial, mixed, shear = modes
    zero = np.zeros(len(radius))
    chi = radius * radial / 4
    h = np.array((zero, zero, zero, radial, mixed, -radial / 2, shear))
    if not odd and section is not None:
        trace = chi if section == "position" else -radial
        value, slope = spatial_ghost_for_section(radius, 2, omega, trace[[0, -1]], section)
        v, w = value.T
        dv, dw = slope.T
        h += np.array((zero, omega * v, omega * w, 2 * dv, dw + (v - w) / radius,
                       (2 * v - 6 * w) / radius, 2 * w / radius))
        chi = chi - v
        section_data = chi if section == "position" else h[3]
        np.testing.assert_allclose(section_data[[0, -1]], 0., atol=1e-11, rtol=0)
        np.testing.assert_allclose(h[[2, 6]][:, [0, -1]], 0., atol=1e-11, rtol=0)
        np.testing.assert_allclose((h[5] + 2 * chi / radius)[[0, -1]], 0., atol=1e-11, rtol=0)
    rows = []
    for c in CAP_TIMES:
        time = c + beta * (radius - center)
        factor = np.exp(omega * time)
        rows.append(quadrupole_cap_rows(radius, beta, h * factor, omega * chi * factor, odd))
    return np.concatenate(rows)


def quadrupole_matrix(center, beta, odd, frequencies, nodes, section=None):
    radius = center - HALF_WIDTH * np.cos(np.pi * np.arange(nodes) / (nodes - 1))
    walls = (radius[0], radius[-1])
    columns = []
    for omega in frequencies:
        modes = master_solution(walls, omega, odd)(radius)
        scale = np.linalg.norm(modes)
        modes = tuple(entry / scale for entry in modes)
        forward = quadrupole_cap_column(radius, center, beta, odd, omega, modes, section)
        backward = quadrupole_cap_column(radius, center, beta, odd, -omega, modes, section)
        for column in ((forward + backward) / 2, (forward - backward) / 2):
            columns.append(column.real)
            if np.imag(omega):
                columns.append(column.imag)
    return np.stack(columns, axis=1)


def dipole_matrix(center, beta, odd, nodes):
    """Include independent wall frames and the dipole vacuum curvature probes."""
    r = center - HALF_WIDTH * np.cos(np.pi * np.arange(nodes) / (nodes - 1))
    rw = r[[0, -1]]
    if odd:
        # One stationary spin, two wall angles, and one integration constant per cap.
        spin, *rest = np.eye(5)
        wall, caps = np.array(rest[:2]), np.array(rest[2:])
        rows = []
        for c, alpha in zip(CAP_TIMES, caps):
            t = c + beta * (rw - center)
            wall_map = rw[:, None] * wall - (t / rw**2)[:, None] * spin
            cap_map = rw[:, None] * alpha + (beta / (2 * rw))[:, None] * spin
            rows.extend(cap_map - wall_map)
        return np.stack(rows), 1

    # h_tt=A Y, h_ij=-A delta_ij Y, with A=a r+b/r**2. Each wall retains
    # two frame constants. Each cap has two integration constants.
    a, b, *frames = np.eye(10)
    potential = r[:, None] * a + r[:, None]**-2 * b
    potential_prime = a - 2 * r[:, None]**-3 * b
    wall_u, wall_w, cap_origin, cap_slope = (np.array(frames[i:i + 2]) for i in (0, 2, 4, 6))
    rows = []
    for c, origin, slope in zip(CAP_TIMES, cap_origin, cap_slope):
        t = (c + beta * (rw - center))[:, None]
        tangent = origin + r[:, None] * slope + (beta**2 - 1) * (r[:, None]**2 * a + r[:, None]**-1 * b) / 4
        tangent_prime = slope + (beta**2 - 1) * (2 * r[:, None] * a - r[:, None]**-2 * b) / 4
        tangent_second = (beta**2 - 1) * potential / (2 * r[:, None])
        u = (-r[:, None] * tangent_prime - r[:, None] * potential / 2) / beta
        v_prime = tangent_prime + (potential + r[:, None] * potential_prime) / 2
        u_prime = (-tangent_prime - r[:, None] * tangent_second
                   - (potential + r[:, None] * potential_prime) / 2) / beta
        wall_time = wall_u - potential[[0, -1]] * t / 2
        wall_tangent = wall_w - wall_u * t / rw[:, None] + potential[[0, -1]] * t**2 / (4 * rw[:, None])
        chi_dot = -wall_time / rw[:, None]
        angle = (u_prime - beta * v_prime)[[0, -1]] + (1 + beta**2) * chi_dot + beta * potential[[0, -1]]
        rows.extend((tangent[[0, -1]] - wall_tangent, u[[0, -1]] - wall_time, angle))
    return np.vstack(rows), 3


def dipole_coordinate_modes(center, beta, odd):
    """One common rotation, or a translation, time-space rotation and flat chart change."""
    if odd:
        return np.array([[0., 1., 1., 1., 1.]]).T
    walls = center + HALF_WIDTH * np.array([-1., 1.])
    offsets = np.array(CAP_TIMES) - beta * center
    translation = np.r_[0, 0, 0, 0, 1, 1, 1, 1, 0, 0]
    rotation = np.r_[0, 0, -walls, 0, 0, offsets, beta, beta]
    chart = np.r_[1, 0, 0, 0, -walls**2 / 4, offsets**2 / 4, beta * offsets / 2]
    return np.column_stack((translation, rotation, chart))


def check_dipole_sections(center, beta, nodes):
    """Lift all even dipole columns into both sections, including affine and quadratic time."""
    radius = center - HALF_WIDTH * np.cos(np.pi * np.arange(nodes) / (nodes - 1))
    walls = radius[[0, -1], None]
    a, b, u_in, u_out, w_in, w_out, *_ = np.eye(10)
    potential = walls * a + walls**-2 * b
    chi_coefficients = np.stack((np.stack((w_in, w_out)) + walls * potential / 2,
                                 -np.stack((u_in, u_out)) / walls, potential / (4 * walls)))
    basis, slopes = spatial_ghost_basis(radius, 1)
    degrees = orbital_basis(1, 1, False, 8)[0]
    powers = np.ravel(np.column_stack((degrees, -degrees - 1)))
    radial = radius[:, None, None]
    particular = -radial**2 * basis / (2 * powers + 3)
    particular_slope = -(radial**2 * slopes + 2 * radial * basis) / (2 * powers + 3)
    ends = [0, -1]
    for section in ("position", "metric"):
        normal = basis if section == "position" else 2 * slopes
        part_normal = particular if section == "position" else 2 * particular_slope
        bc = np.vstack((normal[ends, 0], basis[ends, 1]))
        part_bc = np.vstack((part_normal[ends, 0], particular[ends, 1]))
        targets = chi_coefficients if section == "position" else np.stack((potential, 0 * potential, 0 * potential))
        rhs = np.concatenate((targets, np.zeros_like(targets)), axis=1)
        linear, quadratic = np.linalg.solve(bc, rhs[1:])
        constant = np.linalg.solve(bc, rhs[0] - part_bc @ quadratic)
        np.testing.assert_allclose(bc @ constant + part_bc @ quadratic, rhs[0], rtol=0, atol=1e-11)
        np.testing.assert_allclose(bc @ linear, rhs[1], rtol=0, atol=1e-11)
        np.testing.assert_allclose(bc @ quadratic, rhs[2], rtol=0, atol=1e-11)
        for c in CAP_TIMES:
            time = (c + beta * (radius - center))[:, None, None]
            f = constant + time * linear + time**2 * quadratic
            v, w = (np.einsum("rij,rjk->irk", basis, f) + (particular @ quadratic).transpose(1, 0, 2))
            vt, wt = np.einsum("rij,rjk->irk", basis, linear + 2 * time * quadratic)
            vr, wr = (np.einsum("rij,rjk->irk", slopes, f) + (particular_slope @ quadratic).transpose(1, 0, 2))
            r = radius[:, None]
            induced_rr = 2 * (vr + beta * vt) - 2 * cap_derivative(v)
            induced_rA = wr + (v - w) / r + beta * wt - cap_derivative(w) - (v - w) / r
            induced_sphere = (2 * v - 2 * w) / r + (-2 * v + 2 * w) / r
            angle = beta * cap_derivative(v) - (1 + beta**2) * vt + vt - beta * vr
            np.testing.assert_allclose(np.vstack((induced_rr, induced_rA, induced_sphere, angle[ends], w[ends])),
                                       0., rtol=0, atol=1e-9)


def check():
    frequencies, diagnostics = {}, []
    for center in (1.4, 3., 10.):
        walls = (center - HALF_WIDTH, center + HALF_WIDTH)
        frequencies[center] = unstable_frequency(walls)
    for center in (1.4, 3.):
        walls = (center - HALF_WIDTH, center + HALF_WIDTH)
        for beta in (.25, -.4):
            for odd in (False, True):
                for nodes, count in ((17, 2), (25, 2), (33, 3)):
                    dipole, expected = dipole_matrix(center, beta, odd, nodes)
                    kernel = null_space(normalized_rows(dipole), rcond=1e-9)
                    assert kernel.shape[1] == expected
                    curvature_slot = 0 if odd else 1
                    np.testing.assert_allclose(kernel[curvature_slot], 0., rtol=0, atol=1e-9)
                    coordinate_modes = dipole_coordinate_modes(center, beta, odd)
                    assert np.linalg.matrix_rank(coordinate_modes) == expected
                    np.testing.assert_allclose(normalized_rows(dipole) @ coordinate_modes, 0., rtol=0, atol=1e-11)
                    waves = stable_frequencies(walls, odd, count)
                    if not odd:
                        waves.insert(0, frequencies[center])
                        check_dipole_sections(center, beta, nodes)
                    quad = quadrupole_matrix(center, beta, odd, waves, nodes)
                    cross = quad[:nodes, 0] - quad[len(quad)//2:len(quad)//2 + nodes, 0]
                    mixing = np.linalg.norm(cross) / np.linalg.norm(np.r_[quad[:nodes, 0], quad[len(quad)//2:len(quad)//2 + nodes, 0]])
                    assert mixing > 1e-4
                    errors = []
                    for section in ("position", "metric"):
                        candidate = quadrupole_matrix(center, beta, odd, waves, nodes, section)
                        relative = np.linalg.norm(candidate - quad, axis=0) / np.linalg.norm(quad, axis=0)
                        errors.append(np.max(relative))
                    assert max(errors) < 1e-7
                    scaled = normalized_rows(quad / np.linalg.norm(quad, axis=0))
                    minimum = np.linalg.svd(scaled, compute_uv=False)[-1]
                    assert minimum > 1e-8
                    diagnostics.append((mixing, max(errors), minimum))
    return frequencies, np.array(diagnostics)


if __name__ == "__main__":
    frequencies, diagnostics = check()
    for radius, omega in frequencies.items():
        print(f"r_mid={radius:g} even quadrupole omega={omega.real:.9f}+{omega.imag:.9f}i")
    print(f"Minimum reflection mixing {min(diagnostics[:, 0]):.3e}")
    print(f"Maximum gauge row difference {max(diagnostics[:, 1]):.3e}")
    print(f"Minimum normalized quadrupole singular value {min(diagnostics[:, 2]):.3e}")
