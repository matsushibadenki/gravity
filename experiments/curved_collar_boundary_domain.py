"""Finite-collar metric, embedding and ghost kernel at zero spectral parameter."""

import numpy as np
from scipy.special import spherical_in, spherical_kn


def radial_basis(radius, walls, wave, degree, planar=False):
    """Two independent harmonic radial solutions and their radial derivatives."""
    inner, outer = walls
    if planar:
        values = np.exp(wave*np.array([radius-outer, inner-radius]))
        return values, wave*values*np.array([1., -1.])
    if wave == 0:
        powers = np.array([degree, -degree-1])
        values = np.array([radius/outer, radius/inner])**powers
        return values, powers*values/radius
    scales = np.array([spherical_in(degree, wave*outer), spherical_kn(degree, wave*inner)])
    values = np.array([spherical_in(degree, wave*radius), spherical_kn(degree, wave*radius)])/scales
    derivative = wave*np.array([spherical_in(degree, wave*radius, derivative=True),
                                spherical_kn(degree, wave*radius, derivative=True)])/scales
    return values, derivative


def metric_traces(radius, walls, wave, planar=False):
    """Rows for A=h_tt, B=h_tr, R=h_rr, and S=h_angular in an orthonormal angular frame."""
    values, slopes = np.zeros((4, 10)), np.zeros((4, 10))
    for mode, degree in enumerate((0, 1, 0, 2)):
        slots = slice(2*mode, 2*mode+2)
        values[mode, slots], slopes[mode, slots] = radial_basis(radius, walls, wave, degree, planar)
    # The independent Cartesian scalar and spin-two amplitudes are C,D.
    # Their radial and angular projections are R=C+2D/3 and S=C-D/3.
    for table in (values, slopes):
        scalar, spin_two = table[2:].copy()
        table[2] = scalar+2*spin_two/3
        table[3] = scalar-spin_two/3
    return values, slopes


def wall_rows(face, walls, wave, planar=False):
    radius = walls[face]
    (a, b, radial, angular), (da, db, dr, ds) = metric_traces(radius, walls, wave, planar)
    chi = np.eye(10)[8+face]/wave
    curvature = 0. if planar else 1/radius
    induced = np.stack((a, angular+2*curvature*chi))
    gauge = np.stack((db+2*curvature*b+wave*(radial+2*angular-a)/2,
                      wave*b+dr+2*curvature*(radial-angular)-(da+dr+2*ds)/2))/wave
    # The mixed extrinsic-curvature variations use the plus-r normal.
    temporal_k = da/2-wave*b+wave**2*chi
    angular_k = ds/2-curvature*radial/2-curvature**2*chi
    # Per unit background induced volume, with the Einstein coupling removed.
    shape_momentum = 2*curvature**2*(induced[0]+2*induced[1])+8*curvature*(temporal_k+angular_k)
    return np.vstack((induced, gauge)), radial, shape_momentum, temporal_k+2*angular_k


def cap_rows(walls, wave, planar=False):
    """Fixed cap metric up to its radial map, with the same corner intersections."""
    if planar:
        # On the plane the tangential cap scale is fixed, while its radial
        # coordinate map has one constant. Match its two endpoint values to chi.
        inner, outer = walls
        angular = [metric_traces(r, walls, wave, True)[0][3] for r in walls]
        midpoint_radial = metric_traces((inner+outer)/2, walls, wave, True)[0][2]
        integral = 2*np.sinh(wave*(outer-inner)/2)*midpoint_radial/wave
        corner = (np.eye(10)[9]-np.eye(10)[8])/wave+integral/2
        return np.vstack((*angular, wave*corner))
    rows = []
    for radius in np.linspace(*walls, 9):
        (_, _, radial, angular), (_, _, _, ds) = metric_traces(radius, walls, wave)
        # The fixed angular metric determines the cap map as -r*S/2.
        # Its radial pullback then gives R-(r*S)'=0.
        rows.append(radial-angular-radius*ds)
    return np.stack(rows)


def normal_ghost_lift(walls, wave, planar=False):
    """Lift the two radial harmonic ghost solutions to the metric and wall coordinates."""
    lift = np.zeros((10, 2))
    values, slopes = zip(*(radial_basis(r, walls, wave, 1, planar) for r in walls))
    values, slopes = np.array(values)/wave, np.array(slopes)/wave
    lift[8:] = -wave*values
    angular = np.zeros_like(values) if planar else 2*values/np.array(walls)[:, None]
    # L_xi g has B=-kV, R=2V', S=2V/r for the radial ghost V.
    for slot, (degree, trace) in enumerate(((1, -wave*values), (0, (2*slopes+2*angular)/3),
                                            (2, 2*slopes-angular)), start=1):
        boundary_values = np.stack([radial_basis(r, walls, wave, degree, planar)[0] for r in walls])
        lift[2*slot:2*slot+2] = np.linalg.solve(boundary_values, trace)
    return lift


def ghost_boundary_matrix(walls, wave, radial_metric_fixed, planar=False):
    """Boundary operator on xi_t=U sin(kt), xi_r=V cos(kt)."""
    time_values = np.stack([radial_basis(r, walls, wave, 0, planar)[0] for r in walls])
    normal_traces = np.stack([radial_basis(r, walls, wave, 1, planar)[int(radial_metric_fixed)]
                              for r in walls])
    normal_factor = 2/wave if radial_metric_fixed else -1.
    zeros = np.zeros_like(time_values)
    return np.block([[time_values, zeros], [zeros, normal_factor*normal_traces]])


def normalized_rows(matrix):
    scale = np.linalg.norm(matrix, axis=1)
    nonzero = scale > 0.
    return matrix[nonzero]/scale[nonzero, None]


def check_case(walls, wave, planar=False):
    left, right = (wall_rows(face, walls, wave, planar) for face in (0, 1))
    wall = np.vstack((left[0], right[0]))
    caps = cap_rows(walls, wave, planar)
    base = np.vstack((wall, caps))
    ghost = normal_ghost_lift(walls, wave, planar)
    for radius in np.linspace(*walls, 7)[1:-1]:
        values, slopes = radial_basis(radius, walls, wave, 1, planar)
        angular = np.zeros_like(values) if planar else 2*values/(wave*radius)
        expected = np.stack((np.zeros_like(values), -values, 2*slopes/wave, angular))
        traces, _ = metric_traces(radius, walls, wave, planar)
        np.testing.assert_allclose(traces @ ghost, expected, rtol=0, atol=1e-10)
    np.testing.assert_allclose(base @ ghost, 0., rtol=0, atol=1e-10)
    if not planar:
        assert np.linalg.matrix_rank(normalized_rows(wall), tol=1e-10) == 8
    momentum, curvature = np.stack((left[2], right[2])), np.stack((left[3], right[3]))/wave
    np.testing.assert_allclose(momentum @ ghost, 0., rtol=0, atol=1e-9)
    np.testing.assert_allclose(curvature @ ghost, 0., rtol=0, atol=1e-10)

    wall_position_gauge = np.eye(10)[8:]
    radial_metric_gauge = np.stack((left[1], right[1]))
    minimum = []
    bend = np.r_[np.zeros(8), 1., 1.]
    if not planar:
        np.testing.assert_allclose(wall[[1, 5]] @ bend, 2/(wave*np.array(walls)), rtol=1e-12)
        np.testing.assert_allclose(momentum @ bend, 8*wave/np.array(walls), rtol=1e-12)
    for radial_metric_fixed, fixing in ((False, wall_position_gauge), (True, radial_metric_gauge)):
        ghost_boundary = ghost_boundary_matrix(walls, wave, radial_metric_fixed, planar)
        fp = fixing @ ghost
        np.testing.assert_allclose(fp, ghost_boundary[2:, 2:], rtol=0, atol=1e-12)
        assert np.linalg.svd(normalized_rows(ghost_boundary), compute_uv=False)[-1] > 1e-5
        assembled = normalized_rows(np.vstack((base, fixing)))
        spectrum = np.linalg.svd(assembled, compute_uv=False)
        if planar:
            assert (spectrum < 1e-10).sum() == 1
            representative = bend-ghost @ np.linalg.solve(fp, fixing @ bend)
            np.testing.assert_allclose(assembled @ representative, 0., rtol=0, atol=1e-10)
            np.testing.assert_allclose(curvature @ representative, 1., rtol=0, atol=1e-10)
            np.testing.assert_allclose(momentum @ representative, 0., rtol=0, atol=1e-10)
        else:
            assert spectrum[-1] > 1e-5
        minimum.append(spectrum[-1])
    return minimum


def check():
    flat = check_case((-1/8, 1/8), 3., planar=True)
    curved = [check_case((radius-1/8, radius+1/8), wave) for radius in (1.4, 3., 10.) for wave in (1., 3., 8.)]
    return flat, np.array(curved)


if __name__ == "__main__":
    flat, curved = check()
    print("Planar minimum singular values in the two gauges", *(f"{v:.6e}" for v in flat))
    print("Curved minimum singular values over the tested radii and waves", *(f"{v:.6e}" for v in curved.min(axis=0)))
