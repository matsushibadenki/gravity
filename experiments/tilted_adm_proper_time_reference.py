"""Proper-time normalization checks for the restored Dirichlet and odd references."""

import numpy as np
from scipy.integrate import quad
from scipy.linalg import cholesky, eigh, eigh_tridiagonal, solve_triangular
from scipy.special import roots_legendre

from tilted_adm_elastic_ultraviolet import RADIAL_LOG, branch_coefficients, imaginary_symbol
from tilted_adm_elastic_walls import ORIENTATION, WALLS
from tilted_adm_grid import DURATION


def dirichlet_coefficients(walls):
    """Spatial coefficients inside (4 pi s)^(-3/2), with outward wall curvature."""
    area = 4*np.pi*walls**2
    principal = ORIENTATION/walls
    mean = 2*principal
    curvature_square = 2*principal**2
    curvature_cube = 2*principal**3
    return np.array([
        4*np.pi*np.diff(walls**3)[0]/3,
        -np.sqrt(np.pi)*area.sum()/2,
        area @ mean/3,
        np.sqrt(np.pi)*(area @ (-7*mean**2+10*curvature_square))/192,
        area @ (40*mean**3-264*mean*curvature_square+320*curvature_cube)/(21*360),
    ])


def shell_trace(times, cells, energy_exponent):
    """Second-order radial Dirichlet Laplacian summed over angular degeneracy."""
    inner, outer = WALLS
    spacing = (outer-inner)/cells
    radius = inner+spacing*np.arange(1, cells)
    off_diagonal = np.full(cells-2, -1/spacing**2)
    ceiling = energy_exponent/min(times)
    # This upper angular bound uses only the minimum centrifugal potential.
    angular_count = int(np.sqrt(ceiling)*outer)+1
    heat = np.zeros(len(times))
    for ell in range(angular_count):
        potential = ell*(ell+1)/radius**2
        diagonal = 2/spacing**2+potential
        eigenvalues = eigh_tridiagonal(diagonal, off_diagonal, eigvals_only=True,
                                     select="v", select_range=(0, ceiling), check_finite=False,
                                     lapack_driver="stebz")
        heat += (2*ell+1)*np.exp(-times[:, None]*eigenvalues).sum(axis=1)
    return heat


def shell_sine_trace(times, size):
    """Independent radial sine Galerkin spectrum of the same scalar operator."""
    inner, outer = WALLS
    width = outer-inner
    nodes, weights = roots_legendre(4*size)
    x = (nodes+1)/2
    modes = np.arange(1, size+1)
    moments = np.cos(np.pi*np.arange(2*size+1)[:, None]*x) @ (weights/(2*(inner+width*x)**2))
    potential = moments[np.abs(modes[:, None]-modes)]-moments[modes[:, None]+modes]
    kinetic = np.diag((np.pi*modes/width)**2)
    ceiling = 40/min(times)
    heat = np.zeros_like(times)
    for ell in range(int(np.sqrt(ceiling)*outer)+1):
        if kinetic[0, 0]+ell*(ell+1)/outer**2 >= ceiling:
            break
        frequencies = eigh(kinetic+ell*(ell+1)*potential, eigvals_only=True,
                           subset_by_value=(0, ceiling), check_finite=False)
        heat += (2*ell+1)*np.exp(-times[:, None]*frequencies).sum(axis=1)
    return heat


def dirichlet_check():
    # At each fixed positive time, remove the spectral and radial cutoffs
    # independently before fitting any curvature or log coefficient.
    times = np.array([.0014, .001, .0007, .0005, .00035, .00025])
    cells = (96, 192, 384, 768)
    traces = np.array([shell_trace(times, count, 36.) for count in cells])
    tail_control = shell_trace(times, cells[-1], 42.)
    np.testing.assert_allclose(traces[-1], tail_control, rtol=8e-13, atol=2e-10)
    normalized = traces*(4*np.pi*times)**1.5
    levels = [normalized]
    for power in (4, 16, 64):
        previous = levels[-1]
        levels.append((power*previous[1:]-previous[:-1])/(power-1))
    sine_sizes = (80, 112, 144)
    sine = np.array([shell_sine_trace(times, size) for size in sine_sizes])*(4*np.pi*times)**1.5
    continuum = sine[-1]
    known = dirichlet_coefficients(WALLS)
    basis = times[:, None]**(np.arange(5)/2)
    # The smaller curvature terms are extracted after subtracting the
    # independent volume, area and first curvature terms.
    after_first_terms = continuum-basis[:, :3] @ known[:3]
    reduced = after_first_terms/times**1.5
    fits = np.stack([np.polynomial.polynomial.polyfit(np.sqrt(times[start:]), reduced[start:], 2)[:2]
                     for start in (0, 1, 2)])
    grid_defect = np.max(abs(continuum-levels[-2][-1]))
    sine_defect = np.max(abs(sine[-1]-sine[-2]))
    assert grid_defect < 2e-9 and sine_defect < 1e-10
    assert np.max(abs(sine[-1]-levels[-1][0])) < 2e-9
    np.testing.assert_allclose(fits[-1], known[3:], rtol=.004, atol=2e-5)
    return known, fits, grid_defect, sine_defect, times, continuum


def orthogonal_reference_corners(spatial):
    """Exact product control for the orthogonal Dirichlet cap reference."""
    known, _, _, _, times, spatial_trace = spatial
    n = np.arange(1, 160.)
    time_trace = np.exp(-times[:, None]*(n*np.pi/DURATION)**2).sum(axis=1)
    product = np.sqrt(4*np.pi*times)*time_trace*spatial_trace
    coefficients = DURATION*known-np.sqrt(np.pi)*np.r_[0., known[:-1]]
    basis = times[:, None]**(np.arange(4)/2)
    remainder = (product-basis @ coefficients[:4])/times**2/(4*np.pi)**2
    recovered = np.polynomial.polynomial.polyfit(np.sqrt(times), remainder, 2)[0]
    smooth = DURATION*known[4]/(4*np.pi)**2
    corner = -np.sqrt(np.pi)*known[3]/(4*np.pi)**2
    np.testing.assert_allclose(corner, 1/48, atol=1e-14)
    np.testing.assert_allclose(recovered, smooth+corner, atol=2e-6)
    # The leading corner coefficient from the product also agrees with the
    # scalar Dirichlet right-angle wedge coefficient 1/16 at all four joints.
    wedge = 2*sum(4*np.pi*WALLS**2)/(16*4*np.pi)
    np.testing.assert_allclose(-np.sqrt(np.pi)*known[1]/(4*np.pi)**2, wedge, atol=2e-15)
    return smooth, corner, recovered, wedge


def odd_reference_check():
    """Restore the two half-oscillator heat traces with the same proper time."""
    # The reduced radiative reference starts at ell=2, with weight nu per wall.
    start = 2.5
    # Hurwitz zeta(-1,start)=-B2(start)/2 and zeta(-3,start)=-B4(start)/4.
    z_minus_one = -(start**2-start+1/6)/2
    z_minus_three = -(start**4-2*start**3+start**2-1/30)/4
    coefficient = np.array([sum(WALLS**2)/2, 2*z_minus_one, -sum(1/WALLS**2)*z_minus_three])
    times = np.array([.004, .002, .001, .0005, .00025])
    nu = np.arange(start, 750.)
    exact = np.sum(nu[None, :, None]*np.exp(-times[:, None, None]*(nu[None, :, None]/WALLS)**2), axis=(1, 2))
    remainder = (exact-coefficient[0]/times-coefficient[1])/times
    np.testing.assert_allclose(remainder[-1], coefficient[2], rtol=.002)
    return coefficient, remainder


def odd_radiative_coefficients(walls):
    """Smooth-wall scalar Robin coefficients, with the nonradiative ell=0,1 removed."""
    area = 4*np.pi*walls**2
    curvature = ORIENTATION/walls
    mean = 2*curvature
    square = 2*curvature**2
    cube = 2*curvature**3
    # The potential-free scalar radial variable is u/r. Its Robin term
    # with the inward derivative convention of the heat formulas is S=-2N/r.
    robin = -2*curvature
    raw = np.array([
        4*np.pi*np.diff(walls**3)[0]/3,
        np.sqrt(np.pi)*area.sum()/2,
        area @ (mean/3+2*robin),
        np.sqrt(np.pi)*(area @ (13*mean**2+2*square+96*robin*mean+192*robin**2))/192,
        area @ ((280*mean**3+168*mean*square+224*cube)/21+144*robin*mean**2
                +48*robin*square+480*robin**2*mean+480*robin**3)/360,
    ])
    # The missing master equations contribute one monopole and three dipoles.
    # In one dimension their first curvature coefficients are (q-2) sum(N/r).
    radial_log = np.sum(ORIENTATION/walls)
    raw[2:] -= 4*np.pi*np.array([4*np.diff(walls)[0], 4*np.sqrt(np.pi), -2*radial_log])
    return raw


def odd_cosine_trace(times, size):
    """Robin master spectrum in variables u=g/r with a Neumann basis for g."""
    inner, outer = WALLS
    width = outer-inner
    nodes, weights = roots_legendre(4*size)
    x, weights = (nodes+1)/2, weights/2
    radius = inner+width*x
    index = np.arange(size)
    normalization = np.sqrt(np.where(index == 0, 1., 2.))[:, None]
    phase = np.pi*index[:, None]*x
    value = normalization*np.cos(phase)
    derivative = -normalization*(np.pi*index[:, None]/width)*np.sin(phase)
    metric_weight = weights/radius**2
    mass = (value*metric_weight) @ value.T
    transform = solve_triangular(cholesky(mass, lower=True), np.eye(size), lower=True)
    value = transform @ value
    derivative = transform @ derivative
    kinetic = (derivative*metric_weight) @ derivative.T
    potential = (value*(metric_weight/radius**2)) @ value.T
    ceiling = 40/min(times)
    heat = np.zeros_like(times)
    for ell in range(2, int(np.sqrt(ceiling)*outer)+2):
        angular = ell*(ell+1)-2
        if angular/outer**2 >= ceiling:
            break
        frequencies = eigh(kinetic+angular*potential, eigvals_only=True,
                           subset_by_value=(0, ceiling), check_finite=False)
        heat += (2*ell+1)*np.exp(-times[:, None]*frequencies).sum(axis=1)
    return heat


def odd_radiative_check(times):
    """Compare the full odd physical sector to the analytically restored heat coefficient."""
    spectral = np.array([odd_cosine_trace(times, size) for size in (88, 128, 160)])
    scaled = spectral*(4*np.pi*times)**1.5
    known = odd_radiative_coefficients(WALLS)
    basis = times[:, None]**(np.arange(3)/2)
    reduced = (scaled[-1]-basis @ known[:3])/times**1.5
    fits = np.stack([np.polynomial.polynomial.polyfit(np.sqrt(times[i:]), reduced[i:], 2)[:2]
                     for i in (0, 1, 2)])
    assert np.max(abs(scaled[-1]-scaled[-2])) < np.max(abs(scaled[-2]-scaled[0]))/4
    np.testing.assert_allclose(fits[-1], known[3:], rtol=.003, atol=2e-5)
    return known, fits, np.max(abs(scaled[-1]-scaled[-2])), DURATION*known[-1]/(4*np.pi)**2


def signed_surface_heat_check():
    """Transfer the angular log coefficient of each localized branch to proper time."""
    coefficients = branch_coefficients()
    signs = np.array([1., -1., 1., 1.])
    times = np.array([1e-7, 2.5e-8, 6.25e-9, 1.5625e-9])
    measured = []
    for c, d, e, f in coefficients:
        values = []
        for time in times:
            nu = np.arange(256.5, 6/(c*np.sqrt(time)))
            reference = c*nu+d+e/nu
            shift = f/nu**2
            # Evaluate the paired heat difference directly. Subtracting two
            # full heat traces would lose the order sqrt(time) contribution.
            difference = np.sum(2*nu*np.exp(-time*reference**2)
                                *np.expm1(-time*shift*(2*reference+shift)))
            values.append(difference/np.sqrt(time))
        measured.append(values)
    measured = np.array(measured)
    extrapolated = 2*measured[:, -1]-measured[:, -2]
    expected = -2*np.sqrt(np.pi)*coefficients[:, -1]
    np.testing.assert_allclose(extrapolated, expected, rtol=4e-4, atol=2e-6)
    return expected, extrapolated, -DURATION*(signs @ coefficients[:, -1])


def reduced_stationary_log_check(surface_log, odd_log):
    """Convert the relative propagation symbol to a common proper-time log."""
    frequencies = branch_coefficients()
    # The second spatial resolvent is the Laplace transform of s K_spatial(s).
    # The nu^-3 log symbol produces -3/2 int(g3 dt) in the z^-5/2 term
    # of this resolvent, before restoring the low-angular radial endpoint.
    g3 = np.array([quad(lambda t: imaginary_symbol(t, frequencies)[channel][2],
                        0., np.inf, epsabs=1e-9, epsrel=1e-9)[0] for channel in range(2)])
    low_end = 2.5
    zeta_minus_one = -(low_end**2-low_end+1/6)/2
    relative = -DURATION*(g3+RADIAL_LOG*zeta_minus_one)/np.pi
    # Both reduced parity channels have radiative ell>=2 Dirichlet reference.
    # Removing the monopole and three dipoles subtracts 4 pi*6*a_boundary.
    radiative_dirichlet = DURATION*(dirichlet_coefficients(WALLS)[-1]-24*np.pi*RADIAL_LOG)/(4*np.pi)**2
    combined = radiative_dirichlet+relative+np.array([surface_log, 0.])
    # The two half-oscillator odd anchors have no constant four-dimensional
    # heat term. The direct odd Robin calculation checks the conversion.
    np.testing.assert_allclose(combined[1], odd_log, rtol=0., atol=2e-10)
    return radiative_dirichlet, relative, combined


def check():
    spatial = dirichlet_check()
    radiative = odd_radiative_check(spatial[-2])
    surface = signed_surface_heat_check()
    logarithm = reduced_stationary_log_check(surface[-1], radiative[-1])
    return spatial[:4], odd_reference_check(), orthogonal_reference_corners(spatial), radiative, surface, logarithm


if __name__ == '__main__':
    spatial, odd, corners, radiative, surface, logarithm = check()
    print('Dirichlet coefficients, curvature fits and grid defects:', spatial)
    print('Odd half-oscillator reference coefficients and remainder:', odd)
    print('Smooth wall log, orthogonal corner log, recovered total and edge area term:', corners)
    print('Full odd radiation coefficients, fits, grid defect and smooth proper-time log:', radiative)
    print('Signed surface heat coefficient by branch and four-dimensional log:', surface)
    print('Radiative Dirichlet log, relative propagation and full even/odd stationary logs:', logarithm)
