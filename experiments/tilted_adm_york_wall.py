"""York wall data and the quadrupole boundary dynamics of the tilted collar."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import block_diag, eig, null_space
from scipy.optimize import brentq, root

from tilted_adm_charged_links import exact_link_flow, proper_link_hessian, radial_surface_momentum
from tilted_adm_contour import complex_logparts
from tilted_collar_cutoff import stable_spectrum
from tilted_adm_grid import DURATION, embedding_gauge_matrix, radial_rule
from tilted_adm_hessian import ETA, NEWTON_G, ambient_tensor, cap_canonical_data, radial_jets, trace
from tilted_adm_endpoints import joint_pairing, phase_space_links
from tilted_adm_wall_order import CENTER, SUPPORT, compensated_wall_jets, wall_spectral_data
from tilted_collar_angular_domain import HALF_WIDTH, radial_pair, unstable_frequency
from tilted_collar_packet import ADM_FACTOR, SECTIONS, canonical_frame, mode_profiles, packet, sector_metric
from tilted_wall_high_momentum import de_donder, ghost_lie_trace, orbital_traces, surface_root


def mixed_wall_potential(metric, reference_curvature):
    """Prescribed-mean-curvature wall potential in the Dirichlet action convention."""
    volume = np.sqrt(-np.linalg.det(metric))
    return -4*reference_curvature*volume/(3*16*np.pi*NEWTON_G)


def york_trace_row(r, z, jets):
    """Linearized outward trace K on both fixed-wall charts."""
    h, _, hr, _, dshift, lapse, _ = radial_jets(r, z, *jets)
    k0 = np.diag([0., 1., 1.])/r[:, None, None, None]
    k1 = (hr-dshift-dshift.swapaxes(-2, -1)-lapse[..., None, None]*k0)/2
    row = trace(ETA @ k1 - ETA @ h @ ETA @ k0)
    return np.array([-1., 1.])[:, None]*row


def principal_symbol(momentum, spectral):
    """Metric, normal, gauge and York rows on the decaying flat wall."""
    k = np.asarray(momentum)
    rate = np.sqrt(k @ k-spectral+0j)
    assert rate.real > 0
    # Coordinates are normal-normal, normal-tangent and the common
    # conformal factor. The tracefree tangential Dirichlet rows are solved.
    row = np.zeros((5, 5), complex)
    row[:3, 0] = -1j*k/2
    row[:3, 1:4] = -rate*np.eye(3)
    row[:3, -1] = -1j*k
    row[3, 0] = -rate/2
    row[3, 1:4] = 1j*k
    row[3, -1] = 3*rate
    row[4, 1:4] = -1j*k
    row[4, -1] = -3*rate
    return row


def principal_check():
    """The York and Ward system has no decaying principal null mode off the spectral ray."""
    minima = []
    for k in (np.array([1., 0., 0.]), np.array([.3, -.7, .9]), np.zeros(3)):
        for spectral in (-2., -.1, -.5+.8j, 1.+1j, 0.):
            if spectral == 0. and not np.any(k):
                continue
            matrix = principal_symbol(k, spectral)
            rate = np.sqrt(k @ k-spectral+0j)
            # Adding the last two rows leaves only the H coefficient.
            np.testing.assert_allclose(matrix[3]+matrix[4], np.r_[-rate/2, np.zeros(4)], atol=2e-15)
            expected = rate**3 * (3*rate**2+k @ k)/2
            np.testing.assert_allclose(np.exp(complex_logparts(matrix)[0]), abs(expected), atol=2e-12, rtol=2e-13)
            scaled = matrix/np.linalg.norm(matrix, axis=1)[:, None]
            minima.append(np.linalg.svd(scaled, compute_uv=False)[-1])
    return min(minima)


def master_rows(walls, s, value, derivative):
    """Wall equations before and after retaining the auxiliary pressure coordinate."""
    radius = np.asarray(walls)
    x = (s*radius)**2
    # Polynomial determinant of the two local equations. This stays valid
    # at x=-7, where eliminating the wall coordinate would insert a pole.
    return (x+7)*radius*derivative+(x*x+10*x+27)*value


def spherical_wall_jets(walls, s, phi, radial):
    """Conformal, embedding and trace data from the unreduced metric reconstruction."""
    r = np.asarray(walls)
    x = (s*r)**2
    metric_rr = phi/r**3
    mixed = radial/(6*r*r)
    shear = (r*radial+(3+x)*phi)/(12*r**3)
    angular = -metric_rr/2
    tangent = -r*shear/2
    clock = r*s*tangent
    conformal = s*clock
    displacement = r*(conformal-angular/2)+3*tangent
    drr = radial/r**3-3*phi/r**4
    trace_at_fixed_wall = -drr/2+6*mixed/r-metric_rr/r
    physical_trace = trace_at_fixed_wall+(s*s+4/r**2)*displacement
    return conformal, displacement, physical_trace


def wall_row_check(walls):
    for s in (0.31, 1.7j, .64+2.3j, 9.):
        value, radial = np.array([.42, -.7]), np.array([-.5, .38])
        conformal, displacement, recovered = spherical_wall_jets(walls, s, value, radial)
        x = (s*np.asarray(walls))**2
        expected = -x*master_rows(walls, s, value, radial)/(24*np.asarray(walls)**4)
        np.testing.assert_allclose(recovered, expected, atol=5e-14, rtol=1e-12)
        assert np.linalg.norm(conformal) > 0 and np.linalg.norm(displacement) > 0

    # The static Newtonian vacuum reconstruction is independent of a
    # frequency-zero limit of the transverse traceless metric.
    r = np.asarray(walls)
    static = np.stack((8*r, 13*r**-4), axis=1)
    static /= np.linalg.norm(static, axis=0)
    gap = np.linalg.svd(static, compute_uv=False)[-1]
    assert gap > .25
    return gap


def wall_pencil(walls, cells, compliance=True):
    """Weak master pencil with signed endpoint masses and local wall oscillators."""
    nodes = np.linspace(*walls, cells+1)
    steps = np.diff(nodes)
    n = len(nodes)
    extra = 2 if compliance else 0
    mass = np.zeros((n+extra, n+extra))
    stiffness = np.zeros_like(mass)
    for i, (h, r) in enumerate(zip(steps, (nodes[:-1]+nodes[1:])/2)):
        block = slice(i, i+2)
        m = h*np.array([[2., 1.], [1., 2.]])/6
        mass[block, block] += m
        stiffness[block, block] += np.array([[1., -1.], [-1., 1.]])/h+6*m/r**2
    for side, (idx, r) in enumerate(zip((0, n-1), walls)):
        sign = (-1., 1.)[side]
        mass[idx, idx] += sign*r
        stiffness[idx, idx] += sign*3/r
        if compliance:
            wall = n+side
            mass[wall, wall] = -6*sign*r
            stiffness[wall, wall] = -42*sign/r
            stiffness[wall, idx] = stiffness[idx, wall] = 6*sign/r
    return nodes, mass, stiffness


def bare_wall_pressure(walls, beta):
    """Differentiate the pressure Legendre term and the pure trace wall equation."""
    z, _ = leggauss(8)
    r = np.asarray(walls)
    outward = np.array([-1., 1.])
    sign = outward[:, None, None, None]
    k0 = np.diag([0., 1., 1.])/r[:, None, None, None]
    curvature = 2*outward[:, None]/r[:, None]
    # The two conformal wall traces and independent normal derivatives are
    # prescribed off shell. The shift and normal-normal variations are free.
    harmonic = (3*z*z-1)/2
    sigma = np.array([.21, -.36])[:, None]*harmonic
    value = np.zeros((2, 7))
    value[:, [0, 5]] = np.array([-.42, .72])[:, None]*[1., -1.]
    value[:, 3] = [.51, -.32]
    value[:, 1:3] = [[.7, .3], [-.2, .6]]
    velocity = .61*value
    derivative = np.arange(14).reshape(2, 7)/7-beta*velocity
    jets = value, derivative, velocity
    h, _, hr, _, ds, lapse, _ = radial_jets(r, z, *jets)
    dk = (hr-ds-ds.swapaxes(-2, -1)-lapse[..., None, None]*k0)/2
    trace_row = york_trace_row(r, z, jets)
    shape = sign*radial_surface_momentum(h, k0, dk)
    # Variation of the prescribed-curvature density gives the algebraic
    # correction to the Dirichlet momentum at fixed K_*.
    inv = -ETA @ h @ ETA
    volume = trace(ETA @ h)/2
    shape -= curvature[..., None, None]*(volume[..., None, None]*ETA+inv)/(24*np.pi*NEWTON_G)
    background = sign*(trace(ETA @ k0)[..., None, None]*ETA-k0)/(16*np.pi*NEWTON_G)
    background = background-curvature[..., None, None]*ETA/(24*np.pi*NEWTON_G)
    # The test conformal direction itself varies with the induced metric.
    recovered = 2*np.einsum("...ab,...ab->...", shape, ETA)+2*np.einsum("...ab,...ab->...", background, h)
    expected = trace_row/(4*np.pi*NEWTON_G)
    np.testing.assert_allclose(recovered, expected, atol=8e-11, rtol=2e-13)
    delta = 1e-4
    potential = lambda a: mixed_wall_potential(np.exp(2*a*sigma[..., None, None])*ETA, curvature)
    numerical = (potential(delta)-potential(-delta))/(2*delta)
    exact = -curvature*sigma/(4*np.pi*NEWTON_G)
    np.testing.assert_allclose(numerical, exact, atol=2e-7, rtol=3e-9)
    return np.linalg.norm(recovered-expected)/np.linalg.norm(expected)


def york_frequency_pencil(walls, omega):
    """Impose the polynomial mixed condition on the two bulk radial waves."""
    r = np.asarray(walls)
    value, radial = radial_pair(r, omega, 2)
    return master_rows(r[:, None], 1j*omega, r[:, None]*value, value+r[:, None]*radial)


def york_rates(walls, high_count):
    """Resolve the four low roots and the two-wall high tower."""
    _, mass, stiffness = wall_pencil(walls, 72)
    eigenvalues = eig(stiffness, mass, right=False)
    unstable = np.sqrt(eigenvalues[eigenvalues.imag > 1e-4])
    assert len(unstable) == 1 and unstable[0].real > 0

    def determinant(frequency):
        matrix = york_frequency_pencil(walls, frequency)
        normalized = matrix/np.linalg.norm(matrix, axis=1)[:, None]
        return normalized[0, 0]*normalized[1, 1]-normalized[0, 1]*normalized[1, 0]

    def complex_row(x):
        value = determinant(complex(*x))
        return [value.real, value.imag]

    result = root(complex_row, (unstable[0].real, unstable[0].imag), tol=1e-10)
    np.testing.assert_allclose(result.fun, 0., atol=4e-11, rtol=0)
    unstable = complex(*result.x)
    stable = np.sort(np.sqrt(eigenvalues.real[(abs(eigenvalues.imag) < 1e-8) & (eigenvalues.real < 100)]))
    assert len(stable) == 2 and np.min(stable) > 1.
    low = [brentq(lambda f: determinant(f).real, guess-.03, guess+.03, xtol=3e-14) for guess in stable]

    # On the oscillatory tower use the phase of the exact outgoing wave.
    # The principal boundary part is the inherited Dirichlet-wall pencil.
    r = np.asarray(walls)
    spacing = np.pi/(r[1]-r[0])

    def angle(frequency):
        z = frequency*r
        v = 1+3j/z-3/z**2
        dv = 1j*v-3j/z**2+6/z**3
        bc = (7-z*z)*z*dv + (z**4-10*z*z+27)*v
        # High roots have both real parts of the same positive sign.
        return np.angle(bc[1])-np.angle(bc[0])

    base = spacing*np.arange(1, high_count+1)
    high = np.array([w+brentq(lambda delta: delta+angle(w+delta/(r[1]-r[0])),
                              -.35*np.pi, .35*np.pi, xtol=4e-15)/(r[1]-r[0]) for w in base])
    for frequency in high[np.unique(np.linspace(0, high_count-1, 5, dtype=int))]:
        assert abs(determinant(frequency)) < 2e-9
    return unstable, np.array(low), high


def york_mode(r, omega, section):
    """A pair of compensating embeddings for the same conformal-wall solution."""
    walls = r[[0, -1]]
    row = york_frequency_pencil(walls, omega)[0]
    coeff = np.array([-row[1], row[0]])/np.linalg.norm(row)
    value, radial = radial_pair(r, omega, 2)
    phi = r*(value @ coeff)
    dphi = (value+r[:, None]*radial) @ coeff
    ddphi = (6/r**2-omega**2)*phi
    dddphi = (6/r**2-omega**2)*dphi-12*phi/r**3
    rr, mixed = phi/r**3, dphi/(6*r*r)
    shear = ((ddphi/r+dphi/r**2)/6-rr/2)/2
    drr = dphi/r**3-3*rr/r
    dj = (ddphi/r**2-2*dphi/r**3)/6
    dl = (dddphi/r-5*dphi/r**3+9*phi/r**4)/12
    q = np.zeros((len(r), 7), dtype=np.result_type(omega, phi))
    dr = q.copy()
    q[:, 3:7] = np.stack((rr, mixed, -rr/2, shear), axis=1)
    dr[:, 3:7] = np.stack((drr, dj, -drr/2, dl), axis=1)
    conformal, displacement, _ = spherical_wall_jets(walls, 1j*omega, phi[[0, -1]], dphi[[0, -1]])
    angular = -walls*shear[[0, -1]]/2
    clock = walls*angular
    x = (r-r[0])/(r[-1]-r[0])
    width = r[-1]-r[0]
    lift = np.stack((1-x, x), axis=1)
    lifts = [lift, np.broadcast_to(np.array([-1., 1.])/width, lift.shape), np.zeros_like(lift)]
    xi = np.array([f @ np.stack((displacement, angular, clock), axis=1) for f in lifts])
    if section == "metric":
        # Add a proper normal diffeomorphism fixing h_rr at both walls.
        target = -rr[[0, -1]]/2-xi[1, [0, -1], 0]
        basis = np.array([x*(1-x)**2, x*x*(x-1)]).T*width
        first = np.array([(1-x)*(1-3*x), x*(3*x-2)]).T
        second = np.array([6*x-4, 6*x-2]).T/width
        for i, lift in enumerate((basis, first, second)):
            xi[i, :, 0] += lift @ target
    v, a, t = xi[0].T
    dv, da, dt = xi[1].T
    ddv, dda, ddt = xi[2].T
    zz = np.zeros_like(phi)
    q += np.stack((2*omega**2*t, zz, zz, 2*dv, da+(v-a)/r, (2*v-6*a)/r, 2*a/r), axis=1)
    dr += np.stack((2*omega**2*dt, zz, zz, 2*ddv, dda+(dv-da)/r-(v-a)/r**2,
                    (2*dv-6*da)/r-(2*v-6*a)/r**2, 2*da/r-2*a/r**2), axis=1)
    p = np.stack((zz, v-dt, a-t/r, zz, zz, zz, zz), axis=1)
    dp = np.stack((zz, dv-ddt, da-dt/r+t/r**2, zz, zz, zz, zz), axis=1)
    np.testing.assert_allclose(q[[0, -1]][:, [0, 5]], conformal[:, None]*[-2., 2.], atol=2e-10, rtol=2e-9)
    return q, p, dr, dp


def york_pairing(r, weights, rates, beta, section):
    """Bare tilted cap and corner one-form on the York solutions."""
    z, wz = leggauss(10)
    walls = r[[0, -1]]
    time = beta*(r-r.mean())
    values, velocities = [], []
    for omega in rates:
        q, p, dr, dp = york_mode(r, omega, section)
        sine = np.sin(omega*time)[:, None]
        cosine = np.cos(omega*time)[:, None]
        initial = np.array([q*cosine-omega*p*sine, dr*cosine-omega*dp*sine,
                            -omega*q*sine-omega**2*p*cosine])
        motion = np.array([q*sine/omega+p*cosine, dr*sine/omega+dp*cosine, q*cosine-omega*p*sine])
        for target, jets in ((values, initial), (velocities, motion)):
            if omega.imag:
                q_c, p_c, dr_c, dp_c = q.conj(), p.conj(), dr.conj(), dp.conj()
                nu = omega.conjugate()
                s, c = np.sin(nu*time)[:, None], np.cos(nu*time)[:, None]
                conjugate = (np.array([q_c*c-nu*p_c*s, dr_c*c-nu*dp_c*s, -nu*q_c*s-nu**2*p_c*c])
                             if target is values else
                             np.array([q_c*s/nu+p_c*c, dr_c*s/nu+dp_c*c, q_c*c-nu*p_c*s]))
                target.extend(((jets+conjugate)/2, (jets-conjugate)/(2j)))
            else:
                target.append(jets)
    jets = values+velocities
    h, p = [np.stack(m) for m in zip(*(cap_canonical_data(r, z, *v, beta, False) for v in jets))]
    bare = np.einsum("r,z,irzab,jrzab->ij", weights*r**2, wz, h, p)*np.sqrt(1-beta**2)/(8*NEWTON_G)
    wall_metrics = np.array([ambient_tensor(z, v[0][[0, -1]], False) for v in jets])
    angular = (3*z*z-1)/2
    area = np.einsum("z,z,irz->ri", wz, angular, trace(wall_metrics[..., 2:, 2:]))*5/4
    return bare, joint_pairing(walls, wz, wall_metrics, beta), area


def york_master_metric(r, weights, rates):
    """Signed kinetic form from the local bulk, trace and wall oscillator action."""
    walls = r[[0, -1]]
    profiles, auxiliary, blocks = [], [], []
    for omega in rates:
        row = york_frequency_pencil(walls, omega)[0]
        coeff = np.array([-row[1], row[0]])/np.linalg.norm(row)
        value, _ = radial_pair(r, omega, 2)
        field = omega**2/np.sqrt(12.)*r*(value @ coeff)
        psi = field[[0, -1]]/(7-(walls*omega)**2)
        if omega.imag:
            profiles.extend((field.real, field.imag))
            auxiliary.extend((psi.real, psi.imag))
            lam = omega**2
            blocks.append([[lam.real, lam.imag], [-lam.imag, lam.real]])
        else:
            profiles.append(field)
            auxiliary.append(psi)
            blocks.append([[omega**2]])
    phi, psi = np.array(profiles).T, np.array(auxiliary).T
    m = phi.T @ (weights[:, None]*phi)
    sign = np.array([-1., 1.])*walls
    m += phi[[0, -1]].T @ (sign[:, None]*phi[[0, -1]])-6*psi.T @ (sign[:, None]*psi)
    return (ADM_FACTOR/NEWTON_G)*m, block_diag(*blocks)


def retarded_wall_response(walls, s):
    """Exact wall-to-wall response with the retained York pressure oscillator."""
    r = np.asarray(walls)
    z = s*r
    plus, minus = 1-3/z+3/z**2, 1+3/z+3/z**2
    polynomial = np.stack((plus, minus), axis=-1)
    radial = s*np.stack((plus+3/z**2-6/z**3, -minus-3/z**2-6/z**3), axis=-1)
    scale = np.exp(s*np.stack((r-r[1], r[0]-r), axis=1))
    robin = 3/r+s*s*r+6/(r*(7+z*z))
    traces = polynomial*scale
    sign = np.array([-1., 1.])[:, None]
    flux = sign*(radial+robin[:, None]*polynomial)*scale
    kernel = traces @ np.linalg.inv(flux)
    np.testing.assert_allclose(kernel, kernel.T, atol=2e-15, rtol=2e-10)
    return kernel


def relative_cutoff_energy(walls, york, low):
    """Convergent difference of the real towers, with the two extra low poles."""
    old, _, _ = stable_spectrum(walls, False, len(york))
    difference = york-old
    # Adding the rational compliance changes the high-frequency wall phase
    # first at order omega^-5 in the two tower frequencies.
    normalized = difference[3:24]*old[3:24]**5
    assert np.max(abs(normalized/normalized[0]-1)) < .03
    total = (np.sum(difference)+np.sum(low))/2
    return total, difference


def dirichlet_core(r, w, section):
    """Keep the previously normalized unstable packet in its original chart."""
    walls = r[[0, -1]]
    omega = unstable_frequency(walls)
    reference, d, _ = sector_metric(r, w, [omega], False, None)
    frame = canonical_frame(reference)
    state = packet(frame.T @ reference @ d @ frame)
    m, d, _ = sector_metric(r, w, [omega], False, section)
    mass, stiffness = frame.T @ m @ frame, frame.T @ m @ d @ frame
    phi = mode_profiles(r, omega, False, section)[1][[0, -1]]*omega**2/np.sqrt(12.)
    readout = np.sqrt(ADM_FACTOR/NEWTON_G)*np.stack((phi.real, phi.imag), axis=-1) @ frame
    return mass, stiffness, state, readout


def wall_covariances(times, steps, theta, core, high, traces, epsilon):
    """Causal old-packet wall covariance at a common spectral regulator."""
    eta = np.exp(-1j*theta)
    mass, stiffness, state, readout = core
    flow = exact_link_flow(mass, stiffness, eta*DURATION/steps)
    h, source, _, count = phase_space_links(mass, stiffness, state, steps, theta, flow=flow)
    kinetic = h[count:, count:]
    packet_hessian = h[:count, :count]-h[:count, count:] @ np.linalg.solve(kinetic, h[count:, :count])
    qcov = np.linalg.inv(packet_hessian)
    qmean = qcov @ source[:count]
    trace_map = np.kron(np.eye(steps+1), readout).reshape(steps+1, 2, count)
    trace_map = trace_map.transpose(1, 0, 2).reshape(count, count)
    cov = trace_map @ qcov @ trace_map.T
    mean = trace_map @ qmean
    # Evaluate the stationary stable kernels on the grid of distinct time
    # differences so the radial cutoff can be raised independently.
    differences = np.arange(steps+1)*DURATION/steps
    kernel = np.exp((-1j*eta*differences[:, None])*high)*np.exp(-epsilon*high**2)/(2*high)
    pairs = [(a, b) for a in range(2) for b in range(2)]
    values = kernel @ np.stack([traces[a]*traces[b] for a, b in pairs], axis=1)
    separation = np.abs(np.arange(steps+1)[:, None]-np.arange(steps+1))
    for i, (a, b) in enumerate(pairs):
        rows = slice(a*len(times), (a+1)*len(times))
        cols = slice(b*len(times), (b+1)*len(times))
        cov[rows, cols] += values[:, i][separation]
    return cov, mean


def wall_return_covariance(times, walls, beta, theta, oscillators=None):
    """The local wall oscillator with its physical conformal size fixed at both caps."""
    eta = np.exp(-1j*theta)
    matrices = []
    if oscillators is None:
        oscillators = zip(-6*np.array([-1., 1.])*walls, np.sqrt(7.)/walls)
    for r, (m, wave) in zip(walls, oscillators):
        clock = times-beta*(r-CENTER)
        before, after = np.minimum.outer(clock, clock), DURATION-np.maximum.outer(clock, clock)
        assert np.min(before) > 0. and np.min(after) > 0.
        matrices.append(1j*np.sin(eta*wave*before)*np.sin(eta*wave*after)/(m*wave*np.sin(eta*wave*DURATION)))
    return block_diag(*matrices)


def compliance_blocks(walls, beta, theta, steps, core, high, traces, epsilon, *, switched=True):
    """Trace and conformal-size blocks with the unchanged cap packet."""
    time = np.linspace(0., DURATION, steps+1)
    eta = np.exp(-1j*theta)
    cov, mean = wall_covariances(time, steps, theta, core, high, traces, epsilon)
    if switched:
        active = (time > SUPPORT[0]) & (time < SUPPORT[1])
        pulse = np.sin(np.pi*(time[active]-SUPPORT[0])/(SUPPORT[1]-SUPPORT[0]))**2
    else:
        assert beta == 0.
        active = (time > 0.) & (time < DURATION)
        pulse = np.ones(np.count_nonzero(active))
    selected = np.tile(active, 2)
    cov, mean = cov[np.ix_(selected, selected)], mean[selected]
    t = time[active]
    coupling = (1j*eta*DURATION/steps)*np.kron(6*np.array([-1., 1.])/walls, pulse)
    green = wall_return_covariance(t, walls, beta, theta)
    return cov, mean, green, coupling, active


def relative_history(walls, beta, theta, steps, core, high, traces, epsilon, *, switched=True):
    """Reduced York-compliance insertion at fixed wall-size endpoints."""
    cov, mean, green, coupling, _ = compliance_blocks(walls, beta, theta, steps, core, high, traces, epsilon,
                                                     switched=switched)
    b = coupling[:, None]*cov*coupling
    correction = green @ b
    matrix = np.eye(len(correction))-correction
    log, angle = complex_logparts(matrix)
    shifted = coupling*mean
    contraction = shifted @ np.linalg.solve(matrix, green @ shifted)
    gap = np.linalg.svd(matrix, compute_uv=False)[-1]
    return log+1j*angle, contraction, gap


def bordered_compliance(r, w, beta, theta, section, high, traces):
    """Joint trace and wall quadrature with ADM velocity and ghost blocks on the same links."""
    steps, order = 24, 2
    walls = r[[0, -1]]
    core = dirichlet_core(r, w, section)
    trace_cov, mean, wall_cov, coupling, active = compliance_blocks(walls, beta, theta, steps, core, high, traces, 0.)
    trace_inverse, wall_inverse = np.linalg.inv(trace_cov), np.linalg.inv(wall_cov)
    bare = block_diag(trace_inverse, wall_inverse)
    joined = bare+np.block([[np.zeros_like(trace_inverse), np.diag(coupling)],
                            [np.diag(coupling), np.zeros_like(wall_inverse)]])
    source = np.r_[trace_inverse @ mean, np.zeros(len(wall_inverse))]
    slope = beta if theta == 0. else -1j*beta
    gauge = embedding_gauge_matrix(CENTER, order+1, steps+1, beta, section,
                                   radial_count=len(r), continued_slope=slope, bubble_power=2)
    size, m = len(bare), len(gauge)
    lapse = DURATION/steps*np.exp(-1j*theta)
    auxiliary = proper_link_hessian(r, w, beta, slope, steps, order, m, lapse)
    load = np.zeros((m, size))
    if section == "metric":
        # Extend a pure conformal wall trace by the same trace in the radial
        # component, then impose the h_rr chart. Its ghost is retained.
        normal = 4*order*(steps+1)
        rows = normal+np.flatnonzero(np.tile(active, 2))
        indices = np.arange(len(wall_inverse))
        sigma_factor = -np.sqrt(12)/(4*walls*np.sqrt(ADM_FACTOR/NEWTON_G))
        load[rows, len(trace_inverse)+indices] = 2*np.repeat(sigma_factor, np.count_nonzero(active))
    constraint = np.block([[load, gauge, np.zeros((m, m))],
                           [np.zeros((m, size+m)), np.eye(m)]])
    src = np.r_[source, np.zeros(4*m)]

    def integrate(physical):
        block = np.block([[block_diag(physical, auxiliary), -1j*constraint.T],
                          [-1j*constraint, np.zeros((2*m, 2*m))]])
        determinant = complex_logparts(block)
        return determinant[0]+1j*determinant[1], src @ np.linalg.solve(block, src)

    coupled, curved_source = integrate(joined)
    baseline, reference_source = integrate(bare)
    expected, expected_source, _ = relative_history(walls, beta, theta, steps, core, high, traces, 0.)
    defect = coupled-baseline-expected
    error = max(abs(defect.real), abs(np.angle(np.exp(1j*defect.imag))),
                abs(curved_source-reference_source-expected_source))
    assert error < 3e-9
    return error


def unreduced_wall_rows(walls, wave, spectral):
    """Even metric and ghost trace matrices in the unreduced Fourier problem."""
    r = np.asarray(walls)
    decay = np.sqrt(wave**2-spectral)
    metric, derivative, _ = orbital_traces(r, r, decay, 2, ((0, 1), (1, 2), (2, 4)))
    inverse = np.linalg.inv(metric.reshape(14, 14))
    h, dh = metric @ inverse, derivative @ inverse
    a, b, e, rr, j, s, shear = np.moveaxis(h, 1, 0)
    k = dh[:, 0]/2+dh[:, 5]-wave*b+(6*j-rr)/r[:, None]
    ward = de_donder(r[:, None], wave, 2, h, dh)
    york = np.concatenate((np.stack((a-s, e, shear, k), axis=1), ward), axis=1).reshape(14, 14)

    ghost, slope, second = orbital_traces(r, r, decay, 2, ((0, 1), (1, 2)))
    # A normalized harmonic lift of each independent coordinate wall displacement.
    # The angular and time ghost traces are held at zero in these two lifts.
    normal_data = np.eye(6)[:, [1, 4]]
    coefficients = np.linalg.solve(ghost.reshape(6, 6), normal_data)
    lift = np.column_stack([
        ghost_lie_trace(r, wave, ghost, slope, second, coefficients[:, j])[0].ravel() for j in range(2)
    ])
    for j in range(2):
        generated, gradient = ghost_lie_trace(r, wave, ghost, slope, second, coefficients[:, j])
        residue = de_donder(r, wave, 2, generated, gradient)+spectral*(ghost @ coefficients[:, j])
        assert np.linalg.norm(residue)/(1+wave**2) < 2e-9
    return york, lift


def unreduced_wall_comparison(walls):
    """Keep the independent coordinate embeddings until the ghost-weighted determinant."""
    data = []
    for wave in (16., 64., 256., 1024., 4096.):
        old = surface_root(walls, wave, 0, "position")
        for spectral in (1.5*old, old, .5*old, 0.):
            york, lift = unreduced_wall_rows(walls, wave, spectral)
            york /= np.linalg.norm(york, axis=1)[:, None]
            conditioning = np.linalg.svd(york, compute_uv=False)[-1]
            rr = np.eye(14)[[3, 10]]
            chart = rr @ lift
            physical = np.hstack((york, -york @ lift))
            position = np.vstack((physical, np.hstack((np.zeros((2, 14)), np.eye(2)))))
            metric = np.vstack((physical, np.hstack((rr, np.zeros((2, 2))))))
            log_position, phase_position = complex_logparts(position)
            log_metric, phase_metric = complex_logparts(metric)
            log_ghost, phase_ghost = complex_logparts(chart)
            defect = max(abs(log_metric-log_ghost-log_position),
                         abs(np.angle(np.exp(1j*(phase_metric-phase_ghost-phase_position)))))
            assert conditioning > .01 and defect < 2e-10
            data.append((wave, spectral, conditioning, defect))
    return np.array(data)


def link_pressure_check(walls):
    """Retain the independent embedding and conformal data on a time grid."""
    count = 18
    t = np.linspace(0., DURATION, count)
    derivative = np.gradient(np.eye(count), t, axis=0, edge_order=2)
    identity, zero = np.eye(count), np.zeros((count, count))
    modes = np.stack((np.sin(2*np.pi*t/DURATION), np.cos(3*np.pi*t/DURATION), t*(DURATION-t)))
    errors = []
    for side, r in enumerate(walls):
        # Coordinates are the angular and temporal pullbacks, independent
        # conformal size, and normal embedding on a single wall.
        rows = np.block([[2*identity/r, zero, zero, zero],
                         [derivative, -identity/r, zero, zero],
                         [zero, -2*derivative, 2*identity, zero],
                         [-6*identity/r, zero, -2*identity, 2*identity/r]])
        trace = 2*side+1
        data = trace*np.r_[modes[0], modes[1], modes[2], modes[1]/2]
        original = -np.linalg.solve(rows, data)
        tangent, clock, _, normal = np.split(original, 4)
        pressure = derivative @ derivative+4*identity/r**2
        raw_trace = pressure @ modes[2]
        varied = raw_trace+pressure @ normal
        ghost = np.r_[.4*modes[2], -.2*modes[1], np.zeros(count), .5*modes[0]]
        moved = -np.linalg.solve(rows, data+rows @ ghost)
        np.testing.assert_allclose(moved, original-ghost, atol=2e-12, rtol=2e-12)
        relocated = raw_trace+pressure @ (ghost[-count:]+moved[-count:])
        errors.append(np.max(abs(varied-relocated))/(1+np.max(abs(varied))))
        assert np.linalg.norm(normal) > .1 and np.linalg.norm(tangent)+np.linalg.norm(clock) > .1
    assert max(errors) < 3e-12
    return max(errors)


def width_variation_check(r, w, frequency):
    """The background and mean width stay fixed while local quadrupole width can vary."""
    z, wz = leggauss(8)
    variation = [(w @ york_mode(r, frequency, section)[0][:, 3])/2 for section in SECTIONS]
    np.testing.assert_allclose(variation[0], variation[1], atol=2e-13, rtol=2e-10)
    average = variation[0]*np.dot(wz, (3*z*z-1)/2)/2
    assert abs(average) < 2e-13 and abs(variation[0]) > 1e-7
    return variation[0]


def cap_audit(r, w, rates):
    """Compare bare cap and corner data against the reduced wall extension."""
    mass, evolution = york_master_metric(r, w, rates)
    np.testing.assert_allclose(mass @ evolution, evolution.T @ mass, atol=5e-6, rtol=2e-9)
    zero = np.zeros_like(mass)
    exact = np.block([[zero, mass], [-mass, zero]])
    data = {}
    for beta in (0., .25, -.4, -.25j, .4j):
        sections = []
        for gauge in SECTIONS:
            cap, corner, area = york_pairing(r, w, rates, beta, gauge)
            pairing = cap+corner
            error = pairing-pairing.T-exact
            fixed = null_space(area)
            mismatch = np.linalg.norm(error)/np.linalg.norm(exact)
            constrained = np.linalg.norm(fixed.T @ error @ fixed)/np.linalg.norm(fixed.T @ exact @ fixed)
            sections.append((pairing-pairing.T, mismatch, constrained))
        np.testing.assert_allclose(sections[0][0], sections[1][0], atol=2e-6, rtol=2e-10)
        data[beta] = np.max(np.array([entry[1:] for entry in sections]), axis=0)
    assert max(np.max(row) for row in data.values()) < 2e-8
    return data


def check():
    r, w = radial_rule(CENTER, 62)
    walls = r[[0, -1]]
    symbol = principal_check()
    static_gap = wall_row_check(walls)
    pressure = [bare_wall_pressure(walls, beta) for beta in (.25, -.4)]
    covariance = [compensated_wall_jets(walls, beta) for beta in (.25, -.4)]
    links = link_pressure_check(walls)
    boundary = unreduced_wall_comparison(walls)
    unstable, low, high = york_rates(walls, 1024)
    width_variation = width_variation_check(r, w, low[0])
    energy, tail = relative_cutoff_energy(walls, high, low)
    assert abs(tail[16:].sum()) < 4e-7
    caps = cap_audit(r, w, [unstable, *low, *high[:2]])
    refined_r, refined_w = radial_rule(CENTER, 82)
    refined = cap_audit(refined_r, refined_w, [unstable, *low, *high[:2]])
    for beta in caps:
        np.testing.assert_allclose(caps[beta], refined[beta], atol=2e-9, rtol=0)

    width = walls[1]-walls[0]
    delays = np.array([retarded_wall_response(walls, s)[0, 1]*s**3*np.exp(s*width)
                       for s in (64., 128., 256., 512.)])
    assert abs(delays[-1]/delays[-2]-1) < .01
    for frequency in (2., 7., 15.):
        exact = retarded_wall_response(walls, frequency)
        node_response = []
        for cells in (32, 64, 128):
            _, mass, stiffness = wall_pencil(walls, cells)
            boundary_source = np.eye(len(mass))[:, [0, cells]]
            matrix = stiffness+frequency**2*mass
            discrete = boundary_source.T @ np.linalg.solve(matrix, boundary_source)
            node_response.append(np.linalg.norm(discrete-exact))
        assert node_response[-1] < node_response[0]/10

    old = stable_spectrum(walls, False, 1024)[0]
    values, norm = wall_spectral_data(walls, old, False)
    traces = values/np.sqrt(norm)
    ratio = {}
    for beta in (0., .25, -.4):
        for section in SECTIONS:
            core = dirichlet_core(r, w, section)
            switched = beta != 0.
            entries = []
            for theta in (0., np.pi/2):
                cutoffs = [relative_history(walls, beta, theta, 96, core, old, traces, (width/(np.pi*n))**2,
                                            switched=switched)
                           for n in (16, 32, 64, 128)]
                sample = [relative_history(walls, beta, theta, steps, core, old, traces, 0., switched=switched)
                          for steps in (24, 48, 96)]
                errors = [abs(row[0]-sample[-1][0]) for row in cutoffs]
                assert errors[-1] < errors[0]/30
                assert abs(sample[-2][0]-sample[-1][0]) < abs(sample[0][0]-sample[-1][0])/3
                log, source, gap = sample[-1]
                assert gap > .85
                entries.append((np.exp((source-log)/2), gap, errors[-1]))
            ratio[beta, section] = np.asarray(entries)
        np.testing.assert_allclose(ratio[beta, "position"], ratio[beta, "metric"], atol=2e-10, rtol=0)
        continuation = [relative_history(walls, beta, theta, 48, core, old, traces, 0., switched=switched)[-1]
                        for theta in np.linspace(0., np.pi/2, 17)]
        assert min(continuation) > .85
    bordered = [bordered_compliance(r, w, -.4, theta, gauge, old, traces)
                for gauge in SECTIONS for theta in (0., np.pi/2)]
    return (symbol, static_gap, pressure, covariance, links, boundary, unstable, low, caps, delays, energy, ratio,
            bordered, width_variation)


if __name__ == "__main__":
    symbol, static_gap, pressure, covariance, links, boundary, unstable, low, caps, delays, energy, ratio, bordered, width = check()
    print(f"Principal gap={symbol:.8g}, static gap={static_gap:.8g}, raw pressure errors={pressure}")
    print(f"Embedding Ward errors={covariance}, time-link pressure error={links:.3g}")
    print(f"Unreduced Fourier wall gap={min(boundary[:, 2]):.8g}, gauge determinant error={max(boundary[:, 3]):.3g}")
    print(f"York poles: unstable={unstable}, positive real frequencies={low}")
    print("Bare cap and corner defects, unrestricted and fixed corner trace:", caps)
    print("Scaled causal impulse response:", delays)
    print("Relative real-tower vacuum energy:", energy)
    for key, values in ratio.items():
        print(key, "relative amplitude, gap and shortest-band determinant residual:", values)
    print("Bordered compliance determinant and source errors:", bordered)
    print("Gauge-invariant quadrupole proper-width variation at the first real pole:", width)
