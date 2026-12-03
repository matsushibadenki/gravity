"""Independent radial ADM expansion on the wall-fixed tilted collar."""

import numpy as np
from numpy.polynomial import Legendre, Polynomial
from numpy.polynomial.legendre import leggauss

from curved_collar_angular_domain import orbital_basis
from tilted_adm_contour import packet_link
from tilted_adm_grid import radial_lifts, radial_rule
from tilted_collar_angular_domain import (
    CAP_TIMES, HALF_WIDTH, master_solution, spatial_ghost_for_section, stable_frequencies, unstable_frequency,
)
from tilted_collar_packet import (
    NEWTON_G, SECTIONS, canonical_frame, canonical_matrix, packet, propagate, sector_metric,
)


ETA = np.diag([-1., 1., 1.])


def trace(matrix):
    return np.trace(matrix, axis1=-2, axis2=-1)


def radial_density(radius, h, dh, hr, shift, d_shift, lapse, d_lapse):
    """Coefficient of epsilon squared in the radial Einstein--GHY action."""
    # h and shift are the affine tangential metric and covariant radial shift.
    # hr is the coordinate radial derivative expressed in the background frame.
    t = trace(ETA @ h)
    n1 = lapse / 2
    n2 = -np.einsum("...i,ij,...j->...", shift, ETA, shift) / 2 - lapse**2 / 8
    volume1 = n1 + t / 2
    volume2 = n2 + n1 * t / 2 + t**2 / 8 - trace(ETA @ h @ ETA @ h) / 4
    inverse1 = -ETA @ h @ ETA
    inverse2 = ETA @ h @ ETA @ h @ ETA
    a2 = inverse2 + volume1[..., None, None] * inverse1
    a2 += volume2[..., None, None] * ETA
    dt = np.einsum("ij,...aij->...a", ETA, dh)
    d_a1 = (d_lapse + dt)[..., :, None, None] * ETA / 2 - ETA @ dh @ ETA
    conn = np.einsum("ad,...bcd->...abc", ETA, dh + dh.swapaxes(-3, -2) - np.moveaxis(dh, -3, -1)) / 2
    c_trace = np.einsum("...cac->...a", conn)
    ricci0 = np.diag([0., 1., 1.]) / radius[..., None, None]**2
    intrinsic = np.einsum("...ab,...ab->...", a2, ricci0)
    intrinsic -= np.einsum("...cab,...cab->...", d_a1, conn)
    intrinsic += np.einsum("...bab,...a->...", d_a1, c_trace)
    intrinsic += np.einsum("ab,...d,...dab->...", ETA, c_trace, conn)
    intrinsic -= np.einsum("ab,...cbd,...dac->...", ETA, conn, conn)

    k0 = np.diag([0., 1., 1.]) / radius[..., None, None]
    a1 = (hr - d_shift - d_shift.swapaxes(-2, -1)) / 2
    k1 = a1 - n1[..., None, None] * k0
    k2 = np.einsum("...cab,...c->...ab", conn, shift) - n1[..., None, None] * a1
    k2 += (n1**2 - n2)[..., None, None] * k0
    l0 = ETA @ k0
    l1 = ETA @ k1 + inverse1 @ k0
    l2 = ETA @ k2 + inverse1 @ k1 + inverse2 @ k0
    s0, s1, s2 = trace(l0), trace(l1), trace(l2)
    radial0 = s0**2 - trace(l0 @ l0)
    radial1 = 2 * (s0 * s1 - trace(l0 @ l1))
    radial2 = s1**2 + 2 * s0 * s2 - trace(l1 @ l1) - 2 * trace(l0 @ l2)
    return intrinsic + radial2 + volume1 * radial1 + volume2 * radial0


def tensor_frame(z, field, derivative=False, odd=False):
    """Angular components in the time, polar and azimuthal orthonormal frame."""
    a, b, e, rr, j, s, l = field.T[:, :, None]
    sine = np.sqrt(1 - z**2)
    scalar, vector, tensor = (3*z*z-1)/2, -3*z*sine, 1.5*sine**2
    if derivative:
        scalar, vector, tensor = vector, 3*(1-2*z*z), 3*z*sine
    h = np.zeros((len(field), len(z), 3, 3), dtype=field.dtype)
    shift = np.zeros_like(h[..., 0])
    h[..., 0, 0] = a * scalar
    shift[..., 0] = b * scalar
    angular = 2 if odd else 1
    h[..., 0, angular] = h[..., angular, 0] = e * vector
    shift[..., angular] = j * vector
    if odd:
        h[..., 1, 2] = h[..., 2, 1] = l * tensor
    else:
        h[..., 1, 1] = s * scalar + l * tensor
        h[..., 2, 2] = s * scalar - l * tensor
    return h, shift, rr * scalar


def radial_jets(r, z, value, derivative, velocity, odd=False):
    """Radial ADM metric, shift, lapse and tangential jets."""
    h, shift, lapse = tensor_frame(z, value, odd=odd)
    h_t, shift_t, lapse_t = tensor_frame(z, velocity, odd=odd)
    h_r, _, _ = tensor_frame(z, derivative, odd=odd)
    h_theta, shift_theta, lapse_theta = tensor_frame(z, value, derivative=True, odd=odd)
    radius = r[:, None]
    frame = np.array([0., 1., 1.])
    h_r += (frame[:, None] + frame[None, :]) * h / radius[..., None, None]
    connection = np.zeros((len(r), len(z), 3, 3))
    connection[..., 2, 1] = z / np.sqrt(1 - z**2) / radius
    connection[..., 1, 2] = -connection[..., 2, 1]
    dh = np.stack((h_t, h_theta / radius[..., None, None],
                   -connection.swapaxes(-2, -1) @ h - h @ connection), axis=-3)
    ds = np.stack((shift_t, shift_theta / radius[..., None],
                   -np.einsum("...ab,...a->...b", connection, shift)), axis=-2)
    dn = np.stack((lapse_t, lapse_theta / radius, np.zeros_like(lapse_t)), axis=-1)
    return h, dh, h_r, shift, ds, lapse, dn


def integrate_strip(r, wr, z, wz, value, derivative, velocity, odd=False):
    """Angular and radial integral after dropping tangential total derivatives."""
    density = radial_density(r[:, None], *radial_jets(r, z, value, derivative, velocity, odd))
    return np.einsum("i,j,ij->", wr * r**2, wz, density) / (8 * NEWTON_G)


def base_profile(r, omega, odd):
    radial, mixed, shear = master_solution(r[[0, -1]], omega, odd)(r)
    zero = np.zeros_like(radial)
    if odd:
        phi = r**2 * mixed
        d_phi = 2 * r * shear - phi / r
    else:
        phi, d_phi = r**3 * radial, 6 * r**2 * mixed
    dd_phi = (6 / r**2 - omega**2) * phi
    ddd_phi = (6 / r**2 - omega**2) * d_phi - 12 * phi / r**3
    if odd:
        dr = zero
        dj = d_phi / r**2 - 2 * phi / r**3
        dl = (dd_phi / r - 2 * phi / r**3) / 2
    else:
        dr = d_phi / r**3 - 3 * radial / r
        dj = (dd_phi / r**2 - 2 * d_phi / r**3) / 6
        dl = (ddd_phi / r - 5 * d_phi / r**3 + 9 * phi / r**4) / 12
    h = np.stack((zero, zero, zero, radial, mixed, -radial / 2, shear), axis=1)
    derivative = np.stack((zero, zero, zero, dr, dj, -dr / 2, dl), axis=1)
    return h, derivative


def spatial_lift(r, field, beta):
    """Metric jets of a spatial diffeomorphism with profile times q(t-beta*r)."""
    v, w = field[0].T
    dv, dw = field[1].T
    ddv, ddw = field[2].T
    zero = np.zeros_like(r)
    profile = np.stack((zero, zero, zero, 2*dv, dw+(v-w)/r, (2*v-6*w)/r, 2*w/r), axis=1)
    slope = np.stack((zero, zero, zero, 2*ddv, ddw+(dv-dw)/r-(v-w)/r**2,
                      (2*dv-6*dw)/r-(2*v-6*w)/r**2, 2*dw/r-2*w/r**2), axis=1)
    boost = np.stack((zero, v, w, -2*beta*v, -beta*w, zero, zero), axis=1)
    boost_slope = np.stack((zero, dv, dw, -2*beta*dv, -beta*dw, zero, zero), axis=1)
    return np.stack((profile, boost)), np.stack((slope, boost_slope))


def mode_history(r, omega, odd, gauge, beta):
    base, derivative = base_profile(r, omega, odd)
    if odd:
        return np.stack((base, np.zeros_like(base))), np.stack((derivative, np.zeros_like(base)))
    radial = base[:, 3]
    chi = r * radial / 4
    end = [0, -1]
    target = chi if gauge == "position" else -radial
    vw, dvw = spatial_ghost_for_section(r, 2, omega, target[end], gauge)
    j, u = orbital_basis(2, 1, False, 8)
    angular = (u * (j * (j + 1))) @ np.linalg.inv(u)
    ddvw = -2 * dvw / r[:, None] - omega**2 * vw + (vw @ angular.T) / r[:, None]**2
    # Keep the metric-gauge relative embedding, then pull the moving tube
    # into the fixed radial integration chart by an independent extension.
    if gauge == "metric":
        residual = chi[end] - vw[end, 0]
        functions, _ = radial_lifts()
        width = r[-1] - r[0]
        for n, rows in enumerate((vw, dvw, ddvw)):
            rows[:, 0] += np.stack([p.deriv(n)((r-r[0])/width) / width**n
                                    for p in functions], axis=1) @ residual
    profile, slope = spatial_lift(r, (vw, dvw, ddvw), beta)
    profile[0] += base
    slope[0] += derivative
    np.testing.assert_allclose(profile[:, end][:, :, [0, 2, 5, 6]], 0., atol=2e-11, rtol=0)
    return profile, slope


def field_jets(profile, slope, q, first, second, beta):
    """Temporal and inertial radial derivatives of an arbitrary modal history."""
    h = profile[0] @ q + profile[1] @ first
    ht = profile[0] @ first + profile[1] @ second
    hr = slope[0] @ q + slope[1] @ first - beta * ht
    return h, hr, ht


def time_integral(r, weights, profile, slope, beta, history, odd=False):
    """Evaluate compact cap-time histories before making a time-link reduction."""
    x, wt = leggauss(18)
    z, wz = leggauss(10)
    radius = .12
    values = np.array([[f.deriv(j)(x) / radius**j for f in history] for j in range(3)])
    return radius * sum(w * integrate_strip(r, weights, z, wz,
                                           *field_jets(profile, slope, *jets, beta), odd)
                        for w, jets in zip(wt, values.transpose(2, 0, 1)))


def pure_gauge(r, beta, kind, functions):
    """An independently specified lapse or shift diffeomorphism with zero wall trace."""
    f, df, ddf = functions
    zero = np.zeros_like(r)
    if kind == "lapse":
        value = np.stack((zero, df, f/r, zero, zero, zero, zero), axis=1)
        slope = np.stack((zero, ddf, df/r-f/r**2, zero, zero, zero, zero), axis=1)
        temporal = np.stack((2*f, -beta*f, zero, zero, zero, zero, zero), axis=1)
        d_temporal = np.stack((2*df, -beta*df, zero, zero, zero, zero, zero), axis=1)
        return np.stack((value, temporal)), np.stack((slope, d_temporal))
    radial = kind == "radial"
    jets = [np.stack((p, zero) if radial else (zero, p), axis=1) for p in functions]
    value, slope = spatial_lift(r, jets, beta)
    if kind == "axial":
        value[:, :, 5] = 0.
        slope[:, :, 5] = 0.
    return value, slope


def original_multiplier_rows(r, weights):
    """Independent lapse and both polar shift rows on an off-shell radial profile."""
    x = (r-np.mean(r[[0, -1]])) / HALF_WIDTH
    f = Polynomial([1., 0., -1.])**3
    trial = [f, f * Polynomial([.44, .15]), f * Polynomial([-.32, .1]), f * Polynomial([.7, -.3])]
    profiles = []
    for poly, index, scale in zip(trial, (3, 0, 1, 2), (1., -2., 1., 1.)):
        value = np.zeros((2, len(r), 7, 1))
        slope = np.zeros_like(value)
        slot = int(index in (1, 2))
        value[slot, :, index, 0] = scale * poly(x)
        slope[slot, :, index, 0] = scale * poly.deriv()(x) / HALF_WIDTH
        profiles.append((value, slope))
    a, da = profiles[0]
    base = time_integral(r, weights, a, da, 0., [f])
    overlaps = []
    for b, db in profiles[1:]:
        overlaps.append(time_integral(r, weights, a+b, da+db, 0., [f]) - base
                        - time_integral(r, weights, b, db, 0., [f]))
    def moment(poly):
        anti = (poly*poly).integ()
        return anti(1) - anti(-1)
    rad = trial[0](x)
    scalar = 2 * trial[0].deriv()(x) / (HALF_WIDTH*r) + 8*rad/r**2
    common = weights*r**2 / (20*NEWTON_G)
    lapse = .12 * moment(f) * (common @ (trial[1](x) * scalar))
    shift_r = moment(f.deriv()) / .12 * (common @ (trial[2](x) * 2*rad/r))
    shift_a = moment(f.deriv()) / .12 * (common @ (trial[3](x) * -6*rad/r))
    np.testing.assert_allclose(overlaps, [lapse, shift_r, shift_a], rtol=3e-11)
    return overlaps


def compact_ward(r, weights, beta):
    """Vary the bare action in every proper diffeomorphism channel."""
    coordinate = (r-np.mean(r[[0, -1]])) / HALF_WIDTH
    f = Polynomial([1., 0., -1.])**3
    g = f * Polynomial([.21, .7, -.13])
    spatial = f(coordinate)
    derivative = f.deriv()(coordinate) / HALF_WIDTH
    errors = []
    for kind in ("lapse", "radial", "polar", "axial"):
        odd = kind == "axial"
        data = np.array([0., .3, -.2, 0., .24, 0., -.47]) if odd else np.array([.21, -.3, .1, .7, .2, -.3, -.5])
        static = np.outer(spatial, data)
        slope = np.outer(derivative, data)
        reference = np.stack((static, np.zeros_like(static)))[..., None]
        ref_slope = np.stack((slope, np.zeros_like(slope)))[..., None]
        base = time_integral(r, weights, reference, ref_slope, beta, [f], odd)
        for j in range(5):
            poly = Polynomial([1., 0., -1.]) * Legendre.basis(j).convert(kind=Polynomial)
            jets = [poly.deriv(d)(coordinate) / HALF_WIDTH**d for d in range(3)]
            orbit, orbit_slope = pure_gauge(r, beta, kind, jets)
            lifted = np.concatenate((reference, orbit[..., None]), axis=-1)
            lifted_slope = np.concatenate((ref_slope, orbit_slope[..., None]), axis=-1)
            result = time_integral(r, weights, lifted, lifted_slope, beta, [f, g], odd)
            errors.append(abs(result-base) / (1+abs(base)))
    assert max(errors) < 2e-9
    return max(errors)


def oriented_components(h, beta):
    """Transform tilted temporal ADM jets into the inertial tangential frame."""
    a, b, e, rr, j, s, l = h.T
    eta = 1 / np.sqrt(1-beta**2)
    return np.stack((eta**2*(a-2*beta*b+beta**2*rr),
                     eta**2*((1+beta**2)*b-beta*(a+rr)),
                     eta*(e-beta*j), eta**2*(rr-2*beta*b+beta**2*a),
                     eta*(j-beta*e), s, l), axis=1)


def multiplier_profiles(r, beta, order, odd, compatible):
    """Proper smearing profiles and either their ADM jet images or a bubble-only velocity space."""
    x = (r-np.mean(r[[0, -1]])) / HALF_WIDTH
    eta = 1 / np.sqrt(1-beta**2)
    k = beta*eta/r
    momenta, velocities = [], []
    for kind in (("axial",) if odd else ("lapse", "radial", "polar")):
        for j in range(order):
            poly = Polynomial([1., 0., -1.])**2 * Legendre.basis(j).convert(kind=Polynomial)
            f, df, ddf = [poly.deriv(d)(x) / HALF_WIDTH**d for d in range(3)]
            zero = np.zeros((len(r), 7), dtype=np.result_type(beta, f))
            source, d_source, velocity, d_velocity = [zero.copy() for _ in range(4)]
            multiplier = {"lapse": 0, "radial": 1, "polar": 2, "axial": 2}[kind]
            scale = -2 if kind == "lapse" else 1.
            source[:, multiplier], d_source[:, multiplier] = scale*f, scale*df
            if not compatible:
                slot = {"lapse": 5, "radial": 4, "polar": 6, "axial": 6}[kind]
                velocity[:, slot], d_velocity[:, slot] = f, df
            elif kind == "lapse":
                velocity[:, 5] = 2*eta*k*f
                d_velocity[:, 5] = 2*eta*k*(df-f/r)
            elif kind == "radial":
                velocity[:, 3:6] = eta * np.stack((2*eta*df, f/r, 2*eta*f/r), axis=1)
                d_velocity[:, 3:6] = eta * np.stack((2*eta*ddf, df/r-f/r**2, 2*eta*(df/r-f/r**2)), axis=1)
            else:
                velocity[:, 4] = eta**2*(df-f/r)
                d_velocity[:, 4] = eta**2*(ddf-df/r+f/r**2)
                velocity[:, 6] = 2*eta*f/r
                d_velocity[:, 6] = 2*eta*(df/r-f/r**2)
                if not odd:
                    velocity[:, 5] = -6*eta*f/r
                    d_velocity[:, 5] = -6*eta*(df/r-f/r**2)
            momenta.append((oriented_components(source, beta), oriented_components(d_source, beta)))
            velocities.append((oriented_components(velocity, beta), oriented_components(d_velocity, beta)))
    return velocities, momenta


def multiplier_hessian(r, weights, beta, order, odd, compatible):
    """Extract the velocity and multiplier blocks of the unreduced action."""
    velocities, multipliers = multiplier_profiles(r, beta, order, odd, compatible)
    zero = np.zeros((len(r), 7), dtype=np.result_type(beta, r))
    z, wz = leggauss(10)

    def kinetic(profiles):
        (p, dp), (m, dm) = profiles
        first = integrate_strip(r, weights, z, wz, m, dm-beta*p, p, odd)
        mixed = integrate_strip(r, weights, z, wz, p, dp-beta*m, m, odd)
        mixed -= integrate_strip(r, weights, z, wz, p, dp, zero, odd)
        mixed -= integrate_strip(r, weights, z, wz, zero, -beta*m, m, odd)
        return first - mixed

    basis = [((q, dq), (zero, zero)) for q, dq in velocities]
    basis += [((zero, zero), (m, dm)) for m, dm in multipliers]
    diagonal = np.array([kinetic(item) for item in basis])
    Hessian = np.diag(2*diagonal)
    for i, j in zip(*np.triu_indices(len(basis), 1)):
        joined = [tuple(a+b for a,b in zip(l,r)) for l,r in zip(basis[i], basis[j])]
        Hessian[i,j] = Hessian[j,i] = kinetic(joined) - diagonal[i] - diagonal[j]
    n = len(velocities)
    return Hessian[:n, :n], Hessian[:n, n:], Hessian[n:, n:]


def shift_schur(r, weights, beta, order, odd, compatible):
    """Compute the temporal ADM multiplier Schur block from the raw radial action."""
    m, b, e = multiplier_hessian(r, weights, beta, order, odd, compatible)
    n = len(m)
    assert np.linalg.matrix_rank(m) == n
    defect = np.linalg.norm(e - b.T @ np.linalg.solve(m, b)) / np.linalg.norm(e)
    if compatible:
        np.testing.assert_allclose(m, e, rtol=2e-9, atol=np.max(abs(m))*2e-10)
        np.testing.assert_allclose(b, -m, rtol=2e-9, atol=np.max(abs(m))*2e-10)
    return defect


def action_form(r, weights, frequencies, odd, gauge, beta, frame=None):
    """Quadratic coefficients of q, dot q, and ddot q from the bare action."""
    profiles, slopes = [], []
    for omega in frequencies:
        profile, slope = mode_history(r, omega, odd, gauge, beta)
        profiles.append(profile.real)
        slopes.append(slope.real)
        if omega.imag:
            profiles.append(profile.imag)
            slopes.append(slope.imag)
    profile, slope = np.stack(profiles, axis=-1), np.stack(slopes, axis=-1)
    if frame is not None:
        profile, slope = profile @ frame, slope @ frame
    z, wz = leggauss(10)
    count = profile.shape[-1]
    basis = np.eye(3 * count)

    def action(vector):
        q, first, second = vector.reshape(3, count)
        return integrate_strip(r, weights, z, wz, *field_jets(profile, slope, q, first, second, beta), odd)

    diagonal = np.array([action(v) for v in basis])
    form = np.diag(diagonal)
    for i, j in zip(*np.triu_indices(len(basis), 1)):
        form[i, j] = form[j, i] = (action(basis[i]+basis[j]) - diagonal[i] - diagonal[j]) / 2
    q, v, a = (slice(i*count, (i+1)*count) for i in range(3))
    scale = np.max(abs(form))
    np.testing.assert_allclose(form[a, a], 0., rtol=0, atol=scale*2e-10)
    np.testing.assert_allclose(form[v, a] - form[v, a].T, 0., rtol=0, atol=scale*2e-10)
    kinetic = 2 * (form[v, v] - form[q, a] - form[q, a].T)
    potential = -2 * form[q, q]
    gyroscopic = form[q, v] - form[q, v].T
    return kinetic, potential, gyroscopic


def ambient_tensor(z, values, odd, angular_derivative=False):
    tangential, shift, lapse = tensor_frame(z, values, angular_derivative, odd)
    result = np.zeros((*lapse.shape, 4, 4), dtype=values.dtype)
    indices = np.array([0, 2, 3])
    result[..., indices[:, None], indices] = tangential
    result[..., 1, indices] = result[..., indices, 1] = shift
    result[..., 1, 1] = lapse
    return result


def cap_canonical_data(r, z, h, hr, ht, beta, odd):
    """First variations of the actual fixed tilted cap metric and ADM momentum density."""
    eta = 1 / np.sqrt(1-beta**2)
    normal = eta * np.array([1., beta, 0., 0.])
    tangent = np.array([[eta*beta, 0., 0.], [eta, 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    metric = ambient_tensor(z, h, odd)
    radial = ambient_tensor(z, hr, odd)
    temporal = ambient_tensor(z, ht, odd)
    r_frame = r[:, None, None, None]
    theta = np.zeros((len(r), len(z), 4, 4))
    theta[..., 2, 1], theta[..., 1, 2] = 1/r[:, None], -1/r[:, None]
    phi = np.zeros_like(theta)
    phi[..., 3, 1], phi[..., 1, 3] = 1/r[:, None], -1/r[:, None]
    phi[..., 3, 2] = z / np.sqrt(1-z**2) / r[:, None]
    phi[..., 2, 3] = -phi[..., 3, 2]
    polar = ambient_tensor(z, h, odd, angular_derivative=True) / r_frame
    polar -= theta.swapaxes(-2, -1) @ metric + metric @ theta
    azimuthal = -phi.swapaxes(-2, -1) @ metric - metric @ phi
    derivative = np.stack((temporal, radial, polar, azimuthal), axis=-3)

    induced = tangent.T @ metric @ tangent
    nn = np.einsum("i,...ij,j->...", normal, metric, normal)
    normal_derivative = np.einsum("i,ja,...ijk,kb->...ab", normal, tangent, derivative, tangent)
    tangent_derivative = np.einsum("ia,jb,...ijk,k->...ab", tangent, tangent, derivative, normal)
    k0 = np.diag([0., 1., 1.]) * eta * beta / r_frame
    dk = (normal_derivative - tangent_derivative - tangent_derivative.swapaxes(-2, -1) - nn[..., None, None] * k0) / 2
    metric_identity = np.eye(3)
    momentum = dk - trace(dk)[..., None, None] * metric_identity
    momentum = momentum - induced @ k0 - k0 @ induced
    momentum += trace(induced @ k0)[..., None, None] * metric_identity + trace(k0)[..., None, None] * induced
    momentum += trace(induced)[..., None, None] * (k0 - trace(k0)[..., None, None] * metric_identity) / 2
    return induced, momentum


def cap_mode_jets(r, frequencies, beta, time, odd, gauge):
    """Metric jets for unit modal position and velocity at the cap reference plane."""
    times = time + beta * (r-np.mean(r[[0, -1]]))
    columns = ([], [])
    for omega in frequencies:
        profile, slope = mode_history(r, omega, odd, gauge, 0.)

        def jets(freq, value, derivative, velocity):
            cosine, sine = np.cos(freq * times), np.sin(freq * times)
            q, dq = (sine/freq, cosine) if velocity else (cosine, -freq*sine)
            h = value[0] * q[:, None] + value[1] * dq[:, None]
            hr = derivative[0] * q[:, None] + derivative[1] * dq[:, None]
            ht = value[0] * dq[:, None] - freq**2 * value[1] * q[:, None]
            return np.array([h, hr, ht])

        for i, group in enumerate(columns):
            first = jets(omega, profile, slope, i)
            if not omega.imag:
                group.append(first)
            else:
                second = jets(omega.conjugate(), profile.conj(), slope.conj(), i)
                group.append((first+second)/2)
                group.append((first-second)/(2j))
    return columns[0] + columns[1]


def cap_bare_pairing(r, weights, frequencies, beta, time, odd, gauge):
    """Matrix whose contraction with a variation and a state gives the cap potential."""
    z, wz = leggauss(10)
    jets = cap_mode_jets(r, frequencies, beta, time, odd, gauge)
    h, p = [np.stack(items) for items in zip(*(cap_canonical_data(r, z, *jet, beta, odd) for jet in jets))]
    return np.einsum("r,z,irzab,jrzab->ij", weights*r**2, wz, h, p) * np.sqrt(1-beta**2) / (8*NEWTON_G)


def cap_bare_current(r, weights, frequencies, beta, time, odd, gauge):
    pairing = cap_bare_pairing(r, weights, frequencies, beta, time, odd, gauge)
    return pairing-pairing.T


def transfer_check(matrices, reference, evolution):
    """Compare normalized transfers in the same transported endpoint polarization."""
    frame = canonical_frame(reference[:2, :2])
    mass, stiffness = [frame.T @ block @ frame for block in (reference[:2, :2], (reference @ evolution)[:2, :2])]
    initial = packet(stiffness)
    duration = CAP_TIMES[-1] - CAP_TIMES[0]

    def exact(m, k):
        return np.array([propagate(initial, np.linalg.inv(m), k, duration, euclidean)[0]
                         for euclidean in (False, True)])

    control = exact(mass, stiffness)
    overlaps, errors = [], []
    for bare_mass, bare_stiffness, _ in matrices:
        m, k = [frame.T @ block[:2, :2] @ frame for block in (bare_mass, bare_stiffness)]
        actual = exact(m, k)
        np.testing.assert_allclose(actual, control, rtol=2e-8, atol=2e-9)
        overlaps.append(actual)
        links = np.array([packet_link(m, k, initial, duration, steps)[0] for steps in (4, 8, 16)])
        error = abs(links - actual)
        assert np.all(error[1:] < .28 * error[:-1])
        errors.append(error)
    return overlaps[0], np.max(errors, axis=0)


def check():
    results = {}
    for center in (1.4, 3.):
        r, weights = radial_rule(center, 42)
        walls = r[[0, -1]]
        frequencies = ([unstable_frequency(walls), *stable_frequencies(walls, False, 1)],
                       stable_frequencies(walls, True, 1))
        rows = original_multiplier_rows(r, weights)
        diagnostics = []
        for beta in (.25, -.4):
            ward = compact_ward(r, weights, beta)
            for odd in (False, True):
                for order in (1, 2, 3):
                    raw = shift_schur(r, weights, beta, order, odd, False)
                    compatible = shift_schur(r, weights, beta, order, odd, True)
                    assert raw > .3 and compatible < 2e-9
                    diagnostics.append((ward, raw, compatible))
        cap_errors, radial_errors = [], []
        for odd, rates in enumerate(frequencies):
            reference, evolution, _ = sector_metric(r, weights, rates, odd, None)
            for beta in (0., .25, -.4):
                matrices = [action_form(r, weights, rates, odd, gauge, beta) for gauge in SECTIONS]
                scale = max(np.max(abs(m)) for m in matrices[0])
                for first, second in zip(*matrices):
                    np.testing.assert_allclose(first, second, atol=scale*2e-8, rtol=2e-8)
                m, k, g = matrices[0]
                if beta == 0:
                    np.testing.assert_allclose(m, reference, atol=scale*2e-9, rtol=2e-8)
                    np.testing.assert_allclose(k, reference @ evolution, atol=scale*2e-9, rtol=2e-8)
                    np.testing.assert_allclose(g, 0., atol=scale*2e-9, rtol=0)
                    if not odd:
                        transfer = transfer_check(matrices, reference, evolution)
                results[center, odd, beta] = matrices
            for beta in (.25, -.4, -.25j, .4j):
                for cap in CAP_TIMES:
                    time = -1j*cap if np.iscomplexobj(beta) else cap
                    for gauge in SECTIONS:
                        measured = cap_bare_current(r, weights, rates, beta, time, odd, gauge)
                        control = canonical_matrix(reference)
                        error = np.linalg.norm(measured-control) / np.linalg.norm(control)
                        assert error < 5e-8
                        cap_errors.append(error)
            for gauge, forms in zip(SECTIONS, results[center, odd, -.4]):
                cap = cap_bare_current(r, weights, rates, -.4, CAP_TIMES[0], odd, gauge)
                action_vector = np.concatenate([form.ravel() for form in forms])
                for order in (18, 30):
                    points, quadrature = radial_rule(center, order)
                    coarse_forms = action_form(points, quadrature, rates, odd, gauge, -.4)
                    coarse_cap = cap_bare_current(points, quadrature, rates, -.4, CAP_TIMES[0], odd, gauge)
                    coarse_action = np.concatenate([form.ravel() for form in coarse_forms])
                    for fine, coarse in ((action_vector, coarse_action), (cap, coarse_cap)):
                        error = np.linalg.norm(coarse-fine) / np.linalg.norm(fine)
                        assert error < 2e-9
                        radial_errors.append(error)
        results[center] = (rows, np.array(diagnostics), max(cap_errors), max(radial_errors), transfer)
    return results


if __name__ == "__main__":
    for key, sections in check().items():
        if isinstance(key, float):
            rows, diagnostics, error, radial_error, (overlaps, link_errors) = sections
            print(f"R={key:g} bare multiplier rows {rows}, cap flux error {error:.3e}")
            print(f"  radial quadrature defect across orders 18, 30, 42: {radial_error:.3e}")
            print("  max Ward, min raw Schur, max compatible Schur:",
                  diagnostics[:,0].max(), diagnostics[:,1].min(), diagnostics[:,2].max())
            print(f"  unstable-pair amplitudes: {overlaps[0]:.12g}, {overlaps[1]:.12g}")
            print("  4, 8, 16 time-link errors [Lorentzian, Euclidean]:", link_errors.tolist())
            continue
        center, odd, beta = key
        scale = max(np.max(abs(v)) for v in sections[0])
        defect = max(np.max(abs(a-b)) for a, b in zip(*sections)) / scale
        print(f"R={center:g} odd={odd} tilt={beta:g} relative gauge defect={defect:.3e}")
