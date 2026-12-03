"""Compatible tilted ADM gauge charts and a high-frequency constraint-resolution test."""

import numpy as np
from numpy.polynomial import Legendre, Polynomial
from numpy.polynomial.legendre import leggauss
from scipy.linalg import block_diag, expm, svdvals
from scipy.special import spherical_jn

from tilted_adm_contour import complex_logparts, packet_link
from tilted_collar_angular_domain import CAP_TIMES, HALF_WIDTH, unstable_frequency
from tilted_collar_cutoff import spectral_energy
from tilted_collar_packet import (
    SECTIONS, canonical_frame, cap_current, canonical_matrix, mode_profiles, packet, propagate, sector_metric,
)
from tilted_wall_high_momentum import corner_ward, metric_profile, surface_root


DURATION = CAP_TIMES[1] - CAP_TIMES[0]


def radial_rule(center, count):
    """Include the physical wall endpoints in the common integration grid."""
    legendre = Legendre.basis(count - 1)
    x = np.r_[-1., legendre.deriv().roots(), 1.]
    weight = 2 * HALF_WIDTH / (count * (count - 1) * legendre(x)**2)
    return center + HALF_WIDTH * x, weight


def radial_lifts():
    """Two trace lifts and two zero-trace lifts with unit normal first jets."""
    x = Polynomial([0., 1.])
    width = 2 * HALF_WIDTH
    trace = ((1-x)**2 * (1+.7*x) + .3*x**2*(1-x),
             x*x*(1+.4*(1-x)) - .2*x*(1-x)**2)
    jets = (width*x*(1-x)**2, width*x*x*(x-1))
    return trace, jets


def tilt_generator(radius, beta, kind, value, derivative, second):
    """Metric and ADM momentum-density variations from an actual tilted slice deformation."""
    eta = 1 / np.sqrt(1 - beta**2)
    k = beta * eta / radius
    zero = np.zeros_like(value)
    h = np.zeros((len(radius), 6), dtype=np.result_type(beta, value))
    curvature = np.zeros_like(h)
    if kind == "lapse":
        h[:, 2] = 2 * k * value
        curvature[:, :4] = np.stack((eta**2 * second,
                                    eta * (derivative - value / radius) / radius,
                                    eta**2 * derivative / radius - 3 * value / radius**2 + k**2 * value,
                                    value / radius**2), axis=1)
    elif kind == "radial":
        h[:, :4] = np.stack((2 * eta * derivative, value / radius,
                            2 * eta * value / radius, zero), axis=1)
        curvature[:, 2] = k * eta * value / radius
    elif kind == "polar":
        h[:, :4] = np.stack((zero, eta * (derivative - value / radius),
                            -6 * value / radius, 2 * value / radius), axis=1)
        curvature = k[:, None] * h
    elif kind == "axial":
        h[:, 4:] = np.stack((eta * (derivative - value / radius), 2 * value / radius), axis=1)
        curvature = k[:, None] * h
    else:
        raise ValueError(kind)

    momentum = curvature.copy()
    momentum[:, 0] = -2 * curvature[:, 2] + k * h[:, 0]
    momentum[:, 1] += k * h[:, 1]
    momentum[:, 2] = -curvature[:, 0] - curvature[:, 2] + k * (h[:, 2] - h[:, 0] / 2)
    momentum[:, 4] += k * h[:, 4]
    return h, momentum


def spatial_gauge_matrix(center, beta, order, radial_count=None, *, bubble_power=1):
    """All proper lapse and shift polynomial tests and the eight wall trace lifts."""
    r, weights = radial_rule(center, 2 * order + 10 if radial_count is None else radial_count)
    coordinate = (r - center) / HALF_WIDTH
    common = []
    for j in range(order - 1):
        bubble = Legendre([2/3, 0., -2/3])**bubble_power * Legendre.basis(j)
        common.append(tuple(bubble.deriv(d)(coordinate) / HALF_WIDTH**d for d in range(3)))
    trace, _ = radial_lifts()
    x = (1 + coordinate) / 2
    wall_profiles = [tuple(p.deriv(d)(x) / (2 * HALF_WIDTH)**d for d in range(3)) for p in trace]
    kinds = ("lapse", "radial", "polar", "axial")
    scale = np.sqrt(weights[:, None] * r[:, None]**2 * np.sqrt(1-beta**2)
                    * np.array([1., 12., 2., 12., 12., 12.]))

    def pack(field):
        return np.concatenate([(v * scale).ravel() for v in field])

    proper = np.column_stack([pack(tilt_generator(r, beta, kind, *p)) for kind in kinds for p in common])
    wall = []
    eta = 1 / np.sqrt(1 - beta**2)
    for p in wall_profiles:
        n = pack(tilt_generator(r, beta, "lapse", *p))
        v = pack(tilt_generator(r, beta, "radial", *p))
        wall.extend((eta * (n-beta*v), eta * (v-beta*n),
                     pack(tilt_generator(r, beta, "polar", *p)),
                     pack(tilt_generator(r, beta, "axial", *p))))
    return proper, np.column_stack(wall)


def symplectic(left, right):
    mid = left.shape[0] // 2
    return left[:mid].T @ right[mid:] - left[mid:].T @ right[:mid]


def ward_check(center, beta, order):
    proper, wall = spatial_gauge_matrix(center, beta, order)
    scale = np.linalg.norm(proper, axis=0)
    proper /= scale
    assert svdvals(proper)[-1] > 1e-8
    gp = symplectic(proper, proper)
    mixed = symplectic(proper, wall)
    wall_form = symplectic(wall, wall)
    canonical, _ = np.linalg.qr(proper)
    half = len(canonical) // 2
    dual = canonical.conj()
    partner = np.vstack((-dual[half:], dual[:half]))
    np.testing.assert_allclose(symplectic(canonical, partner), np.eye(len(scale)), rtol=0, atol=3e-13)
    probe = np.sin(np.arange(len(canonical), dtype=float))[:, None]
    projected = probe - partner @ symplectic(canonical, probe) + canonical @ symplectic(partner, probe)
    np.testing.assert_allclose(symplectic(proper, projected), 0., rtol=0, atol=2e-10)
    # Pull back the fixed-chart symplectic form by z -> z+G_wall X.
    # The field-wall and wall-wall contributions are required together.
    field = np.column_stack((proper, wall))
    bare = symplectic(field, field)
    extension = np.vstack((np.zeros((len(scale), 8)), np.eye(8)))
    pullback = np.column_stack((np.eye(field.shape[1]), extension))
    presymplectic = pullback.T @ bare @ pullback
    extended = block_diag(presymplectic, np.zeros((8, 8)))
    extended[-16:-8, -8:] = np.eye(8)
    extended[-8:, -16:-8] = -np.eye(8)
    orbit = np.vstack((-extension, np.eye(8), np.zeros((8, 8))))
    moment = np.vstack((np.zeros((len(extended)-8, 8)), -np.eye(8)))
    np.testing.assert_allclose(extended @ orbit, moment, rtol=0, atol=1e-13)
    assert np.linalg.norm(bare @ extension) > 1.
    error = np.max(abs(gp))
    assert error < 2e-10
    return error, np.linalg.norm(mixed), np.linalg.norm(wall_form)


def time_polynomials(count):
    """Exact proper-time derivative and cap evaluations in a common modal basis."""
    degree = np.arange(count)
    i, j = degree[:, None], degree[None, :]
    derivative = (2 / DURATION) * np.sqrt((2*i+1)*(2*j+1)) * ((j > i) & ((j-i) % 2 == 1))
    caps = np.stack(((-1.)**degree, np.ones(count))) * np.sqrt(2*degree+1)
    return derivative, caps


def wall_trace_blocks(beta, time_count):
    derivative, caps = time_polynomials(time_count)
    trace, jets = radial_lifts()
    walls = np.array([0., 1.])
    radial = np.stack([p.deriv()(walls) / (2 * HALF_WIDTH) for p in trace], axis=1)
    jet_trace = np.stack([p(walls) for p in jets], axis=1)
    jet_normal = np.stack([p.deriv()(walls) / (2 * HALF_WIDTH) for p in jets], axis=1)
    np.testing.assert_allclose(jet_trace, 0., rtol=0, atol=2e-15)
    np.testing.assert_allclose(jet_normal, np.eye(2), rtol=0, atol=2e-15)
    spatial = np.kron(radial, np.eye(time_count))
    temporal = beta * np.kron(np.eye(2), derivative)
    naive = -2 * (spatial - temporal)
    corrected = -2 * (spatial + beta * np.kron(jet_normal, derivative)
                      - temporal - beta**2 * np.kron(jet_trace, derivative @ derivative))
    return naive, corrected, radial, caps


def wall_conditioning(beta):
    data = []
    for count in (4, 8, 12, 16, 24):
        naive, corrected, radial, caps = wall_trace_blocks(beta, count)
        nodes, weights = leggauss(80)
        values = np.stack([expm(radial * (DURATION * x / (2 * beta))) @ [1., .3] for x in nodes])
        polynomials = np.stack([Legendre.basis(n)(nodes) * np.sqrt(2*n+1) for n in range(count)])
        coefficients = (values.T @ (weights[:, None] * polynomials.T) / 2).ravel()
        near = np.linalg.norm(naive @ coefficients) / np.linalg.norm(coefficients)
        conditioned = svdvals(corrected)[-1]
        anchors = np.kron(np.eye(2), caps) @ coefficients
        assert np.linalg.norm(anchors) / np.linalg.norm(coefficients) > 1
        data.append((count, near, conditioned, svdvals(naive)[-1]))
    data = np.array(data)
    assert data[-1, 1] < 2e-8 and data[0, 1] > 1e-2
    assert np.min(data[:, 2]) > 1.
    return data


def lapse_visibility(center, beta, wave, order, time_count):
    """Projection of an exact negative wall profile on all proper lapse tests."""
    walls = center + HALF_WIDTH * np.array([-1., 1.])
    eigenvalue = surface_root(walls, wave, 0, "position")

    def constraint(radius):
        a, b, _, rr, _, s, _ = metric_profile(walls, radius, wave, eigenvalue, 0)[0].T
        trace = a + rr + 2 * s
        normal = (a-trace/2 + 2j*beta*b + beta**2*(rr-trace/2)) / (1+beta**2)
        return normal * np.exp(1j * wave * beta * (radius-center))

    def tests(radius):
        x = (radius-center) / HALF_WIDTH
        return (1-x*x)[:, None] * np.stack([Legendre.basis(j)(x) for j in range(order-1)], axis=1)

    r, weights = radial_rule(center, 2 * order + 10)
    gram_fields = tests(r)
    mass = weights * r**2
    gram = gram_fields.T @ (mass[:, None] * gram_fields)
    sampled = gram_fields.T @ (mass * constraint(r))
    # Independent resolution of the inward layer at the same physical width.
    nodes, gw = leggauss(max(64, order + 16))
    layer = min(HALF_WIDTH, 24 / wave)
    widths = np.array([layer, 2 * HALF_WIDTH - layer])
    starts = walls[0] + np.array([0., layer])
    radial = (starts[:, None] + (nodes+1) * widths[:, None] / 2).ravel()
    weight = (widths[:, None] * gw / 2).ravel() * radial**2
    data = constraint(radial)
    exact = tests(radial).T @ (weight * data)
    norm = np.vdot(data, weight * data).real

    def fraction(load):
        return np.sqrt(max(0., np.vdot(load, np.linalg.solve(gram, load)).real / norm))

    j = np.arange(time_count)
    time = np.sqrt(np.sum((2*j+1) * spherical_jn(j, wave * DURATION / 2)**2))
    return fraction(sampled) * time, fraction(exact) * time


def embedding_gauge_matrix(center, order, time_count, beta, section, *, radial_count=None,
                           continued_slope=None, bubble_power=1, time_factor=1., outgoing_speed=1.):
    """All proper gauge, wall and matched corner rows on a tensor product grid."""
    generators, _ = spatial_gauge_matrix(center, beta, order, radial_count, bubble_power=bubble_power)
    scales = np.linalg.norm(generators, axis=0)
    dual, proper_kernel = np.linalg.qr(generators / scales)
    slope = beta if continued_slope is None else continued_slope
    if continued_slope is not None:
        continued, _ = spatial_gauge_matrix(center, slope, order, radial_count, bubble_power=bubble_power)
        proper_kernel = dual.T @ (continued / scales)
    local = np.kron(proper_kernel, np.eye(time_count))
    proper = len(local)
    _, normal, _, _ = wall_trace_blocks(beta, time_count)
    if section == "position":
        normal = np.eye(2 * time_count)
    if section == "outgoing":
        # One row fixes the initial coordinate representative. The later
        # rows use the proper radial derivative and a retarded wall-time link.
        identity = np.eye(time_count)
        time_link = (identity-np.eye(time_count, k=-1))*(time_count-1)*time_factor/DURATION
        time_link[0] = 0.
        initial_rows = [0, time_count]
        normal = normal-2*outgoing_speed*np.kron(np.diag([-1., 1.]), time_link)
        normal[initial_rows] = np.eye(2*time_count)[initial_rows]
    wall = block_diag(normal, np.eye(6 * time_count))
    # Time variables below are stored at the same nodes as the packet history.
    caps = np.eye(time_count)[[0, -1]]
    matching = -np.kron(np.eye(8), caps)
    # The derivative of a proper radial ghost contributes to the rr row even
    # though its value vanishes at both walls.
    mixed = np.zeros((8 * time_count, proper), dtype=proper_kernel.dtype)
    if section in ("metric", "outgoing") and bubble_power == 1:
        endpoints = np.array([-1., 1.])
        radial = (4 / HALF_WIDTH) * endpoints[:, None] * np.stack(
            [Legendre.basis(n)(endpoints) for n in range(order-1)], axis=1)
        eta = 1 / np.sqrt(1 - slope**2)
        stride = (order-1) * time_count
        n = order - 1
        mixed[:2*time_count, :stride] = slope * eta * np.kron(radial / scales[:n], np.eye(time_count))
        mixed[:2*time_count, stride:2*stride] = eta * np.kron(radial / scales[n:2*n], np.eye(time_count))
        if section == "outgoing":
            mixed[initial_rows] = 0.
    return np.block([[local, np.zeros((proper, wall.shape[0] + 16))],
                     [mixed, wall, np.zeros((wall.shape[0], 16))],
                     [np.zeros((16, proper)), matching, np.eye(16)]])


def finite_measure(history, source, gauge, wall_load):
    n, m = len(history), len(gauge)
    # Canonical constraint momenta and chart conditions. Wall rr rows see the
    # physical metric. Corner rows are retained through their trace matrix.
    zero = np.zeros((m, m))
    c = np.block([[wall_load, gauge, zero], [np.zeros((m, n+m)), np.eye(m)]])
    q = block_diag(history, np.zeros((2*m, 2*m)))
    bordered = np.block([[q, -1j*c.T], [-1j*c, np.zeros((2*m, 2*m))]])
    log, angle = complex_logparts(bordered)
    reference, phase = complex_logparts(history)
    gauge_density = np.linalg.slogdet(gauge)[1]
    difference = np.array([log - 2*gauge_density - reference, np.angle(np.exp(1j*(angle-phase)))])
    np.testing.assert_allclose(difference, 0., rtol=0, atol=2e-9)
    load = np.r_[source, np.zeros(4*m)]
    np.testing.assert_allclose(load @ np.linalg.solve(bordered, load),
                               source @ np.linalg.solve(history, source), rtol=0, atol=2e-10)
    return np.linalg.norm(difference)


def wall_packet_trace(radius, omega, frame, mass, stiffness, beta, steps):
    """The mode trace in the transported physical packet chart at each wall."""
    base = mode_profiles(radius, omega, False, None)[0][0][[0, -1]]
    field = np.stack((base.real, base.imag), axis=1) @ frame
    generator = np.block([[np.zeros((2, 2)), np.linalg.inv(mass)],
                          [-stiffness, np.zeros((2, 2))]])
    shifted = [np.r_[field[i], np.zeros(2)] @ expm(-1j * beta * (r - np.mean(radius[[0, -1]])) * generator)
               for i, r in enumerate(radius[[0, -1]])]
    count = steps + 1
    derivative = np.gradient(np.eye(count), DURATION / steps, axis=0, edge_order=2)
    return np.vstack([np.kron(np.eye(count), read[:2]) + np.kron(1j * derivative, read[2:] @ mass)
                      for read in shifted])


def contour_on_grid(center, beta):
    x, w = leggauss(40)
    r = center + HALF_WIDTH * np.r_[-1., x, 1.]
    weights = HALF_WIDTH * np.r_[0., w, 0.]
    omega = unstable_frequency(r[[0, -1]])
    base, d, _ = sector_metric(r, weights, [omega], False, None)
    frame = canonical_frame(base)
    initial = packet(frame.T @ base @ d @ frame)
    summaries = []
    for section in SECTIONS:
        raw_mass, d, _ = sector_metric(r, weights, [omega], False, section)
        for offset in CAP_TIMES:
            tilted = cap_current(r, weights, center, -1j*beta, -1j*offset, [omega], False, section)
            np.testing.assert_allclose(tilted, canonical_matrix(raw_mass), rtol=3e-9, atol=2e-8)
        mass = frame.T @ raw_mass @ frame
        stiffness = frame.T @ raw_mass @ d @ frame
        stiffness = (stiffness + stiffness.T) / 2
        values = []
        for order, steps in ((3, 4), (5, 8), (7, 16)):
            amplitude, gap, history, source = packet_link(mass, stiffness, initial, DURATION, steps)
            gauge = embedding_gauge_matrix(center, order, steps+1, beta, section)
            load = np.zeros((len(gauge), len(history)), complex)
            start = 4 * (order-1) * (steps+1)
            if section == "metric":
                load[start:start+2*(steps+1)] = wall_packet_trace(r, omega, frame, mass, stiffness, beta, steps)
            defect = finite_measure(history, source, gauge, load)
            values.append((amplitude, gap, defect, len(gauge)))
        target = np.array([propagate(initial, np.linalg.inv(mass), stiffness, DURATION, euclidean)[0]
                           for euclidean in (False, True)])
        errors = np.array([np.max(abs(row[0] - target)) for row in values])
        assert np.all(errors[1:] < errors[:-1] / 3.5)
        assert min(row[1] for row in values) > 4.
        summaries.append((values, target))
    np.testing.assert_allclose([row[0] for row in summaries[0][0]], [row[0] for row in summaries[1][0]],
                               rtol=2e-11, atol=2e-12)
    return summaries


def check():
    corner_ward()
    results = {}
    center = 1.4
    walls = center + HALF_WIDTH * np.array([-1., 1.])
    energy = spectral_energy(walls)[0]
    stable_factor = np.exp(-DURATION * energy * np.array([1j, 1.]))
    for beta in (.25, -.4):
        ward = np.array([ward_check(center, slope, p)
                         for slope in (beta, -1j*beta) for p in (3, 5, 8, 16)])
        conditioning = wall_conditioning(beta)
        unresolved = np.array([lapse_visibility(1.4, beta, k, 6, 12)
                               for k in (64., 256., 1024., 4096.)])
        resolved = np.array([lapse_visibility(1.4, beta, 4096., p, n)
                             for p, n in ((6, 12), (40, 210), (96, 810), (160, 810))])
        assert unresolved[-1, 1] < 1e-4 and resolved[-1, 1] > .95
        np.testing.assert_allclose(resolved[-1, 0], resolved[-1, 1], rtol=1e-9)
        amplitudes = contour_on_grid(center, beta)
        reduced = amplitudes[0][1] * stable_factor
        np.testing.assert_allclose(reduced, amplitudes[1][1] * stable_factor, rtol=2e-10, atol=0)
        results[beta] = (ward, conditioning, unresolved, resolved, amplitudes, reduced)
    return results


if __name__ == "__main__":
    for beta, (ward, conditioning, unresolved, resolved, amplitudes, reduced) in check().items():
        print(f"beta={beta:g} max normalized proper Ward residual {ward[:,0].max():.3e}")
        print("  naive/corrected wall minimum singular values", conditioning[-1, [3, 2]])
        print("  fixed-grid exact projection", unresolved[:, 1])
        print("  refined-grid exact projection at k=4096", resolved[:, 1])
        for section, (samples, limit) in zip(SECTIONS, amplitudes):
            print(f"  {section}: packet limit {limit}; finite rows and max determinant error",
                  samples[-1][3], max(row[2] for row in samples))
        print("  Reduced radial-cutoff amplitudes", reduced)
