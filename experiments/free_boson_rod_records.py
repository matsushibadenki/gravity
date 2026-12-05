"""Average the coupled clock and rod records on canonical interval modes."""

import argparse
from dataclasses import dataclass
from math import lgamma

import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import logsumexp, ndtr

from free_boson_clock_rod import DISPLACEMENT, WIDTH, clock_profile
from free_boson_clock_slice import clock_slice, general_entropy, periodic_difference, slice_observables
from free_boson_dynamical_rod import SPEEDS, preparation


RATE = 64.
TIME = 0.12
CENTERS = np.array([0.25, -0.125])
NOISE = np.array([0.1, 0.06**2])


def disk_rule(radius, radial, angular):
    nodes, weights = np.polynomial.legendre.leggauss(radial)
    r = (nodes+1)*radius/2
    mass = -np.expm1(-radius**2/2)
    angles = 2*np.pi*np.arange(angular)/angular
    directions = np.column_stack((np.cos(angles), np.sin(angles)))
    samples = (r[:, None, None]*directions).reshape(-1, 2)
    weights = np.repeat(radius*weights*r*np.exp(-r*r/2)/(2*mass*angular), angular)
    return samples, weights


def hermite_disk_rule(radius, order):
    nodes, weights = np.polynomial.hermite.hermgauss(order)
    left, right = np.meshgrid(nodes, nodes, indexing="ij")
    points = np.sqrt(2)*np.column_stack((left.ravel(), right.ravel()))
    retained = np.sum(points**2, axis=1) <= radius**2
    joint = np.outer(weights, weights).ravel()/np.pi
    return points[retained], joint[retained]/(-np.expm1(-radius**2/2))


def endpoint_preimage(surface, a, sites, offsets):
    """Invert proper distance from each requested endpoint on a periodic slice."""
    links = np.sqrt(a*a-(np.roll(surface, -1)-surface)**2)
    arc = np.r_[0., np.cumsum(links)]
    n = len(surface)
    wraps, indices = np.divmod(sites, n)
    proper = wraps*arc[-1]+arc[indices]-offsets
    turns, local = np.divmod(proper, arc[-1])
    return np.interp(local, arc, a*np.arange(n+1))+turns*n*a


def normal_panels(edges, rule, small_rule, narrow, interior, exterior_rule, central_parts=1,
                  narrow_parts=1):
    """Integrate the normal measure on panels, retaining its exact panel mass."""
    points, weights = [], []
    for lower, upper in zip(edges[:-1], edges[1:]):
        parts = 1
        if abs((lower+upper)/2) >= interior:
            nodes, legendre = exterior_rule
        elif upper-lower < narrow:
            nodes, legendre = small_rule
            parts = narrow_parts
        else:
            nodes, legendre = rule
            parts = central_parts
        subedges = np.linspace(lower, upper, parts+1)
        for left, right in zip(subedges[:-1], subedges[1:]):
            values = left+(right-left)*(1+nodes)/2
            density_weights = legendre*np.exp(-values**2/2)
            mass = ndtr(-left)-ndtr(-right) if left > 0 else ndtr(right)-ndtr(left)
            points.extend(values)
            weights.extend(mass*density_weights/density_weights.sum())
    return np.array(points), np.array(weights)


def rod_record_axes(root):
    """Columns give the clock and rod directions in the whitened record disk."""
    rod = root[1]/np.linalg.norm(root[1])
    return np.column_stack((rod[::-1]*[1., -1.], rod))


def rod_endpoint_knots(clock_reading, interior, root, surface_at, a):
    sigma = np.linalg.norm(root[1])
    clock_axis, rod_axis = rod_record_axes(root).T
    base = clock_reading*clock_axis
    limit = interior*sigma
    knots = []
    correction_error = 0.
    for offset in (0., DISPLACEMENT, WIDTH, DISPLACEMENT+WIDTH):
        sites = np.arange(np.ceil((offset-limit)/a), np.floor((offset+limit)/a)+1, dtype=int)
        for site in sites:
            value = site*a-offset
            if offset:
                for _ in range(3):
                    t = surface_at(base+(value/sigma)*rod_axis)
                    value = endpoint_preimage(t, a, site, offset)
                t = surface_at(base+(value/sigma)*rod_axis)
                residual = abs(endpoint_preimage(t, a, site, offset)-value)
                correction_error = max(correction_error, residual)
            if abs(value) < limit:
                knots.append(value/sigma)
    return knots, correction_error


def endpoint_disk_rule(radius, clock_order, rod_order, small_order, root, surface_at, a,
                       core=4.5, exterior_order=None, central_parts=1, narrow_parts=1,
                       *, additional_surfaces=()):
    """Split rod integration where proper interval endpoints meet lattice sites."""
    if min(central_parts, narrow_parts) < 1:
        raise ValueError("Central and narrow panels need at least one part")
    rod_sigma = np.linalg.norm(root[1])
    clock_axis, rod_axis = rod_record_axes(root).T
    clock_nodes, clock_weights = np.polynomial.hermite.hermgauss(clock_order)
    rod_rule = np.polynomial.legendre.leggauss(rod_order)
    small_rule = np.polynomial.legendre.leggauss(small_order)
    exterior_rule = (rod_rule if exterior_order is None
                     else np.polynomial.legendre.leggauss(exterior_order))
    points, weights = [], []
    correction_error = 0.
    surfaces = ((root, surface_at), *additional_surfaces)
    for clock, clock_weight in zip(np.sqrt(2)*clock_nodes, clock_weights/np.sqrt(np.pi)):
        if abs(clock) >= radius:
            continue
        base = clock*clock_axis
        cap = np.sqrt(radius**2-clock**2)
        interior = min(core, cap)
        knots = [-cap, -interior, interior, cap]
        for reading_root, surface in surfaces:
            crossings, residual = rod_endpoint_knots(clock, interior, reading_root, surface, a)
            knots.extend(crossings)
            correction_error = max(correction_error, residual)
        sorted_knots = np.unique(np.clip(knots, -cap, cap))
        # Coincident crossings and tiny panels below numerical endpoint accuracy.
        keep = np.r_[True, np.diff(sorted_knots) > 1e-10]
        values, masses = normal_panels(sorted_knots[keep], rod_rule, small_rule,
                                      0.1*a/rod_sigma, interior, exterior_rule, central_parts,
                                      narrow_parts)
        points.extend(base+values[:, None]*rod_axis)
        weights.extend(clock_weight*masses)
    return (np.array(points), np.array(weights)/(-np.expm1(-radius**2/2)),
            correction_error)


def meters(x, centers, length):
    w = np.zeros((2, 3*len(x)))
    w[0, len(x):2*len(x)] = clock_profile(x, centers[0], length)
    w[1, 2*len(x):] = 0.35*clock_profile(x, centers[1], length)
    return w


def measurement(meter, modes, omega):
    observed = meter @ modes
    weighted = observed*(0.5/omega)
    root = np.linalg.cholesky(weighted @ observed.T+np.diag(NOISE))
    return root, np.linalg.solve(root, weighted).T


def spacelike_certificate(clock_modes, omega, posterior, a, radius, rate=RATE):
    """Uniform root, monotonicity and link-slope bounds on the record disk."""
    rows = clock_modes/np.sqrt(a)
    weights = np.linalg.norm(posterior, axis=1)
    position = radius*np.max(abs(rows) @ weights)
    temporal = radius*np.max(abs(rows) @ (weights*omega))
    spatial = radius*np.max(abs(np.roll(rows, -1, axis=0)-rows) @ weights)/a
    monotonicity = rate-temporal
    return TIME-position/rate, TIME+position/rate, monotonicity, spatial/monotonicity


def original_rate_failure_bound(clock_modes, omega, posterior, a):
    """Lower-bound the probability of no future root in the rate-eight benchmark."""
    rate, radius = 8., 3.
    _, _, monotonicity, _ = spacelike_certificate(clock_modes, omega, posterior, a, radius, rate)
    if monotonicity <= 0:
        return 0.
    largest_sd = np.max(np.linalg.norm(clock_modes @ posterior, axis=1))/np.sqrt(a)
    return max(0., ndtr(-rate*TIME/largest_sd)-np.exp(-radius**2/2))


@dataclass
class ClockPolynomial:
    """The conditional mean clock with a bounded spectral Taylor remainder."""

    coefficients: np.ndarray
    half_width: float
    remainder: float
    rate: float

    @classmethod
    def build(cls, modes, omega, posterior, a, certificate, rate):
        lower, upper, monotone, _ = certificate
        half_width = max(TIME-lower, upper-TIME)
        maximum = omega[-1]*half_width
        amplitude = rate*half_width
        degree = 1
        while (np.log(amplitude*omega[-1])+degree*np.log(maximum)-lgamma(degree+1)) > np.log(1e-12):
            degree += 1
        remainder = amplitude*np.exp((degree+1)*np.log(maximum)-lgamma(degree+2))/monotone
        phase = omega*TIME
        trig = (np.cos(phase), -np.sin(phase), -np.cos(phase), np.sin(phase))
        scaled = np.ones_like(omega)
        coefficients = []
        rows = modes/np.sqrt(a)
        for k in range(degree+1):
            coefficients.append(rows @ ((trig[k % 4]*scaled)[:, None]*posterior))
            scaled *= omega*half_width/(k+1)
        return cls(np.array(coefficients), half_width, remainder, rate)

    def surface(self, standardized, ordering=None):
        coefficients = self.coefficients @ standardized
        if ordering is not None:
            coefficients = coefficients[:, ordering]
        derivative = coefficients[1:]*np.arange(1, len(coefficients))[:, None]
        t = np.zeros(coefficients.shape[1])
        for _ in range(12):
            residual = (self.rate*self.half_width*t
                        + np.polynomial.polynomial.polyval(t, coefficients, tensor=False))
            if np.max(abs(residual)) < 1e-12:
                assert np.max(abs(t)) <= 1.
                return TIME+self.half_width*t
            slope = (self.rate*self.half_width
                     + np.polynomial.polynomial.polyval(t, derivative, tensor=False))
            t -= residual/slope
        raise RuntimeError("polynomial clock slice did not converge")


def interval_modes(t, x, origin, a, count, taper, interval_map="cholesky"):
    """Use the same proper-distance mode labels in each interval and record."""
    return interval_mode_basis(t, x, origin, a, count, taper, interval_map)[0]


def interval_mode_basis(t, x, origin, a, count, taper, interval_map):
    dt = np.roll(t, -1)-t
    links = np.sqrt(a*a-dt*dt)
    arc = np.r_[0., np.cumsum(links)]
    length = len(t)*a
    x0 = x[0]+(origin-x[0]) % length
    distance = np.interp(x0, np.r_[x, x[0]+length], arc)
    distance = (arc[:-1]-distance) % arc[-1]
    volume = np.sqrt((links+np.roll(links, 1))/2)
    profiles, factors = [], []
    for start in (0., DISPLACEMENT):
        s = (distance-start)/WIDTH
        inside = (s > 0) & (s < 1)
        angle = np.pi*s[inside]
        rank = len(angle) if count is None else count
        if len(angle) < rank:
            raise ValueError(f"Only {len(angle)} sites support {rank} interval modes")
        samples = (np.sin(np.arange(1, rank+1)[:, None]*angle)
                   * np.sin(angle)**taper * volume[inside])
        # QR preserves the ordered Cholesky modes without squaring the condition
        # number of a highest sine mode sampled very close to an endpoint.
        orthogonal, upper = np.linalg.qr(samples.T)
        signs = np.where(np.diag(upper) < 0., -1., 1.)
        factor = upper.T*signs
        basis = signs[:, None]*orthogonal.T
        if interval_map == "polar":
            left, singular, right = np.linalg.svd(factor, full_matrices=False)
            basis = (left @ right) @ basis
        else:
            singular = np.linalg.svd(factor, compute_uv=False)
            factors.append(factor)
        if singular[-1] <= np.finfo(float).eps*len(angle)*singular[0]:
            raise ValueError(f"Rank-deficient samples for {rank} interval modes")
        rows = np.zeros((rank, len(x)))
        rows[:, inside] = basis
        profiles.append(np.pad(rows, ((0, 0), (0, 2*len(x)))))
    return np.concatenate(profiles), factors


def rotate_to_polar(covariances, means, factors):
    """Rotate paired canonical coordinates to the polar basis of each record."""
    left, _, right = np.linalg.svd(factors, full_matrices=False)
    rotation = left @ right
    rank = rotation.shape[-1]
    canonical = np.zeros((*rotation.shape[:-2], 2*rank, 2*rank))
    canonical[..., :rank, :rank] = rotation
    canonical[..., rank:, rank:] = rotation
    canonical = canonical[:, :, None]
    return (canonical @ covariances @ canonical.swapaxes(-1, -2),
            (canonical @ means[..., None])[..., 0])


@dataclass
class Chain:
    a: float
    length: float
    stiffness: csr_matrix
    omega: np.ndarray
    modes: np.ndarray
    clock_polynomial: ClockPolynomial

    def branch(self, record, steps, count, taper, lab_reference, rod_chart, interval_map="cholesky",
               *, return_factors=False):
        if count is None and interval_map != "cholesky":
            raise ValueError("Full site supports start from the Cholesky interval basis")
        size = len(self.omega)
        n = size//3
        positions = self.a*np.arange(n)
        origin = record[1]
        ordering = None
        if rod_chart:
            pivot = int(np.floor(origin/self.a))
            ordering = (np.arange(n)+pivot) % n
            permutation = np.concatenate([species*n+ordering for species in range(3)])
            positions += pivot*self.a-origin
            meter = meters(positions, CENTERS-origin, self.length)
            # Move the coordinate meter back before multiplying into the common vacuum.
            lab_meter = np.empty_like(meter)
            lab_meter[:, permutation] = meter
            np.testing.assert_allclose(lab_meter, lab_reference[0], atol=2e-13, rtol=0)
            root, posterior = measurement(lab_meter, self.modes, self.omega)
            standardized = np.linalg.solve(root, record)
            stiffness = self.stiffness[permutation][:, permutation]
            origin = 0.
        else:
            meter, root, posterior = lab_reference
            standardized = np.linalg.solve(root, record)
            stiffness = self.stiffness
        t = self.clock_polynomial.surface(standardized, ordering)
        assert t.min() > 0
        rows, factors = interval_mode_basis(t, positions, origin, self.a, count, taper, interval_map)
        # Evolve exactly to the reference time and use midpoint transport only for the tilt.
        covectors = slice_observables(stiffness, self.a, t-TIME, rows, steps, SPEEDS,
                                      frequency_scale=1/self.a)
        q, p = covectors[:size], covectors[size:]
        if rod_chart:
            q_lab, p_lab = np.empty_like(q), np.empty_like(p)
            q_lab[permutation], p_lab[permutation] = q, p
            q, p, meter = q_lab, p_lab, lab_meter
        # Sparse midpoint transport leaves sites outside its computed support
        # exactly zero. Omit those rows from the dense spectral projection.
        support = np.any(q, axis=1) | np.any(p, axis=1)
        supported_modes = self.modes[support]
        q_modes = q[support].T @ supported_modes
        p_modes = p[support].T @ supported_modes
        omega = self.omega
        trace = (q_modes*(0.5/omega)) @ q_modes.T+(p_modes*(0.5*omega)) @ p_modes.T
        angle = omega*TIME
        initial_q = q_modes*np.cos(angle)-p_modes*(omega*np.sin(angle))
        initial_p = q_modes*(np.sin(angle)/omega)+p_modes*np.cos(angle)
        disturbance = (initial_p @ (meter @ self.modes).T)/np.sqrt(4*NOISE)
        correlation = initial_q @ posterior
        conditioned = trace+disturbance @ disturbance.T-correlation @ correlation.T
        means = correlation @ standardized
        # Trace and conditioned states have the same measured geometric pullback.
        states = []
        counts = (count, count) if count is not None else tuple(len(factor) for factor in factors)
        total = sum(counts)
        offset = 0
        for rank in counts:
            indices = np.arange(offset, offset+rank)
            indices = np.r_[indices, total+indices]
            region = np.ix_(indices, indices)
            states.append((np.stack((conditioned[region], trace[region])),
                           np.stack((means[indices], np.zeros(2*rank)))))
            offset += rank
        link_tilt = np.max(abs(np.roll(t, -1)-t))/self.a
        return (states, link_tilt, factors) if return_factors else (states, link_tilt)


def entropy_values(covariances, means, weights, count, tail, omega, purity_tol):
    """Return retained vN averages and erased Rényi-2 with tail bounds."""
    outputs = np.empty((2, 2, 2))
    bounds = np.empty_like(outputs)
    pair_errors = np.empty((2, 2))
    overlap_counts = np.empty((2, 2), dtype=int)
    # Flat preparation-slice fallback for the vN tail. A canonical isometry
    # contracts the covariance. The displacement of a Gaussian changes no entropy.
    covariance_bound = max(0.5/omega[0], 0.5*omega[-1]+max(1/NOISE[0], 0.35**2/NOISE[1])/4)
    fallback_vn = count*(1+np.log(covariance_bound+0.5))
    for region in (0, 1):
        for state in (0, 1):
            cov = covariances[:, region, state]
            v_n = weights @ np.array([general_entropy(v, 0, count) for v in cov])
            log_purity, pair_error, overlap_count = bounded_log_purity(
                weights, cov, means[:, region, state], purity_tol)
            outputs[region, state] = v_n, -log_purity
            bounds[region, state, 0] = tail*max(v_n, fallback_vn)
            bounds[region, state, 1] = renyi_tail_bound(log_purity-pair_error, tail)
            pair_errors[region, state] = pair_error
            overlap_counts[region, state] = overlap_count
    return outputs, bounds, pair_errors.sum(), overlap_counts.sum()


def gaussian_log_overlaps(covariance_sums, difference=None):
    return gaussian_log_overlap_terms(covariance_sums, difference).sum(axis=1)


def gaussian_log_overlap_terms(covariance_sums, difference=None):
    """Log-overlap terms whose prefixes use only the leading coordinates."""
    roots = np.linalg.cholesky(covariance_sums)
    result = -np.log(np.diagonal(roots, axis1=1, axis2=2))
    if difference is not None:
        whitened = np.empty_like(difference)
        for k in range(difference.shape[1]):
            inner = np.einsum("ij,ij->i", roots[:, k, :k], whitened[:, :k])
            whitened[:, k] = (difference[:, k]-inner)/roots[:, k, k]
        result -= 0.5*whitened**2
    return result


def mixture_log_purity(weights, covariances, means, batch=128):
    """Evaluate Gaussian pair overlaps in bounded-memory batches."""
    left, right = np.tril_indices(len(weights))
    log_weights = np.log(weights)
    log_purity = -np.inf
    displaced = np.any(means)
    for start in range(0, len(left), batch):
        i = left[start:start+batch]
        j = right[start:start+batch]
        difference = means[i]-means[j] if displaced else None
        log_overlaps = gaussian_log_overlaps(covariances[i]+covariances[j], difference)
        terms = log_weights[i]+log_weights[j]+log_overlaps+(i != j)*np.log(2)
        log_purity = np.logaddexp(log_purity, logsumexp(terms))
    return log_purity


def bounded_log_purity(weights, covariances, means, tolerance, batch=128):
    """Use the positive overlap kernel to bound the uncomputed contribution."""
    count = len(weights)
    exact_count = count*(count+1)//2
    limit = min(count//4, 160) if tolerance else 0
    if not limit:
        return mixture_log_purity(weights, covariances, means, batch), 0., exact_count

    diagonal = np.empty(count)
    for start in range(0, count, batch):
        block = slice(start, start+batch)
        diagonal[block] = np.exp(gaussian_log_overlaps(2*covariances[block]))
    remainder = diagonal.copy()
    factor = np.empty((count, limit), order="F")
    column = np.zeros(count)
    unresolved = np.ones(count, dtype=bool)
    known_purity = 0.
    evaluated = count
    lower = 0.
    displaced = np.any(means)
    eps = np.finfo(float).eps
    roundoff = 32*eps*max(1., diagonal.max())
    for rank in range(limit):
        pivot = np.argmax(weights*np.sqrt(np.maximum(remainder, 0.)))
        scale = remainder[pivot]
        if scale <= roundoff:
            break
        active = np.flatnonzero(unresolved)
        for start in range(0, len(active), batch):
            block = active[start:start+batch]
            difference = means[block]-means[pivot] if displaced else None
            column[block] = np.exp(gaussian_log_overlaps(covariances[block]+covariances[pivot],
                                                        difference))
        evaluated += len(active)
        # Account for each pivot pair once, including the pivot diagonal.
        known_purity += weights[pivot]*(2*(weights[active] @ column[active])
                                        -weights[pivot]*column[pivot])
        column -= factor[:, :rank] @ factor[pivot, :rank]
        column[~unresolved] = 0.
        factor[:, rank] = column/np.sqrt(scale)
        remainder -= factor[:, rank]**2
        remainder[pivot] = 0.
        unresolved[pivot] = False
        lower += (weights @ factor[:, rank])**2
        allowance = roundoff*(rank+1)
        if np.min(remainder) < -allowance:
            break
        # The residual is PSD. Its off-diagonal entries are bounded by
        # the geometric mean of the residual diagonal entries.
        missing = (weights @ np.sqrt(np.maximum(remainder, 0.)+allowance))**2
        log_lower = np.log(lower-allowance) if lower > allowance else -np.inf
        log_upper = np.log(lower+missing+allowance)
        half_span = (log_upper-log_lower)/2
        if half_span <= tolerance:
            return log_lower+half_span, half_span, evaluated
    # The exact fallback needs only the block between unused pivots.
    count_left = np.count_nonzero(unresolved)
    rest = mixture_log_purity(weights[unresolved], covariances[unresolved], means[unresolved], batch)
    known = np.log(known_purity) if known_purity else -np.inf
    return np.logaddexp(known, rest), 0., evaluated+count_left*(count_left+1)//2


def renyi_tail_bound(log_purity, tail):
    """Absolute Rényi-2 error bound for any normalized omitted state."""
    return np.maximum(-2*np.log1p(-tail),
                      np.log1p((2*tail-tail*tail)*np.expm1(-log_purity)))


def prepare_record_chain(a, length, epsilon, radius, rate, rod_coupling, clock_coupling):
    stiffness, omega, modes = preparation(a, length, epsilon, rod_coupling, clock_coupling)
    n = round(length/a)
    meter = meters(a*np.arange(n), CENTERS, length)
    root, posterior = measurement(meter, modes, omega)
    certificate = spacelike_certificate(modes[n:2*n], omega, posterior, a, radius, rate)
    lower, upper, monotone, tilt = certificate
    assert lower > 0 and monotone > 0 and tilt < 1, certificate
    clock = ClockPolynomial.build(modes[n:2*n], omega, posterior, a, certificate, rate)
    chain = Chain(a, length, csr_matrix(stiffness), omega, modes, clock)
    return chain, (meter, root, posterior), certificate


def record_quadrature(root, surface, a, radius, radial, angular, hermite, split, shared_rule):
    if shared_rule is not None:
        coordinates, weights, residual = shared_rule
        return coordinates @ rod_record_axes(root).T, weights, residual
    if split:
        return endpoint_disk_rule(radius, *split[:3], root, surface, a, *split[3:])
    if hermite:
        points, weights = hermite_disk_rule(radius, hermite)
    else:
        points, weights = disk_rule(radius, radial, angular)
    return points, weights, 0.


def propagate_records(chain, readings, steps, count, taper, reference, chart,
                      interval_map="cholesky", *, collect_factors=False):
    covariances = np.empty((len(readings), 2, 2, 2*count, 2*count))
    means = np.empty((len(readings), 2, 2, 2*count))
    factors = np.empty((len(readings), 2, count, count)) if collect_factors else None
    max_tilt = 0.
    for i, record in enumerate(readings):
        states, link_tilt, factor = chain.branch(record, steps, count, taper, reference,
                                                chart, interval_map, return_factors=True)
        for region, (covariance, mean) in enumerate(states):
            covariances[i, region] = covariance
            means[i, region] = mean
        if collect_factors:
            factors[i] = factor
        max_tilt = max(max_tilt, link_tilt)
    return covariances, means, factors, max_tilt


def shared_endpoint_grid(a, length, radius, rate, rod_coupling, clock_coupling, split):
    chain, (_, root, _), _ = prepare_record_chain(
        a, length, 0., radius, rate, rod_coupling, clock_coupling)
    points, weights, residual = endpoint_disk_rule(
        radius, *split[:3], root, chain.clock_polynomial.surface, a, *split[3:])
    return points @ rod_record_axes(root), weights, residual


def sample(a, length, epsilon, radius, radial, angular, steps, count, taper, rate,
           rod_coupling, clock_coupling, frames, hermite, split, ranks, purity_tol, interval_map,
           shared_rule, compare_polar):
    chain, (meter, root, posterior), certificate = prepare_record_chain(
        a, length, epsilon, radius, rate, rod_coupling, clock_coupling)
    n = round(length/a)
    omega, modes, clock = chain.omega, chain.modes, chain.clock_polynomial
    lower, _, monotone, tilt = certificate
    audit = radius*np.array([0.35, -0.65])
    exact = clock_slice(modes[n:2*n], omega, posterior @ audit, a, periodic_difference(n, a),
                        rate=rate, target=rate*TIME)
    clock_error = np.max(abs(exact-clock.surface(audit)))
    assert clock_error < 1e-12
    maximum_radius = min(radius*TIME/(TIME-lower), radius*rate/(rate-monotone+monotone*tilt))
    points, weights, correction_error = record_quadrature(
        root, clock.surface, a, radius, radial, angular, hermite, split, shared_rule)
    quadrature_mass_error = abs(weights.sum()-1.)
    weights = weights/weights.sum()
    tail = np.exp(-radius**2/2)
    result, bounds, max_tilt = [], [], 0.
    nested = {rank: [] for rank in ranks}
    nested_errors = {rank: [] for rank in ranks}
    polar = {rank: [] for rank in (count, *ranks)} if compare_polar else {}
    polar_errors = {rank: [] for rank in polar}
    states_by_frame = []
    pair_errors, overlap_counts = [], []
    for chart in frames:
        covariances, means, factors, link_tilt = propagate_records(
            chain, points @ root.T, steps, count, taper, (meter, root, posterior), chart,
            interval_map, collect_factors=compare_polar)
        max_tilt = max(max_tilt, link_tilt)
        states_by_frame.append((covariances, means))
        values, allowances, pair_error, overlaps = entropy_values(
            covariances, means, weights, count, tail, omega, purity_tol)
        pair_errors.append(pair_error)
        overlap_counts.append(overlaps)
        result.append(values[1]-values[0])
        bounds.append(allowances.sum(axis=0))
        for rank in ranks:
            keep = np.r_[0:rank, count:count+rank]
            smaller, _, error, _ = entropy_values(covariances[..., keep, :][..., keep],
                                                  means[..., keep], weights, rank, tail, omega,
                                                  purity_tol)
            nested[rank].append(smaller[1]-smaller[0])
            nested_errors[rank].append(error)
        if compare_polar:
            for rank in polar:
                keep = np.r_[0:rank, count:count+rank]
                rotated = rotate_to_polar(covariances[..., keep, :][..., keep],
                                          means[..., keep], factors[..., :rank, :rank])
                values, _, error, _ = entropy_values(*rotated, weights, rank, tail, omega, purity_tol)
                polar[rank].append(values[1]-values[0])
                polar_errors[rank].append(error)
    frame_error = max(np.max(abs(left-right)) for left, right in zip(*states_by_frame)) if len(frames) == 2 else 0.
    return np.array(result), np.array(bounds), {
        "certificate": certificate, "observed_tilt": max_tilt, "frame_state_error": frame_error,
        "quadrature_mass_error": quadrature_mass_error,
        "quadrature_nodes": len(points),
        "shared_record_grid": shared_rule is not None,
        "crossing_error": correction_error,
        "clock_remainder_bound": clock.remainder,
        "clock_replay_error": clock_error,
        "pair_errors": np.array(pair_errors),
        "overlaps": np.array(overlap_counts),
        "nested_pair_errors": {rank: np.array(errors) for rank, errors in nested_errors.items()},
        "polar_pair_errors": {rank: np.array(errors) for rank, errors in polar_errors.items()},
        "certified_radius_supremum": maximum_radius,
        "original_rate_failure_lower_bound": original_rate_failure_bound(
            modes[n:2*n], omega, posterior, a),
    }, nested, polar


def response(a, length=8, amplitude=0.005, radius=8., radial=12, angular=24, steps=2,
             count=4, taper=2, rate=RATE, rod_coupling=0.55, clock_coupling=0.6,
             frames=(False, True), hermite=10, split=(), ranks=(), purity_tol=0.,
             interval_map="cholesky", shared_record_grid=False, compare_polar=False):
    assert all(0 < rank < count for rank in ranks)
    if not np.isfinite(purity_tol) or purity_tol < 0.:
        raise ValueError("Purity tolerance must be finite and nonnegative")
    if interval_map not in ("cholesky", "polar"):
        raise ValueError("Unknown interval map")
    if ranks and interval_map == "polar":
        raise ValueError("Nested ranks require the Cholesky interval map")
    if compare_polar and interval_map != "cholesky":
        raise ValueError("The paired map comparison starts from the Cholesky map")
    shared_rule = None
    if shared_record_grid:
        if not split:
            raise ValueError("The shared endpoint rule requires split quadrature")
        shared_rule = shared_endpoint_grid(a, length, radius, rate, rod_coupling,
                                           clock_coupling, split)
    minus, plus = [sample(a, length, sign*amplitude, radius, radial, angular, steps, count,
                          taper, rate, rod_coupling, clock_coupling, frames, hermite, split, ranks,
                          purity_tol, interval_map, shared_rule, compare_polar)
                   for sign in (-1, 1)]
    responses = (plus[0]-minus[0])/(2*amplitude)
    bounds = (minus[1]+plus[1])/(2*amplitude)
    nested_gaps = {}
    for rank in ranks:
        smaller = (np.array(plus[3][rank])-minus[3][rank])/(2*amplitude)
        nested_gaps[rank] = smaller[:, 0]-smaller[:, 1]
    polar_gaps = {}
    for rank in plus[4]:
        values = (np.array(plus[4][rank])-minus[4][rank])/(2*amplitude)
        polar_gaps[rank] = values[:, 0]-values[:, 1]
    return {
        "responses": responses, "gaps": responses[:, 0]-responses[:, 1],
        "nested_gaps": nested_gaps,
        "polar_gaps": polar_gaps,
        "polar_pair_gap_bounds": {rank: (minus[2]["polar_pair_errors"][rank]
                                        +plus[2]["polar_pair_errors"][rank])/(2*amplitude)
                                  for rank in polar_gaps},
        "pair_gap_bound": (minus[2]["pair_errors"]+plus[2]["pair_errors"])/(2*amplitude),
        "nested_pair_gap_bounds": {rank: (minus[2]["nested_pair_errors"][rank]
                                         +plus[2]["nested_pair_errors"][rank])/(2*amplitude)
                                   for rank in ranks},
        "tail_mass": np.exp(-radius**2/2), "gap_tail_bound": bounds.sum(axis=1).max(axis=0),
        "diagnostics": (minus[2], plus[2]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacings", type=int, nargs="+", default=(16, 24, 32, 48))
    parser.add_argument("--radial", type=int, default=12)
    parser.add_argument("--angular", type=int, default=24)
    parser.add_argument("--count", type=int, default=4)
    parser.add_argument("--taper", type=int, default=2)
    parser.add_argument("--hermite", type=int, default=10, help="use 0 for polar quadrature")
    parser.add_argument("--steps", type=int, default=2)
    parser.add_argument("--split", type=int, nargs=3, metavar=("CLOCK", "ROD", "NARROW"))
    parser.add_argument("--exterior-order", type=int,
                        help="Gauss order in the two outer rod panels")
    parser.add_argument("--central-parts", type=int, default=1,
                        help="equal subdivisions of each regular central rod panel")
    parser.add_argument("--shared-record-grid", action="store_true",
                        help="use zero-source panel nodes for both source signs")
    parser.add_argument("--ranks", type=int, nargs="*", default=())
    parser.add_argument("--purity-tol", type=float, default=0.,
                        help="target log-purity half-width for the positive-kernel approximation")
    parser.add_argument("--interval-map", choices=("cholesky", "polar"), default="cholesky")
    parser.add_argument("--compare-polar", action="store_true",
                        help="also evaluate polar gaps using the same propagated states")
    parser.add_argument("--lab-only", action="store_true")
    args = parser.parse_args()
    split = args.split
    if args.shared_record_grid and not split:
        parser.error("--shared-record-grid requires --split")
    if args.exterior_order is not None or args.central_parts != 1:
        if not split:
            parser.error("panel controls require --split")
        split = (*split, 4.5, args.exterior_order, args.central_parts)
    np.set_printoptions(precision=11)
    for denominator in args.spacings:
        result = response(1/denominator, radial=args.radial, angular=args.angular,
                          count=args.count, taper=args.taper, steps=args.steps, hermite=args.hermite,
                          split=split, ranks=args.ranks,
                          purity_tol=args.purity_tol, interval_map=args.interval_map,
                          shared_record_grid=args.shared_record_grid, compare_polar=args.compare_polar,
                          frames=(False,) if args.lab_only else (False, True))
        print(f"a=1/{denominator}: {result}", flush=True)
        if not args.lab_only:
            tolerance = 1e-9+result["pair_gap_bound"].sum()
            np.testing.assert_allclose(*result["responses"], atol=tolerance, rtol=0)
            for rank, gaps in result["polar_gaps"].items():
                tolerance = 1e-9+result["polar_pair_gap_bounds"][rank].sum()
                np.testing.assert_allclose(*gaps, atol=tolerance, rtol=0)


if __name__ == "__main__":
    main()
