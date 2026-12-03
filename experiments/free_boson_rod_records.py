"""Average the coupled clock and rod records on canonical interval modes."""

import argparse
from dataclasses import dataclass
from math import lgamma

import numpy as np
from scipy.linalg import solve_triangular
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


def normal_panels(edges, rule, small_rule, narrow):
    """Integrate the normal measure on panels, retaining its exact panel mass."""
    points, weights = [], []
    for lower, upper in zip(edges[:-1], edges[1:]):
        half = (upper-lower)/2
        nodes, legendre = small_rule if 2*half < narrow else rule
        values = lower+half*(1+nodes)
        density_weights = legendre*np.exp(-values**2/2)
        mass = ndtr(-lower)-ndtr(-upper) if lower > 0 else ndtr(upper)-ndtr(lower)
        points.extend(values)
        weights.extend(mass*density_weights/density_weights.sum())
    return np.array(points), np.array(weights)


def endpoint_disk_rule(radius, clock_order, rod_order, small_order, root, surface_at, a,
                       core=4.5):
    """Split rod integration where proper interval endpoints meet lattice sites."""
    rod_sigma = np.linalg.norm(root[1])
    rod_axis = root[1]/rod_sigma
    clock_axis = rod_axis[::-1]*[1., -1.]
    clock_nodes, clock_weights = np.polynomial.hermite.hermgauss(clock_order)
    rod_rule = np.polynomial.legendre.leggauss(rod_order)
    small_rule = np.polynomial.legendre.leggauss(small_order)
    points, weights = [], []
    correction_error = 0.
    offsets = np.array([0., DISPLACEMENT, WIDTH, DISPLACEMENT+WIDTH])
    for clock, clock_weight in zip(np.sqrt(2)*clock_nodes, clock_weights/np.sqrt(np.pi)):
        if abs(clock) >= radius:
            continue
        base = clock*clock_axis
        cap = np.sqrt(radius**2-clock**2)
        interior = min(core, cap)
        physical_limit = interior*rod_sigma
        knots = [-cap, -interior, interior, cap]
        for offset in offsets:
            sites = np.arange(np.ceil((offset-physical_limit)/a),
                              np.floor((offset+physical_limit)/a)+1, dtype=int)
            for site in sites:
                value = site*a-offset
                if offset:
                    for _ in range(3):
                        t = surface_at(base+(value/rod_sigma)*rod_axis)
                        value = endpoint_preimage(t, a, site, offset)
                    t = surface_at(base+(value/rod_sigma)*rod_axis)
                    residual = abs(endpoint_preimage(t, a, site, offset)-value)
                    correction_error = max(correction_error, residual)
                if abs(value) < physical_limit:
                    knots.append(value/rod_sigma)
        sorted_knots = np.unique(np.clip(knots, -cap, cap))
        # Coincident crossings and tiny panels below numerical endpoint accuracy.
        keep = np.r_[True, np.diff(sorted_knots) > 1e-10]
        values, masses = normal_panels(sorted_knots[keep], rod_rule, small_rule,
                                      0.1*a/rod_sigma)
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


def interval_modes(t, x, origin, a, count, taper):
    """Use the same proper-distance mode labels in each interval and record."""
    dt = np.roll(t, -1)-t
    links = np.sqrt(a*a-dt*dt)
    arc = np.r_[0., np.cumsum(links)]
    length = len(t)*a
    x0 = x[0]+(origin-x[0]) % length
    distance = np.interp(x0, np.r_[x, x[0]+length], arc)
    distance = (arc[:-1]-distance) % arc[-1]
    volume = np.sqrt((links+np.roll(links, 1))/2)
    profiles = []
    for start in (0., DISPLACEMENT):
        s = (distance-start)/WIDTH
        inside = (s > 0) & (s < 1)
        rows = np.zeros((count, len(x)))
        angle = np.pi*s[inside]
        rows[:, inside] = (np.sin(np.arange(1, count+1)[:, None]*angle)
                          * np.sin(angle)**taper * volume[inside])
        gram = rows @ rows.T
        values = np.linalg.eigvalsh(gram)
        assert values[0] > 1e-10*values[-1], (len(x), count, values[0], values[-1])
        rows = solve_triangular(np.linalg.cholesky(gram), rows, lower=True, check_finite=False)
        profiles.append(np.pad(rows, ((0, 0), (0, 2*len(x)))))
    return np.concatenate(profiles)


@dataclass
class Chain:
    a: float
    length: float
    stiffness: csr_matrix
    omega: np.ndarray
    modes: np.ndarray
    clock_polynomial: ClockPolynomial

    def branch(self, record, steps, count, taper, lab_reference, rod_chart):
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
        rows = interval_modes(t, positions, origin, self.a, count, taper)
        # Evolve exactly to the reference time and use midpoint transport only for the tilt.
        covectors = slice_observables(stiffness, self.a, t-TIME, rows, steps, SPEEDS,
                                      frequency_scale=1/self.a)
        q, p = covectors[:size], covectors[size:]
        if rod_chart:
            q_lab, p_lab = np.empty_like(q), np.empty_like(p)
            q_lab[permutation], p_lab[permutation] = q, p
            q, p, meter = q_lab, p_lab, lab_meter
        q_modes = q.T @ self.modes
        p_modes = p.T @ self.modes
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
        for j in (0, 1):
            indices = np.arange(j*count, (j+1)*count)
            indices = np.r_[indices, 2*count+indices]
            region = np.ix_(indices, indices)
            states.append((np.stack((conditioned[region], trace[region])),
                           np.stack((means[indices], np.zeros(2*count)))))
        return states, np.max(abs(np.roll(t, -1)-t))/self.a


def entropy_values(covariances, means, weights, count, tail, omega):
    """Return retained vN averages and erased Rényi-2 with tail bounds."""
    outputs = np.empty((2, 2, 2))
    bounds = np.empty_like(outputs)
    # Flat preparation-slice fallback for the vN tail. A canonical isometry
    # contracts the covariance. The displacement of a Gaussian changes no entropy.
    covariance_bound = max(0.5/omega[0], 0.5*omega[-1]+max(1/NOISE[0], 0.35**2/NOISE[1])/4)
    fallback_vn = count*(1+np.log(covariance_bound+0.5))
    for region in (0, 1):
        for state in (0, 1):
            cov = covariances[:, region, state]
            v_n = weights @ np.array([general_entropy(v, 0, count) for v in cov])
            log_purity = mixture_log_purity(weights, cov, means[:, region, state])
            outputs[region, state] = v_n, -log_purity
            bounds[region, state, 0] = tail*max(v_n, fallback_vn)
            bounds[region, state, 1] = renyi_tail_bound(log_purity, tail)
    return outputs, bounds


def mixture_log_purity(weights, covariances, means, batch=128):
    """Evaluate Gaussian pair overlaps in bounded-memory batches."""
    left, right = np.tril_indices(len(weights))
    log_weights = np.log(weights)
    log_purity = -np.inf
    displaced = np.any(means)
    for start in range(0, len(left), batch):
        i = left[start:start+batch]
        j = right[start:start+batch]
        roots = np.linalg.cholesky(covariances[i]+covariances[j])
        log_overlaps = -np.log(np.diagonal(roots, axis1=1, axis2=2)).sum(axis=1)
        if displaced:
            difference = means[i]-means[j]
            whitened = np.empty_like(difference)
            for k in range(difference.shape[1]):
                inner = np.einsum("ij,ij->i", roots[:, k, :k], whitened[:, :k])
                whitened[:, k] = (difference[:, k]-inner)/roots[:, k, k]
            log_overlaps -= 0.5*np.einsum("ij,ij->i", whitened, whitened)
        terms = log_weights[i]+log_weights[j]+log_overlaps+(i != j)*np.log(2)
        log_purity = np.logaddexp(log_purity, logsumexp(terms))
    return log_purity


def renyi_tail_bound(log_purity, tail):
    """Absolute Rényi-2 error bound for any normalized omitted state."""
    return max(-2*np.log1p(-tail),
               np.log1p((2*tail-tail*tail)*np.expm1(-log_purity)))


def sample(a, length, epsilon, radius, radial, angular, steps, count, taper, rate,
           rod_coupling, clock_coupling, frames, hermite, split, ranks):
    stiffness, omega, modes = preparation(a, length, epsilon, rod_coupling, clock_coupling)
    n = round(length/a)
    meter = meters(a*np.arange(n), CENTERS, length)
    root, posterior = measurement(meter, modes, omega)
    certificate = spacelike_certificate(modes[n:2*n], omega, posterior, a, radius, rate)
    lower, upper, monotone, tilt = certificate
    assert lower > 0 and monotone > 0 and tilt < 1, certificate
    clock = ClockPolynomial.build(modes[n:2*n], omega, posterior, a, certificate, rate)
    chain = Chain(a, length, csr_matrix(stiffness), omega, modes, clock)
    audit = radius*np.array([0.35, -0.65])
    exact = clock_slice(modes[n:2*n], omega, posterior @ audit, a, periodic_difference(n, a),
                        rate=rate, target=rate*TIME)
    clock_error = np.max(abs(exact-clock.surface(audit)))
    assert clock_error < 1e-12
    maximum_radius = min(radius*TIME/(TIME-lower), radius*rate/(rate-monotone+monotone*tilt))
    correction_error = 0.
    if split:
        clock_order, rod_order, small_order, *panel_options = split
        points, weights, correction_error = endpoint_disk_rule(
            radius, clock_order, rod_order, small_order, root, clock.surface, a, *panel_options)
    else:
        points, weights = hermite_disk_rule(radius, hermite) if hermite else disk_rule(radius, radial, angular)
    quadrature_mass_error = abs(weights.sum()-1.)
    weights /= weights.sum()
    tail = np.exp(-radius**2/2)
    result, bounds, max_tilt = [], [], 0.
    nested = {rank: [] for rank in ranks}
    states_by_frame = []
    for chart in frames:
        branches = []
        for record in points @ root.T:
            state, link_tilt = chain.branch(record, steps, count, taper,
                                           (meter, root, posterior), chart)
            branches.append(state)
            max_tilt = max(max_tilt, link_tilt)
        covariances, means = (np.stack([np.stack([row[k] for row in branch])
                                      for branch in branches]) for k in (0, 1))
        states_by_frame.append((covariances, means))
        values, allowances = entropy_values(covariances, means, weights, count, tail, omega)
        result.append(values[1]-values[0])
        bounds.append(allowances.sum(axis=0))
        for rank in ranks:
            keep = np.r_[0:rank, count:count+rank]
            smaller, _ = entropy_values(covariances[..., keep, :][..., keep],
                                        means[..., keep], weights, rank, tail, omega)
            nested[rank].append(smaller[1]-smaller[0])
    frame_error = max(np.max(abs(left-right)) for left, right in zip(*states_by_frame)) if len(frames) == 2 else 0.
    return np.array(result), np.array(bounds), {
        "certificate": certificate, "observed_tilt": max_tilt, "frame_state_error": frame_error,
        "quadrature_mass_error": quadrature_mass_error,
        "quadrature_nodes": len(points),
        "crossing_error": correction_error,
        "clock_remainder_bound": clock.remainder,
        "clock_replay_error": clock_error,
        "certified_radius_supremum": maximum_radius,
        "original_rate_failure_lower_bound": original_rate_failure_bound(
            modes[n:2*n], omega, posterior, a),
    }, nested


def response(a, length=8, amplitude=0.005, radius=8., radial=12, angular=24, steps=2,
             count=4, taper=2, rate=RATE, rod_coupling=0.55, clock_coupling=0.6,
             frames=(False, True), hermite=10, split=(), ranks=()):
    assert all(0 < rank < count for rank in ranks)
    minus, plus = [sample(a, length, sign*amplitude, radius, radial, angular, steps, count,
                          taper, rate, rod_coupling, clock_coupling, frames, hermite, split, ranks)
                   for sign in (-1, 1)]
    responses = (plus[0]-minus[0])/(2*amplitude)
    bounds = (minus[1]+plus[1])/(2*amplitude)
    nested_gaps = {}
    for rank in ranks:
        smaller = (np.array(plus[3][rank])-minus[3][rank])/(2*amplitude)
        nested_gaps[rank] = smaller[:, 0]-smaller[:, 1]
    return {
        "responses": responses, "gaps": responses[:, 0]-responses[:, 1],
        "nested_gaps": nested_gaps,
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
    parser.add_argument("--ranks", type=int, nargs="*", default=())
    parser.add_argument("--lab-only", action="store_true")
    args = parser.parse_args()
    np.set_printoptions(precision=11)
    for denominator in args.spacings:
        result = response(1/denominator, radial=args.radial, angular=args.angular,
                          count=args.count, taper=args.taper, steps=args.steps, hermite=args.hermite,
                          split=args.split, ranks=args.ranks,
                          frames=(False,) if args.lab_only else (False, True))
        print(f"a=1/{denominator}: {result}", flush=True)
        if not args.lab_only:
            np.testing.assert_allclose(*result["responses"], atol=1e-9, rtol=0)


if __name__ == "__main__":
    main()
