"""Reference-frame comparison with an interacting rod on a nonuniform clock slice."""

from itertools import product

import numpy as np
from scipy.linalg import eigh
from scipy.special import ndtr

from free_boson_clock_field import bump, joint_stiffness
from free_boson_clock_rod import DISPLACEMENT, WIDTH, clock_profile
from free_boson_clock_slice import (
    clock_slice, general_entropy, periodic_difference, slice_observables,
)


SPEEDS = (1., 0.8, 0.7)


def preparation(a, length, epsilon, rod_coupling, clock_coupling):
    pair, x = joint_stiffness(a, length, epsilon, 0, clock_coupling)
    n = len(x)
    index = np.arange(n)
    gradient = (SPEEDS[2]/a)**2
    stiffness = np.zeros((3*n, 3*n))
    stiffness[:2*n, :2*n] = pair
    stiffness[2*n+index, 2*n+index] = 1.6**2+2*gradient
    neighbor = (index+1) % n
    stiffness[2*n+index, 2*n+neighbor] = stiffness[2*n+neighbor, 2*n+index] = -gradient
    mixing = rod_coupling*bump(x+0.125, 0.75)
    stiffness[index, 2*n+index] = stiffness[2*n+index, index] = mixing
    values, modes = eigh(stiffness, check_finite=False, driver="evd")
    assert values[0] > 0
    return stiffness, np.sqrt(values), modes


def regions(coordinates, t, origin, a):
    """Select proper-length intervals on the piecewise linear clock surface."""
    dt = np.roll(t, -1)-t
    assert np.max(abs(dt)) < a
    arc = np.r_[0., np.cumsum(np.sqrt(a*a-dt*dt))]
    period = len(t)*a
    x0 = coordinates[0]+(origin-coordinates[0]) % period
    grid = np.r_[coordinates, coordinates[0]+period]
    origin_arc = np.interp(x0, grid, arc)
    distance = (arc[:-1]-origin_arc) % arc[-1]
    ordered = np.argsort(distance)
    hard, interpolated = [], []
    for start in (0., DISPLACEMENT):
        hard.append(ordered[(distance[ordered] >= start) & (distance[ordered] < start+WIDTH)])
        ends = origin_arc+np.array([start, start+WIDTH])
        turns, remainder = np.divmod(ends, arc[-1])
        endpoints = np.interp(remainder, arc, grid)+turns*period
        # Entropies at cuts on link midpoints form a continuous interpolant
        # in the two physical endpoints. This resolves subcell motion.
        labels = (endpoints-coordinates[0])/a-0.5
        nearest = np.rint(labels)
        labels = np.where(abs(labels-nearest) < 1e-11, nearest, labels)
        lower = np.floor(labels).astype(int)
        fraction = labels-lower
        weights = np.column_stack((1-fraction, fraction))
        cases = [(weights[0, i]*weights[1, j],
                  np.arange(lower[0]+i+1, lower[1]+j+1) % len(t))
                 for i, j in product(range(2), repeat=2)]
        interpolated.append(cases)
    return hard, interpolated


def frame(stiffness, omega, modes, a, coordinates, origin, meter_centers, outcome, noise,
          steps, clock_target):
    n = len(coordinates)
    size = len(modes)
    length = n*a
    clock_weights, rod_weights, probe_weights = [
        clock_profile(coordinates, center, length) for center in meter_centers
    ]
    # Calibrate the rod and probe position readings in background length units.
    probes = np.zeros((2, size))
    probes[0, n:2*n] = clock_weights
    probes[1, 2*n:] = 0.35*rod_weights
    probe_position = 0.35*(probe_weights @ modes[:n])
    measured = probes @ modes
    x_weight = 0.5/omega
    weighted = measured*x_weight
    reading_covariance = weighted @ measured.T + np.diag(noise)
    posterior_reading = np.linalg.solve(reading_covariance, outcome)
    mean_modes = weighted.T @ posterior_reading

    relative = probe_position-measured[1]
    cross = weighted @ relative
    variance = (relative*x_weight) @ relative-cross @ np.linalg.solve(reading_covariance, cross)
    mean = relative @ mean_modes
    assert variance > 0
    # A second simultaneous-position instrument has independent detector noise.
    repeat_noise = 0.04**2
    predictive_variance = variance+repeat_noise
    gain = variance/predictive_variance
    test_reading = 0.15
    repeated_mean = mean+gain*(test_reading-mean)
    repeated_variance = repeat_noise*(1+gain)
    points = np.linspace(-1., 1., 401)
    cdfs = np.stack((ndtr((points-mean)/np.sqrt(predictive_variance)),
                     ndtr((points-repeated_mean)/np.sqrt(repeated_variance))))

    t = clock_slice(modes[n:2*n], omega, mean_modes, a, periodic_difference(n, a),
                    rate=8, target=clock_target)
    assert np.min(t) > 0
    intervals, interpolated = regions(coordinates, t, origin, a)
    selected = np.unique(np.concatenate(intervals+[sites for cases in interpolated
                                                   for _, sites in cases]))
    covectors = slice_observables(stiffness, a, t, selected, steps, SPEEDS)
    q, p = covectors[:size], covectors[size:]
    q_modes, p_modes = q.T @ modes, p.T @ modes
    traced = (q_modes*x_weight) @ q_modes.T + (p_modes*(0.5*omega)) @ p_modes.T
    backaction = p.T @ probes.T / np.sqrt(4*noise)
    cross_on_slice = q_modes @ weighted.T
    conditioned = (traced + backaction @ backaction.T
                   - cross_on_slice @ np.linalg.solve(reading_covariance, cross_on_slice.T))
    moving, hard_moving = [], []
    for covariance in (conditioned, traced):
        def entropy_on(interval):
            indices = np.searchsorted(selected, interval)
            canonical = np.r_[indices, len(selected)+indices]
            return general_entropy(covariance[np.ix_(canonical, canonical)], 0, len(indices))

        entropies = [sum(weight*entropy_on(interval) for weight, interval in cases if weight)
                     for cases in interpolated]
        moving.append(entropies[1]-entropies[0])
        hard_moving.append(entropy_on(intervals[1])-entropy_on(intervals[0]))
    bracket = q.T @ p-p.T @ q
    identity = np.eye(len(selected))
    symplectic = np.block([[0*identity, identity], [-identity, 0*identity]])
    sign, logdet = np.linalg.slogdet(reading_covariance)
    assert sign == 1
    log_density = -0.5*(outcome @ posterior_reading+logdet+2*np.log(2*np.pi))
    return {
        "moving": np.array(moving), "hard_moving": np.array(hard_moving),
        "cdfs": cdfs, "times": t, "intervals": intervals, "interpolation": interpolated,
        "variance": variance, "repeat_rms": np.sqrt(2*repeat_noise), "repeat_gain": gain,
        "repeat_variance": repeated_variance,
        "canonical_error": np.max(abs(bracket-symplectic)),
        "density": np.exp(log_density), "posterior": conditioned, "selected": selected,
        "backaction": np.linalg.norm(backaction @ backaction.T),
    }


def paired_sample(a, length, epsilon, steps, reading, noise, rod_coupling, clock_coupling):
    stiffness, omega, modes = preparation(a, length, epsilon, rod_coupling, clock_coupling)
    n = round(length/a)
    x = a*np.arange(n)
    origin = reading[1]
    centers = np.array([0.25, -0.125, 0.35])
    target = 8*0.12
    lab = frame(stiffness, omega, modes, a, x, origin, centers, reading, noise, steps, target)
    pivot = int(np.floor(origin/a))
    order = (np.arange(n)+pivot) % n
    permutation = np.concatenate([species*n+order for species in range(len(SPEEDS))])
    rod = frame(stiffness[np.ix_(permutation, permutation)], omega, modes[permutation], a,
                x+(pivot*a-origin), 0., centers-origin, reading, noise, steps, target)
    for left, right in zip(lab["intervals"], rod["intervals"]):
        np.testing.assert_array_equal(left, order[right])
    for left, right in zip(lab["interpolation"], rod["interpolation"]):
        for (lab_weight, lab_sites), (rod_weight, rod_sites) in zip(left, right):
            np.testing.assert_array_equal(lab_sites, order[rod_sites])
            np.testing.assert_allclose(lab_weight, rod_weight, atol=2e-11, rtol=0)
    # The covariance is returned in sorted site order, which can cross the cut.
    lab_sites = lab["selected"]
    rod_sites = order[rod["selected"]]
    alignment = np.argsort(rod_sites)
    np.testing.assert_array_equal(lab_sites, rod_sites[alignment])
    canonical = np.r_[alignment, len(alignment)+alignment]
    posterior_error = np.max(abs(lab["posterior"]-rod["posterior"][np.ix_(canonical, canonical)]))
    return lab, rod, {
        "cdf_error": np.max(abs(lab["cdfs"]-rod["cdfs"])),
        "density_error": abs(lab["density"]-rod["density"]),
        "time_error": np.max(abs(lab["times"][order]-rod["times"])),
        "canonical_error": max(lab["canonical_error"], rod["canonical_error"]),
        "posterior_error": posterior_error,
    }


def response(a, length=8, steps=8, amplitude=0.005, reading=(-0.12, -0.13),
             rod_noise=0.06, clock_variance=0.1, rod_coupling=0.55, clock_coupling=0.6):
    reading = np.asarray(reading)
    noise = np.array([clock_variance, rod_noise**2])
    minus, plus = [paired_sample(a, length, sign*amplitude, steps, reading, noise,
                                 rod_coupling, clock_coupling) for sign in (-1, 1)]
    response_by_frame = np.array([(high["moving"]-low["moving"])/(2*amplitude)
                                  for low, high in zip(minus[:2], plus[:2])])
    lab = plus[0]
    hard_response = (lab["hard_moving"]-minus[0]["hard_moving"])/(2*amplitude)
    return {
        "responses": response_by_frame,
        "gap": response_by_frame[:, 0]-response_by_frame[:, 1],
        "response_error": np.max(abs(response_by_frame[0]-response_by_frame[1])),
        "hard_delta": response_by_frame[0]-hard_response,
        "hard_sites_changed": any(not np.array_equal(low, high)
                                  for low, high in zip(minus[0]["intervals"], lab["intervals"])),
        "slice_span": np.ptp(lab["times"]),
        "max_link_tilt": np.max(abs(np.roll(lab["times"], -1)-lab["times"]))/a,
        "sites": tuple(map(len, lab["intervals"])),
        **{key: lab[key] for key in ("variance", "repeat_rms", "repeat_gain",
                                    "repeat_variance", "backaction")},
        **{key: max(minus[2][key], plus[2][key]) for key in minus[2]},
    }


def check():
    np.set_printoptions(precision=11)
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    results = []
    for a in spacings:
        result = response(a)
        print(f"a={a:g}, L=8 {result}", flush=True)
        results.append(result)
        assert result["slice_span"] > 1e-3
        assert result["response_error"] < 5e-9
        assert result["canonical_error"] < 1e-9
        assert max(result[key] for key in ("cdf_error", "density_error", "time_error")) < 1e-12
    data = np.array([np.r_[r["responses"][0], r["gap"][0]] for r in results])
    for degree, start in ((1, 1), (2, 0)):
        print(f"degree={degree} spatial fits {np.polynomial.polynomial.polyfit(spacings[start:], data[start:], degree)[0]}",
              flush=True)
    for label, options in (
        ("time step / 2", {"steps": 16}), ("time step / 4", {"steps": 32}),
        ("source step / 2", {"amplitude": 0.0025}), ("box", {"length": 12}),
        ("another rod reading", {"reading": (-0.12, 0.21)}),
        ("rod noise", {"rod_noise": 0.12}), ("clock noise", {"clock_variance": 0.2}),
        ("rod decoupled", {"rod_coupling": 0}), ("both decoupled", {"rod_coupling": 0, "clock_coupling": 0}),
    ):
        result = response(1/64, **options)
        print(f"{label}, a=1/64 {result}", flush=True)
        assert result["response_error"] < 5e-9
        if label == "both decoupled":
            assert np.max(abs(result["gap"])) < 5e-9


if __name__ == "__main__":
    check()
