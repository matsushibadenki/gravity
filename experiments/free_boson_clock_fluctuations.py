"""Fixed-information clock readouts and entropy averaged over resolved clock slices."""

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

from free_boson_clock_field import bump, joint_stiffness
from free_boson_clock_slice import (
    clock_slice, general_entropy, periodic_difference, slice_observables,
)
from free_boson_moving_cut import entropy


INFORMATION = 1.0
PROBE_NOISE = 0.1
OUTCOME_WINDOW = 3.0


def model(a, length, epsilon, coupling):
    stiffness, x = joint_stiffness(a, length, epsilon, 0, coupling)
    values, modes = eigh(stiffness, check_finite=False, driver="evd")
    assert values[0] > 0
    return stiffness, x, np.sqrt(values), modes


def probes(x, channels):
    centers = np.r_[np.linspace(0, 0.5, channels), 0.25]
    profiles = np.array([bump(x-center, 0.25) for center in centers])
    return profiles/np.linalg.norm(profiles, axis=1, keepdims=True)


def noise_matrix(noise, count, auxiliary=1):
    return np.r_[np.full(count-auxiliary, noise), np.full(auxiliary, PROBE_NOISE)]


def information(signal, variances):
    normalized = signal/np.sqrt(np.outer(variances, variances))
    return 0.5*np.linalg.slogdet(np.eye(len(signal))+normalized)[1]


def calibrated_noise(omega, modes, profiles, auxiliary=1):
    projected = profiles @ modes[len(modes)//2:]
    signal = (projected*(0.5/omega)) @ projected.T
    return brentq(lambda noise: information(signal, noise_matrix(noise, len(profiles), auxiliary))
                  - INFORMATION, 1e-4, 1e4, xtol=1e-12)


def sample(model_data, a, profiles, noise, quadrature, steps, auxiliary=1, rule=None,
           record_control=False, return_ensemble=False, clock_rate=20):
    stiffness, x, omega, modes = model_data
    sites, size = len(x), len(modes)
    width, shift = round(1/a), round(0.5/a)
    keep = width+shift
    difference = periodic_difference(sites, a)
    position_weight = 0.5/omega
    momentum_weight = 0.5*omega
    field = modes[:keep]
    variances = noise_matrix(noise, len(profiles), auxiliary)
    observed = profiles @ modes[sites:]
    weighted = observed*position_weight
    signal = weighted @ observed.T
    measurement = signal + np.diag(variances)
    count = len(profiles)-auxiliary
    fixed_outcomes = -0.12*np.sqrt(a)*profiles[:count].sum(axis=1)
    link = measurement[:count, count:]
    prediction = np.linalg.solve(measurement[:count, :count], link)
    outcome_mean = prediction.T @ fixed_outcomes
    outcome_variance = measurement[count:, count:] - link.T @ prediction
    readout_root = np.linalg.cholesky(outcome_variance)
    # The posterior position variance excludes the probe's own readout noise.
    intrinsic_variance = np.trace(outcome_variance)-auxiliary*PROBE_NOISE
    assert intrinsic_variance > 0

    x_field = (field*position_weight) @ field.T
    p_field = (field*momentum_weight) @ field.T
    cross = field @ weighted.T
    conditional_x = x_field - cross @ np.linalg.solve(measurement, cross.T)
    fixed_trace = entropy((x_field, p_field), shift, width)-entropy((x_field, p_field), 0, width)
    fixed_conditioned = entropy((conditional_x, p_field), shift, width)-entropy((conditional_x, p_field), 0, width)

    def on_slice(outcome):
        readout = np.r_[fixed_outcomes, outcome]
        mean_modes = weighted.T @ np.linalg.solve(measurement, readout)
        # Set a future clock target and a fixed background rate so the
        # quadrature surfaces remain spacelike and after preparation.
        t = clock_slice(modes[sites:], omega, mean_modes, a, difference,
                        rate=clock_rate, target=0.18*clock_rate)
        assert np.min(t) >= 0
        covectors = slice_observables(stiffness, a, t, keep, steps)
        q_modes = covectors[:size].T @ modes
        p_modes = covectors[size:].T @ modes
        traced = (q_modes*position_weight) @ q_modes.T + (p_modes*momentum_weight) @ p_modes.T
        cross_slice = q_modes @ weighted.T
        disturbance = (covectors[size+sites:].T @ profiles.T)/np.sqrt(4*variances)
        conditioned = (traced + disturbance @ disturbance.T
                       - cross_slice @ np.linalg.solve(measurement, cross_slice.T))
        if return_ensemble:
            return traced, conditioned, q_modes @ mean_modes, t
        states = [traced, conditioned]
        if record_control:
            # Perform the same instrument and keep the primary record only.
            # In particular, discarding the auxiliary outcome retains backaction.
            primary_cross = cross_slice[:, :count]
            unread = (traced + disturbance @ disturbance.T
                      - primary_cross @ np.linalg.solve(measurement[:count, :count],
                                                        primary_cross.T))
            conditional_cross = cross_slice[:, count:] - primary_cross @ prediction
            increment = conditional_cross @ np.linalg.solve(outcome_variance, conditional_cross.T)
            assert np.max(abs(unread-conditioned-increment)) < 1e-10
            states.append(unread)
        entropy_by_state = np.array([[general_entropy(state, start, width) for start in (0, shift)]
                                     for state in states])
        if record_control:
            # At a fixed surface, ignoring the auxiliary result adds Gaussian
            # displacements to the conditioned field state.
            assert np.all(entropy_by_state[2]-entropy_by_state[1] > -1e-9)
        pair = entropy_by_state[:, 1]-entropy_by_state[:, 0]
        return pair, t[round(0.25/a)]

    # Work in a common conditional three-sigma window. This keeps the
    # comparison on the near-future spacelike branch of the clock.
    if rule is None:
        nodes, weights = np.polynomial.legendre.leggauss(quadrature)
        standardized = (OUTCOME_WINDOW*nodes)[:, None]
        weighted_outcomes = weights*np.exp(-standardized[:, 0]**2/2)
        weighted_outcomes /= weighted_outcomes.sum()
    else:
        standardized, weighted_outcomes = rule
    if return_ensemble:
        states = [on_slice(outcome_mean+readout_root @ value) for value in standardized]
        return weighted_outcomes, states, (shift, width)
    pairs, times = zip(*(on_slice(outcome_mean+readout_root @ value)
                         for value in standardized))
    averaged = weighted_outcomes @ np.array(pairs)
    times = np.asarray(times)
    rms_time = np.sqrt(weighted_outcomes @ (times-weighted_outcomes @ times)**2)
    mean_slice = pairs[np.argmin(np.linalg.norm(standardized, axis=1))]
    diagnostics = intrinsic_variance, rms_time, information(signal, variances)-INFORMATION
    return np.r_[fixed_trace, fixed_conditioned, mean_slice, averaged], diagnostics


def response(a, length, counts, quadrature=7, steps=4, amplitude=0.005, coupling=0.6):
    _, x, omega, modes = model(a, length, 0, coupling)
    profiles = [probes(x, count) for count in counts]
    noises = [calibrated_noise(omega, modes, weights) for weights in profiles]
    del modes
    derivatives = []
    for weights, noise in zip(profiles, noises):
        # Calibrate once at zero perturbation, then hold the instrument fixed.
        print(f"a={a:g} L={length} points={len(weights)-1} noise={noise:.9g}",
              flush=True)
    for epsilon in (-amplitude, amplitude):
        prepared = model(a, length, epsilon, coupling)
        results = [sample(prepared, a, weights, noise, quadrature, steps)
                   for weights, noise in zip(profiles, noises)]
        derivatives.append(np.stack([result[0] for result in results]))
        diagnostics = np.array([item[1] for item in results])
        assert np.max(abs(diagnostics[:, 2])) < 1e-4
        print(f"epsilon={epsilon:g} posterior probe variance, slice time SD, information drift\n"
              f"{diagnostics}", flush=True)
    return (derivatives[1]-derivatives[0])/(2*amplitude)


def contrasts(values):
    gaps = values[:, 1::2]-values[:, 0::2]
    return np.column_stack((gaps, gaps[:, 2]-gaps[:, 1]))


def check():
    np.set_printoptions(precision=10)
    counts = (1, 5, 17)
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    results = []
    for a in spacings:
        result = response(a, 8, counts)
        print("responses [fixed traced/conditioned, mean slice traced/conditioned, "
              f"averaged traced/conditioned]\n{result}", flush=True)
        results.append(contrasts(result))
    for first, degree in ((1, 1), (0, 2)):
        intercept = np.polynomial.polynomial.polyfit(spacings[first:],
            np.array(results[first:]).reshape(len(spacings)-first, -1), degree)[0].reshape(len(counts), -1)
        assert np.all(intercept[:, :3] < 0)
        print(f"degree={degree} intercepts [fixed gap, mean gap, averaged gap, fluctuation correction]\n"
              f"{intercept}", flush=True)
    for label, a, length, options in (
        ("quadrature", 1/64, 8, {"quadrature": 11}),
        ("slice integration", 1/64, 8, {"steps": 8}),
        ("box", 1/64, 12, {}),
        ("amplitude", 1/32, 8, {"amplitude": 0.0025}),
        ("uncoupled", 1/16, 8, {"coupling": 0}),
    ):
        result = contrasts(response(a, length, counts, **options))
        print(f"{label} control {result}", flush=True)
        if label == "uncoupled":
            assert np.max(abs(result)) < 1e-8


if __name__ == "__main__":
    check()
