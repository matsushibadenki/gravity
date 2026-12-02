"""Several spatial clock modes and unresolved timing noise at fixed information."""

import argparse
from itertools import product

import numpy as np

from free_boson_clock_field import bump
from free_boson_clock_fluctuations import (
    OUTCOME_WINDOW, calibrated_noise, contrasts, model, noise_matrix, probes, sample,
)
from free_boson_clock_slice import clock_slice, periodic_difference


def mode_profiles(x, primary_count, auxiliary_count):
    primary = probes(x, primary_count)[:-1]
    coordinate = (x-0.25)/0.25
    envelope = bump(x-0.25, 0.25)
    raw = np.column_stack([envelope*coordinate**order for order in range(auxiliary_count)])
    orthogonal, triangular = np.linalg.qr(raw, mode="reduced")
    return np.vstack((primary, (orthogonal*np.sign(triangular.diagonal())).T))


def outcome_rule(count, tensor=False):
    # Match the second and fourth moments of each conditional, standardized
    # Gaussian innovation inside [-3, 3]. The joint window is a product.
    nodes, weights = np.polynomial.legendre.leggauss(32)
    z = OUTCOME_WINDOW*nodes
    density = weights*np.exp(-z**2/2)
    density /= density.sum()
    second, fourth = density @ z**2, density @ z**4
    radius = np.sqrt(fourth/second)
    p = second/radius**2
    if tensor or count == 1:
        # In one dimension the axis and corner nodes coincide. The product
        # rule already stores their combined probability at each node.
        configurations = np.array(list(product((0, -1, 1), repeat=count)))
        probability = np.prod(np.where(configurations == 0, 1-p, p/2), axis=1)
    else:
        axes = np.vstack((np.eye(count), -np.eye(count)))
        corners = np.array(list(product((-1, 1), repeat=count)))
        configurations = np.vstack((np.zeros((1, count)), axes, corners))
        corner_probability = p**2
        axis_probability = (p-corner_probability)/2
        center_probability = 1-corner_probability-2*count*axis_probability
        probability = np.r_[center_probability, np.full(2*count, axis_probability),
                            np.full(len(corners), corner_probability/len(corners))]
    assert np.min(probability) > 0
    return radius*configurations, probability


def remaining_time_noise(data, a, profiles, noise, auxiliary):
    """Estimate residual timing SD for finite-width clock probes on the mean slice."""
    _, x, omega, modes = data
    clock_modes = modes[len(x):]
    variances = noise_matrix(noise, len(profiles), auxiliary)
    observed = profiles @ clock_modes
    weighted = observed*(0.5/omega)
    measurement = weighted @ observed.T + np.diag(variances)
    count = len(profiles)-auxiliary
    primary = -0.12*np.sqrt(a)*profiles[:count].sum(axis=1)
    auxiliary_mean = measurement[count:, :count] @ np.linalg.solve(measurement[:count, :count], primary)
    mean_modes = weighted.T @ np.linalg.solve(measurement, np.r_[primary, auxiliary_mean])
    surface = clock_slice(clock_modes, omega, mean_modes, a, periodic_difference(len(x), a),
                          rate=20, target=3.6)
    estimates = []
    for center in (0.25, 0.75, 1.25):
        weight = bump(x-center, 0.25)
        weight /= np.linalg.norm(weight)
        scale = np.sqrt(a)*weight.sum()
        time = surface[round(center/a)]
        v = weight @ clock_modes
        q = v*np.cos(omega*time)
        p = v*np.sin(omega*time)/omega
        vacuum = np.sum(v**2*(0.5/omega))
        cross = weighted @ q
        disturbance = np.sum((observed @ p)**2/(4*variances))
        posterior = vacuum + disturbance - cross @ np.linalg.solve(measurement, cross)
        clock_rate = 20-(v*omega*np.sin(omega*time)) @ mean_modes/scale
        assert posterior > 0 and clock_rate > 0
        estimates.append(np.sqrt(posterior)/(scale*clock_rate))
    return estimates


def response(a, length, counts=(1, 2, 3), amplitude=0.005, coupling=0.6,
             steps=4, tensor=False, record_control=False):
    data = model(a, length, 0, coupling)
    configurations = []
    for count in counts:
        weights = mode_profiles(data[1], 5, count)
        noise = calibrated_noise(*data[2:], weights, count)
        rule = outcome_rule(count, tensor)
        configurations.append((count, weights, noise, rule))
        residual = remaining_time_noise(data, a, weights, noise, count)
        print(f"L={length:g} a={a:g} modes={count} noise={noise:.9g} "
              f"residual time SD={residual}", flush=True)
    del data
    measurements = []
    for epsilon in (-amplitude, amplitude):
        data = model(a, length, epsilon, coupling)
        values = []
        for count, weights, noise, rule in configurations:
            result, diagnostics = sample(data, a, weights, noise, 7, steps, count, rule,
                                         record_control=record_control)
            values.append(result)
            assert abs(diagnostics[2]) < 1e-4
            print(f"epsilon={epsilon:g} modes={count} resolved time SD={diagnostics[1]:.9g} "
                  f"information drift={diagnostics[2]:.4g}", flush=True)
        measurements.append(values)
    derivatives = (np.array(measurements[1])-measurements[0])/(2*amplitude)
    if record_control:
        _, _, _, mean_full, mean_unread, traced, full, unread = derivatives.T
        return np.stack((full-traced, unread-traced, full-unread, mean_full-mean_unread), axis=1)
    return contrasts(derivatives)


def check():
    np.set_printoptions(precision=10)
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    grid = np.stack([response(a, 8) for a in spacings])
    print("finite-grid gaps [fixed, mean, averaged, fluctuation correction]", grid, flush=True)
    for degree, start in ((1, 1), (2, 0)):
        intercept = np.polynomial.polynomial.polyfit(
            spacings[start:], grid[start:].reshape(len(spacings)-start, -1), degree,
        )[0].reshape(3, -1)
        assert np.all(intercept[:, 2] < 0)
        print(f"degree={degree} intercepts\n{intercept}", flush=True)
    for label, a, length, options, index in (
        ("outcome cubature", 1/64, 8, {"tensor": True}, 2),
        ("slice integration", 1/64, 8, {"steps": 8}, 2),
        ("periodic box", 1/64, 12, {}, 2),
        ("amplitude", 1/32, 8, {"amplitude": 0.0025}, 1),
        ("uncoupled", 1/16, 8, {"coupling": 0}, 0),
    ):
        gaps = response(a, length, **options)
        if label == "uncoupled":
            assert np.max(abs(gaps)) < 1e-8
            print(f"{label} averaged gaps {gaps[:, 2]}", flush=True)
        else:
            print(f"{label} averaged-gap changes {gaps[:, 2]-grid[index, :, 2]}", flush=True)


def check_record_control():
    np.set_printoptions(precision=10)
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    counts = (1, 3)
    grid = []
    for a in spacings:
        values = response(a, 8, counts, record_control=True)
        grid.append(values)
        print(f"a={a:g} gaps [full-trace, primary-only-trace, full-primary-only, "
              f"mean-slice full-primary-only]\n{values}", flush=True)
    grid = np.asarray(grid)
    for degree, start in ((1, 1), (2, 0)):
        fit = np.polynomial.polynomial.polyfit(spacings[start:],
              grid[start:].reshape(len(spacings)-start, -1), degree)[0].reshape(2, -1)
        assert np.all(fit[:, 0] < 0)
        print(f"degree={degree} record-control intercepts\n{fit}", flush=True)
    for label, a, length, index, options in (
        ("periodic box", 1/64, 12, 2, {}),
        ("slice steps", 1/64, 8, 2, {"steps": 8}),
        ("amplitude", 1/32, 8, 1, {"amplitude": 0.0025}),
        ("uncoupled", 1/16, 8, 0, {"coupling": 0}),
    ):
        values = response(a, length, counts, record_control=True, **options)
        if label == "uncoupled":
            assert np.max(abs(values)) < 1e-8
            print("uncoupled gaps", values, flush=True)
        else:
            print(f"{label} changes\n{values-grid[index]}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record-control", action="store_true")
    (check_record_control if parser.parse_args().record_control else check)()
