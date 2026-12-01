"""Semiclassical sensitivity to residual clock timing covariance."""

import numpy as np

from free_boson_clock_field import bump
from free_boson_clock_fluctuations import calibrated_noise, model, noise_matrix
from free_boson_clock_modes import mode_profiles
from free_boson_clock_slice import (
    clock_slice, general_entropy, periodic_difference, slice_observables,
)


def timing_covariance(a, x, omega, clock_modes, surface, mean_modes,
                      centers, observed, weighted, measurement, variances):
    """Symmetrized residual covariance of smeared crossing-time perturbations."""
    weights = np.stack([bump(x-center, 0.25) for center in centers])
    weights /= np.linalg.norm(weights, axis=1, keepdims=True)
    v = weights @ clock_modes
    phase = surface[np.rint(centers/a).astype(int), None]*omega
    q = v*np.cos(phase)
    p = v*np.sin(phase)/omega
    cross = q @ weighted.T
    disturbance = (p @ observed.T)/np.sqrt(4*variances)
    residual = ((q*(0.5/omega)) @ q.T + (p*(0.5*omega)) @ p.T
                + disturbance @ disturbance.T
                - cross @ np.linalg.solve(measurement, cross.T))
    scale = np.sqrt(a)*weights.sum(axis=1)
    rate = 20-((v*omega*np.sin(phase)) @ mean_modes)/scale
    assert min(rate) > 0
    return residual/np.outer(scale*rate, scale*rate)


def slice_gap(data, a, profiles, noise, centers_by_count, scale, steps, interpolation_width):
    stiffness, x, omega, modes = data
    sites, size = len(x), len(modes)
    clock_modes = modes[sites:]
    observed = profiles @ clock_modes
    weighted = observed*(0.5/omega)
    variances = noise_matrix(noise, len(profiles), 3)
    measurement = weighted @ observed.T+np.diag(variances)
    primary = -0.12*np.sqrt(a)*profiles[:-3].sum(axis=1)
    predicted = measurement[-3:, :-3] @ np.linalg.solve(measurement[:-3, :-3], primary)
    mean_modes = weighted.T @ np.linalg.solve(measurement, np.r_[primary, predicted])
    difference = periodic_difference(sites, a)
    surface = clock_slice(clock_modes, omega, mean_modes, a, difference, rate=20, target=3.6)
    width, shift = round(1/a), round(0.5/a)

    def gap(time):
        assert min(time) >= 0 and max(abs(difference @ time)) < 1
        covectors = slice_observables(stiffness, a, time, width+shift, steps)
        q = covectors[:size].T @ modes
        p = covectors[size:].T @ modes
        traced = (q*(0.5/omega)) @ q.T + (p*(0.5*omega)) @ p.T
        cross = q @ weighted.T
        disturbance = (covectors[size+sites:].T @ profiles.T)/np.sqrt(4*variances)
        conditioned = traced+disturbance @ disturbance.T-cross @ np.linalg.solve(measurement, cross.T)
        return sum(sign*(general_entropy(conditioned, start, width)
                         - general_entropy(traced, start, width))
                   for sign, start in ((1, shift), (-1, 0)))

    base = gap(surface)
    estimates = []
    for count in centers_by_count:
        centers = np.linspace(0.25, 1.25, count)
        covariance = timing_covariance(a, x, omega, clock_modes, surface, mean_modes,
                                       centers, observed, weighted, measurement, variances)
        eigenvalues, vectors = np.linalg.eigh(covariance)
        assert np.min(eigenvalues) > 0
        # Fit the compact interpolation coefficients exactly at the anchors.
        basis = np.column_stack([bump(x-center, interpolation_width/2) for center in centers])
        knots = basis[np.rint(centers/a).astype(int)]
        displacements = basis @ np.linalg.solve(knots, vectors*np.sqrt(count*eigenvalues))
        # A symmetric covariance-matched rule. Scaling the perturbations
        # down estimates the quadratic response without large shape changes.
        correction = np.mean([gap(surface+sign*scale*v)-base
                              for v in displacements.T for sign in (-1, 1)])/scale**2
        estimates.append(correction)
        print(f"anchors={count} residual SD={np.sqrt(np.diag(covariance))} "
              f"surface entropy correction={correction:.9g}", flush=True)
    return np.r_[base, estimates]


def response(a, length, counts=(3, 5), scale=1, steps=4, coupling=0.6,
             interpolation_width=0.9):
    _, x, omega, modes = model(a, length, 0, coupling)
    profiles = mode_profiles(x, 5, 3)
    noise = calibrated_noise(omega, modes, profiles, 3)
    del modes
    values = [slice_gap(model(a, length, epsilon, coupling), a, profiles, noise,
                        counts, scale, steps, interpolation_width)
              for epsilon in (-0.005, 0.005)]
    return (values[1]-values[0])/0.01


def check():
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    grid = []
    for a in spacings:
        result = response(a, 8)
        grid.append(result)
        print(f"a={a:g} mean-slice gap and residual corrections={result}", flush=True)
    grid = np.array(grid)
    for degree, start in ((1, 1), (2, 0)):
        fit = np.polynomial.polynomial.polyfit(spacings[start:], grid[start:], degree)[0]
        assert np.all(fit[0]+fit[1:] < 0)
        print(f"degree={degree} intercepts={fit}, adjusted gaps={fit[0]+fit[1:]}", flush=True)
    for label, length, options in (
        ("shape amplitude", 8, {"scale": 0.5}),
        ("slice steps", 8, {"steps": 8}),
        ("interpolation width", 8, {"interpolation_width": 1.1}),
        ("box", 12, {}),
        ("decoupled", 8, {"coupling": 0}),
    ):
        result = response(1/64, length, **options)
        print(f"{label} result={result} change={result-grid[2]}", flush=True)
        if label == "decoupled":
            assert np.max(abs(result)) < 1e-8


if __name__ == "__main__":
    check()
