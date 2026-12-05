"""Moving-region entropy on the conditional-mean slice of a Gaussian clock."""

from functools import lru_cache

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import bmat, block_diag, diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import xlogy

from free_boson_clock_field import bump, joint_stiffness
from free_boson_moving_cut import entropy


def periodic_difference(size, a):
    return diags([-np.ones(size-1), np.ones(size-1), [1], [-1]],
                 [-1, 1, -(size-1), size-1], shape=(size, size), format="csr") / (2*a)


def clock_slice(clock_modes, omega, mean_modes, a, difference, rate=1, target=0):
    """Solve rate*t + <T(t,x)> = target near the measurement time."""
    t = np.full(len(clock_modes), target/rate, dtype=float)
    for _ in range(12):
        phase = t[:, None]*omega
        mean = np.einsum("ij,j->i", clock_modes*np.cos(phase), mean_modes)/np.sqrt(a)
        slope = -np.einsum("ij,j->i", clock_modes*np.sin(phase), mean_modes*omega)/np.sqrt(a)
        assert np.min(rate+slope) > rate/2
        residual = rate*t+mean-target
        if np.max(abs(residual)) < 1e-12:
            assert np.max(abs(difference @ t)) < 1
            return t
        t -= residual/(rate+slope)
    raise RuntimeError("clock slice did not converge")


@lru_cache(maxsize=8)
def slice_derivatives(sites, a, species):
    forward = diags([-np.ones(sites), np.ones(sites-1), [1]],
                    [0, 1, -(sites-1)], shape=(sites, sites), format="csr") / a
    difference = periodic_difference(sites, a)
    return forward, difference, block_diag([difference]*species, format="csr")


def slice_observables(stiffness, a, t, keep, steps, speeds=(1., 0.8), frequency_scale=1.):
    """Pull back canonical covectors for a nearest-neighbor chain with on-site mixing.

    Keep a leading site count, select global site indices, or supply mode rows.
    """
    sites = len(t)
    species = len(speeds)
    size = species*sites
    selection = np.arange(keep) if np.isscalar(keep) else np.asarray(keep)
    forward, difference, all_differences = slice_derivatives(sites, a, species)
    speed_squared = np.square(speeds)
    speed2 = np.repeat(speed_squared, sites)
    all_times = np.tile(t, species)
    tilt = np.tile(difference @ t, species)
    link_weight = (t+np.roll(t, -1))/2
    weighted_gradient = forward.T @ diags(link_weight) @ forward
    offsets = np.arange(1-species, species)*sites
    local = [stiffness.diagonal(offset).copy() for offset in offsets]
    local[species-1] -= 2*speed2/a**2
    masses = diags([all_times[:len(values)]*values for values in local], offsets, format="csr")
    spatial = block_diag([coefficient*weighted_gradient for coefficient in speed_squared],
                         format="csr") + masses
    count = len(selection)
    covectors = np.zeros((2*size, 2*count))
    columns = np.arange(count)
    if selection.ndim == 1:
        covectors[selection, columns] = 1.
        covectors[size+selection, count+columns] = 1.
    else:
        covectors[:size, :count] = selection.T
        covectors[size:, count:] = selection.T
    # Balance the kinetic and gradient blocks by a canonical similarity.
    # Convert covectors back to the original coordinates after transport.
    scale = np.sqrt(frequency_scale)
    covectors[:size] /= scale
    covectors[size:] *= scale
    # On t_s=s*t(x), p=(1-c^2*s^2*t'^2)*d_t Q+c^2*s*t'*Q'.
    # Evolve the corresponding s-Hamiltonian with canonical midpoint steps.
    for step in reversed(range(steps)):
        s = (step+0.5)/steps
        inverse = diags(all_times/(1-speed2*(s*tilt)**2))
        mixed = diags(speed2*s*tilt) @ all_differences
        kinetic_mix = inverse @ mixed
        hessian = spatial + mixed.T @ kinetic_mix
        generator = bmat([[-kinetic_mix, frequency_scale*inverse],
                          [-hessian/frequency_scale, kinetic_mix.T]], format="csr")
        covectors = expm_multiply(generator.T/steps, covectors, traceA=0)
    covectors[:size] *= scale
    covectors[size:] /= scale
    return covectors


def general_entropy(covariance, start, width):
    size = len(covariance)//2
    indices = np.arange(start, start+width)
    region = np.r_[indices, size+indices]
    root = np.linalg.cholesky(covariance[np.ix_(region, region)])
    symplectic = root[:width].T @ root[width:] - root[width:].T @ root[:width]
    spectrum = np.linalg.eigvalsh(1j*symplectic)[width:]
    assert np.min(spectrum) > 0.5-1e-8
    occupation = np.maximum(spectrum-0.5, 0)
    return np.sum(xlogy(1+occupation, 1+occupation)-xlogy(occupation, occupation))


def sample(a, length, epsilon, counts, steps, reading, coupling):
    stiffness, x = joint_stiffness(a, length, epsilon, 0, coupling)
    eigenvalues, modes = eigh(stiffness, check_finite=False, driver="evd")
    assert eigenvalues[0] > 0
    omega = np.sqrt(eigenvalues)
    sites = len(x)
    size = 2*sites
    width, shift = round(1/a), round(0.5/a)
    keep = width+shift
    position_weight = 0.5/omega
    field = modes[:keep]
    position = (field*position_weight) @ field.T
    momentum = (field*(0.5*omega)) @ field.T
    difference = periodic_difference(sites, a)

    def moved(entropy_at):
        return entropy_at(shift)-entropy_at(0)

    noise = 0.1
    coordinate_trace = moved(lambda start: entropy((position, momentum), start, width))
    result = []
    for count in counts:
        centers = np.linspace(0, 0.5, count)
        probes = np.array([bump(x-center, 0.25) for center in centers])
        probes /= np.linalg.norm(probes, axis=1, keepdims=True)
        observed = probes @ modes[sites:]
        weighted = observed*position_weight
        measurement = weighted @ observed.T + noise*np.eye(count)
        # This corresponds to a uniform physical reading of the scalar
        # offset before the clock is evolved away from coordinate time zero.
        outcomes = reading*np.sqrt(a)*probes.sum(axis=1)
        mean_modes = weighted.T @ np.linalg.solve(measurement, outcomes)
        t = clock_slice(modes[sites:], omega, mean_modes, a, difference)
        assert np.min(t) >= -1e-12

        cross = field @ weighted.T
        conditioned_x = position - cross @ np.linalg.solve(measurement, cross.T)
        coordinate_conditioned = moved(lambda start: entropy((conditioned_x, momentum), start, width))

        covectors = slice_observables(stiffness, a, t, keep, steps)
        q_modes = covectors[:size].T @ modes
        p_modes = covectors[size:].T @ modes
        slice_trace = (q_modes*position_weight) @ q_modes.T + (p_modes*(0.5*omega)) @ p_modes.T
        # A Gaussian position Kraus operator adds W.T W/(4*noise) to
        # clock momentum covariance, even when the outcomes are discarded.
        disturbance = covectors[size+sites:].T @ probes.T
        slice_unread = slice_trace + disturbance @ disturbance.T/(4*noise)
        cross_slice = q_modes @ weighted.T
        slice_conditioned = slice_unread - cross_slice @ np.linalg.solve(measurement, cross_slice.T)
        result.append([coordinate_trace, coordinate_conditioned,
                       moved(lambda start: general_entropy(slice_trace, start, width)),
                       moved(lambda start: general_entropy(slice_conditioned, start, width)),
                       moved(lambda start: general_entropy(slice_unread, start, width))])
        print(f"sample a={a:g} L={length} epsilon={epsilon:g} channels={count} "
              f"max time={np.max(abs(t)):.6g} max tilt={np.max(abs(difference @ t)):.6g}",
              flush=True)
    return np.array(result)


def response(a, length, counts, steps=4, reading=-0.12, amplitude=0.005, coupling=0.6):
    plus = sample(a, length, amplitude, counts, steps, reading, coupling)
    minus = sample(a, length, -amplitude, counts, steps, reading, coupling)
    return (plus-minus)/(2*amplitude)


def check():
    np.set_printoptions(precision=10)
    counts = (1, 2, 3, 5, 9, 17)
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    results = []
    for a in spacings:
        result = response(a, 8, counts)
        print(f"derivatives a={a:g} columns=coordinate traced, coordinate conditioned, "
              f"slice traced, slice conditioned, slice outcomes discarded\n{result}", flush=True)
        results.append(result)
    results = np.array(results)
    contrasts = np.stack((results[:, :, 1]-results[:, :, 0],
                          results[:, :, 3]-results[:, :, 2],
                          results[:, :, 3]-results[:, :, 1],
                          results[:, :, 2]-results[:, :, 0],
                          results[:, :, 3]-results[:, :, 4]), axis=-1)
    for label, degree, start in (("linear", 1, 1), ("quadratic", 2, 0)):
        intercept = np.polynomial.polynomial.polyfit(spacings[start:],
                          contrasts[start:].reshape(len(spacings)-start, -1), degree)[0]
        intercept = intercept.reshape(len(counts), -1)
        assert np.all(intercept[:, :2] < 0)
        print(f"{label} intercepts [coordinate gap, matched slice gap, "
              f"conditioned shape effect, traced shape effect, "
              f"conditioned minus discarded outcomes]\n{intercept}",
              flush=True)
    for name, a, length, selected, options in (
        ("time integration", 1/128, 8, (1, 5, 17), {"steps": 8}),
        ("time integration finer", 1/128, 8, (1, 5, 17), {"steps": 16}),
        ("periodic box", 1/64, 12, (1, 5, 17), {}),
        ("perturbation amplitude", 1/32, 8, (5, 17), {"amplitude": 0.0025}),
        ("zero reading", 1/32, 8, (5,), {"reading": 0}),
        ("zero coupling", 1/32, 8, (5,), {"coupling": 0}),
    ):
        result = response(a, length, selected, **options)
        print(f"{name} control\n{result}", flush=True)
        if name == "zero reading":
            assert np.max(abs(result[0, :2]-result[0, 2:4])) < 1e-8
        if name == "zero coupling":
            assert abs(result[0, 3]-result[0, 2]) < 1e-8


if __name__ == "__main__":
    check()
