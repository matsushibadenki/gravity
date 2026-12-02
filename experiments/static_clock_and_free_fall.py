"""Compare static clock rates, release dynamics, and tides in one metric."""

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import solve_ivp


def geodesic(lapse, initial_position, times):
    """Integrate the metric geodesic equations in proper time."""
    gradient = lapse.deriv()

    def flow(_, state):
        _, position, ut, ux = state
        n, dn = lapse(position), gradient(position)
        return ut, ux, -2*dn*ut*ux/n, -n*dn*ut**2

    initial = (0., initial_position, 1/lapse(initial_position), 0.)
    result = solve_ivp(flow, (0., times[-1]), initial, t_eval=times, method="DOP853", rtol=2e-13, atol=2e-15)
    assert result.success
    _, position, ut, ux = result.y
    np.testing.assert_allclose(-(lapse(position)*ut)**2+ux**2, -1., rtol=0, atol=2e-12)
    return result.y


def tidal_measurement(lapse, separation, times):
    """Project the separation of nearby geodesics onto the central falling frame."""
    _, position, ut, ux = geodesic(lapse, 0., times)
    left = geodesic(lapse, -separation, times)
    right = geodesic(lapse, separation, times)
    jt, jx = (right[:2]-left[:2])/(2*separation)
    n = lapse(position)
    # e = (u^x/N, N u^t) is the parallel spacelike unit vector in the t,x plane.
    physical = n*(ut*jx-ux*jt)
    return 2*(physical-1)/times**2, 2*(jx-1)/times**2


def probe_energy(lapse, position, momentum, mass, gap, level, coupled):
    rest = mass+gap*level
    energy = np.hypot(rest, momentum)
    redshift = lapse(position)
    if coupled:
        return redshift*energy
    return energy+level*gap*(redshift-1)


def release_acceleration(lapse, mass, gap, level, coupled, duration):
    """Infer acceleration from the trajectories of two calibrated Hamiltonians."""
    rest = mass+gap*level
    gradient = lapse.deriv()

    def flow(_, state):
        position, momentum = state
        energy = np.hypot(rest, momentum)
        if coupled:
            return lapse(position)*momentum/energy, -gradient(position)*energy
        return momentum/energy, -gradient(position)*level*gap

    elapsed = duration/lapse(0.)
    result = solve_ivp(flow, (0., elapsed), (0., 0.), method="DOP853", rtol=2e-13, atol=2e-15)
    assert result.success
    energies = probe_energy(lapse, *result.y, mass, gap, level, coupled)
    np.testing.assert_allclose(energies, energies[0], rtol=0, atol=2e-12)
    return 2*result.y[0, -1]/duration**2


def check():
    gradient, curvature = 0.25, 0.36
    flat = Polynomial([1., gradient])
    curved = Polynomial([1., gradient, curvature/2])
    times = np.array([0.025, 0.05, 0.1])
    flat_tides, flat_coordinate = tidal_measurement(flat, 0.001, times)
    np.testing.assert_allclose(flat_tides, 0., rtol=0, atol=2e-6)
    np.testing.assert_allclose(flat_coordinate[0], gradient**2, rtol=0, atol=1e-5)

    curved_tides, _ = tidal_measurement(curved, 0.001, times)
    errors = abs(curved_tides+curvature)
    assert np.all(np.diff(errors) > 0.) and errors[0] < 2e-5
    fine, _ = tidal_measurement(curved, 0.0005, times)
    np.testing.assert_allclose(fine, curved_tides, rtol=0, atol=2e-6)

    gap = 0.1
    positions = np.array([-0.04, 0., 0.04])
    gradient_probes = np.array([-0.001, 0.001])
    releases = []
    for lapse in (flat, curved):
        holding = lapse.deriv()(0.)/lapse(0.)
        for mass in (0.8, 1.6):
            for coupled in (True, False):
                gaps = (probe_energy(lapse, positions, 0., mass, gap, 1, coupled)
                        -probe_energy(lapse, positions, 0., mass, gap, 0, coupled))
                np.testing.assert_allclose(gaps/gap, lapse(positions), rtol=0, atol=5e-15)
                local_gaps = (probe_energy(lapse, gradient_probes, 0., mass, gap, 1, coupled)
                              -probe_energy(lapse, gradient_probes, 0., mass, gap, 0, coupled))
                inferred = np.diff(np.log(local_gaps))[0]/(gradient_probes[1]-gradient_probes[0])
                np.testing.assert_allclose(inferred, holding, rtol=0, atol=1e-7)
                expected = [-holding, -holding] if coupled else [0., -holding*gap/(mass+gap)]
                acceleration = [release_acceleration(lapse, mass, gap, level, coupled, times[0]) for level in (0, 1)]
                np.testing.assert_allclose(acceleration, expected, rtol=0, atol=3e-5)
                releases.append(acceleration)
    return flat_tides, curved_tides, flat_coordinate, np.array(releases)


if __name__ == "__main__":
    flat_tides, curved_tides, flat_coordinate, releases = check()
    print(f"Rindler tidal coefficient at shortest time {flat_tides[0]:+.8f}")
    print(f"Curved tidal coefficient at shortest time {curved_tides[0]:+.8f}")
    print(f"Untransported Rindler coordinate coefficient {flat_coordinate[0]:+.8f}")
    print(f"Matched Hamiltonian releases {releases[0][0]:+.8f} {releases[0][1]:+.8f}")
    print(f"Clock-only coupling releases {releases[1][0]:+.8f} {releases[1][1]:+.8f}")
