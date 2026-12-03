"""Finite-delay repeatability of the relative position readout."""

import numpy as np

from free_boson_clock_rod import clock_profile
from free_boson_dynamical_rod import preparation
from free_boson_rod_records import CENTERS, NOISE, measurement, meters


PROBE_VARIANCE = 0.04**2


def repeatability(a, length=8, delays=(0., 0.025, 0.05, 0.1, 0.2),
                  radius=8., chart_shift=0.):
    _, omega, modes = preparation(a, length, 0., 0.55, 0.6)
    n = round(length/a)
    pivot = int(np.floor(chart_shift/a))
    order = (np.arange(n)+pivot) % n
    indices = np.concatenate([species*n+order for species in range(3)])
    x = a*np.arange(n)+pivot*a-chart_shift
    basis = modes[indices]
    meter = meters(x, CENTERS-chart_shift, length)
    observed = meter @ basis
    _, posterior = measurement(meter, basis, omega)
    relative = 0.35*(clock_profile(x, 0.35-chart_shift, length) @ basis[:n])-observed[1]
    position_weight = 0.5/omega
    momentum_weight = 0.5*omega

    def posterior_position(left, right):
        return (left*position_weight) @ right-(left @ posterior) @ (right @ posterior)

    intrinsic = posterior_position(relative, relative)
    first_variance = intrinsic+PROBE_VARIANCE
    disk_energy = radius**2/2
    disk_variance = 1-disk_energy/np.expm1(disk_energy)
    result = []
    for delay in delays:
        q = relative*np.cos(omega*delay)
        p = relative*np.sin(omega*delay)/omega
        covariance = posterior_position(relative, q)
        disturbance = (relative @ p)**2/(4*PROBE_VARIANCE)
        clock_rod_noise = (observed @ p)/np.sqrt(4*NOISE)
        second_raw = (posterior_position(q, q)+(p*momentum_weight) @ p
                      + clock_rod_noise @ clock_rod_noise+PROBE_VARIANCE)
        second_variance = second_raw+disturbance
        conditional = second_variance-covariance**2/first_variance
        # Average drift of the conditional means over the retained record disk.
        drift = (q-relative) @ posterior
        rms = np.sqrt(first_variance+second_variance-2*covariance
                      + disk_variance*(drift @ drift))
        result.append((conditional, rms, disturbance))
    return intrinsic, np.array(result)


def main():
    for a in (1/16, 1/32, 1/64):
        intrinsic, lab = repeatability(a)
        _, rod = repeatability(a, chart_shift=-0.13)
        np.testing.assert_allclose(lab, rod, atol=2e-14, rtol=0)
        np.testing.assert_allclose(lab[0, 1], np.sqrt(2*PROBE_VARIANCE), atol=2e-14, rtol=0)
        print(f"a={a:g}, intrinsic variance={intrinsic:.10g}, "
              f"frame difference={np.max(abs(lab-rod)):.3g}\n{lab}", flush=True)


if __name__ == "__main__":
    main()
