"""Compare field-region sewing with and without position-clock conditioning."""

import argparse

import numpy as np

from free_boson_moving_cut import (
    chain_stiffness, entropy, ground_covariance, interval_covariance, occupations,
)


def joint_covariance(a, length, epsilon, coupling, source_phase=0, profile_name="centered"):
    field, _ = chain_stiffness(a, length, epsilon, source_phase)
    x = (np.arange(len(field))*a + length/2) % length - length/2
    center, radius = {"centered": (0, 0.75), "shifted-narrow": (0.25, 0.5)}[profile_name]
    u = (x-center)/radius
    profile = np.zeros_like(x)
    inside = abs(u) < 1
    profile[inside] = np.exp(1-1/(1-u[inside]**2))
    joint = np.zeros((len(field)+1, len(field)+1))
    joint[:-1, :-1] = field
    joint[-1, -1] = 1.3**2
    joint[:-1, -1] = joint[-1, :-1] = coupling*np.sqrt(a)*profile
    return ground_covariance(joint)


def condition(joint_state, variance):
    x, p = joint_state
    traced = x[:-1, :-1], p[:-1, :-1]
    # Gaussian readout noise adds variance to the clock-position outcome.
    cross = x[:-1, -1]
    conditioned = traced[0] - np.outer(cross, cross)/(x[-1, -1]+variance), traced[1]
    return traced, conditioned


def clock_states(a, length, epsilon, coupling):
    return condition(joint_covariance(a, length, epsilon, coupling), 0)


def sewn_entropy(state, start, width):
    x, p = interval_covariance(state, start, width)
    number = occupations(x, p)

    def log_trace(order):
        return -np.sum(np.log1p(np.expm1(order*np.log1p(number))-number**order))

    # The overlap of two identical centered Gaussian Wigner functions
    # gives the two-copy cyclic trace independently of the spectrum.
    determinant = -0.5*(np.linalg.slogdet(2*x)[1]+np.linalg.slogdet(2*p)[1])
    assert abs(log_trace(2)-determinant) < 1e-9
    step = 1e-5
    replica = -(log_trace(1+step)-log_trace(1-step))/(2*step)
    direct = entropy(state, start, width)
    assert abs(replica-direct) < 1e-8
    return direct, replica, -determinant


def check():
    for length, a in ((8, 1/16), (8, 1/32), (8, 1/64), (8, 1/128), (12, 1/64)):
        width, shift = round(1/a), round(0.5/a)
        for coupling in (0, 0.6):
            responses = []
            for epsilon in (-0.005, 0.005):
                states = clock_states(a, length, epsilon, coupling)
                responses.append(np.array([
                    np.subtract(sewn_entropy(state, shift, width), sewn_entropy(state, 0, width))
                    for state in states
                ]))
            derivative = (responses[1]-responses[0])/0.01
            if coupling == 0:
                assert np.array_equal(derivative[0], derivative[1])
            print(f"L={length} a={a:g} coupling={coupling:g} "
                  f"traced={derivative[0, 0]:.9g} conditioned={derivative[1, 0]:.9g} "
                  f"gap={derivative[1, 0]-derivative[0, 0]:.9g} "
                  f"replica_error={np.max(abs(derivative[:, 1]-derivative[:, 0])):.3g} "
                  f"S2={derivative[:, 2]}")


def resolution_check(length, spacings, strengths=(0.3, 0.6)):
    variances = (0, 0.0001, 0.01, 0.1, 1, 10)
    placements = [(cut, source) for source in (0, 0.5) for cut in (-0.25, 0.25)]
    for profile in ("centered", "shifted-narrow"):
        for coupling in strengths:
            gaps = np.empty((len(spacings), len(placements), len(variances)))
            for i, a in enumerate(spacings):
                width, shift = round(1/a), round(0.5/a)
                for j, (cut, source) in enumerate(placements):
                    if j % 2 == 0:
                        joint_states = [joint_covariance(a, length, eps, coupling, source, profile)
                                        for eps in (-0.005, 0.005)]
                    start = int(np.ceil(cut))

                    def moved(state):
                        return entropy(state, start+shift, width)-entropy(state, start, width)

                    contrasts = []
                    for joint_state in joint_states:
                        traced, _ = condition(joint_state, 0)
                        baseline = moved(traced)
                        contrasts.append([moved(condition(joint_state, noise)[1])-baseline
                                          for noise in variances])
                    gaps[i, j] = (np.array(contrasts[1])-contrasts[0])/0.01
            assert np.max(abs(gaps[:, :, 1]-gaps[:, :, 0])) < 5e-7
            assert np.all(np.diff(abs(gaps), axis=2) < 0)
            print(f"L={length} profile={profile} g={coupling:g}")
            print("finest range", np.stack((gaps[-1].min(0), gaps[-1].max(0)), axis=-1))
            print("sharp spread across spacings", np.ptp(gaps[:, :, 0], axis=1))
            if len(spacings) >= 4:
                linear = np.polynomial.polynomial.polyfit(spacings[-3:], gaps[-3:].reshape(3, -1), 1)[0]
                quadratic = np.polynomial.polynomial.polyfit(spacings, gaps.reshape(len(spacings), -1), 2)[0]
                fits = np.concatenate((linear.reshape(4, -1), quadratic.reshape(4, -1)))
                print("extrapolated range", np.stack((fits.min(0), fits.max(0)), axis=-1))
            print("maximum sharp-limit discrepancy", np.max(abs(gaps[:, :, 1]-gaps[:, :, 0])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resolution", action="store_true")
    if parser.parse_args().resolution:
        resolution_check(8, np.array([1/16, 1/32, 1/64, 1/128]))
        resolution_check(12, np.array([1/64]))
    else:
        check()
