"""Moving-interval entropy of a massive Gaussian scalar on a ring."""

import argparse

import numpy as np
from scipy.linalg import eigh
from scipy.special import xlogy


def chain_stiffness(spacing, length, epsilon, source_phase=0):
    sites = round(length / spacing)
    index = np.arange(sites)
    neighbor = (index + 1) % sites
    x = ((index - source_phase) * spacing + length / 2) % length - length / 2
    # Positive mass retains the periodic zero mode with frequency one.
    profile = np.zeros(sites)
    inside = abs(x) < 0.75
    profile[inside] = np.exp(1 - 1 / (1 - (x[inside] / 0.75)**2))
    stiffness = np.diag(1 + 2 / spacing**2 + epsilon * profile)
    stiffness[index, neighbor] = stiffness[neighbor, index] = -1 / spacing**2
    return stiffness, profile


def ground_covariance(stiffness):
    eigenvalues, modes = eigh(stiffness)
    omega = np.sqrt(eigenvalues)
    return (modes * (0.5 / omega)) @ modes.T, (modes * (0.5 * omega)) @ modes.T


def covariance(spacing, length, epsilon, source_phase=0):
    stiffness, _ = chain_stiffness(spacing, length, epsilon, source_phase)
    return ground_covariance(stiffness)


def interval_covariance(covariances, start, width):
    return tuple(matrix[start:start+width, start:start+width] for matrix in covariances)


def occupations(x, p):
    root = np.linalg.cholesky(x)
    return np.maximum(0, np.sqrt(np.linalg.eigvalsh(root.T @ p @ root)) - 0.5)


def entropy(covariances, start, width):
    occupation = occupations(*interval_covariance(covariances, start, width))
    return np.sum(xlogy(1+occupation, 1+occupation) - xlogy(occupation, occupation))


def check():
    for spacing in (0.125, 0.0625, 0.03125, 0.015625):
        for length in (4, 8, 12):
            width, shift = round(1/spacing), round(0.5/spacing)
            clean = covariance(spacing, length, 0)
            null = entropy(clean, shift, width) - entropy(clean, 0, width)
            assert abs(null) < 1e-10
            responses = []
            for epsilon in (0.02, 0.01, 0.005):
                plus = covariance(spacing, length, epsilon)
                minus = covariance(spacing, length, -epsilon)
                derivatives = [(entropy(plus, i, width) - entropy(minus, i, width))/(2*epsilon)
                               for i in (0, shift)]
                responses.append(np.array([derivatives[0], derivatives[1]-derivatives[0]]))
            step_error = np.max(abs(responses[-1]-responses[-2]))
            assert step_error < 2e-6
            print(f"a={spacing:g} L={length} null={null:.3g} "
                  f"fixed={responses[-1][0]:.9g} moving={responses[-1][1]:.9g} "
                  f"step difference={step_error:.3g}")


def placement_check(length):
    print(f"L={length:g}")
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    responses = {}
    for spacing in spacings:
        width, shift = round(1/spacing), round(0.5/spacing)
        for source_phase in (0, 0.5):
            plus = covariance(spacing, length, 0.005, source_phase)
            minus = covariance(spacing, length, -0.005, source_phase)
            for cut_phase in (-0.25, 0.25):
                # Select sites in [cut_phase*a, cut_phase*a + 1).
                start = int(np.ceil(cut_phase))

                def moved(state):
                    return entropy(state, start+shift, width) - entropy(state, start, width)

                coefficient = (moved(plus) - moved(minus))/0.01
                responses.setdefault((cut_phase, source_phase), []).append(coefficient)
    extrapolations = []
    for placement, values in responses.items():
        linear = np.polynomial.polynomial.polyfit(spacings[-3:], values[-3:], 1)[0]
        quadratic = np.polynomial.polynomial.polyfit(spacings, values, 2)[0]
        extrapolations.append((linear, quadratic))
        print(f"cut/source={placement}: {np.array(values)}, "
              f"linear={linear:.9g} quadratic={quadratic:.9g}")
    spread = np.ptp(list(responses.values()), axis=0)
    assert np.all(spread[1:] < 0.6*spread[:-1])
    print("finite-spacing spread", spread)
    print("intercept spread", np.ptp(extrapolations, axis=0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--placements", action="store_true")
    args = parser.parse_args()
    if args.placements:
        for length in (8, 12):
            placement_check(length)
    else:
        check()
