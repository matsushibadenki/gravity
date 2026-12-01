"""Translation and defect controls for a moving interval in a Gaussian chain."""

import numpy as np
from scipy.special import expit, xlogy


def covariance(sites, beta, defect):
    h = np.zeros((sites, sites))
    i = np.arange(sites)
    j = (i + 1) % sites
    h[i, j] = h[j, i] = -1
    h[0, 1] = h[1, 0] = -1 + defect
    energy, modes = np.linalg.eigh(h)
    occupation = expit(-beta*energy) if beta is not None else (energy < 0)
    return (modes * occupation) @ modes.T


def entropy(correlation, start, width):
    indices = (start + np.arange(width)) % len(correlation)
    values = np.clip(np.linalg.eigvalsh(correlation[np.ix_(indices, indices)]), 0, 1)
    return -np.sum(xlogy(values, values) + xlogy(1-values, 1-values))


def check():
    # N=2 mod 4 avoids zero-energy modes at half filling with periodic hopping.
    for sites in (66, 130, 258):
        for beta in (None, 8):
            clean = covariance(sites, beta, 0)
            moved = lambda state: entropy(state, 1, 12) - entropy(state, 0, 12)
            null = moved(clean)
            assert abs(null) < 1e-11
            responses = []
            for epsilon in (0.02, 0.01, 0.005):
                positive = moved(covariance(sites, beta, epsilon))
                negative = moved(covariance(sites, beta, -epsilon))
                responses.append((positive-negative)/(2*epsilon))
            assert abs(responses[-1]-responses[-2]) < abs(responses[-2]-responses[-3])
            print(f"N={sites} beta={beta} translation={null:.3g} derivative={responses}")


if __name__ == "__main__":
    check()
