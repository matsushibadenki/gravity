"""Frozen half-space boundary symbol of the Euclidean de Donder operator."""

import numpy as np


def boundary_symbol(momentum, decay, conformal=False):
    """Use inward x and amplitudes exp(-decay*x + i*momentum*y).

    The fixed-induced-metric amplitudes are h_xx and h_xi. In the conformal
    comparison the tangential metric is h_ij = b delta_ij and delta K is fixed.
    """
    momentum = np.asarray(momentum)
    tangential_dim = len(momentum)
    size = 1+tangential_dim+int(conformal)
    symbol = np.zeros((size, size), complex)
    tangential = slice(1, 1+tangential_dim)
    symbol[0, 0] = -decay/2
    symbol[0, tangential] = 1j*momentum
    symbol[tangential, 0] = -0.5j*momentum
    symbol[tangential, tangential] = -decay*np.eye(tangential_dim)
    if conformal:
        symbol[0, -1] = decay*tangential_dim/2
        symbol[tangential, -1] = -0.5j*(tangential_dim-2)*momentum
        symbol[-1, tangential] = -1j*momentum
        symbol[-1, -1] = -decay*tangential_dim/2
    return symbol


def check():
    smallest = []
    for momentum in (np.array([1., 0., 0.]), np.array([0.5, -2., 3.]), np.array([16., 0., 8.])):
        decay = np.linalg.norm(momentum)
        # A normal displacement generates the mode. It has a nonzero ghost
        # value at the boundary despite vanishing tangential metric variation.
        displacement = -1/(2*decay)
        metric = np.r_[1., 1j*momentum*displacement]
        symbol = boundary_symbol(momentum, decay)
        np.testing.assert_allclose(symbol @ metric, 0., rtol=0, atol=4e-14)
        singular = np.linalg.svd(symbol/decay, compute_uv=False)
        assert singular[-1] < 1e-14 and singular[-2] > 0.1

        for spectral_ratio in (-1., -0.01, 0.01j, 1j):
            root = decay*np.sqrt(1-spectral_ratio)
            assert np.linalg.svd(boundary_symbol(momentum, root)/decay, compute_uv=False)[-1] > 1e-4

        comparison = np.linalg.svd(boundary_symbol(momentum, decay, conformal=True)/decay, compute_uv=False)
        assert comparison[-1] > 0.1
        smallest.append((singular[-1], comparison[-1]))
    return np.array(smallest)


if __name__ == "__main__":
    data = check()
    print(f"Largest normalized minimum singular value with induced metric fixed {data[:, 0].max():.3e}")
    print(f"Smallest value with conformal class and mean curvature fixed {data[:, 1].min():.9f}")
