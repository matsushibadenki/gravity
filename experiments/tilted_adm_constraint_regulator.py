"""Proper-time probes inserted on the physical trace subspace of ADM time links."""

import numpy as np
from scipy.integrate import quad

from tilted_adm_elastic_walls import WALLS, packet_blocks
from tilted_adm_grid import radial_rule
from tilted_adm_proper_time_ghost import SUBCRITICAL
from tilted_adm_wall_order import wall_spectral_data
from tilted_adm_york_unswitched import bordered_history_matrix, bordered_unswitched_system
from tilted_collar_cutoff import stable_spectrum


def recovered_block(history, auxiliary, constraints, shift):
    """Recover the physical Green block after the constraint integration."""
    dimension = len(history)
    matrix = bordered_history_matrix(history+shift*np.eye(dimension), auxiliary, constraints)
    injection = np.zeros((len(matrix), dimension), complex)
    injection[:dimension] = np.eye(dimension)
    inverse = np.linalg.solve(matrix, injection)[:dimension]
    block = np.linalg.solve(inverse, np.eye(dimension))-shift*np.eye(dimension)
    return block, np.trace(inverse)


def regulated_log(free, coupled, shift, cutoff):
    """Relative determinant with a common lower proper-time bound."""
    spectra = [np.linalg.eigvals(block)+shift for block in (free, coupled)]
    assert min(s.real.min() for s in spectra) > 0.
    # Use the same physical heat-time rescaling on both traces. Subtracting
    # expm1 sums, rather than trace sums, preserves precision at the lower end.
    base, linked = (s/shift for s in spectra)

    def kernel(time):
        if time == 0.:
            return (linked-base).sum()
        if time < .05:
            difference = np.expm1(-time*linked).sum()-np.expm1(-time*base).sum()
        else:
            difference = np.exp(-time*linked).sum()-np.exp(-time*base).sum()
        return -difference/time

    real = quad(lambda u: kernel(u).real, cutoff, np.inf, epsabs=3e-10, epsrel=2e-8)[0]
    imaginary = quad(lambda u: kernel(u).imag, cutoff, np.inf, epsabs=3e-10, epsrel=2e-8)[0]
    exact = np.log(spectra[1]).sum()-np.log(spectra[0]).sum()
    return real+1j*imaginary, exact


def check():
    r, weights = radial_rule(WALLS.mean(), 32)
    rates = stable_spectrum(WALLS, False, 192)[0]
    values, norms = wall_spectral_data(WALLS, rates, False)
    traces = values/np.sqrt(norms)
    reconstruction, resolvents, overlap, removed = [], [], [], []
    for steps in (8, 12):
        reference_logs = None
        shift = None
        for section in ("position", "outgoing"):
            free, coupled, _, auxiliary, constraints, _, _ = bordered_unswitched_system(
                r, weights, -.4, np.pi/2, section, rates, traces, 0., 128.,
                packet_blocks, steps=steps, outgoing_speed=SUBCRITICAL)
            # A positive resolvent translation selects a sectorial half-plane
            # without prescribing a Wick rotation of the physical packet.
            if shift is None:
                lower = min(np.linalg.eigvals(free).real.min(), np.linalg.eigvals(coupled).real.min())
                shift = float(2**np.ceil(np.log2(max(2., 2.-lower))))
            recovered = []
            for matrix in (free, coupled):
                block, trace = recovered_block(matrix, auxiliary, constraints, shift)
                reconstruction.append(np.linalg.norm(block-matrix)/max(1., np.linalg.norm(matrix)))
                direct_trace = np.trace(np.linalg.solve(matrix+shift*np.eye(len(matrix)), np.eye(len(matrix))))
                resolvents.append(abs(trace-direct_trace))
                recovered.append(block)

            regulated = []
            for cutoff in (.08, .02, .005, 0.):
                value, exact = regulated_log(*recovered, shift, cutoff)
                regulated.append(value)
            removed.append(abs(regulated[-1]-exact))
            assert abs(regulated[-2]-exact) < abs(regulated[0]-exact)/7
            if reference_logs is None:
                reference_logs = np.array(regulated)
            else:
                overlap.append(np.max(abs(np.array(regulated)-reference_logs)))
    assert max(reconstruction) < 5e-11
    assert max(resolvents) < 5e-11
    assert max(overlap) < 3e-9 and max(removed) < 2e-9
    return max(reconstruction), max(resolvents), max(overlap), max(removed)


if __name__ == '__main__':
    print('Recovered quotient, projected resolvent, gauge heat determinant and cutoff limit defects:', check())
