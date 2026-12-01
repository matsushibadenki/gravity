"""Moving-interval response to local readouts of a propagating Gaussian clock."""

import argparse
import numpy as np
from scipy.linalg import eigh

from free_boson_moving_cut import chain_stiffness, entropy


def bump(x, half_width):
    coordinate = x / half_width
    inside = abs(coordinate) < 1
    values = np.zeros_like(x)
    values[inside] = np.exp(1 - 1 / (1 - coordinate[inside]**2))
    return values


def joint_stiffness(a, length, epsilon, source_phase, coupling):
    """Return the coupled matter-clock stiffness and periodic site coordinates."""
    field, _ = chain_stiffness(a, length, epsilon, source_phase)
    sites = len(field)
    index = np.arange(sites)
    neighbor = (index + 1) % sites
    x = (index*a + length/2) % length - length/2
    clock_speed, clock_mass = 0.8, 1.3
    gradient = (clock_speed/a)**2
    joint = np.zeros((2*sites, 2*sites), order="F")
    joint[:sites, :sites] = field
    joint[sites+index, sites+index] = clock_mass**2 + 2*gradient
    joint[sites+index, sites+neighbor] = -gradient
    joint[sites+neighbor, sites+index] = -gradient
    joint[index, sites+index] = joint[sites+index, index] = coupling*bump(x, 0.75)
    return joint, x


def local_states(a, length, epsilon, source_phase, coupling=0.6, variance=0.1,
                 readouts=None, selections=None):
    """Return the traced field and field states conditioned on selected readouts."""
    if readouts is None:
        readouts = ((0, 0.5, variance),)
    if selections is None:
        selections = (tuple(range(len(readouts))),)
    joint, x = joint_stiffness(a, length, epsilon, source_phase, coupling)
    sites = len(x)
    eigenvalues, modes = eigh(joint, overwrite_a=True, check_finite=False, driver="evd")
    assert eigenvalues[0] > 0
    omega = np.sqrt(eigenvalues)

    # In canonical lattice coordinates the weights approach sqrt(a)
    # times each L2-normalized continuum readout profile.
    probes = np.array([bump(x-center, width/2) for center, width, _ in readouts])
    probes /= np.linalg.norm(probes, axis=1, keepdims=True)
    observed = probes @ modes[sites:]
    keep = round(1.5/a) + 1
    field_modes = modes[:keep]
    x_field = (field_modes * (0.5/omega)) @ field_modes.T
    p_field = (field_modes * (0.5*omega)) @ field_modes.T
    weighted = observed*(0.5/omega)
    cross = field_modes @ weighted.T
    readings = weighted @ observed.T + np.diag([noise for _, _, noise in readouts])
    states = [(x_field, p_field)]
    for selection in selections:
        selected_cross = cross[:, selection]
        selected_readings = readings[np.ix_(selection, selection)]
        # Keep the off-diagonal clock correlations in the Schur complement.
        conditioned = x_field - selected_cross @ np.linalg.solve(selected_readings, selected_cross.T)
        states.append((conditioned, p_field))
    return tuple(states)


def responses(a, length, amplitude=0.005, coupling=0.6, readouts=None, selections=None):
    """Return the moving derivatives for each source and interval placement."""
    width, shift = round(1/a), round(0.5/a)
    slopes = []
    for source in (0, 0.5):
        values = []
        for epsilon in (-amplitude, amplitude):
            states = local_states(a, length, epsilon, source, coupling,
                                  readouts=readouts, selections=selections)
            values.append([
                [entropy(state, start+shift, width)-entropy(state, start, width)
                 for state in states]
                for start in (0, 1)  # sites in the intervals starting at -a/4 and a/4
            ])
        slopes.extend((np.array(values[1])-values[0])/(2*amplitude))
    return np.asarray(slopes)


def check():
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    by_length = {}
    for length in (8, 12):
        results = np.stack([responses(a, length) for a in spacings])
        gaps = results[:, :, 1]-results[:, :, 0]
        by_length[length] = gaps
        print(f"L={length}", flush=True)
        for a, values, delta in zip(spacings, results, gaps):
            print(f"a={a:g} traced={values[0, 0]:.10g} conditioned={values[0, 1]:.10g} "
                  f"gap_range=[{min(delta):.10g}, {max(delta):.10g}]", flush=True)
        linear = np.polynomial.polynomial.polyfit(spacings[-3:], gaps[-3:], 1)[0]
        quadratic = np.polynomial.polynomial.polyfit(spacings, gaps, 2)[0]
        print(f"linear={linear} quadratic={quadratic}", flush=True)
        spread = np.ptp(gaps, axis=1)
        print("placement spread", spread, flush=True)
        assert np.all(spread[1:] < 0.6*spread[:-1])
        assert np.all(linear < 0) and np.all(quadratic < 0)

    box_difference = np.max(abs(by_length[12]-by_length[8]), axis=1)
    assert np.max(box_difference) < 1e-7
    print("box difference by spacing", box_difference)
    half_step = responses(1/64, 8, amplitude=0.0025)
    step_difference = np.max(abs((half_step[:, 1]-half_step[:, 0])-by_length[8][2]))
    assert step_difference < 1e-8
    print("amplitude halving gap change", step_difference)
    decoupled = responses(1/16, 8, coupling=0)
    assert np.max(abs(decoupled[:, 1]-decoupled[:, 0])) < 1e-10
    print("decoupled gap", np.max(abs(decoupled[:, 1]-decoupled[:, 0])))


def check_multiple_readouts():
    spacings = np.array([1/16, 1/32, 1/64, 1/128])
    # The first channel is common to every comparison. Keep the noise
    # variance and each channel geometry fixed as the lattice is refined.
    readouts = ((0, 0.5, 0.1), (0.5, 0.5, 0.1), (-0.5, 0.5, 0.1), (0.5, 0.75, 0.1))
    selections = ((0,), (0, 1), (0, 2), (0, 3))
    labels = ("single", "pair at +0.5", "pair at -0.5", "pair at +0.5 with wider second readout")
    by_length = {}
    for length in (8, 12):
        results = np.stack([responses(a, length, readouts=readouts, selections=selections)
                            for a in spacings])
        gaps = results[:, :, 1:] - results[:, :, :1]
        by_length[length] = gaps
        print(f"L={length}, finest reference responses={results[-1, 0]}", flush=True)
        for label, values in zip(labels, gaps.transpose(2, 0, 1)):
            linear = np.polynomial.polynomial.polyfit(spacings[-3:], values[-3:], 1)[0]
            quadratic = np.polynomial.polynomial.polyfit(spacings, values, 2)[0]
            print(f"{label}: finest gap=[{min(values[-1]):.10g}, {max(values[-1]):.10g}] "
                  f"linear={linear} quadratic={quadratic}", flush=True)
            print("placement spread", np.ptp(values, axis=1), flush=True)
        # Fit the pair-minus-single observable as a separate signed contrast.
        extra = gaps[:, :, 1:] - gaps[:, :, :1]
        fits = [np.polynomial.polynomial.polyfit(x, values.reshape(len(x), -1), degree)[0]
                for x, values, degree in ((spacings[-3:], extra[-3:], 1), (spacings, extra, 2))]
        extrema = np.concatenate([fit.reshape(4, -1) for fit in fits])
        print("pair-minus-single intercept ranges", np.stack((extrema.min(0), extrema.max(0)), 1),
              flush=True)

    box_difference = np.max(abs(by_length[12]-by_length[8]), axis=(0, 1))
    print("box difference by readout", box_difference)
    half_step = responses(1/64, 8, amplitude=0.0025, readouts=readouts, selections=selections)
    step_difference = np.max(abs((half_step[:, 1:]-half_step[:, :1])-by_length[8][2]))
    assert step_difference < 1e-8
    print("amplitude halving gap change", step_difference)
    decoupled = responses(1/16, 8, coupling=0, readouts=readouts, selections=selections)
    assert np.max(abs(decoupled[:, 1:]-decoupled[:, :1])) < 1e-10
    print("decoupled gap", np.max(abs(decoupled[:, 1:]-decoupled[:, :1])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--multiple-readouts", action="store_true")
    (check_multiple_readouts if parser.parse_args().multiple_readouts else check)()
