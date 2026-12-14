"""Compare two-mode entanglement witnesses in the dynamical clock and rod vacuum."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from free_boson_clock_field import bump
from free_boson_clock_slice import general_entropy
from free_boson_dynamical_rod import preparation
from free_boson_rod_records import CENTERS as METER_CENTERS, NOISE, meters


CENTERS = (0.35, 0.25, -0.125)
MASSES = (1., 1.3, 1.6)
COUPLINGS = (0.55, 0.6)  # rod, clock
READOUTS = {"clock": [0], "rod": [1], "both": [0, 1]}


def two_mode_diagnostics(position, momentum, masses):
    """Use [q,p]=i and covariances with zero mixed position-momentum block."""
    scale = np.sqrt(masses)
    sign = np.array([1., -1.])
    position_variance = scale @ position @ scale
    momentum_variance = (sign/scale) @ momentum @ (sign/scale)
    witness = position_variance * momentum_variance

    # Partial transpose reverses the momentum of the second extracted mode.
    root = np.linalg.cholesky(position)
    transposed = (sign[:, None]*momentum)*sign
    spectrum = np.sqrt(np.linalg.eigvalsh(root.T @ transposed @ root))
    covariance = block_diag(position, momentum)
    mutual_information = (general_entropy(covariance, 0, 1)
                          + general_entropy(covariance, 1, 1)
                          - general_entropy(covariance, 0, 2))
    return dict(witness=float(witness), ppt_min=float(spectrum[0]),
                log_negativity=float(np.maximum(-np.log(2*spectrum), 0).sum()),
                mutual_information=float(mutual_information))


def scan(denominator, length, widths, coupled=True, readout=None):
    """Keep physical smearing widths fixed while refining the periodic lattice."""
    sites = round(length*denominator)
    if sites < 3 or not np.isclose(sites, length*denominator, rtol=0, atol=1e-10):
        raise ValueError("The periodic length must span an integer number of lattice sites")
    x = np.arange(sites)/denominator
    rod, clock = COUPLINGS if coupled else (0., 0.)
    _, omega, vacuum_modes = preparation(1/denominator, length, 0., rod, clock)
    if readout is not None:
        selected = READOUTS[readout]
        meter = meters(x, METER_CENTERS, length)[selected] @ vacuum_modes
        noise = NOISE[selected]
        reading = (meter*(0.5/omega)) @ meter.T + np.diag(noise)
    modes = vacuum_modes.reshape(3, sites, 3*sites)
    records = []
    for width in (*widths, None):
        profiles = []
        for center in CENTERS:
            distance = (x-center+length/2) % length-length/2
            weights = np.ones(sites) if width is None else bump(distance, width/2)
            norm = np.linalg.norm(weights)
            if not norm:
                raise ValueError("The smearing has no lattice sites in its support")
            profiles.append(weights/norm)
        normal_modes = [profile @ basis for profile, basis in zip(profiles, modes)]
        for species, name in ((1, "clock"), (2, "rod")):
            pair = np.stack((normal_modes[0], normal_modes[species]))
            np.testing.assert_allclose(pair @ pair.T, np.eye(2), atol=1e-12, rtol=0)
            position = (pair*(0.5/omega)) @ pair.T
            momentum = (pair*(0.5*omega)) @ pair.T
            state = dict(denominator=denominator, width=width, coupled=coupled, pair=name)
            masses = (MASSES[0], MASSES[species])
            records.append(dict(**state, **two_mode_diagnostics(position, momentum, masses)))
            if readout is not None:
                cross = (pair*(0.5/omega)) @ meter.T
                kick = (pair @ meter.T)/np.sqrt(4*noise)
                posterior = position-cross @ np.linalg.solve(reading, cross.T)
                disturbed = momentum+kick @ kick.T
                # On this fixed algebra the Gaussian distribution of branch means
                # restores exactly the position covariance removed by conditioning.
                records.extend([
                    dict(**state, readout=readout, record="retained",
                         **two_mode_diagnostics(posterior, disturbed, masses)),
                    dict(**state, readout=readout, record="erased",
                         **two_mode_diagnostics(position, disturbed, masses)),
                ])
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--denominators", type=int, nargs="+", default=[16, 32, 64, 128])
    parser.add_argument("--length", type=float, default=8.)
    parser.add_argument("--widths", type=float, nargs="+", default=[0.5, 1., 2., 4., 8.])
    parser.add_argument("--readout", choices=READOUTS,
                        help="Include the preparation-slice Gaussian instrument")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if min(args.denominators) < 1 or not 0 < min(args.widths) <= max(args.widths) <= args.length:
        parser.error("Use positive denominators and widths no larger than the box")
    records = scan(args.denominators[0], args.length, args.widths, coupled=False)
    for denominator in args.denominators:
        records.extend(scan(denominator, args.length, args.widths, readout=args.readout))
    report = dict(length=args.length, centers=CENTERS, masses=MASSES,
                  couplings=dict(rod=COUPLINGS[0], clock=COUPLINGS[1]), cases=records)
    payload = json.dumps(report, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(payload+"\n")
    else:
        print(payload)


if __name__ == "__main__":
    main()
