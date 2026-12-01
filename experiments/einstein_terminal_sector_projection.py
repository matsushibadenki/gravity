"""Project refined ADM tests onto an archived homogeneous constraint surface."""

import argparse
from pathlib import Path

import numpy as np


def replay_compact(history_archive, control_archive):
    """Replay a fitted state in the same canonical chart with a different row basis."""
    from einstein_multiplier_precision import audit_compact_preservation

    replayed = False
    for frame in ("average", "inner"):
        prefix = f"{frame}_"
        state_key = prefix + "compact_state"
        if state_key not in control_archive or prefix + "rows_0" not in history_archive:
            continue
        for name in ("drift", "poisson"):
            key = prefix + name
            if not np.array_equal(history_archive[key], control_archive[key]):
                raise ValueError(f"{frame} archives disagree on the canonical {name} matrix")
        for name in ("rows_0", "flow"):
            key = prefix + name
            first, second = history_archive[key], control_archive[key]
            if name == "flow":
                first, second = first.T, second.T
            defect = max(np.linalg.norm(first - (first @ second.T) @ second),
                         np.linalg.norm(second - (second @ first.T) @ first))
            if defect > 1e-10:
                raise ValueError(f"{frame} archives disagree on the {name} subspace")
            print(f"Compact archive match ({frame}) {name}: {defect:.9g}")
        stem = prefix + "rows_"
        stages = sorted(int(name.removeprefix(stem)) for name in history_archive.files
                        if name.startswith(stem))
        history = [(history_archive[f"{stem}{stage}"], None) for stage in stages]
        audit_compact_preservation(history, control_archive[prefix + "master"],
                                   control_archive[state_key], frame)
        replayed = True
    if not replayed:
        raise ValueError("no matching frame with a fitted compact state")


def null_space(rows, cutoff):
    _, singular, right = np.linalg.svd(rows, full_matrices=True)
    rank = np.count_nonzero(singular > cutoff)
    return right[rank:].T, rank


def audit(snapshot, terminal, frame, *, trace_knots=False):
    key = lambda label: f"{frame}_{label}"
    initial = snapshot[key("rows_0")]
    old_initial = terminal[key("rows_0")]
    if not np.array_equal(snapshot[key("drift")], terminal[key("drift")]):
        raise ValueError(f"{frame} phase coordinates have different drifts")
    initial_defect = max(
        np.linalg.norm(initial - (initial @ old_initial.T) @ old_initial, 2),
        np.linalg.norm(old_initial - (old_initial @ initial.T) @ initial, 2),
    )
    if initial_defect > 1e-10:
        raise ValueError(f"{frame} starting constraints have different spans")
    prefix = key("rows_")
    stage = max(int(name.removeprefix(prefix)) for name in terminal.files if name.startswith(prefix))
    rows = terminal[f"{prefix}{stage}"]
    tangent, _ = null_space(rows, 1e-10)
    field = snapshot[key("master")]
    restricted = field @ tangent
    field_cutoff = 1e-10 * np.linalg.norm(field, 2)
    _, master_rank = null_space(restricted, field_cutoff)

    form = np.linalg.inv(snapshot[key("poisson")])
    reduced_form = tangent.T @ form @ tangent
    _, singular, right = np.linalg.svd(reduced_form)
    physical_rank = np.count_nonzero(singular > 1e-10)
    physical = right[:physical_rank].T
    kernel = right[physical_rank:].T
    physical_form = physical.T @ reduced_form @ physical
    characteristic = restricted @ kernel
    observable_tests, characteristic_rank = null_space(characteristic.T, field_cutoff)
    characteristic_norm = np.linalg.norm(characteristic, 2) if characteristic.size else 0
    invariant_map = observable_tests.T @ restricted
    _, invariant_rank = null_space(invariant_map, field_cutoff)
    print(f"{frame}: terminal stage {stage}, tangent {tangent.shape[1]}, "
          f"symplectic rank {physical_rank}, master rank {master_rank}, "
          f"characteristic master rank {characteristic_rank}, "
          f"characteristic master norm {characteristic_norm:.9g}, "
          f"gauge-invariant master rank {invariant_rank}")
    if invariant_rank and physical_rank:
        observables = invariant_map @ physical
        bracket = observables @ np.linalg.solve(physical_form, observables.T)
        _, bracket_rank = null_space(bracket, field_cutoff * np.linalg.norm(field, 2))
        print(f"{frame}: reduced master bracket rank {bracket_rank}, "
              f"norm {np.linalg.norm(bracket, 2):.9g}")

    blocks = {}
    for name in ("lapse_metric", "lapse_velocity", "shift"):
        tests = snapshot[key(f"refined_{name}")]
        blocks[name] = (tests @ tangent) / max(1, np.linalg.norm(tests, 2))
    blocks["lapse"] = np.vstack((blocks["lapse_metric"], blocks["lapse_velocity"]))
    blocks["joint"] = np.vstack((blocks["lapse"], blocks["shift"]))
    if trace_knots:
        lapse = snapshot[key("refined_lapse_metric")]
        coarse, jumps = lapse[:-4], lapse[-4:]
        coarse_defect = np.linalg.norm(coarse @ tangent, 2)
        if coarse_defect > 1e-10 * max(1, np.linalg.norm(coarse, 2)):
            raise ValueError(f"{frame} archive does not separate the coarse lapse and jump moments")
        added = jumps @ tangent
        added_cutoff = 1e-10 * np.linalg.norm(jumps, 2)
        kernel_added, rank_added = null_space(added, added_cutoff)
        kernel_master, _ = null_space(restricted, field_cutoff)
        forward = np.linalg.norm(restricted @ kernel_added, 2) / np.linalg.norm(field, 2)
        reverse = np.linalg.norm(added @ kernel_master, 2) / np.linalg.norm(jumps, 2)
        singular = np.linalg.svd(added, compute_uv=False) / np.linalg.norm(jumps, 2)
        print(f"{frame}: coarse lapse restriction={coarse_defect:.9g}, "
              f"jump-moment rank={rank_added}, normalized singular values={singular}, "
              f"master/jump kernel defects={forward:.9g}/{reverse:.9g}")
        for index in (0, 1):
            remaining, rank = null_space(added[2*index:2*index+2], added_cutoff)
            _, master_left = null_space(restricted @ remaining, field_cutoff)
            print(f"{frame}: split {index+1}, moment rank {rank}, reachable master rank {master_left}")
    for name, tests in blocks.items():
        allowed, constraint_rank = null_space(tests, 1e-10)
        _, reachable = null_space(restricted @ allowed, field_cutoff)
        print(f"{frame}: {name}, restricted test rank {constraint_rank}, "
              f"reachable master rank {reachable}, normalized norm {np.linalg.norm(tests, 2):.9g}")
        if name in ("lapse", "shift", "joint") and physical_rank:
            gauge_defect = np.linalg.norm(tests @ kernel, 2) if kernel.size else 0
            physical_tests = tests @ physical
            bracket = physical_tests @ np.linalg.solve(physical_form, physical_tests.T)
            _, remaining_rank = null_space(allowed.T @ reduced_form @ allowed, 1e-10)
            print(f"{frame}: {name}, characteristic defect {gauge_defect:.9g}, "
                  f"reduced test bracket norm {np.linalg.norm(bracket, 2):.9g}, "
                  f"remaining symplectic rank {remaining_rank}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("average", type=Path, nargs="?")
    parser.add_argument("inner", type=Path, nargs="?")
    parser.add_argument("--trace-knots", action="store_true",
                        help="audit a terminal archive with the four jump moments")
    parser.add_argument("--seam-controls", type=Path,
                        help="replay seam-matched states from a matching ADM archive")
    parser.add_argument("--compact-control", type=Path,
                        help="replay the fitted compact state from a matching ADM archive")
    args = parser.parse_args()
    with np.load(args.snapshot, allow_pickle=False) as snapshot:
        if args.compact_control:
            with np.load(args.compact_control, allow_pickle=False) as controls:
                replay_compact(snapshot, controls)
            raise SystemExit
        if args.seam_controls:
            import mpmath as mp

            from einstein_multiplier_precision import audit_seam_controls

            with np.load(args.seam_controls, allow_pickle=False) as controls:
                replayed = False
                for frame in ("average", "inner"):
                    prefix = f"{frame}_"
                    if prefix + "seam_control_3" not in controls or prefix + "rows_0" not in snapshot:
                        continue
                    recorded = [name for name in controls.files if name.startswith(prefix + "rows_")]
                    for key in recorded + [prefix + name for name in (
                        "master", "flow", "drift", "refined_lapse_metric", "refined_lapse_velocity"
                    )]:
                        if key not in snapshot or not np.array_equal(controls[key], snapshot[key]):
                            parser.error(f"seam control and terminal archives disagree on {key}")
                    stages = sorted(int(name.removeprefix(prefix + "rows_"))
                                    for name in snapshot.files if name.startswith(prefix + "rows_"))
                    history = [(snapshot[f"{prefix}rows_{stage}"], None) for stage in stages]
                    states = [(power, controls[f"{prefix}seam_control_{power}"]) for power in (3, 8)]
                    refined = {name: mp.matrix(snapshot[prefix + "refined_" + name].tolist())
                               for name in ("lapse_metric", "lapse_velocity")}
                    drift = snapshot[prefix + "drift"]
                    audit_seam_controls(history, states, refined, mp.eye(drift.shape[0]), drift,
                                        snapshot[prefix + "flow"], snapshot[prefix + "master"], frame)
                    replayed = True
                if not replayed:
                    parser.error("no matching frame with seam-matched controls")
            raise SystemExit
        if args.trace_knots:
            for frame in ("average", "inner"):
                if f"{frame}_rows_0" in snapshot:
                    if f"{frame}_source_map" not in snapshot:
                        parser.error(f"{frame} archive must contain terminal source compatibility")
                    audit(snapshot, snapshot, frame, trace_knots=True)
            raise SystemExit
        if not args.average or not args.inner:
            parser.error("both terminal archives are required without --trace-knots")
        for frame in ("average", "inner"):
            with np.load(getattr(args, frame), allow_pickle=False) as terminal:
                audit(snapshot, terminal, frame)
