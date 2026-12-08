"""Compare both compact master initial data and their ADM time derivatives."""

import argparse
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

from einstein_compact_master_momentum import compact_master_reference, compact_spatial_reference, compact_support
from einstein_compatible_momentum_basis import R


def compact_observations(edges, transform, basis_at, nodes, weights, count=8, *, packet="smooth"):
    """Sample Psi and test P weakly on each side of the seam."""
    origin = int(edges[0])
    u = R-origin
    tests = [u**3*(1-u)**3*sp.legendre(j, 2*u-1) for j in range(count)]
    traces = [test.diff(R)+3*test/R for test in tests]
    radial = [R*test.diff(R, 2)+test.diff(R)-3*test/R for test in tests]
    test_at = sp.lambdify(R, (tests, radial, traces), "mpmath", cse=True)
    exact = compact_master_reference(packet)
    spatial = compact_spatial_reference(packet) if origin == 0 else None
    lower, upper = map(mp.mpf, compact_support(packet))
    momentum = mp.zeros(count, transform.rows)
    strong_force, weak_force = mp.zeros(1, transform.rows), mp.zeros(1, transform.rows)
    targets = mp.zeros(count, 2)
    gram = mp.zeros(count)
    pairing = mp.mpf(0)

    # Subdivide the continuum target and both test integrals at every spline
    # knot and packet endpoint. The same physical test polynomials span each side.
    cuts = sorted({*edges, *(mp.mpf(origin)+mp.mpf(j)/32 for j in range(1, 32)),
                   *(r for r in (lower, upper) if edges[0] < r < edges[-1])})
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        for point, weight in zip(nodes, weights):
            r = (lo+hi+(hi-lo)*point)/2
            measure = (hi-lo)*weight/2
            derivative, radial_tensor, trace_tensor, (mixed, shear) = basis_at(r)
            value, h, k = map(mp.matrix, test_at(r))
            gram += measure*(value@value.T)
            momentum += (measure*r*r)*(h@radial_tensor + 2*k@trace_tensor)
            displacement, velocity, acceleration = exact(r)
            targets += measure*value@mp.matrix([[3*velocity/8, 3*acceleration/8]])
            pairing += measure*3*displacement*velocity/10
            if spatial is not None and lower < r < upper:
                exact_h, exact_k, exact_rk, a, b, c, d = spatial(r)
                angular_norm = measure * mp.mpf(".8")
                strong_force += angular_norm*r*r*(a*radial_tensor + 12*b*mixed + 2*c*trace_tensor + 12*d*shear)
                weak_force += angular_norm/16*((exact_rk-exact_h)*(derivative-radial_tensor+6*mixed)
                                                + 2*exact_k*radial_tensor + 2*exact_h*(trace_tensor+3*shear))
    whitener = mp.cholesky(gram)**-1

    # A common, overdetermined set of proper radial sample nodes for Psi.
    field, field_target = [], []
    sample_nodes, sample_weights = mp.gauss_quadrature(10, "legendre")
    for cell in range(8):
        for point, weight in zip(sample_nodes, sample_weights):
            r = mp.mpf(origin)+(2*cell+1+point)/16
            scale = mp.sqrt(weight/16)
            derivative, h, c, mixed_shear = basis_at(r)
            b, d = mixed_shear
            field.append((scale*r*(c+3*d+(h-derivative)/2-3*b)/3).tolist()[0])
            displacement, velocity, _ = exact(r)
            field_target.append((scale*displacement, scale*velocity))
    strong_force, weak_force = (load@transform.T for load in (strong_force, weak_force))
    if spatial is not None:
        discrepancy = mp.norm(strong_force-weak_force)/mp.norm(strong_force)
        print(f"Compact spatial strong/weak load relative defect={mp.nstr(discrepancy, 9)}", flush=True)
    return (mp.matrix(field)@transform.T, whitener@momentum@transform.T,
            mp.matrix(field_target), whitener@targets, pairing, weak_force)


def state_fit(matrix, target, anchor, *, scale=0.):
    left, values, right = np.linalg.svd(matrix, full_matrices=False)
    active = values > 1e-10*max(scale, max(values, default=0.))
    correction = (right[active].T/values[active]) @ (left[:, active].T@(target-matrix@anchor))
    return anchor+correction


def tangent_basis(rows):
    # The exported preservation rows are orthonormal on each homogeneous tangent.
    return np.linalg.svd(rows, full_matrices=True)[2][len(rows):].T


def multiplier_solution(rows, flow, cutoff):
    u, values, vh = np.linalg.svd(rows@flow, full_matrices=True)
    rank = np.count_nonzero(values > cutoff)
    inverse = (vh[:rank].T/values[:rank])@u[:, :rank].T
    return inverse, flow@vh[rank:].T, u[:, rank:]


def bounded_correction(matrix, residual, radii):
    """Minimize the linear residual with independently bounded state corrections."""
    left, values, right = np.linalg.svd(matrix, full_matrices=False)
    keep = values > 1e-10*max(values, default=0.)
    values = values[keep]
    right = right[keep].T
    projected = left[:, keep].T@residual
    correction = np.zeros((matrix.shape[1], residual.shape[1]))
    for column, radius in enumerate(radii):
        if not radius or not len(values):
            continue
        rhs = values*projected[:, column]
        denominators = values**2
        unconstrained = rhs/denominators
        if np.linalg.norm(unconstrained) <= radius:
            correction[:, column] = right@unconstrained
            continue
        lo, hi = 0., np.linalg.norm(rhs)/radius
        for _ in range(80):
            mid = (lo+hi)/2
            if np.linalg.norm(rhs/(denominators+mid)) > radius:
                lo = mid
            else:
                hi = mid
        correction[:, column] = right@(rhs/(denominators+hi))
    return correction


def audit_spatial_force(label, flux, bulk, exact, reference_momentum, phases,
                        drift, tangent_velocity, velocity_map, jet_targets, free, free_scale):
    """Compare the weak force before and after the finite momentum lift."""
    def jump(vector):
        return (flux@vector).tolist()

    print(f"Compact spatial seam force ({label}): "
          f"lifted={jump(bulk@phases[0][1][:, 0])}, exact weak load={jump(exact)}, "
          f"independent momentum jet={jump(reference_momentum)}, "
          f"resolved exact load={jump(tangent_velocity(exact))}, "
          f"relative projected lapse difference={np.linalg.norm(exact-reference_momentum)/np.linalg.norm(exact):.9g}",
          flush=True)
    for name, state in phases:
        velocity = tangent_velocity(drift@state)
        observed = velocity_map@velocity
        free_map = velocity_map@free
        coefficients = state_fit(free_map, jet_targets-observed, np.zeros((free.shape[1], 2)), scale=free_scale)
        observed += free_map@coefficients
        force_error = np.linalg.norm(bulk@state[:, 0]-exact)/np.linalg.norm(exact)
        print(f"Compact {name} force comparison ({label}): force fit={force_error:.9g}, "
              f"spatial seam={jump(bulk@state[:, 0])}, "
              f"resolved total seam={jump(velocity[:, 0])}", flush=True)
        yield name, state, observed, velocity


def compatible_spline_momentum(rows, charges, basis, target):
    """Project in the scalar mass norm after eliminating boundary charges."""
    charge_rows = rows[:, charges]
    constraint = rows@basis
    constrained = constraint - charge_rows@np.linalg.lstsq(charge_rows, constraint, rcond=1e-10)[0]
    _, singular, right = np.linalg.svd(constrained, full_matrices=False)
    rejected = right[singular > 1e-10*np.linalg.norm(basis, 2)]
    coefficients = target - rejected.T@(rejected@target)
    error = np.sqrt(max(0., 1-coefficients@coefficients))
    return basis@coefficients, error, len(rejected)


def audit_history(history, observations, targets, references, drift, flow, poisson,
                  field_count, expected_pairing, label, cutoff, drift_parts=(), stages=None,
                  primary_groups=(), boundary_flux=None, spatial_reference=None, frame_charge_indices=None,
                  strong_trial=None, strong_momentum=None):
    """Test reachable initial jets, quotient free multipliers, and fit the flow jointly."""
    shape = slice(0, field_count)
    momentum = slice(field_count, None)
    channel_norms = np.array([[np.linalg.norm(targets[indices, j])
                               for indices in (shape, momentum)] for j in range(2)])
    scales = [np.repeat(1/norms, (field_count, len(observations)-field_count))
              for norms in channel_norms]
    state_map, velocity_map = [factor[:, None]*observations for factor in scales]
    state, velocity = targets.T*scales
    initial_targets = np.column_stack((np.r_[state[shape], np.zeros_like(state[momentum])],
                                       np.r_[np.zeros_like(state[shape]), state[momentum]]))
    jet_targets = np.column_stack((np.r_[np.zeros_like(velocity[shape]), velocity[momentum]],
                                   np.r_[velocity[shape], np.zeros_like(velocity[momentum])]))
    form = np.linalg.inv(poisson)
    print(f"Compact continuum pairing ({label}): {expected_pairing:.12g}", flush=True)
    free_scale = np.linalg.norm(velocity_map@flow, 2)

    def errors(measured, target):
        diff = measured-target
        return tuple(np.linalg.norm(diff[indices]) for indices in (shape, momentum))

    def fmt(pair):
        return "/".join(f"{value:.9g}" for value in pair)

    records = []
    for stage, rows in enumerate(history):
        if stages is not None and stage not in stages:
            continue
        tangent = tangent_basis(rows)
        fitted = tangent@state_fit(state_map@tangent, initial_targets, tangent.T@references)
        stage_cutoff = cutoff if cutoff is not None else (1e-8 if stage == 3 else 1e-6)
        inverse, free, unresolved = multiplier_solution(rows, flow, stage_cutoff)
        raw = drift@fitted
        particular = raw-flow@inverse@rows@raw
        projected = velocity_map@particular
        optimal = state_fit(velocity_map@free, jet_targets-projected,
                            np.zeros((free.shape[1], 2)), scale=free_scale)
        optimal_velocity = projected+velocity_map@free@optimal
        incident_defect = unresolved.T@rows@raw
        tangency = np.linalg.norm(incident_defect, axis=0)
        print(f"Compact phase ({label}) stage={stage}: "
              f"initial Psi/P={fmt(errors(state_map@fitted, initial_targets))}, "
              f"tangency q/p={fmt(tangency)}, "
              f"minimum velocity Psi/P={fmt(errors(optimal_velocity, jet_targets))}, "
              f"initial pairing={fitted[:, 1]@form@fitted[:, 0]:.9g}", flush=True)
        if stage == 0 and boundary_flux is not None:
            jump = boundary_flux[:2]-boundary_flux[2:]
            derivative = jump@particular
            print(f"Compact flux-matching derivative ({label}): radial q/p={fmt(derivative[0])}, "
                  f"angular q/p={fmt(derivative[1])}, "
                  f"free multiplier norm={np.linalg.norm(jump@free):.9g}", flush=True)
            if spatial_reference is not None:
                exact, reference_momentum = spatial_reference.T
                bulk = dict(drift_parts)["bulk-spatial"]
                force_norm = np.linalg.norm(exact)
                operator = np.vstack((state_map@tangent, bulk@tangent/force_norm))
                goal = np.r_[initial_targets[:, 0], exact/force_norm]
                graph_q = tangent@state_fit(operator, goal, tangent.T@references[:, 0])
                graph = np.column_stack((graph_q, fitted[:, 1]))
                phases = [("observation", fitted), ("graph", graph)]
                def complete_momentum(momentum_reference, name):
                    coefficients = np.linalg.lstsq(rows[:, frame_charge_indices], -rows@momentum_reference,
                                                    rcond=1e-10)[0]
                    completed = momentum_reference.copy()
                    completed[frame_charge_indices] += coefficients
                    reference_norm = max(np.linalg.norm(momentum_reference), np.finfo(float).tiny)
                    relative_defect = np.linalg.norm(rows@completed)/reference_norm
                    print(f"Compact {name} ({label}): "
                          f"primary relative defect={relative_defect:.9g}, "
                          f"reference pairing={momentum_reference@form@references[:, 0]:.12g}", flush=True)
                    return completed if relative_defect < 1e-10 else None

                if frame_charge_indices is not None:
                    completed = complete_momentum(references[:, 1], "charge-only momentum completion")
                    if completed is not None:
                        phases.append(("graph with charge-only momentum", np.column_stack((graph_q, completed))))
                if strong_trial is not None:
                    metric_modes = np.linalg.qr(strong_trial[:, :-1])[0]
                    defect = np.linalg.norm(rows@metric_modes)
                    print(f"Compact strong metric primary defect ({label}): {defect:.9g}", flush=True)
                    completed = complete_momentum(strong_trial[:, -1], "strong spline momentum completion")
                    if strong_momentum is not None:
                        basis, target = strong_momentum
                        compatible, error, rank = compatible_spline_momentum(rows, frame_charge_indices, basis, target)
                        print(f"Compact compatible momentum ({label}): constraint rank={rank}/{len(target)}, "
                              f"relative master momentum error={error:.9g}", flush=True)
                        completed = complete_momentum(compatible, "compatible spline momentum completion")
                    if completed is not None:
                        phases.append(("graph with strong spline momentum", np.column_stack((graph_q, completed))))
                        if defect < 1e-10:
                            operator = np.vstack((state_map@metric_modes, bulk@metric_modes/force_norm))
                            compact_q = metric_modes@state_fit(operator, goal, metric_modes.T@references[:, 0])
                            phases.append(("strong spline pair", np.column_stack((compact_q, completed))))

                def tangent_velocity(vector):
                    return vector - flow@inverse@rows@vector

                momentum_errors = [np.linalg.norm(velocity_map[momentum]@load - jet_targets[momentum, 0])
                                   for load in (reference_momentum, exact, tangent_velocity(exact))]
                print(f"Compact projected momentum jet ({label}): reference/weak/resolved errors="
                      f"{fmt(momentum_errors)}", flush=True)
                comparisons = audit_spatial_force(label, jump, bulk, exact, reference_momentum,
                                                  phases, drift, tangent_velocity, velocity_map,
                                                  jet_targets, free, free_scale)
                for name, phase, observed, velocity in comparisons:
                    relative_correction = np.linalg.norm(phase[:, 0]-references[:, 0])/np.linalg.norm(references[:, 0])
                    pairing = phase[:, 1]@form@phase[:, 0]
                    preserved = (f", next-stage defect={fmt(np.linalg.norm(history[1]@phase, axis=0))}"
                                 if len(history) > 1 else "")
                    print(f"Compact {name} phase comparison ({label}): "
                          f"initial={fmt(errors(state_map@phase, initial_targets))}, "
                          f"velocity={fmt(errors(observed, jet_targets))}, "
                          f"resolved velocity={fmt(errors(velocity_map@velocity, jet_targets))}, "
                          f"displacement correction={relative_correction:.9g}, "
                          f"tangency={fmt(np.linalg.norm(rows@velocity, axis=0))}, "
                          f"pairing={pairing:.12g}, pairing deviation={pairing-expected_pairing:.9g}"
                          f"{preserved}", flush=True)
                    if name == "strong spline pair" and len(history) > 2:
                        for step, preceding, current in zip(range(2, len(history)), history[1:], history[2:]):
                            # Replay re-orthogonalizes the cumulative row basis. Resolve
                            # new rows by projection, independent of their ordering.
                            new_rows = current-(current@preceding.T)@preceding
                            added_defect = np.linalg.norm(new_rows@phase, axis=0)
                            print(f"Compact fixed spline pair ({label}) stage={step}: "
                                  f"added defect={fmt(added_defect)}, "
                                  f"cumulative defect={fmt(np.linalg.norm(current@phase, axis=0))}", flush=True)
        if stage == 0 and drift_parts:
            norm = np.linalg.norm(incident_defect)
            parts = [(name, np.vdot(incident_defect, unresolved.T@rows@block@fitted).real/norm)
                     for name, block in drift_parts] if norm else []
            print(f"Compact primary tangency witness ({label}): "
                  f"norm={norm:.9g}, signed contributions={parts}", flush=True)
            if primary_groups and norm:
                original_rows = np.vstack([group for _, group in primary_groups])
                parents = (unresolved@incident_defect).T@rows
                coefficients = np.linalg.lstsq(original_rows.T, parents.T, rcond=1e-10)[0]
                reconstruction = np.linalg.norm(original_rows.T@coefficients-parents.T)
                start = 0
                contributions = []
                for name, group in primary_groups:
                    contribution = (group.T@coefficients[start:start+len(group)]).T@raw
                    contributions.append((name, np.trace(contribution)/norm))
                    start += len(group)
                print(f"Compact primary witness in ADM rows ({label}): relative reconstruction="
                      f"{reconstruction/np.linalg.norm(parents):.9g}, "
                      f"signed contributions={contributions}", flush=True)

        # Restrict the initial data to states with a velocity tangent to the
        # selected surface. The remaining multiplier flow changes only the jet.
        drift_on_tangent = drift@tangent
        obstruction = unresolved.T@rows@drift_on_tangent
        _, values, vh = np.linalg.svd(obstruction, full_matrices=True)
        allowed = tangent@vh[np.count_nonzero(values > 1e-6):].T
        if stage+1 < len(history):
            next_rows = history[stage+1]
            defect = np.linalg.norm(next_rows@allowed)
            difference = allowed.shape[1]+len(next_rows)-observations.shape[1]
            print(f"Compact next-tangent check ({label}) stage={stage}: "
                  f"dimension difference={difference}, row defect={defect:.9g}", flush=True)
        constrained_drift = drift@allowed
        constrained_drift -= flow@inverse@rows@constrained_drift
        matrix = np.block([[state_map@allowed, np.zeros((len(state_map), free.shape[1]))],
                           [velocity_map@constrained_drift, velocity_map@free]])
        anchor = np.vstack((allowed.T@references, np.zeros((free.shape[1], 2))))
        coefficients = state_fit(matrix, np.vstack((initial_targets, jet_targets)), anchor)
        joined = allowed@coefficients[:allowed.shape[1]]
        actual = constrained_drift@coefficients[:allowed.shape[1]]+free@coefficients[allowed.shape[1]:]
        initial_error = errors(state_map@joined, initial_targets)
        velocity_error = errors(velocity_map@actual, jet_targets)
        pairing = joined[:, 1]@form@joined[:, 0]
        actual_tangency = np.linalg.norm(rows@actual)
        correction = np.linalg.norm(joined-references, axis=0)/np.linalg.norm(references, axis=0)
        records.append((stage, *initial_error, *velocity_error, pairing, actual_tangency))
        print(f"Compact joint fit ({label}) stage={stage}: initial Psi/P={fmt(initial_error)}, "
              f"velocity Psi/P={fmt(velocity_error)}, initial pairing={pairing:.9g}, "
              f"relative state corrections q/p={fmt(correction)}, tangency={actual_tangency:.9g}, "
              f"tangent dimension={allowed.shape[1]}", flush=True)

        # Eliminate the observable free multiplier image before constraining
        # the adjustment to the independent continuum state representatives.
        free_map = velocity_map@free
        left, values, _ = np.linalg.svd(free_map, full_matrices=False)
        image = left[:, values > 1e-10*free_scale]
        state_operator = state_map@allowed
        velocity_operator = velocity_map@constrained_drift
        tangential_velocity = velocity_operator-image@(image.T@velocity_operator)
        tangential_targets = jet_targets-image@(image.T@jet_targets)
        state_anchor = allowed.T@references
        radii = np.linalg.norm(state_anchor, axis=0)
        operator = np.vstack((state_operator, tangential_velocity))
        target = np.vstack((initial_targets, tangential_targets))
        _, observed, right = np.linalg.svd(operator, full_matrices=True)
        hidden = right[np.count_nonzero(observed > 1e-10*max(observed, default=0.)):]
        symplectic = allowed.T@form@allowed
        couplings = np.linalg.svd(hidden@symplectic, compute_uv=False)
        print(f"Compact unobserved data ({label}) stage={stage}: dimension={len(hidden)}, "
              f"symplectic coupling rank={np.count_nonzero(couplings > 1e-10)}, "
              f"coupling norm={max(couplings, default=0.):.9g}", flush=True)
        bounded_coordinates = state_anchor+bounded_correction(operator, target-operator@state_anchor, radii)
        bounded_state = allowed@bounded_coordinates
        bounded_velocity = constrained_drift@bounded_coordinates
        free_coordinates = state_fit(free_map, jet_targets-velocity_map@bounded_velocity,
                                     np.zeros((free.shape[1], 2)), scale=free_scale)
        bounded_velocity += free@free_coordinates
        print(f"Compact bounded fit ({label}) stage={stage}: "
              f"initial Psi/P={fmt(errors(state_map@bounded_state, initial_targets))}, "
              f"velocity Psi/P={fmt(errors(velocity_map@bounded_velocity, jet_targets))}, "
              f"initial pairing={bounded_state[:, 1]@form@bounded_state[:, 0]:.9g}, "
              f"relative state corrections q/p="
              f"{fmt(np.linalg.norm(bounded_state-references, axis=0)/np.linalg.norm(references, axis=0))}, "
              f"tangency={np.linalg.norm(rows@bounded_velocity):.9g}", flush=True)
    return np.asarray(records)


def replay(archive, stages=None, replay_through=None):
    replayed = False
    for label in ("average", "inner"):
        prefix = f"{label}_"
        key = lambda name: prefix+name
        if key("compact_observations") not in archive:
            continue
        names = sorted((name for name in archive.files if name.startswith(key("rows_"))),
                       key=lambda name: int(name.rsplit("_", 1)[-1]))
        history = [archive[name] for name in names]
        cutoff = float(archive[key("compact_multiplier_cutoff")])
        if replay_through is not None:
            from einstein_multiplier_precision import replay_homogeneous_history

            if not np.isfinite(cutoff) or replay_through < 0:
                raise ValueError("A double-precision replay needs a uniform cutoff and a nonnegative stage")
            extended = replay_homogeneous_history(archive, label, cutoff, replay_through)
            defects = [np.linalg.norm(rows-(rows@trial.T)@trial)
                       for rows, trial in zip(history, extended) if len(rows) == len(trial)]
            ranks_match = all(len(rows) == len(trial) for rows, trial in zip(history, extended))
            print(f"Compact double-precision replay ({label}): ranks match archived stages={ranks_match}, "
                  f"maximum inclusion defect={max(defects, default=0.):.9g}", flush=True)
            history = extended
        audit_history(history, archive[key("compact_observations")], archive[key("compact_targets")],
                      archive[key("compact_references")], archive[key("drift")],
                      archive[key("flow")], archive[key("poisson")],
                      int(archive[key("compact_field_count")]), float(archive[key("compact_pairing")]), label,
                      cutoff if np.isfinite(cutoff) else None, stages=stages,
                      drift_parts=[("bulk-spatial", archive[key("compact_bulk_spatial")])]
                      if key("compact_bulk_spatial") in archive else (),
                      boundary_flux=archive[key("compact_boundary_flux")]
                      if key("compact_boundary_flux") in archive else None,
                      spatial_reference=archive[key("compact_spatial_reference")]
                      if key("compact_spatial_reference") in archive else None,
                      frame_charge_indices=archive[key("compact_frame_charge_indices")]
                      if key("compact_frame_charge_indices") in archive else None,
                      strong_trial=archive[key("compact_strong_trial")]
                      if key("compact_strong_trial") in archive else None,
                      strong_momentum=(archive[key("compact_strong_momentum_basis")],
                                       archive[key("compact_strong_momentum_target")])
                      if key("compact_strong_momentum_basis") in archive else None)
        replayed = True
    if not replayed:
        raise ValueError("No compact phase observations in this archive")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--stages", nargs="+", type=int)
    parser.add_argument("--replay-through", type=int,
                        help="extend the homogeneous recurrence in double precision for comparison")
    args = parser.parse_args()
    with np.load(args.archive, allow_pickle=False) as archive:
        replay(archive, args.stages, args.replay_through)
