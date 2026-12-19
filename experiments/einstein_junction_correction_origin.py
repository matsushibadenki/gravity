"""Trace a preservation correction from the ADM rows to the locked tangent."""

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_multiplier_modes import as_report, edges_of_phase, horizontal, mul, norms, project_off


def matrix_report(value):
    return [list(map(as_report,row)) for row in value.tolist()]


def named_primary_groups(groups):
    detail = {
        'face_charges':('inner_energy','inner_tangential_charge','inner_corner_area',
                        'outer_energy','outer_tangential_charge','outer_corner_area'),
        'flux_matching':('radial_flux_matching','tangential_flux_matching'),
    }
    start = 0
    for name,width in groups:
        stop = start+width
        if name in detail:
            if len(detail[name]) != width:
                raise ValueError(f'Unexpected width for the ADM primary group {name}')
            for index,label in enumerate(detail[name],start=start):
                yield label,slice(index,index+1)
        else:
            yield name,slice(start,stop)
        start = stop


def propagate_primary_samples(samples, history, projections, width):
    for stage,projection in zip(history,projections):
        same_order = samples[:,:samples.cols-width]
        next_order = samples[:,width:]
        samples = adm.stack(same_order,mul(stage.lift,next_order)-mul(projection,same_order))
    return samples


def preservation_primary_contributions(frame, history, values, *, normalize_primary_rows=False):
    """Contract the final parent row by primary group using shared drift iterates."""
    final = history[-1]
    inherited = final.inherited
    on_surface = values-mul(inherited.T,mul(inherited,values)-final.offsets)
    apply_drift = adm.multiply_right(frame.drift.T)
    jets = [apply_drift(on_surface.T).T]
    for _ in history[:-1]:
        jets.append(apply_drift(jets[-1].T).T)
    write_drift = adm.multiply_right(frame.drift)
    # For a previous increment N_j, its row recurrence is
    # N_j = L_j C_j D - (L_j C_j D C_j^T) C_j.
    projections = [
        mul(write_drift(mul(stage.lift,stage.inherited)),stage.inherited.T)
        for stage in history[:-1]
    ]
    design = mul(frame.equations,frame.rows.T)
    if normalize_primary_rows:
        scaling = mp.diag([1/(mp.norm(design[i,:]) or 1) for i in range(design.rows)])
        scaled = mul(scaling,design)
        primary_pullback = mul(adm.inverse(mul(scaled.T,scaled)),mul(scaled.T,scaling))
    else:
        primary_pullback = mul(adm.inverse(mul(design.T,design)),design.T)
    all_jets = horizontal(*jets)
    sampled_equations = mul(frame.equations,all_jets)
    width = values.cols
    contributions = {}
    pieces = {name:mul(primary_pullback[:,section],sampled_equations[section,:])
              for name,section in named_primary_groups(frame.groups)}
    for name,samples in pieces.items():
        propagated = propagate_primary_samples(samples,history[:-1],projections,width)
        contributions[name] = mul(final.lift,propagated)
    paired_names = ('inner_corner_area','outer_corner_area')
    joined_corners = None
    if all(name in pieces for name in paired_names):
        joined = sum((pieces[name] for name in paired_names),mp.zeros(frame.rows.rows,all_jets.cols))
        joined_corners = mul(final.lift,propagate_primary_samples(joined,history[:-1],projections,width))
    exact_parent = mul(mul(final.lift,inherited),jets[0])
    restored = sum(contributions.values(),mp.zeros(exact_parent.rows,exact_parent.cols))
    actual_residual = mul(final.new,values)-final.new_offsets
    raw_weights = mul(mul(final.lift,inherited),frame.drift)
    native_weights = mul(raw_weights,frame.pull)
    native_state = mul(frame.push,on_surface)
    q,p,tail = edges_of_phase(frame.link)
    slots = (
        ('metric',slice(0,q)),('embedding',slice(q,p)),
        ('momentum',slice(p,p+q)),('boundary_charges',slice(p+q,tail)),
        ('explicit_shift_sector',slice(tail,native_state.rows)),
    )
    last_drift = {key:mul(native_weights[:,section],native_state[section,:]) for key,section in slots}
    report = dict(
        primary_groups={name:matrix_report(block) for name,block in contributions.items()},
        last_drift_inputs={name:matrix_report(block) for name,block in last_drift.items()},
        direct_residual=matrix_report(actual_residual),parent_residual=matrix_report(exact_parent),
        primary_reconstruction=norms(restored-exact_parent),
        affine_projection_error=norms(exact_parent-actual_residual),
        state_before_projection=norms(on_surface-values),
        primary_span_error=as_report(mp.norm(mul(primary_pullback,frame.equations)-frame.rows)),
        last_drift_reconstruction=norms(sum(last_drift.values(),mp.zeros(exact_parent.rows,width))-exact_parent),
    )
    if joined_corners is not None:
        split_sum = sum((contributions[name] for name in paired_names),mp.zeros(joined_corners.rows,width))
        report['combined_oriented_corner_area'] = matrix_report(joined_corners)
        report['corner_combination_error'] = norms(joined_corners-split_sum)
    raw_primary = getattr(frame.link,'raw_primary',None)
    if raw_primary is not None:
        raw_samples = mul(raw_primary,mul(frame.push,all_jets))
        raw_groups = {}
        for name,section in named_primary_groups(frame.groups):
            if section.stop <= raw_primary.rows:
                samples = mul(primary_pullback[:,section],raw_samples[section,:])
                raw = mul(final.lift,propagate_primary_samples(samples,history[:-1],projections,width))
                raw_groups[name] = dict(original=matrix_report(raw),
                                        null_velocity_dressing=matrix_report(contributions[name]-raw))
        report['original_primary_and_dressing'] = raw_groups
    return contributions,report


def normalized_contractions(left,right):
    results = []
    for i in range(left.cols):
        scale = mp.fdot(left[:,i],left[:,i])
        results.append(as_report(mp.fdot(left[:,i],right[:,i])/scale if scale else mp.mpf(0)))
    return results


def lapse_flux_overlap(frame, stage, normals, cutoff):
    """Compare the excluded lapse directions with the radial flux and its time derivative."""
    from einstein_common_junction_momentum import multiplier_model

    start = 0
    for name,width in frame.link.primary_groups:
        if name == 'flux_matching':
            break
        start += width
    else:
        raise ValueError('The ADM chart has no radial flux row')
    basis = adm.row_span(normals,cutoff)[0]
    flux = mul(frame.link.raw_primary[start:start+1,:],frame.push)
    correction,drive,_ = multiplier_model(frame,stage)
    rate = mul(flux-mul(mul(flux,correction),drive),frame.drift)
    result = dict(excluded_rank=basis.rows)
    for key,values in (('radial_flux',flux),('radial_flux_rate',rate),('preservation_row',stage.new)):
        total = mp.norm(values)
        removed = mp.norm(mul(values,basis.T))
        result[key] = dict(norm=as_report(total),excluded_projection=as_report(removed),
                           fraction=as_report(removed/total if total else 0))
    return result


def audit_correction_origin(base,fine,histories,mapping,anchor,locked,correction,cutoff,
                            *,normalize_primary_rows=False):
    """Compare the projected response and drive of one shared affine fit."""
    charts = base,fine
    final = tuple(history[-1] for history in histories)
    rows = adm.stack(final[0].new,mul(final[1].new,mapping))
    rhs = adm.stack(*(stage.new_offsets for stage in final))
    response = project_off(locked,rows.T).T
    driving = rhs-mul(rows,anchor)
    squares,left = mp.eigsy(mul(response,response.T))
    active = [(mp.sqrt(value),left[:,i:i+1]) for i,value in enumerate(squares) if value > cutoff**2]
    inverse_response = mp.zeros(response.cols,response.rows)
    singular_directions = []
    for singular,dual in active:
        direction = mul(response.T,dual)/singular
        drive = mul(dual.T,driving)
        inverse_response += mul(direction,dual.T)/singular
        singular_directions.append(dict(
            singular_value=as_report(singular),row_weights=matrix_report(dual.T)[0],driving=matrix_report(drive)[0],
            coordinate_correction=matrix_report(drive/singular)[0],
        ))
    if len(active) != rows.rows:
        raise ArithmeticError('Origin analysis requires independent projected preservation rows')
    per_chart,groups = {},[]
    start = 0
    for name,frame,history,state,local_correction in zip(
            ('baseline','refined'),charts,histories,(anchor,mul(mapping,anchor)),
            (correction,mul(mapping,correction))):
        contributions,source = preservation_primary_contributions(
            frame,history,state,normalize_primary_rows=normalize_primary_rows)
        stop = start+history[-1].new.rows
        response_to_source = inverse_response[:,start:stop]
        groups.append({key:mul(response_to_source,-value) for key,value in contributions.items()})
        native = mul(frame.push,local_correction)
        q,p,_ = edges_of_phase(frame.link)
        _,tangent,lapse,compact,_ = frame.link.comparison_geometry
        metric_and_momentum = mul(tangent,horizontal(native[:q,:],native[p:p+q,:]))
        per_chart[name] = dict(
            **source,
            lapse_residual=norms(mul(lapse,metric_and_momentum)),
            compact_lapse_residual=norms(mul(compact,metric_and_momentum)),
            projected_row_norms=norms(response[start:stop,:].T),
            isolated_row_contraction=normalized_contractions(
                correction,mul(response_to_source,driving[start:stop,:])),
        )
        start = stop
    rebuild = sum((value for table in groups for value in table.values()),mp.zeros(correction.rows,correction.cols))
    for report,group in zip(per_chart.values(),groups):
        report['primary_correction_contractions'] = {
            name:normalized_contractions(correction,increment) for name,increment in group.items()
        }
    return dict(singular_directions=singular_directions,charts=per_chart,normalize_primary_rows=normalize_primary_rows,
                norm=norms(correction),inverse_response_error=norms(mul(inverse_response,driving)-correction),
                primary_correction_error=norms(rebuild-correction))
