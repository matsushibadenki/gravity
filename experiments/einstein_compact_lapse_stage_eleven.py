"""Trace stage eleven on the frozen 128-panel single-knot control."""

import argparse
from dataclasses import replace
import gc
import json
from pathlib import Path

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_adm_thin_action import adm_action_vectors
from einstein_common_junction_momentum import multiplier_model
from einstein_compact_lapse_refinement import REFERENCE, frozen_input, load_frozen, write_report
from einstein_compact_lapse_origin import phase_transfer, trace_stage
from einstein_compact_lapse_single_knot import KNOT, trace_coordinates
from einstein_junction_correction_origin import (
    matrix_report, preservation_primary_contributions, preservation_surface,
)
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, as_report, gauge_frame, mul, norms, orthogonal_columns, preservation_stages,
)
from einstein_stage_fifteen_nested import load, save


STAGE = 11


def candidate(args):
    """Load one fixed configuration for both the checkpoint and the analysis."""
    reference = json.loads(REFERENCE.read_text())
    link,assembly = load(args.link_checkpoint)
    common,_,source,fine,_ = load(args.control_checkpoint)
    state,fit = frozen_input(args.work)
    native,_ = load_frozen(args.work,128,'paired4',state)
    expected = json.loads(args.record.read_text())['cases']['fine_single_knot_restore']
    if (assembly['panels'] != 128 or assembly['selection']['radius'] != str(KNOT)
            or assembly['selection']['unit_jump_error'] != expected['selection']['unit_jump_error']
            or assembly['initial_charges'] != reference['charge_reference']
            or assembly['initial_charges'] != common['initial_charges']
            or assembly['half_width'] != str(adm.HALF_WIDTH)
            or assembly['working_digits'] != mp.mp.dps
            or any(expected['gauges'][g]['blocked_at'] != STAGE for g in GAUGES)):
        raise ValueError('The checkpoint does not match the measured single-knot control')
    chart_map = mul(link.comparison_geometry[1].T,source.comparison_geometry[1])
    frozen = phase_transfer(native,source,chart_map)
    return link,frozen,native,source,fine,reference,mp.mpf(fit['tolerance']),expected


def replay(args):
    link,frozen,_,_,_,reference,_,expected = candidate(args)
    primary,multiplier,row = (mp.mpf(reference['cutoffs'][key]) for key in ('primary','multiplier','row'))
    for gauge in GAUGES:
        path = args.checkpoints/f'stage-eleven-{gauge}.pkl'
        if path.exists():
            continue
        print(f'{gauge}: replaying the single-knot ADM constraints through stage eleven',flush=True)
        frame = gauge_frame(link,gauge,primary)
        history = []
        for number,stage in enumerate(preservation_stages(frame,multiplier,row,steps=STAGE),1):
            history.append(stage)
            if number >= 9:
                actual = mul(stage.new,mul(frame.pull,frozen))-stage.new_offsets
                recorded = expected['gauges'][gauge]['stages'][str(number)]
                if stage.new.rows != recorded['rank'] or stage.resolved.rows != recorded['multiplier_rank']:
                    raise ArithmeticError(f'{gauge}: preservation ranks differ at stage {number}')
                for a,b in zip((mp.norm(actual[:,i]) for i in range(actual.cols)),recorded['residual']):
                    if abs(a-mp.mpf(b)) > mp.mpf('1e-30'):
                        raise ArithmeticError(f'{gauge}: frozen-state residual differs at stage {number}')
                print(f'{gauge}: reproduced stage {number}',flush=True)
        save(path,(replace(frame,link=None),history))
        del history,frame,stage


def inherited_sections(history):
    """Locate the primary and successive preservation rows in the final prefix."""
    stop = history[0].inherited.rows
    sections = {'primary':slice(0,stop)}
    for number,stage in enumerate(history[:-1],1):
        end = stop+stage.new.rows
        sections[f'stage_{number}'] = slice(stop,end)
        stop = end
    if stop != history[-1].inherited.rows:
        raise ArithmeticError('The archived preservation prefix is incomplete')
    return sections


def multiplier_breakdown(frame, history, on_surface, orientation):
    """Resolve the permitted multipliers in the small retained constraint system."""
    stage = history[-1]
    sections = inherited_sections(history)
    parent = orientation*mul(stage.lift,stage.inherited)
    drift = mul(frame.drift,on_surface)
    correction,drive,free = multiplier_model(frame,stage)
    velocity = drift-mul(correction,mul(drive,drift))
    inherited_drift = mul(stage.inherited,drift)
    inherited_velocity = mul(stage.inherited,velocity)
    terms = {
        name:dict(bare=matrix_report(mul(orientation*stage.lift[:,rows],inherited_drift[rows,:]))[0],
                  determined=matrix_report(mul(orientation*stage.lift[:,rows],inherited_velocity[rows,:]))[0],
                  weight_norm=as_report(mp.norm(stage.lift[:,rows])))
        for name,rows in sections.items()
    }

    retained = orthogonal_columns(mul(stage.mapping.T,stage.resolved.T))
    accessible = mul(frame.flow,retained)
    system = mul(stage.resolved,mul(stage.mapping,retained))
    left,singular,right = mp.svd(system)
    left_rows = mul(left.T,stage.resolved)
    modes,rebuilt = [],mp.zeros(velocity.rows,velocity.cols)
    for j,value in enumerate(singular):
        weight = left_rows[j:j+1,:]
        drive_j = mul(weight,inherited_drift)
        direction = mul(accessible,right[j:j+1,:].T)
        velocity_j = mul(direction,-drive_j/value)
        rebuilt += velocity_j
        modes.append(dict(
            singular_value=as_report(value),drive=matrix_report(drive_j)[0],
            multiplier_amplitude=matrix_report(-drive_j/value)[0],
            final_parent_contraction=matrix_report(mul(parent,velocity_j))[0],
            drive_from_rows={name:matrix_report(mul(weight[:,rows],inherited_drift[rows,:]))[0]
                             for name,rows in sections.items()},
        ))
    closure = norms(rebuilt-(velocity-drift))
    if max(map(mp.mpf,closure),default=0) > mp.mpf('1e-30'):
        raise ArithmeticError('The resolved multiplier modes did not reconstruct the determined velocity')
    return dict(inherited_rows=terms,multiplier_modes=modes,multiplier_reconstruction=closure,
                total_multiplier_contraction=matrix_report(mul(parent,velocity-drift))[0],
                parent_on_free_flow=as_report(mp.norm(mul(parent,free))),
                retained_constraint_residual=norms(mul(drive,velocity))),parent,correction,drive


def affine_breakdown(frame, history, effective_parent, frozen, residual):
    """Separate the stage-eleven drive at the frozen point from inherited subtractions."""
    stage = history[-1]
    response = mul(effective_parent,frame.drift)
    weights = mul(response,stage.inherited.T)
    defects = mul(stage.inherited,frozen)-stage.offsets
    raw = mul(response,frozen)
    subtractions = {name:-mul(weights[:,rows],defects[rows,:])
                    for name,rows in inherited_sections(history).items()}
    closure = norms(raw+sum(subtractions.values(),mp.zeros(raw.rows,raw.cols))-residual)
    if max(map(mp.mpf,closure)) > mp.mpf('1e-30'):
        raise ArithmeticError('The inherited affine subtractions did not reconstruct the eleventh row')
    return dict(unprojected_drive=matrix_report(raw)[0],
                inherited_subtractions={name:matrix_report(value)[0] for name,value in subtractions.items()},
                reconstruction=closure)


def audit(args):
    link,frozen,native,source,fine,reference,tolerance,expected = candidate(args)
    faces,_ = load(args.compact_inputs)
    checked,geometry,coordinates = trace_coordinates(link,source,native,fine,tolerance)
    if mp.norm(checked-frozen) > mp.mpf('1e-40') or geometry['omitted_quotient']['rank'] != 63:
        raise ArithmeticError('The audit did not recover the same 63-direction omitted quotient')
    report = dict(half_width=str(adm.HALF_WIDTH),working_digits=mp.mp.dps,stage=STAGE,
                  phase_columns=PHASE_COLUMNS,initial_charges=reference['charge_reference'],
                  frozen_fit_tolerance=as_report(tolerance),geometry=geometry,gauges={})
    parents = []
    for gauge in GAUGES:
        print(f'{gauge}: tracing stage eleven to the original action',flush=True)
        frame,history = load(args.checkpoints/f'stage-eleven-{gauge}.pkl')
        frame = replace(frame,link=link)
        stage = history[-1]
        x = mul(frame.pull,frozen)
        actual = mul(stage.new,x)-stage.new_offsets
        recorded = expected['gauges'][gauge]['stages'][str(STAGE)]['residual']
        if actual.rows != 1 or abs(abs(actual[0,1])-mp.mpf(recorded[1])) > mp.mpf('1e-30'):
            raise ArithmeticError('The archived eleventh row does not reproduce the recorded frozen residual')
        orientation = mp.sign(actual[0,1])
        on_surface = preservation_surface(stage,x)
        terms,parent,correction,drive = multiplier_breakdown(frame,history,on_surface,orientation)
        state = mul(frame.push,on_surface)
        vectors,seam_rank = adm_action_vectors(link,faces,state,mp.mpf(reference['cutoffs']['primary']))
        closure = norms(sum(vectors.values(),mp.zeros(state.rows,state.cols))-mul(link.hamiltonian_drift,state))
        if max(map(mp.mpf,closure)) > mp.mpf('1e-30'):
            raise ArithmeticError(f'{gauge}: the original ADM terms did not reconstruct the drift: {closure}')
        raw_parent = mul(parent,frame.pull)
        effective_parent = parent-mul(mul(parent,correction),drive)
        projected_parent = mul(effective_parent,frame.pull)
        parents.append(raw_parent/mp.norm(raw_parent))
        action = {name:matrix_report(mul(projected_parent,term))[0] for name,term in vectors.items()}
        affine = affine_breakdown(frame,history,effective_parent,x,orientation*actual)
        oriented = replace(stage,lift=orientation*stage.lift,new=orientation*stage.new,
                           new_offsets=orientation*stage.new_offsets)
        _,ancestry = preservation_primary_contributions(frame,[*history[:-1],oriented],x,
                                                        normalize_primary_rows=True)
        original,archived = load(args.archive/f'refinement15-128-paired4-{gauge}-through15.pkl')
        native_stage = archived[STAGE-1]
        del archived
        omitted = trace_stage(frame,stage,frozen,original,native_stage,native,source,*coordinates,
                              None,tolerance,orientation=orientation)
        report['gauges'][gauge] = dict(
            residual=matrix_report(orientation*actual)[0],multipliers=terms,action_terms=action,
            bare_action_terms={name:matrix_report(mul(raw_parent,term))[0] for name,term in vectors.items()},
            action_reconstruction=closure,active_seam_rank=seam_rank,affine_projection=affine,
            primary_ancestry=ancestry,
            omitted_lapse_trace=omitted)
        write_report(args.output,report)
        print(f'{gauge}: closed the action and omitted-lapse budgets',flush=True)
        del frame,history,stage,original,native_stage,vectors
    left,right = (report['gauges'][gauge] for gauge in GAUGES)
    residual_difference = mp.matrix([left['residual']])-mp.matrix([right['residual']])
    report['gauge_comparison'] = dict(parent_overlap=as_report(mul(parents[0],parents[1].T)[0]),
                                      residual_difference=norms(residual_difference))
    write_report(args.output,report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('link-checkpoint','control-checkpoint','work','record','checkpoints'):
        parser.add_argument('--'+key,type=Path,required=True)
    parser.add_argument('--phase',choices=('replay','audit'),default='replay')
    for key in ('archive','compact-inputs','output'):
        parser.add_argument('--'+key,type=Path)
    args = parser.parse_args()
    if args.phase == 'audit' and not all((args.archive,args.compact_inputs,args.output)):
        parser.error('The audit requires --archive, --compact-inputs and --output')
    args.checkpoints.mkdir(parents=True,exist_ok=True)
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            (replay if args.phase == 'replay' else audit)(args)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
