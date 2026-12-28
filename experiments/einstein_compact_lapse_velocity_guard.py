"""Test a local lapse combination selected from the fixed stage-seven velocity."""

import argparse
from dataclasses import replace
from fractions import Fraction
import gc
import json
from pathlib import Path

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_compact_lapse_origin import compact_in_raw_chart, discarded_spline_jumps
from einstein_compact_lapse_refinement import (
    REFERENCE, assemble_control, covariant_embed, embedding_gate, ward_checks, ward_gate, write_report,
)
from einstein_compact_lapse_single_knot import KNOT, raw_phase, single_jump_test
from einstein_compact_lapse_stage_eleven import check_stage
from einstein_compact_lapse_stage_seven import (
    ACCURACY, FIRST, TARGETS, capture, compare_stage, reference_data, removed_lapse_normal, stage_data,
)
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, as_report, gauge_frame, horizontal, mul, norms, preservation_stages,
)
from einstein_stage_fifteen_nested import load, save


LOCAL_KNOTS = tuple(Fraction(n,256) for n in (183,185,187,189))
ANCHOR = Fraction(187,256)
MOMENTUM_COLUMNS = (1,3)


def guarded_row(tests, tangent, metric_rates, anchor):
    """Maximize anchor overlap in the local test span orthogonal to the two rates."""
    projected = mul(tests,tangent)
    whitening = adm.whitener(mul(projected,projected.T))
    basis = mul(whitening.T,projected)
    response = mul(basis,mul(tangent.T,metric_rates))
    # Equilibrate only the directions that are resolved at the original lapse cutoff.
    cutoff = mp.mpf('1e-12')
    scales = [mp.norm(response[:,i]) for i in range(response.cols)]
    active = [response[:,i]/size for i,size in enumerate(scales) if size > cutoff]
    rows = horizontal(*active).T if active else mp.zeros(0,basis.rows)
    resolved,_,_ = adm.row_span(rows,cutoff)
    seed = mul(basis,projected[anchor:anchor+1,:].T)/mp.norm(projected[anchor,:])
    coeff = seed-mul(resolved.T,mul(resolved,seed))
    overlap = mp.norm(coeff)
    if overlap <= cutoff:
        raise ArithmeticError('The stage-seven constraints remove the local anchor')
    weights = mul(whitening,coeff/overlap)
    row = mul(weights.T,tests)
    normal = mul(tangent,mul(tangent.T,row.T))
    defect = mul(normal.T,metric_rates)
    if max(mp.norm(defect),abs(mp.norm(normal)-1)) > mp.mpf(ACCURACY):
        raise ArithmeticError('The new unit normal does not preserve the stage-seven metric rates')
    return weights,row,dict(rate_constraint_rank=resolved.rows,anchor_overlap=as_report(overlap),
                            original_rate_projection=norms(response),guarded_rate_projection=norms(defect))


def settings():
    common,history = reference_data()
    reference = json.loads(REFERENCE.read_text())
    if (common['working_digits'] != mp.mp.dps or common['half_width'] != str(adm.HALF_WIDTH)
            or common['initial_charges'] != reference['charge_reference'] or common['cutoffs'] != reference['cutoffs']):
        raise ValueError('Use the archived half-width, charges, cutoffs and working precision')
    return common,history['one']


def prepare(args):
    common,known = settings()
    faces,shared = load(args.compact_inputs)
    link,archive = load(args.one_link)
    if archive['selection'] != known['selection'] or archive['ward'] != known['ward']:
        raise ValueError('The single-knot report belongs to another link')
    _,tangent,lapse,retained,_ = link.comparison_geometry
    baseline = retained[:,:shared.cols]
    if (archive['selection']['radius'] != str(KNOT) or baseline.rows != shared.rows+1
            or baseline[:shared.rows,:] != shared
            or retained != compact_in_raw_chart(baseline,lapse.cols)):
        raise ValueError('The control must retain the original one-knot lapse family')
    del link
    rates = load(args.checkpoints/'one-average-stage7.pkl')
    metric_rates = horizontal(*(rates[:tangent.rows,i] for i in MOMENTUM_COLUMNS))
    removed,_,jumps = discarded_spline_jumps()
    local = [single_jump_test(faces[0].compact_lapse,jumps,removed.index(r)) for r in LOCAL_KNOTS]
    tests = compact_in_raw_chart(adm.stack(*(row for row,_ in local)),lapse.cols)
    weights,row,selection = guarded_row(tests,tangent,metric_rates,LOCAL_KNOTS.index(ANCHOR))
    row = row[:,:baseline.cols]
    selected = adm.stack(baseline,row)
    ward = ward_checks(faces[0],selected)
    added_ward = ward_checks(faces[0],row)['compact_lapse']
    cutoff = mp.mpf(common['cutoffs']['primary'])
    gate = ward_gate(ward,archive['ward'],cutoff)
    if not gate['compatible'] or mp.mpf(added_ward) > cutoff:
        raise ArithmeticError('The guarded lapse row violates the proper-shift Ward identity')
    selection.update(jump_coordinates={str(r):as_report(weights[i]) for i,r in enumerate(LOCAL_KNOTS)},
                     unit_jump_errors={str(r):check['unit_jump_error'] for r,(_,check) in zip(LOCAL_KNOTS,local)},
                     anchor=str(ANCHOR),training_gauge='average',training_columns=[PHASE_COLUMNS[i] for i in MOMENTUM_COLUMNS])
    report = dict(**common,panels=128,selection=selection,ward=ward,ward_gate=gate,added_test_ward=added_ward)
    write_report(args.output,report)
    print('Stage-seven metric-rate and Ward checks passed. Assembling the guarded lapse link.',flush=True)
    reference = json.loads(REFERENCE.read_text())
    candidate = assemble_control(replace(faces[0],compact_lapse=selected),faces[1],reference,cutoff)
    save(args.candidate_link,(candidate,report))


def replay(args):
    common,expected = settings()
    baseline = args.phase == 'control'
    chart = 'one' if baseline else 'guarded'
    link,assembly = load(args.one_link if baseline else args.candidate_link)
    if (any(assembly[key] != common[key] for key in ('half_width','working_digits','initial_charges'))
            or not assembly['ward_gate']['compatible']):
        raise ValueError('Replay requires a Ward-compatible link built with the archived reference')
    if baseline and (assembly['selection'] != expected['selection'] or assembly['ward'] != expected['ward']):
        raise ValueError('The baseline must be the measured 191/256 link')
    source,native,transfer = load(args.native_phase)
    tolerance = mp.mpf(common['frozen_fit_tolerance'])
    frozen,embedding = covariant_embed(source,link,None,native)
    if not embedding_gate(embedding,tolerance) or any(mp.mpf(x) for x in embedding['charge']):
        raise ArithmeticError('The covariant transfer changed the fixed state or charges')
    faces,_ = load(args.compact_inputs)
    primary,multiplier,row = (mp.mpf(common['cutoffs'][k]) for k in ('primary','multiplier','row'))
    for gauge in args.gauges:
        path = args.checkpoints/f'{chart}-{gauge}.pkl'
        if path.exists():
            continue
        frame = gauge_frame(link,gauge,primary)
        state = mul(frame.pull,frozen)
        endpoint = norms(mul(frame.endpoint_rows,state)-frame.endpoint_values)
        defect = mul(frame.rows,state)-frame.offsets
        primary_residual = norms(defect)
        power = [mp.fdot(defect[:,i],defect[:,i]) for i in range(state.cols)]
        blocked = 'endpoint_or_primary' if max(map(mp.mpf,endpoint+primary_residual)) > tolerance else None
        history,checked,summary = [],{},{}
        for number,stage in enumerate(preservation_stages(frame,multiplier,row,steps=14),1):
            history.append(stage)
            actual = mul(stage.new,state)-stage.new_offsets
            if baseline:
                check_stage(stage,state,expected,gauge,number)
            checked[number] = actual
            power = [p+mp.fdot(actual[:,i],actual[:,i]) for i,p in enumerate(power)]
            cumulative = [mp.sqrt(p) for p in power]
            if max(cumulative) > tolerance and blocked is None:
                blocked = number
            summary[number] = dict(rank=stage.new.rows,multiplier_rank=stage.resolved.rows,
                                   residual=norms(actual),cumulative_residual=list(map(as_report,cumulative)))
            if number == FIRST and baseline:
                data = stage_data(frame,history,state,1)
                save(args.checkpoints/f'one-{gauge}-stage7.pkl',raw_phase(link,mul(frame.push,data['velocity'])))
            if number in (*TARGETS,14):
                print(f'{chart} {gauge}: stage {number}, cumulative {as_report(max(cumulative))}',flush=True)
        if all(checked[n].rows == 1 and checked[n][0,1] for n in TARGETS):
            stages = capture(frame,history[:max(TARGETS)],state,checked,faces,primary)
        else:
            stages = {}
        save(path,dict(embedding=embedding,transfer=transfer,endpoint=endpoint,primary=primary_residual,
                       stages=stages,preservation=summary,first_failed=blocked,passes_stage_14=blocked is None))
        del frame,history,stage


def compare(args):
    common,_ = settings()
    normal,geometry = removed_lapse_normal(args.one_link,args.candidate_link)
    link,assembly = load(args.candidate_link)
    del link
    results = {}
    for gauge in GAUGES:
        control,candidate = (load(args.checkpoints/f'{chart}-{gauge}.pkl') for chart in ('one','guarded'))
        velocity = load(args.checkpoints/f'one-{gauge}-stage7.pkl')
        width = normal.rows
        momentum = slice(width+6,2*width+6)
        rates = dict(metric=velocity[:width,:],momentum=velocity[momentum,:])
        guard = {slot:norms(mul(normal.T,values)) for slot,values in rates.items()}
        admission = {k:v for k,v in candidate.items() if k != 'stages'}
        comparison = {n:compare_stage(control['stages'][n],candidate['stages'][n],normal)
                      for n in TARGETS} if candidate['stages'] else {}
        results[gauge] = dict(stage_seven_control_velocity_on_removed_direction=guard,
                             control_preservation=control['preservation'],candidate=admission,comparison=comparison)
    report = dict(**common,panels=128,phase_columns=PHASE_COLUMNS,assembly=assembly,
                  removed_lapse_direction=geometry,gauges=results,
                  passes_stage_14=all(value['candidate']['passes_stage_14'] for value in results.values()))
    write_report(args.output,report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase',choices=('control','prepare','trial','compare'))
    parser.add_argument('--gauges',nargs='+',choices=GAUGES,default=GAUGES)
    for name in ('one-link','candidate-link','native-phase','compact-inputs','checkpoints','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    args = parser.parse_args()
    args.checkpoints.mkdir(parents=True,exist_ok=True)
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            {'control':replay,'prepare':prepare,'trial':replay,'compare':compare}[args.phase](args)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
