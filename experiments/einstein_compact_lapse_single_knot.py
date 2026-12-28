"""Restore one compact lapse jump on the unchanged 128-panel ADM tensor chart."""

import argparse
from dataclasses import replace
from fractions import Fraction
import gc
import json
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_common_junction_momentum import multiplier_velocity
from einstein_compact_lapse_origin import (
    STAGE, compact_in_raw_chart, compact_inputs, discarded_spline_jumps, jump_dual,
    omitted_quotient, phase_transfer, preservation_parent, trace_stage,
)
from einstein_compact_lapse_refinement import (
    REFERENCE, assemble_control, covariant_embed, embedding_gate, frozen_input, load_frozen,
    verify_chain, ward_checks, ward_gate, write_report,
)
from einstein_junction_correction_origin import matrix_report, preservation_surface
from einstein_junction_multiplier_modes import (
    FIXED_LINK_EDGES, GAUGES, PHASE_COLUMNS, as_report, gauge_frame, mul, preservation_stages,
)
from einstein_stage_fifteen_nested import load, save


KNOT = Fraction(191,256)


def direct_knot_check(removed, knot=KNOT, existing=()):
    """Check one rational knot insertion while retaining any earlier add-backs."""
    edges = set(FIXED_LINK_EDGES[:-1])|adm.compact_panel_edges(64,Fraction(0))|set(existing)
    coarse = adm.spline_knots(sorted(edges),4,3)
    refined = adm.spline_knots(sorted(edges|{knot}),4,3)
    jump_norms = {}
    for radius in removed:
        s = adm.scalar(radius**2)
        right = adm.spline_jet(refined,s,4,4,drop=4)[4]
        left = adm.spline_jet(refined,s,4,4,drop=4,left=True)[4]
        jump_norms[radius] = mp.norm(mp.matrix((right-left).tolist()))
    selected = {knot,*existing}
    others = max(value for radius,value in jump_norms.items() if radius not in selected)
    if len(refined)-len(coarse) != 1 or any(not jump_norms[radius] for radius in selected) or others != 0:
        raise ArithmeticError('The direct one-knot spline space did not add exactly one jump')
    report = dict(coarse_splines=len(coarse)-9,refined_splines=len(refined)-9,
                  selected_jump_row_norm=as_report(jump_norms[knot]),other_jump_row_maximum=as_report(others))
    if existing:
        report['retained_jump_row_norms'] = {str(radius):as_report(jump_norms[radius]) for radius in existing}
    return report


def single_jump_test(fine, raw_jumps, index):
    """Lift one normalized jump to a fine test with all other omitted jumps zero."""
    scales = [mp.norm(fine[i,:]) for i in range(fine.rows)]
    jumps,dual,dual_error = jump_dual(raw_jumps,scales)
    coefficients = dual[index:index+1,:]
    expected = mp.eye(jumps.rows)[index:index+1,:]
    jump_error = mp.norm(mul(coefficients,jumps.T)-expected)
    row = mul(mul(coefficients,mp.diag([1/scale for scale in scales])),fine)
    if jump_error > mp.mpf('1e-35'):
        raise ArithmeticError('The restored test has other omitted jumps')
    return row,dict(jump_dual_error=dual_error,selected_jump=as_report(mul(coefficients,jumps.T)[0,index]),
                    unit_jump_error=as_report(jump_error))


def assemble(args, reference):
    """Change just the compact test family and rebuild the original full time link."""
    faces,shared = compact_inputs(args.fixtures,args.compact_inputs)
    removed,_,jumps = discarded_spline_jumps()
    row,selection = single_jump_test(faces[0].compact_lapse,jumps,removed.index(KNOT))
    tests = adm.stack(shared,row)
    selection.update(radius=str(KNOT),common_test_rows=shared.rows,modified_test_rows=tests.rows,
                     integrated_row_norm=as_report(mp.norm(row)),direct_knot_check=direct_knot_check(removed))
    ward = ward_checks(faces[0],tests)
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    gate = ward_gate(ward,ward_checks(faces[0],shared),cutoff)
    report = dict(half_width=str(adm.HALF_WIDTH),working_digits=mp.mp.dps,panels=128,
                  initial_charges=reference['charge_reference'],selection=selection,
                  ward=ward,ward_gate=gate,progress='assembling_time_link',gauges={})
    write_report(args.output,report)
    if not gate['compatible']:
        raise ArithmeticError('The added test fails the proper shift Ward check')
    print(f'Assembling the unchanged fine tensor action with only the {KNOT} lapse jump restored',flush=True)
    link = assemble_control(replace(faces[0],compact_lapse=tests),faces[1],reference,cutoff)
    report['progress'] = 'time_link_saved'
    save(args.link_checkpoint,(link,report))
    write_report(args.output,report)


def native_inputs(args):
    """Recover the archived frozen phase and the original fine lapse tangent."""
    state,fit = frozen_input(args.work)
    frozen,endpoints = load_frozen(args.work,128,'paired4',state)
    faces,_ = compact_inputs(args.fixtures,args.compact_inputs)
    ordinary = adm.ordinary_lapse_rows(faces)
    fine = compact_in_raw_chart(faces[0].compact_lapse,ordinary.cols)
    del faces
    fine_lift,_ = adm.extend_lapse_span(ordinary,fine,mp.mpf('1e-12'))
    q = fine_lift.cols
    source = SimpleNamespace(comparison_geometry=(None,fine_lift),master_momentum_rows=mp.zeros(0,q),
                             charge_start=2*q+6)
    return source,frozen,endpoints,fine,mp.mpf(fit['tolerance'])


def trace_coordinates(link, source, frozen, fine, tolerance):
    """Use the same normalized knot coordinates even when one jump has been restored."""
    lift = link.comparison_geometry[1]
    native_lift = source.comparison_geometry[1]
    embedded,embedding = covariant_embed(source,link,None,frozen)
    chart_map = mul(lift.T,native_lift)
    omitted,basis,dual,scales,bounds = omitted_quotient(fine,lift,mp.mpf('1e-12'))
    native_loss = mp.norm(native_lift-mul(lift,chart_map))
    native_normal = mp.norm(mul(basis,chart_map))
    if not embedding_gate(embedding,tolerance) or any(mp.mpf(x) for x in embedding['charge']):
        raise ArithmeticError('The frozen state or fixed initial boundary charges failed the embedding')
    if bounds['rank'] != lift.cols-native_lift.cols or max(native_loss,native_normal) > mp.mpf('1e-30'):
        raise ArithmeticError('The omitted quotient does not span the complement of the native tangent')
    removed,knots,raw_jumps = discarded_spline_jumps()
    jumps,knot_dual,error = jump_dual(raw_jumps,scales)
    index = removed.index(KNOT)
    restored = mul(knot_dual[index:index+1,:],omitted)
    geometry = dict(embedding=embedding,omitted_quotient=bounds,native_tangent_loss=as_report(native_loss),
                    native_normal_overlap=as_report(native_normal),knot_dual_error=error,
                    selected_jump_on_tangent=as_report(mp.norm(restored)),
                    tangent_dimension=lift.cols)
    return embedded,geometry,(chart_map,omitted,basis,dual,knots,removed,jumps,knot_dual)


def native_ninth(archive, gauge):
    frame,history = load(archive/f'refinement15-128-paired4-{gauge}-through15.pkl')
    return frame,history[STAGE-1]


def raw_phase(link, vectors):
    """Lift vector or metric-dual covector columns into the common raw coordinates."""
    return phase_transfer(vectors,link,link.comparison_geometry[1])


def control(args, reference):
    """Replay the unaltered common-lapse parent in both gauges for signed comparisons."""
    old = json.loads(args.record.read_text())['cases']['fine_common_tests']['stage_nine_origin']
    if old['half_width'] != str(adm.HALF_WIDTH):
        raise ValueError('The recorded common-lapse trace uses a different collar')
    source,native,_,fine,tolerance = native_inputs(args)
    link = load(args.common_link)
    frozen,geometry,coordinates = trace_coordinates(link,source,native,fine,tolerance)
    if geometry['omitted_quotient']['rank'] != 64:
        raise ArithmeticError('Expected 64 omitted directions in the common-lapse control')
    report = dict(half_width=str(adm.HALF_WIDTH),working_digits=mp.mp.dps,
                  initial_charges=reference['charge_reference'],geometry=geometry,gauges={})
    vectors = {}
    for gauge in GAUGES:
        frame = gauge_frame(link,gauge,mp.mpf(reference['cutoffs']['primary']))
        print(f'{gauge}: replaying the common-lapse ninth parent',flush=True)
        for stage in preservation_stages(frame,mp.mpf(reference['cutoffs']['multiplier']),
                                         mp.mpf(reference['cutoffs']['row']),steps=STAGE):
            pass
        base,ninth = native_ninth(args.archive,gauge)
        expected = [abs(mp.mpf(value)) for value in old['gauges'][gauge]['residual']]
        trace,parent,rates = trace_stage(frame,stage,frozen,base,ninth,native,source,*coordinates,
                                         expected,tolerance,keep_vectors=True)
        for term in ('residual','omitted_normal','within_restored_tangent','restored_velocity'):
            difference = mp.norm(mp.matrix(trace[term])-mp.matrix(old['gauges'][gauge][term]))
            if difference > mp.mpf('1e-23'):
                raise ArithmeticError(f'The common control did not reproduce {term}')
        report['gauges'][gauge] = trace
        vectors[gauge] = raw_phase(link,parent.T).T,raw_phase(link,rates)
        save(args.control_checkpoint,(report,vectors,source,fine,link.comparison_geometry[2:4]))
        write_report(args.output,report)
        print(f'{gauge}: saved the common-lapse ninth parent and velocity',flush=True)
        del base,ninth,frame,stage


def signed_change(common_parent, common_velocity, parent, velocity):
    """Separate the change of velocity from the change of preservation parent."""
    before = mul(common_parent,common_velocity)
    fixed_parent = mul(common_parent,velocity)
    velocity_change = mul(common_parent,velocity-common_velocity)
    parent_change = mul(parent-common_parent,velocity)
    after = mul(parent,velocity)
    return dict(common_parent_before=matrix_report(before)[0],common_parent_after=matrix_report(fixed_parent)[0],
                velocity_change=matrix_report(velocity_change)[0],parent_change=matrix_report(parent_change)[0],
                closure=as_report(mp.norm(after-before-velocity_change-parent_change)))


def replay(args, reference):
    link,report = load(args.link_checkpoint)
    common,vectors,source,fine,(ordinary,compact) = load(args.control_checkpoint)
    state,fit = frozen_input(args.work)
    native,endpoints = load_frozen(args.work,128,'paired4',state)
    tolerance = mp.mpf(fit['tolerance'])
    if (report['selection']['radius'] != str(KNOT) or
            any(report[key] != common[key] for key in ('half_width','working_digits','initial_charges')) or
            report['initial_charges'] != reference['charge_reference'] or set(vectors) != set(GAUGES)):
        raise ValueError('Both control gauges and the single-knot action must use one fixed setting')
    tests = link.comparison_geometry[3]
    if link.comparison_geometry[2] != ordinary or tests[:tests.rows-1,:] != compact:
        raise ArithmeticError('The ordinary or common compact tests changed during assembly')
    frozen,geometry,coordinates = trace_coordinates(link,source,native,fine,tolerance)
    if (geometry['omitted_quotient']['rank'] != 63 or
            common['geometry']['tangent_dimension']-geometry['tangent_dimension'] != 1 or
            mp.mpf(geometry['selected_jump_on_tangent']) > mp.mpf('1e-30')):
        raise ArithmeticError('The restoration did not remove exactly the selected quotient direction')
    if 'direct_knot_check' not in report['selection']:
        removed,_,_ = discarded_spline_jumps()
        report['selection']['direct_knot_check'] = direct_knot_check(removed)
    report.update(geometry=geometry,frozen_fit_tolerance=str(tolerance),phase_columns=PHASE_COLUMNS,
                  progress='replaying_preservation')

    def publish(gauges):
        report['gauges'] = gauges
        write_report(args.output,report)

    def observe(gauge, frame, number, stage, checks):
        if number != STAGE:
            return
        common_parent,common_velocity = vectors[gauge]
        base,ninth = native_ninth(args.archive,gauge)
        traces = []
        for row in range(stage.new.rows):
            raw = raw_phase(link,preservation_parent(frame,stage,row).T).T
            cross = mul(raw,common_parent.T)[0]
            sign = -1 if cross < 0 else 1
            trace,parent,rates = trace_stage(frame,stage,frozen,base,ninth,native,source,*coordinates,
                                             None,tolerance,row=row,orientation=sign,keep_vectors=True)
            trace['parent_overlap'] = as_report(abs(cross)/(mp.norm(raw)*mp.norm(common_parent)))
            trace['parent_norm_ratio'] = as_report(mp.norm(raw)/mp.norm(common_parent))
            trace['row'] = row
            velocity = raw_phase(link,rates)
            change = signed_change(common_parent,common_velocity,sign*raw,velocity)
            if mp.mpf(change['closure']) > mp.mpf('1e-30'):
                raise ArithmeticError('The fixed-parent and rederived-parent changes do not close')
            trace['fixed_parent_comparison'] = change
            traces.append(trace)
        if not traces:
            surface = preservation_surface(stage,mul(frame.pull,frozen))
            velocity,_ = multiplier_velocity(frame,stage,surface)
            raw_velocity = raw_phase(link,mul(frame.push,velocity))
            checks['fixed_parent_without_new_row'] = signed_change(common_parent,common_velocity,
                                                                  common_parent,raw_velocity)
        checks['stage_nine_trace'] = traces
        print(f'{gauge}: compared the ninth-stage cancellation',flush=True)

    gauges = verify_chain(128,link,frozen,endpoints,reference,tolerance,publish,observe=observe)
    report['progress'] = 'complete'
    report['passes_stage_14'] = all(gauges[gauge]['passes_stage_14'] for gauge in GAUGES)
    publish(gauges)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--phase',choices=('assembly','control','replay'),default='assembly')
    parser.add_argument('--output',type=Path,required=True)
    for name in ('fixtures','compact-inputs','link-checkpoint','archive','work',
                 'common-link','control-checkpoint','record'):
        parser.add_argument('--'+name,type=Path)
    args = parser.parse_args()
    if args.phase != 'replay' and (args.compact_inputs is None
                                   or (args.fixtures is None and not args.compact_inputs.exists())):
        parser.error('Assembly and control require the compact-input cache or --fixtures and --compact-inputs')
    if args.phase != 'control' and args.link_checkpoint is None:
        parser.error('The assembly and replay require --link-checkpoint')
    if args.phase != 'assembly' and not all((args.archive,args.work,args.control_checkpoint)):
        parser.error('The control and replay require --archive, --work and --control-checkpoint')
    if args.phase == 'control' and not all((args.record,args.common_link)):
        parser.error('The control requires --record and --common-link')
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            run = {'assembly':assemble,'control':control,'replay':replay}[args.phase]
            run(args,json.loads(REFERENCE.read_text()))
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
