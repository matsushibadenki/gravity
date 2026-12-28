"""Add only the 187/256 lapse jump to the archived 191/256 ADM link."""

import argparse
from dataclasses import replace
from fractions import Fraction
import gc
import json
from pathlib import Path

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_compact_lapse_origin import compact_in_raw_chart, compact_inputs, discarded_spline_jumps
from einstein_compact_lapse_refinement import (
    REFERENCE, assemble_control, verify_chain, ward_checks, ward_gate, write_report,
)
from einstein_compact_lapse_single_knot import (
    KNOT, direct_knot_check, native_inputs, single_jump_test, trace_coordinates,
)
from einstein_junction_multiplier_modes import GAUGES, PHASE_COLUMNS, as_report, mul
from einstein_stage_fifteen_nested import load, save


ADDED_KNOT = Fraction(187,256)
PANELS = 128
TARGET_STAGES = (11,13,14)
FACTORIAL = Path(__file__).with_name('checkpoints')/'adm-compact-lapse-factorial.json'


def fixed_settings(reference):
    return dict(half_width=str(adm.HALF_WIDTH),working_digits=mp.mp.dps,panels=PANELS,
                initial_charges=reference['charge_reference'],cutoffs=reference['cutoffs'])


def one_knot_geometry(args, reference, baseline):
    """Read the actual single-knot test family from the assembled baseline link."""
    link,saved = load(args.baseline_link)
    settings = fixed_settings(reference)
    if (any(saved[key] != value for key,value in settings.items() if key != 'cutoffs')
            or saved['selection']['radius'] != str(KNOT)
            or saved['selection']['unit_jump_error'] != baseline['selection']['unit_jump_error']):
        raise ValueError('The baseline link does not match the archived one-knot control')
    _,lift,ordinary,compact,_ = link.comparison_geometry
    if lift.cols != baseline['geometry']['tangent_dimension'] or compact.rows != saved['selection']['modified_test_rows']:
        raise ArithmeticError('The baseline does not have the recorded lapse tangent or tests')
    return ordinary,compact,lift.cols


def assemble(args, reference, baseline):
    ordinary,raw_compact,_ = one_knot_geometry(args,reference,baseline)
    faces,shared = compact_inputs(args.fixtures,args.compact_inputs)
    compact = raw_compact[:,:shared.cols]
    if (compact.rows != shared.rows+1 or compact[:shared.rows,:] != shared
            or compact_in_raw_chart(compact,ordinary.cols) != raw_compact):
        raise ArithmeticError('The baseline does not contain exactly the common tests and the 191/256 row')
    removed,_,jumps = discarded_spline_jumps()
    expected,_ = single_jump_test(faces[0].compact_lapse,jumps,removed.index(KNOT))
    if mp.norm(expected-compact[shared.rows:,:]) > mp.mpf('1e-35'):
        raise ArithmeticError('The saved 191/256 row differs from the fine unit-jump lift')
    row,selection = single_jump_test(faces[0].compact_lapse,jumps,removed.index(ADDED_KNOT))
    tests = adm.stack(compact,row)
    selection.update(added_radius=str(ADDED_KNOT),retained_radius=str(KNOT),
                     baseline_test_rows=compact.rows,modified_test_rows=tests.rows,
                     integrated_row_norm=as_report(mp.norm(row)),
                     direct_knot_check=direct_knot_check(removed,ADDED_KNOT,(KNOT,)))
    ward = ward_checks(faces[0],tests)
    added_ward = ward_checks(faces[0],row)['compact_lapse']
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    gate = ward_gate(ward,ward_checks(faces[0],compact),cutoff)
    report = dict(**fixed_settings(reference),selection=selection,ward=ward,ward_gate=gate,
                  added_test_ward=added_ward,progress='assembling_time_link',gauges={})
    write_report(args.output,report)
    if not gate['compatible'] or mp.mpf(added_ward) > cutoff:
        raise ArithmeticError('The enlarged family or added test fails the proper-shift Ward identity')
    print('The added jump and Ward checks passed. Assembling the 72-test ADM link.',flush=True)
    link = assemble_control(replace(faces[0],compact_lapse=tests),faces[1],reference,cutoff)
    if (link.comparison_geometry[2] != ordinary
            or link.comparison_geometry[3] != compact_in_raw_chart(tests,ordinary.cols)):
        raise ArithmeticError('Assembly did not preserve the ordinary and selected compact lapse rows')
    report['progress'] = 'time_link_saved'
    save(args.link_checkpoint,(link,report))
    write_report(args.output,report)


def residual_comparison(gauges, baseline, tolerance):
    result = {}
    for gauge in GAUGES:
        current = gauges[gauge]['stages']
        previous = baseline['gauges'][gauge]['stages']
        comparisons = {}
        for number in TARGET_STAGES:
            key = str(number)
            quantity = 'cumulative_residual' if number == 14 else 'residual'
            before = previous[key][quantity]
            after = current[number][quantity]
            ratios = [as_report(mp.mpf(new)/mp.mpf(old)) if mp.mpf(old) else None
                      for new,old in zip(after,before)]
            comparisons[number] = dict(quantity=quantity,before=before,after=after,after_over_before=ratios,
                                       rank_before=previous[key]['rank'],rank_after=current[number]['rank'])
        comparisons['stage_fourteen_max_over_tolerance'] = as_report(
            max(map(mp.mpf,current[14]['cumulative_residual']))/tolerance)
        result[gauge] = comparisons
    return result


def compare_gauges(gauges):
    first,second = (gauges[gauge]['stages'] for gauge in GAUGES)
    ranks = ('rank','multiplier_rank')
    keys = ('residual','cumulative_residual')
    differences = {key:as_report(max(abs(mp.mpf(a)-mp.mpf(b)) for number in first
                                     for a,b in zip(first[number][key],second[number][key]))) for key in keys}
    return dict(same_ranks=all(first[number][key] == second[number][key] for number in first for key in ranks),
                max_absolute_difference=differences)


def replay(args, reference, baseline):
    ordinary,compact,baseline_dimension = one_knot_geometry(args,reference,baseline)
    link,report = load(args.link_checkpoint)
    tests = link.comparison_geometry[3]
    if (any(report[key] != value for key,value in fixed_settings(reference).items())
            or report['selection']['added_radius'] != str(ADDED_KNOT)
            or not report['ward_gate']['compatible']
            or mp.mpf(report['added_test_ward']) > mp.mpf(reference['cutoffs']['primary'])
            or link.comparison_geometry[2] != ordinary
            or tests.rows != compact.rows+1 or tests[:compact.rows,:] != compact):
        raise ValueError('The replay requires the fixed baseline plus the isolated Ward-compatible test')
    source,native,endpoints,fine,tolerance = native_inputs(args)
    if tolerance != mp.mpf(args.baseline_tolerance):
        raise ArithmeticError('The frozen-state tolerance changed')
    frozen,geometry,coordinates = trace_coordinates(link,source,native,fine,tolerance)
    _,omitted,_,_,_,removed,_,dual = coordinates
    index = removed.index(ADDED_KNOT)
    geometry['added_jump_on_tangent'] = as_report(mp.norm(mul(dual[index:index+1,:],omitted)))
    if (geometry['tangent_dimension'] != baseline_dimension-1
            or geometry['omitted_quotient']['rank'] != baseline['geometry']['omitted_quotient']['rank']-1
            or max(mp.mpf(geometry[key]) for key in ('selected_jump_on_tangent','added_jump_on_tangent')) > mp.mpf('1e-30')):
        raise ArithmeticError('The added test must remove exactly one direction and preserve the 191/256 removal')
    del coordinates,omitted,dual,fine,source,native
    report.update(geometry=geometry,frozen_fit_tolerance=str(tolerance),phase_columns=PHASE_COLUMNS,
                  progress='replaying_preservation')

    def publish(gauges):
        report['gauges'] = gauges
        write_report(args.output,report)

    gauges = verify_chain(PANELS,link,frozen,endpoints,reference,tolerance,publish)
    report['comparison'] = residual_comparison(gauges,baseline,tolerance)
    report['gauge_comparison'] = compare_gauges(gauges)
    report['passes_stage_14'] = all(gauges[gauge]['passes_stage_14'] for gauge in GAUGES)
    report['progress'] = 'complete'
    publish(gauges)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--phase',choices=('assembly','replay'),required=True)
    for name in ('baseline-link','link-checkpoint','compact-inputs','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    for name in ('fixtures','work'):
        parser.add_argument('--'+name,type=Path)
    args = parser.parse_args()
    if args.phase == 'assembly' and args.fixtures is None and not args.compact_inputs.exists():
        parser.error('Assembly requires the compact-input cache or --fixtures')
    if args.phase == 'replay' and not (args.work and args.compact_inputs.exists()):
        parser.error('Replay requires --work and the compact-input cache')
    reference = json.loads(REFERENCE.read_text())
    factorial = json.loads(FACTORIAL.read_text())
    args.baseline_tolerance = factorial['frozen_fit_tolerance']
    baseline = factorial['cases']['fine_single_knot_restore']
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            run = {'assembly':assemble,'replay':replay}[args.phase]
            run(args,reference,baseline)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
