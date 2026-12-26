"""Measure the admitted local Hessian control in the original ADM correction norm."""

import argparse
from dataclasses import replace
import gc
import json
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp
import numpy as np

import einstein_common_junction_profile as profile
from einstein_common_junction_momentum import common_blocks, stack_blocks
from einstein_compact_lapse_refinement import frozen_input, local_face, write_report
from einstein_coupled_junction import embed_junction, extend_joint_span, prepare_gauge
from einstein_stage_fifteen_nested import (
    GAUGES, REFERENCE, adm, archive_stem, as_report, edges_of_phase, face_embedding,
    fit_native_preservation_rows, get_chain, get_link, load, mul, norms,
    orthogonal_columns, project_off, radial_cuts, save,
)
from einstein_stage_fifteen_response import even_momentum_drive
from einstein_stage_fifteen_rotation import original_norm_rotation, overlap_spectrum, track_principal_pairs


def stage_fourteen_passes(case, tolerance):
    """Require the endpoint and cumulative orthonormal row bounds in each gauge."""
    for gauge in GAUGES:
        data = case['gauges'].get(gauge,{})
        if not data.get('passes_stage_14',False) or len(data['stages']) != 14:
            return False
        for column,value in enumerate(data['primary']):
            squared = mp.mpf(value)**2
            squared += mp.fsum(mp.mpf(stage['residual'][column])**2 for stage in data['stages'].values())
            if max(mp.sqrt(squared),mp.mpf(data['endpoint'][column])) > tolerance:
                return False
    return True


def extend_lock(locked, rows, cutoff, *, weak=None):
    """Use the original orthogonalization and cutoff for each group of hard rows."""
    projected = project_off(locked,rows.T).T
    added,discarded,_ = adm.row_span(projected,cutoff)
    if weak is not None and discarded >= weak:
        added,_ = extend_joint_span(added,projected,weak)
    if added.rows:
        added = orthogonal_columns(project_off(locked,added.T)).T
    return adm.stack(locked,added)


def correction_lock(base, refined, embedding, normals, primary, cutoff):
    """Rebuild the stage-fourteen tangent without fitting a different input state."""
    a,old = base
    b,new = refined
    mapping = mul(b.pull,mul(embedding,a.push))
    _,fixed,_,_ = common_blocks(a,b,old[:1],new[:1],embedding,normals)
    rows,_ = stack_blocks(fixed)
    locked = adm.row_span(mul(rows,a.push),primary)[0]
    inherited = adm.stack(old[5].inherited,mul(new[5].inherited,mapping))
    locked = extend_lock(locked,inherited,primary,weak=cutoff)

    probes,profiles = [],[]
    for (frame,stages),pull in zip((base,refined),(a.link.identity,mapping)):
        model = profile.multiplier_model(frame,stages[6])
        row,_,reference = profile.master_rate_probes(frame,stages[6],model=model)
        operator,*_ = profile.profile_operator(frame,model,reference)
        probes.append(mul(row,pull))
        profiles.append(mul(operator,pull))
    locked = extend_lock(locked,adm.stack(*probes),cutoff)

    def preservation_rows(number):
        return adm.stack(old[number-1].new,mul(new[number-1].new,mapping))

    # The sample lock enters after stage five and stays fixed as rows six and seven are added.
    samples = adm.stack(*profiles)
    projected = project_off(locked,samples.T).T
    _,_,_,added = profile.fit_sampled_rate(projected,mp.zeros(projected.rows,1),cutoff,return_span=True)
    locked = adm.stack(locked,orthogonal_columns(project_off(locked,added.T)).T) if added.rows else locked
    for number in range(6,10):
        locked = extend_lock(locked,preservation_rows(number),cutoff)
    configuration,_ = profile.fixed_configuration(a,b,mapping,locked,cutoff)
    locked,_ = profile.fixed_master_displacement(a,b,mapping,locked,configuration,cutoff)
    for number in range(10,15):
        locked = extend_lock(locked,preservation_rows(number),cutoff)
    return locked


def native_chain(archive, work, link, chart, gauge, reference):
    """Load the constraints and the stage-seven multiplier model from the native archive."""
    stem = archive_stem(64,chart)
    frame,first = load(archive/f'{stem}-{gauge}-through-twelve.pkl')
    _,(fourteen,fifteen) = get_chain(archive,work,64,chart,gauge,reference)
    end = first[-1].inherited.rows+first[-1].new.rows
    thirteen = SimpleNamespace(new=fourteen.inherited[end:,:])
    return replace(frame,link=link),(*first,thirteen,fourteen,fifteen)


def assemble_sample_geometry(link, reference):
    """Recover the tensor and master samplers in the exact checkpoint coordinates."""
    samples,fields,cuts = zip(*(local_face(reference,inner,geometry_only=True) for inner in (True,False)))
    _,lift,*tail = link.comparison_geometry
    if lift.rows != sum(sample.cols+1 for sample in samples):
        raise ArithmeticError('The sampled charts have a different rank from the fixed link')
    master = mp.zeros(sum(field.rows for field in fields),link.identity.rows)
    at = start = 0
    for field in fields:
        master[at:at+field.rows,:lift.cols] = mul(field,lift[start:start+field.cols,:])
        at += field.rows
        start += field.cols+1
    return replace(link,master_field=master,comparison_geometry=(samples,lift,*tail)),cuts


def archived_correction_lock(archive):
    path = archive/'refinement15-64-paired4-stage14.pkl'
    if not path.exists():
        path = archive/'stage15-origin-input-64-average.pkl'
    archived_map,_,archived,*_ = load(path)
    return archived_map,archived


def certify_original_lock(archive, work, base, reference, primary, cutoff):
    """Check the rebuilt homogeneous lock against the archived original-norm lock."""
    archived_map,archived = archived_correction_lock(archive)
    paired = get_link(archive,64,'paired4')
    mapping,normals,_ = embed_junction(base,paired,primary)
    map_error = mp.norm(mapping-archived_map)
    if map_error > cutoff:
        raise ArithmeticError('The unchanged paired chart did not reproduce the original coordinate transfer')
    charts = [native_chain(archive,work,link,chart,'average',reference)
              for link,chart in ((base,'baseline'),(paired,'paired4'))]
    rebuilt = correction_lock(*charts,mapping,normals,primary,cutoff)
    forward = mp.norm(project_off(archived,rebuilt.T))
    backward = mp.norm(project_off(rebuilt,archived.T))
    if rebuilt.rows != archived.rows or max(forward,backward) > mp.mpf('1e-10'):
        raise ArithmeticError(f'The unchanged original correction lock did not replay: '
                              f'{rebuilt.rows}/{archived.rows}, {as_report(forward)}/{as_report(backward)}')
    return dict(rank=archived.rows,mapping_error=as_report(map_error),
                projector_error=list(map(as_report,(forward,backward))))


def response_system(baseline, candidate, frozen, mapping, locked, cutoff):
    """Fit the same two affine rows in the unweighted baseline ADM coordinates."""
    rows = adm.stack(mul(baseline[1][-1].new,baseline[0].pull),
                     mul(mul(candidate[1][-1].new,candidate[0].pull),mapping))
    if rows.rows != 2:
        raise ArithmeticError('The locally enriched chart does not have one stage-fifteen row per link')
    rhs = adm.stack(baseline[1][-1].new_offsets,candidate[1][-1].new_offsets)
    all_rows,first,matched = fit_native_preservation_rows(locked,frozen,rows,rhs,cutoff)
    tangent = all_rows[:all_rows.rows-1,:]
    _,_,projected = even_momentum_drive(rows,rhs,first,tangent)
    defect = mp.norm(mul(rows,matched)-rhs)
    lock_defect = mp.norm(mul(tangent,matched-first))
    if max(defect,lock_defect) > cutoff:
        raise ArithmeticError('The original-norm correction fails the two stage-fifteen rows')
    return tangent,(matched-first)[:,3:4],dict(projected_row_norm=as_report(projected),
                                              row_defect=as_report(defect),lock_defect=as_report(lock_defect))


def replay_rotation(arrays, gauge, tangent, actual):
    """Compare with the unchanged finest chart on the previously validated physical overlap."""
    coarse,fine,cosines,_ = overlap_spectrum(arrays['cross'],tangent,adm.matrix(arrays[f'{gauge}_fine_lock']))
    row = arrays[f'{gauge}_fine_row']
    pull = arrays['cross'].T @ row
    weights = ((coarse.T @ pull)[:,0]*float(arrays[f'{gauge}_fine_scale']))
    pairs = tuple(arrays[f'{gauge}_{name}'] for name in ('old','new'))
    rotation = (arrays['band_32_1'] @ pairs[1]-arrays['band_32_0'] @ pairs[0])*arrays[f'{gauge}_weights']
    signed = abs(rotation.T @ rotation.sum(axis=1))
    indices = np.argsort(signed)[-2:][::-1]
    tracked = track_principal_pairs(pairs,(coarse,fine),indices,(None,None))
    results = {}
    for order in (24,32):
        bands = (arrays[f'band_{order}_0'],arrays[f'band_{order}_1'])
        original = original_norm_rotation(
            pairs,arrays[f'{gauge}_singular'],arrays[f'{gauge}_weights'],bands,
            tuple(arrays[f'{gauge}_actual_{side}'] for side in ('coarse','fine')),
            track_principal_pairs(pairs,pairs,indices,(None,None)))
        modified = original_norm_rotation(
            (coarse,fine),cosines,weights,bands,(adm.as_double(actual),arrays[f'{gauge}_actual_fine']),tracked)
        for previous,current in zip(original['dominant_pairs'],modified['dominant_pairs']):
            current['angle_change_deg'] = current['angle_deg']-previous['angle_deg']
            current['band_rotation_change'] = current['band_rotation']-previous['band_rotation']
        results[order] = dict(original=original,modified=modified,
                              gap_change=modified['angular_trace_gap']-original['angular_trace_gap'])
    return results


def evaluate(args):
    reference = json.loads(REFERENCE.read_text())
    state,_ = frozen_input(args.work)
    mesh,link,mapped,_,name,initial = load(args.link_checkpoint)
    preservation = json.loads(args.preservation.read_text())
    case = preservation['cases'][name]
    tolerance = mp.mpf(initial['frozen_fit_tolerance'])
    frozen_keys = ('initial_charges','half_width','frozen_phase_error','frozen_fit_tolerance','working_digits')
    if (mesh != 64 or any(initial[key] != preservation[key] for key in frozen_keys)
            or initial['cases'][name]['embedding'] != case['embedding']
            or not stage_fourteen_passes(case,tolerance)):
        raise ValueError('Both refined gauges must pass stage fourteen on the same frozen phase')
    primary = mp.mpf(reference['cutoffs']['primary'])
    cutoff = mp.mpf('1e-18')
    if args.reuse_calibration:
        saved = json.loads(args.output.read_text())
        calibration = saved['original_lock']
        expected_rank = archived_correction_lock(args.archive)[1].rows
        if (saved['half_width'] != initial['half_width'] or calibration['rank'] != expected_rank
                or mp.mpf(calibration['mapping_error']) > cutoff
                or max(map(mp.mpf,calibration['projector_error'])) > mp.mpf('1e-10')):
            raise ValueError('The output does not contain a valid calibration for this archive')
    else:
        base = get_link(args.archive,64,'baseline')
        print('Checking the correction lock on the unchanged 64-panel case',flush=True)
        calibration = certify_original_lock(args.archive,args.work,base,reference,primary,cutoff)
        del base
    report = dict(half_width=initial['half_width'],original_lock=calibration,gauges={})
    write_report(args.output,report)
    if args.geometry.exists():
        sampled,cuts = load(args.geometry)
        if sampled.comparison_geometry[1] != link.comparison_geometry[1]:
            raise ArithmeticError('The saved samplers use a different lapse tangent')
        link = sampled
    else:
        print('Sampling the two locally enriched ADM faces',flush=True)
        link,cuts = assemble_sample_geometry(link,reference)
        save(args.geometry,(link,cuts))

    base = get_link(args.archive,64,'baseline')
    baseline_map,*_ = load(args.work/'problem-64-baseline.pkl')
    frozen = mul(baseline_map,state)
    del baseline_map
    order,boundary = reference['order'],reference['boundary_panels']
    old,new = (item.comparison_geometry[0] for item in (base,link))
    transfer = [face_embedding(a,b,radial_cuts(64,boundary,inner),target,order)
                for a,b,inner,target in zip(old,new,(True,False),cuts)]
    mapping,normals,geometry = embed_junction(base,link,primary,face_transfer=tuple(zip(*transfer)))
    defect = max(map(mp.mpf,norms(mul(mapping,frozen)-mapped)))
    if defect > tolerance or max(error for _,error in transfer) > cutoff:
        raise ArithmeticError('The original correction chart does not carry the fixed candidate phase')
    report.update(geometry=geometry,frozen_phase_transfer=as_report(defect))
    write_report(args.output,report)

    with np.load(args.rotation) as arrays:
        locked = None
        for gauge in GAUGES:
            print(f'{gauge}: replaying both stage-fifteen ADM rows',flush=True)
            baseline = native_chain(args.archive,args.work,base,'baseline',gauge,reference)
            candidate = prepare_gauge(link,gauge,reference['cutoffs'],steps=15)
            chart_state = mul(candidate[0].pull,mapped)
            stage = candidate[1][13]
            residual = adm.stack(mul(stage.inherited,chart_state)-stage.offsets,
                                 mul(stage.new,chart_state)-stage.new_offsets)
            if max(map(mp.mpf,norms(residual))) > tolerance:
                raise ArithmeticError('The stage-fifteen replay lost the admitted input')
            if locked is None:
                locked = correction_lock(baseline,candidate,mapping,normals,primary,cutoff)
            tangent,actual,diagnostic = response_system(baseline,candidate,frozen,mapping,locked,cutoff)
            report['gauges'][gauge] = dict(diagnostic,correction_lock_rank=locked.rows,
                                          quadratures=replay_rotation(arrays,gauge,tangent,actual))
            write_report(args.output,report)
            del baseline,candidate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('archive','work','link-checkpoint','preservation','geometry','rotation','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--reuse-calibration',action='store_true',
                        help='Reuse the original lock certificate in the output file for the same archive')
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            evaluate(parser.parse_args())
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
