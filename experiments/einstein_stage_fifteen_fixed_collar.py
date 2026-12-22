"""Test a fixed stage-fourteen ADM state under independent collar refinement."""

import argparse
import json
from pathlib import Path

import mpmath as mp

import einstein_compact_link_precision as adm
import einstein_common_junction_profile as profile
from einstein_coupled_junction import embed_junction, prepare_gauge, project_junction_multiplier_tests
from einstein_junction_multiplier_modes import (
    GAUGES, REFERENCE, as_report, edges_of_phase, gauge_frame, horizontal, mul, norms, replay,
)
from einstein_junction_radial_norm import gauss_nodes
from einstein_stage_fifteen_action_replay import load_local_checkpoint as load, save_local_checkpoint as save
from einstein_stage_fifteen_fixed_state import (
    common_samples, normalized_constraint_residual, physical_difference, primary_constraint_groups, radial_cuts,
    recover_native, state_constraints,
)


def collar_shift_embedding(boundary_panels, coarse, fine):
    """Embed proper shift smearings and their conjugate momenta in nested collar tests."""
    old = adm.junction_smearings(boundary_panels,coarse)
    new = adm.junction_smearings(boundary_panels,fine)
    nodes,weights = gauss_nodes(16,mp.mp.prec)
    rule = adm.radial_rule(adm.junction_cell_edges(boundary_panels,fine,True),nodes,weights)
    rule += adm.radial_rule(adm.junction_cell_edges(boundary_panels,fine,False),nodes,weights)

    def sampled(tests):
        values = []
        for r,w in rule:
            _,(u,_,v,_) = tests(r*r)
            values.extend([[mp.sqrt(w)*x for x in column] for column in (u,v)])
        return mp.matrix(values)

    a,b = sampled(old),sampled(new)
    mapping = mul(adm.inverse(mul(b.T,b)),mul(b.T,a))
    error = mp.norm(mul(b,mapping)-a)/mp.norm(a)
    if error > mp.mpf('1e-35'):
        raise ArithmeticError('The new proper shift tests cannot represent the inherited shift')
    return mapping,error


def collar_transport(old,new,reference,coarse,fine,native):
    """Project only the frozen packet onto the new tensor and lapse trial spaces."""
    q,p,old_tail = edges_of_phase(old)
    new_tail = edges_of_phase(new)[-1]
    old_count = (old.identity.rows-old_tail)//2
    new_count = (new.identity.rows-new_tail)//2
    local,error = collar_shift_embedding(reference['boundary_panels'],coarse,fine)
    common = old_count-local.cols
    if common != new_count-local.rows:
        raise ValueError('The noncollar shift coordinates differ')
    shift = adm.diagonal(mp.eye(common),local)
    dual = adm.diagonal(mp.eye(common),mul(local,adm.inverse(mul(local.T,local))))
    old_samples,tangent,*_ = old.comparison_geometry
    new_samples,new_tangent,*_ = new.comparison_geometry
    fields = mul(tangent,horizontal(native[:q,:],native[p:p+q,:]))
    start,coefficients,defects = 0,[],[]
    for a,b in zip(old_samples,new_samples):
        if a.rows!=b.rows:
            raise ValueError('The collar tensor spaces must use the same radial rule')
        stop = start+a.cols
        sampled = mul(a,fields[start:stop,:])
        fitted = mul(b.T,sampled)
        coefficients.append(adm.stack(fitted,fields[stop:stop+1,:]))
        defects.append(norms(sampled-mul(b,fitted)))
        start = stop+1
    physical = adm.stack(*coefficients)
    reduced = mul(new_tangent.T,physical)
    lapse_loss = norms(physical-mul(new_tangent,reduced))
    columns = native.cols
    candidate = adm.stack(reduced[:,:columns],native[q:p,:],reduced[:,columns:],native[p+q:old_tail,:],
                          mul(shift,native[old_tail:old_tail+old_count,:]),
                          mul(dual,native[old_tail+old_count:,:]))
    return candidate,dict(tensor_image_loss=defects,lapse_tangent_loss=lapse_loss,shift_embedding_error=as_report(error),
                          shift_pairing_error=as_report(mp.norm(mul(dual.T,shift)-mp.eye(old_count))))


def assemble(directory, reference, subdivisions, shared):
    from einstein_junction_multiplier_modes import assemble_fixed_link
    path = directory/f'collar16-{subdivisions}-link.pkl'
    if not path.exists():
        model = assemble_fixed_link(reference,None,mp.mp.dps,subdivisions=subdivisions,shared_subdivisions=shared,
                                    matched_tests=bool(subdivisions))
        save(path,model)
    return load(path)[0]


def prepare(directory, reference, shared):
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    weak = mp.mpf('1e-18')
    base, fine = (assemble(directory,reference,n,shared) for n in (0,4))
    charts_path = directory/'collar16-reference-average.pkl'
    if charts_path.exists():
        charts = load(charts_path)
    else:
        charts = tuple(prepare_gauge(link,'average',reference['cutoffs'],steps=15) for link in (base,fine))
        save(charts_path,charts)
    embedding = embed_junction(base,fine,cutoff)
    prefix = profile.locked_prefix(*charts,embedding[:2],cutoff,weak)
    report,prepared = profile.audit_profile(*charts,prefix,weak,weak,stage_fourteen=True,return_paired_state=True)
    (directory/'collar16-preparation.json').write_text(json.dumps(report,indent=2)+'\n')
    if prepared is None:
        raise ArithmeticError('Could not certify a common stage-fourteen reference at the coarse collar')
    mapping,native,locked,rates = prepared
    save(directory/'collar16-prepared.pkl',(mul(mapping,native),rates[1]))
    del base,fine


def import_anchor(source,directory,reference,shared):
    """Keep the archived coarse packet while putting it on the shared integration rule."""
    old,_ = load(source/'paired4-16.pkl')
    new = assemble(directory,reference,4,shared)
    embedding,anchor,*_ = load(source/'stage15-origin-input-16-average.pkl')
    native = mul(embedding,anchor)
    q,p,tail = edges_of_phase(old)
    samplers,tangent,*_ = old.comparison_geometry
    fields = mul(tangent,horizontal(native[:q,:],native[p:p+q,:]))
    edge = (fields[samplers[0].cols:samplers[0].cols+1,:],fields[fields.rows-1:fields.rows,:])
    auxiliary = adm.stack(native[q:p,:],native[p+q:tail,:],native[tail:,:])
    unions = [radial_cuts(16,reference['boundary_panels'],inner,shared) for inner in (True,False)]
    expected = common_samples(old,native,dict(reference,shared_subdivisions=4),unions,24)
    candidate,projection = recover_native(new,expected,reference,unions,24,edge,auxiliary)
    actual = common_samples(new,candidate,reference,unions,24)
    error = physical_difference(expected,actual,native.cols)
    diagnostics = dict(chart='paired4-16',physical_difference=error,projection=projection)
    diagnostics['reference_audits'] = {}
    for gauge in GAUGES:
        path = source/f'stage15-profile-16-{gauge}.json'
        if path.exists():
            diagnostics['reference_audits'][gauge] = json.loads(path.read_text(encoding='utf-8'))['transfer']['refined']
    (directory/'collar16-archived-transfer.json').write_text(json.dumps(diagnostics,indent=2)+'\n')
    save(directory/'collar16-archived-state.pkl',(candidate,None))


def audit(directory, reference, fine_subdivisions, shared, *, archived=False, depth=14):
    old,new = (assemble(directory,reference,n,shared) for n in (4,fine_subdivisions))
    frozen,_ = load(directory/('collar16-archived-state.pkl' if archived else 'collar16-prepared.pkl'))
    candidate,details = collar_transport(old,new,reference,4,fine_subdivisions,frozen)
    unions = [radial_cuts(reference['panels'],reference['boundary_panels'],inner,shared) for inner in (True,False)]
    expected = common_samples(old,frozen,reference,unions,24)
    actual = common_samples(new,candidate,reference,unions,24)
    difference = physical_difference(expected,actual,frozen.cols)
    tolerance = 100*mp.eps**mp.mpf('.55')*max(1,*(mp.norm(face) for face in expected))
    representable = max(mp.mpf(v) for values in difference.values() for v in values) <= tolerance
    result = dict(subdivisions=fine_subdivisions,coarse=4,half_width=reference['collar_half_width'],
                  initial_charges=reference['charge_reference'],panels=reference['panels'],geometry=details,
                  numerical_cutoffs=reference['cutoffs'],digits=mp.mp.dps,
                  source='archived_packet' if archived else 'prepared_on_shared_rule',requested_depth=depth,
                  physical_difference=difference,representation_tolerance=as_report(tolerance),
                  fixed_representation=representable,
                  original_ward=old.junction_test_audits,
                  refined_ward=new.junction_test_audits,gauges={})
    charges = mp.matrix(reference['charge_reference']['levels'])
    tail = edges_of_phase(new)[-1]
    result['charge_error'] = norms(candidate[tail-6:tail,:]-horizontal(charges,charges))
    if not representable:
        result['blocked'] = 'The refined lapse tangent cannot retain the fixed tensor profile'
    print(fine_subdivisions,'fixed tensor profile',difference,flush=True)
    for gauge in GAUGES:
        print(fine_subdivisions,gauge,'fixed collar state',flush=True)
        if not depth:
            push,pull = (new.identity,new.identity) if gauge=='average' else (new.identity-new.shear,new.identity+new.shear)
            local = mul(pull,candidate)
            native = mul(push,local)
            rows = new.frames[:3,:]
            if gauge=='average':
                rows = (rows+new.frames[3:,:])/2
            result['gauges'][gauge] = dict(
                native_primary=norms(mul(new.primary,native)),
                dressed_ADM=norms(mul(new.dressed_primary,native)),
                frame_condition=norms(mul(rows,native)))
            continue
        cutoff,multiplier,row = (mp.mpf(reference['cutoffs'][k]) for k in ('primary','multiplier','row'))
        chart = gauge_frame(new,gauge,cutoff)
        local = mul(chart.pull,candidate)
        report = dict(normalized_primary_violation=norms(mul(chart.rows,local)-chart.offsets),
                      primary_by_group=primary_constraint_groups(chart,local))
        if representable:
            if not archived:
                old_chart,old_history = prepare_gauge(old,gauge,reference['cutoffs'],steps=14)
                report['reference'] = state_constraints(old_chart,old_history,frozen)
            history = []
            defects = []
            for _ in range(depth):
                latest, = replay(chart,multiplier,row,steps=1,previous=history[-1] if history else None)
                history.append(latest)
                defect = norms(mul(latest.new,local)-latest.new_offsets)
                defects.append(defect)
                print(fine_subdivisions,gauge,'preservation',len(history),defect,flush=True)
                if max(map(mp.mpf,defect))>tolerance:
                    break
            report['verified_stages'] = defects
            if max(map(mp.mpf,defects[-1]))>tolerance:
                report['first_failing_stage'] = len(history)
            if len(history)==14:
                report['transported'] = state_constraints(chart,history,candidate)
        result['gauges'][gauge] = report
    suffix = ('-archived' if archived else '')+(f'-depth{depth}' if depth!=14 else '')
    (directory/f'collar16-fixed-{fine_subdivisions}{suffix}.json').write_text(json.dumps(result,indent=2)+'\n')


def frozen_tensor_audit(directory, output, reference, panels):
    """Vary the proper collar tests before changing the tensor representation."""
    reference = dict(reference,panels=panels,order=28)
    mapping,frozen,_,_ = load(directory/f'refinement15-{panels}-paired4-stage14.pkl')
    native = mul(mapping,frozen)
    link,_ = load(directory/f'refinement15-{panels}-paired4-link.pkl')
    faces = load(directory/f'refinement15-{panels}-paired4-faces.pkl')
    q,_,tail = edges_of_phase(link)
    shift_count = (native.rows-tail)//2
    shift_state = native[tail:tail+shift_count,:]
    tangent = link.comparison_geometry[1]
    metric = mul(tangent,native[:q,:])
    result = dict(panels=panels,half_width=reference['collar_half_width'],
                  initial_charges=reference['charge_reference'],tests={})
    velocities = {}
    for gauge in GAUGES:
        frame,_ = load(directory/f'refinement15-{panels}-paired4-{gauge}-through15.pkl')
        velocities[gauge] = mul(tangent,mul(frame.push[:q,:],mul(frame.drift,mul(frame.pull,native))))
        del frame
    del link
    for subdivisions in (4,8,16):
        print(panels,subdivisions,'fixed-tensor collar tests',flush=True)
        updated,projection = project_junction_multiplier_tests(faces,reference,subdivisions)
        tests = adm.junction_smearings(reference['boundary_panels'],subdivisions)
        data = dict(projection=projection,gauges={})
        for gauge,velocity in velocities.items():
            start = 0
            regions = {}
            for side,face,fine in zip(('inner','outer'),faces,updated):
                end = start+face.mass.rows
                new_lapse = fine.lapse[fine.lapse.rows-tests.lapse_count:,:]
                new_shift = fine.shift[:,fine.shift.cols-tests.shift_count:]
                # The proper shift tests have no seam charge.
                dual = mul(new_shift.T,face.mass)
                rate = velocity[start:end,:]-mul(face.shift,shift_state)
                regions[side] = dict(lapse=normalized_constraint_residual(new_lapse,metric[start:end,:]),
                                     shift=normalized_constraint_residual(dual,rate))
                start = end+1
            data['gauges'][gauge] = regions
        result['tests'][str(subdivisions)] = data
        (output/f'collar-tests-at-fixed-{panels}-state.json').write_text(json.dumps(result,indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path,help='Directory of trusted local ADM checkpoints')
    parser.add_argument('subdivisions',type=int,choices=(4,8,16))
    parser.add_argument('--frozen-checkpoints',type=Path,help='Trusted native 96-panel checkpoints')
    parser.add_argument('--import-anchor',type=Path,help='Trusted native checkpoints of the original 16-panel state')
    parser.add_argument('--archived-state',action='store_true',help='Use the imported and fixed 16-panel state')
    parser.add_argument('--depth',type=int,choices=range(15),default=14,help='Last preservation stage, or zero for primary rows')
    args = parser.parse_args()
    reference = json.loads(REFERENCE.read_text(encoding='utf-8'))
    reference.update(panels=16,order=28,shared_subdivisions=16)
    with mp.workdps(52):
        if args.frozen_checkpoints is not None:
            frozen_tensor_audit(args.frozen_checkpoints,args.directory,reference,96)
        elif args.import_anchor is not None:
            import_anchor(args.import_anchor,args.directory,reference,16)
        elif args.subdivisions==4:
            prepare(args.directory,reference,16)
        else:
            audit(args.directory,reference,args.subdivisions,16,archived=args.archived_state,depth=args.depth)


if __name__ == '__main__':
    main()
