"""Replay the admitted ADM charts and compare weak master rates on the frozen phase."""

import argparse
import gc
import json
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_common_junction_momentum import multiplier_velocity
from einstein_compact_lapse_refinement import (
    FROZEN_REFERENCE, LOCAL_KNOTS, assemble_control, covariant_embed, embedding_gate,
    frozen_face_samples, hessian_samples, local_face, strip_samples, transport_face_fields, ward_checks, ward_gate, write_report,
)
from einstein_compact_lapse_two_knots import FACTORIAL
from einstein_junction_correction_origin import matrix_report, preservation_surface
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, REFERENCE, as_report, assemble_fixed_link, edges_of_phase,
    gauge_frame, mul, norms, preservation_stages, project_off,
)
from einstein_master_weak_moments import INTERVAL, signed_moments, weak_evolution, weak_readout
from einstein_stage_fifteen_nested import (
    AVAILABLE_PANELS, CHARTS, load, radial_cuts, read_frozen_phase, save, state_pairs,
)


ADMISSION_STAGE = 14
QUADRATURES = (24,32)
NATIVE_ORDER = 28


def settings(mesh):
    reference = dict(json.loads(REFERENCE.read_text()),panels=mesh,order=NATIVE_ORDER)
    archive = json.loads(FACTORIAL.read_text())
    keys = dict(half_width=str(adm.HALF_WIDTH),working_digits=mp.mp.dps,
                initial_charges=reference['charge_reference'])
    if any(archive[k] != v for k,v in keys.items()):
        raise ValueError('The charts require the archived half-width, precision and charges')
    return reference,archive,mp.mpf(archive['frozen_fit_tolerance'])


def prepare_fine(work, inputs, reference, archive, tolerance):
    faces,_ = load(inputs/'origin-inputs.pkl')
    ward = ward_checks(faces[0],faces[0].compact_lapse)
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    gate = ward_gate(ward,archive['cases']['fine_native']['ward'],cutoff)
    if not gate['compatible']:
        raise ArithmeticError(f'The native proper-shift Ward test failed: {gate}')
    link = assemble_control(*faces,reference,cutoff)
    source,state,transfer = load(inputs/'frozen-native.pkl')
    fixed,embedding = covariant_embed(source,link,None,state)
    if link.comparison_geometry[1] != source.comparison_geometry[1]:
        raise ArithmeticError('The original native tangent differs from the recovered tangent')
    if not embedding_gate(embedding,tolerance) or any(mp.mpf(entry) for entry in embedding['charge']):
        raise ArithmeticError('The native state or charges failed to transfer')
    save(work/'native128.pkl',(link,fixed,dict(ward=ward,embedding=embedding,transfer=transfer,mesh=128)))


def extended_phase(source, state, target, reduced, auxiliary):
    """Pad the appended shift pairs and leave the six boundary pairs fixed."""
    target_tail = edges_of_phase(target)[2]
    source_tail = edges_of_phase(source)[2]
    old_shifts = (state.rows-source_tail)//2
    new_shifts = (target.identity.rows-target_tail)//2
    if new_shifts < old_shifts:
        raise ArithmeticError('The enriched chart lost inherited shift slots')
    padding = mp.zeros(new_shifts-old_shifts,state.cols)
    return adm.stack(reduced[:,:state.cols],auxiliary[:6,:],reduced[:,state.cols:],auxiliary[6:12,:],
                     auxiliary[12:12+old_shifts,:],padding,auxiliary[12+old_shifts:,:],padding)


def prepare_coarse(work, inputs, reference, archive, tolerance):
    samplers,lift,size,_ = load(inputs/'base-geometry.pkl')
    q = lift.cols
    source = SimpleNamespace(comparison_geometry=(samplers,lift),charge_start=2*q+6,
                             master_momentum_rows=SimpleNamespace(cols=q),identity=SimpleNamespace(rows=size))
    state = read_frozen_phase(FROZEN_REFERENCE,AVAILABLE_PANELS,CHARTS)
    fields,edges,auxiliary = frozen_face_samples(source,state)
    faces = tuple(local_face(reference,inner) for inner in (True,False))
    ward = ward_checks(faces[0],faces[0].compact_lapse)
    baseline = archive['cases']['coarse_local_hessian_tensors']
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    gate = ward_gate(ward,baseline['ward'],cutoff)
    if not gate['compatible']:
        raise ArithmeticError(f'The enriched proper-shift Ward test failed: {gate}')
    if (faces[0].compact_lapse.rows != baseline['compact_test_rows']
            or faces[0].tensor_samples.cols != baseline['tensor_dimension']):
        raise ArithmeticError('The enriched inner face has a different dimension from the archived chart')
    collar = reference['boundary_panels']
    original = tuple(radial_cuts(16,collar,inner) for inner in (True,False))
    cuts = (sorted(set(radial_cuts(64,collar,True))|set(LOCAL_KNOTS)),radial_cuts(64,collar,False))
    raw,sample_defects = transport_face_fields(fields,edges,faces,original,cuts,NATIVE_ORDER)
    if max(map(mp.mpf,sample_defects)) > tolerance:
        raise ArithmeticError(f'The physical tensor samples did not transfer: {sample_defects}')
    save(work/'samples64.pkl',(tuple(face.tensor_samples for face in faces),cuts))
    link = assemble_control(*tuple(map(strip_samples,faces)),reference,cutoff)
    chart = link.comparison_geometry[1]
    reduced = mul(chart.T,raw)
    projection = norms(raw-mul(chart,reduced))
    fixed = extended_phase(source,state,link,reduced,auxiliary)
    old_tail,new_tail = edges_of_phase(source)[2],edges_of_phase(link)[2]
    embedding = dict(metric=projection[:state.cols],momentum=projection[state.cols:],
                     pairing=as_report(mp.norm(state_pairs(link,fixed)-state_pairs(source,state))),
                     charge=norms(fixed[new_tail-6:new_tail,:]-state[old_tail-6:old_tail,:]))
    if not embedding_gate(embedding,tolerance) or any(mp.mpf(entry) for entry in embedding['charge']):
        raise ArithmeticError(f'The state or boundary charges failed to transfer: {embedding}')
    save(work/'enriched64.pkl',(link,fixed,dict(ward=ward,embedding=embedding,mesh=64,
         physical_trial_errors=sample_defects,transfer='direct from portable 16-panel state')))


def chart_path(work, mesh):
    return work/('enriched64.pkl' if mesh == 64 else 'native128.pkl')


def prepare(args):
    reference,archive,tolerance = settings(args.mesh)
    build = prepare_coarse if args.mesh == 64 else prepare_fine
    build(args.work,args.inputs,reference,archive,tolerance)


def probes(args):
    reference,_,_ = settings(args.mesh)
    if args.mesh == 64:
        samplers,cuts = load(args.work/'samples64.pkl')
        inner,radial_cuts_inner = samplers[0],cuts[0]
        outer_size = samplers[1].cols
    else:
        geometry,outer = assemble_fixed_link(reference,None,mp.mp.dps,subdivisions=4,shared_subdivisions=4,
                                             matched_tests=True,geometry_only=True)
        inner,_,radial_cuts_inner = geometry
        outer_size = outer[0].cols
        del geometry,outer
        faces,_ = load(args.inputs/'origin-inputs.pkl')
        hessians = hessian_samples(128,radial_cuts_inner,NATIVE_ORDER)
        original = faces[0].compact_lapse[:hessians.cols,:]
        agreement = mp.norm(mul(hessians.T,inner)-original)
        if agreement > mp.mpf('1e-38'):
            raise ArithmeticError(f'The native sampler changed the compact lapse pullback: {agreement}')
        print('The native sampler reproduced the compact lapse pullback',as_report(agreement),flush=True)
        del faces,hessians,original
    link,_,_ = load(chart_path(args.work,args.mesh))
    tangent = link.comparison_geometry[1]
    del link
    if inner.cols+outer_size+2 != tangent.rows:
        raise ArithmeticError('The interior sampler has a different tensor chart size')
    local_lift = tangent[:inner.cols,:]
    output = {}
    for order in QUADRATURES:
        output[order] = [mul(row,local_lift) for row in weak_readout(inner,radial_cuts_inner,NATIVE_ORDER,order)]
    save(args.work/f'probes-{args.mesh}.pkl',output)


def velocity_checkpoint(frame, stage, state):
    projected = preservation_surface(stage,state)
    velocity,free = multiplier_velocity(frame,stage,projected)
    return dict(state=mul(frame.push,projected),velocity=mul(frame.push,velocity),
                free=mul(frame.push,free),state_projection=norms(projected-state),
                tangent_defect=norms(mul(stage.inherited,velocity)),
                endpoint_rates=matrix_report(mul(frame.endpoint_rows,velocity)),
                free_tangent_defect=as_report(mp.norm(mul(stage.inherited,free))))


def locked_correction_bound(frame, stage, defect, cutoff):
    """Bound the affine update with the previous rows, endpoints and seam data held fixed."""
    keep = adm.stack(frame.endpoint_rows,mul(frame.link.seam_observables,frame.push))
    extra = adm.row_span(project_off(stage.inherited,keep.T).T,cutoff)[0]
    allowed = project_off(extra,stage.new.T)
    response = mp.norm(allowed)
    minimum = [as_report(mp.norm(defect[:,i])/response) for i in range(defect.cols)] if response else None
    return dict(extra_lock_rank=extra.rows,projected_response_norm=as_report(response),correction_lower_bound=minimum)


def replay(args):
    reference,_,tolerance = settings(args.mesh)
    link,state,metadata = load(chart_path(args.work,args.mesh))
    primary,multiplier,row = (mp.mpf(reference['cutoffs'][k]) for k in ('primary','multiplier','row'))
    q,p,_ = edges_of_phase(link)
    for gauge in args.gauges:
        path = args.work/f'replay-{args.mesh}-{gauge}.pkl'
        if path.exists():
            previous = load(path)
            if previous['closure'] or previous['stage_limit'] >= args.stages:
                continue
        print(f'{args.mesh} {gauge}: replaying the fixed-state constraints',flush=True)
        frame = gauge_frame(link,gauge,primary)
        coords = mul(frame.pull,state)
        endpoint = norms(mul(frame.endpoint_rows,coords)-frame.endpoint_values)
        initial = mul(frame.rows,coords)-frame.offsets
        power = [mp.fdot(initial[:,i],initial[:,i]) for i in range(coords.cols)]
        stages = {}
        first_failed = 'endpoint_or_primary' if max(map(mp.mpf,endpoint+norms(initial))) > tolerance else None
        closure,obstruction,admitted = None,None,False
        progress = args.work/f'progress-{args.mesh}-{gauge}.json'
        print(f'{args.mesh} {gauge}: assembled {frame.rows.rows} primary rows',flush=True)
        for n,stage in enumerate(preservation_stages(frame,multiplier,row,steps=args.stages),1):
            actual = mul(stage.new,coords)-stage.new_offsets
            power = [value+mp.fdot(actual[:,i],actual[:,i]) for i,value in enumerate(power)]
            largest = mp.sqrt(max(power))
            stages[n] = dict(rank=stage.new.rows,multiplier_rank=stage.resolved.rows,
                              residual=norms(actual),cumulative=list(map(as_report,map(mp.sqrt,power))),
                              row_bounds=list(map(as_report,stage.row_bounds)),
                              multiplier_bounds=list(map(as_report,stage.multiplier_bounds)))
            if first_failed is None and largest > tolerance:
                first_failed = n
                obstruction = locked_correction_bound(frame,stage,actual,primary)
            if n == ADMISSION_STAGE:
                admitted = first_failed is None
                if admitted:
                    velocity = velocity_checkpoint(frame,stage,coords)
                    save(args.work/f'velocity-{args.mesh}-{gauge}.pkl',velocity)
                    del velocity
            write_report(progress,dict(stages=stages,first_failure=first_failed,
                                       passes_stage_14=admitted,first_correction_bound=obstruction))
            if n % 4 == 0 or n >= ADMISSION_STAGE:
                print(f'{args.mesh} {gauge}: stage {n}, {stage.new.rows} new rows, '
                      f'cumulative {as_report(largest)}',flush=True)
            if stage.new.rows == 0:
                diagnostic = velocity_checkpoint(frame,stage,coords)
                tangent_defect = diagnostic['tangent_defect']
                closure = dict(stage=n,tangent_defect=tangent_defect,state_admitted=first_failed is None,
                               affine_velocity_compatible=max(map(mp.mpf,tangent_defect)) <= tolerance)
                break
        record = dict(mesh=args.mesh,gauge=gauge,phase_columns=PHASE_COLUMNS,metadata=metadata,
                      tolerance=as_report(tolerance),endpoint=endpoint,primary=norms(initial),
                      stages=stages,first_failure=first_failed,first_correction_bound=obstruction,
                      passes_stage_14=admitted,closure=closure,
                      pairing=matrix_report(state_pairs(link,state)),
                      seam_data=matrix_report(mul(link.seam_observables,state)),q=q,p=p,stage_limit=args.stages)
        save(path,record)
        del frame,stage


def metric_rate_sources(link, state, velocity):
    """Separate the original ADM metric drift by canonical slot and kinetic range."""
    q,p,tail = edges_of_phase(link)
    shifts = slice(tail,tail+(state.rows-tail)//2)
    momentum = slice(p,p+q)
    block = link.hamiltonian_drift[:q,:]
    null = link.null_velocity[:q,:]
    total = mul(block,state)
    seam = mul(null,mul(null.T,total))
    kinetic = project_off(null.T,mul(block[:,momentum],state[momentum,:]))
    shifted = project_off(null.T,mul(block[:,shifts],state[shifts,:]))
    determined = velocity[:q,:]-total
    remainder = total-seam-kinetic-shifted
    return dict(kinetic_momentum=kinetic,shift=shifted,seam_null=seam,
                determined_multiplier=determined,remainder=remainder)


def metric_rate_budget(operators, state, velocity, q, p, sources):
    """Resolve the weak displacement-rate error into terms of its native drift."""
    metric,momentum,_ = operators
    expectation = (mp.mpf(8)/3)*mul(momentum,state[p:p+q,:])
    observed = mul(metric,velocity[:q,:])
    contributions = {name:mul(metric,value) for name,value in sources.items()}
    contributions['kinetic_momentum'] -= expectation
    defect = observed-expectation
    total = sum(contributions.values(),mp.zeros(defect.rows,defect.cols))
    result = {}
    for name,value in contributions.items():
        projections = []
        for i in range(value.cols):
            residual = defect[:,i]
            length = mp.fdot(residual,residual)
            projections.append(as_report(mp.fdot(value[:,i],residual)/length) if length else None)
        result[name] = dict(norm=norms(value),signed_fraction=projections)
    return dict(terms=result,reconstruction_error=norms(total-defect))


def moment_differences(a, b):
    quantities = ('field_moments','measured_moments','expected_moments')
    return {slot:{key:norms(mp.matrix(a[slot][key])-mp.matrix(b[slot][key])) for key in quantities}
            for slot in ('psi','momentum')}


def compare(args):
    reference,archive,tolerance = settings(args.mesh)
    cutoff = mp.mpf(reference['cutoffs']['multiplier'])
    report = dict(half_width=archive['half_width'],working_digits=mp.mp.dps,initial_charges=archive['initial_charges'],
                  tolerance=as_report(tolerance),cutoffs=reference['cutoffs'],phase_columns=PHASE_COLUMNS,
                  admission_stage=ADMISSION_STAGE,action_quadrature=NATIVE_ORDER,probe_quadratures=QUADRATURES,
                  probe_interval=list(map(str,INTERVAL)),meshes={})
    endpoint_matrices = {}
    for mesh in (64,128):
        operators = load(args.work/f'probes-{mesh}.pkl')
        link,state,_ = load(chart_path(args.work,mesh))
        _,_,tail = edges_of_phase(link)
        endpoint_matrices[mesh] = adm.stack(mul(link.frames,state),state[tail-6:tail,:])
        pairing = signed_moments(state_pairs(link,state))
        seam_data = signed_moments(mul(link.seam_observables,state))
        del state
        null = link.null_velocity[:link.master_momentum_rows.cols,:]
        restricted = link.comparison_geometry[-1]
        null_check = dict(orthogonality=as_report(mp.norm(mul(null.T,null)-mp.eye(null.cols))),
                          kernel_residual=as_report(mp.norm(mul(restricted,null))/mp.norm(restricted)))
        del null
        gauges = {}
        for gauge in GAUGES:
            result = load(args.work/f'replay-{mesh}-{gauge}.pkl')
            result.update(pairing=pairing,seam_data=seam_data)
            if result['passes_stage_14']:
                data = load(args.work/f'velocity-{mesh}-{gauge}.pkl')
                result['stage_14_determined_velocity'] = {k:data[k] for k in
                                                  ('state_projection','tangent_defect','endpoint_rates','free_tangent_defect')}
                result['weak_master'] = {order:weak_evolution(
                    values,data['state'],data['velocity'],data['free'],result['q'],result['p'],cutoff)
                    for order,values in operators.items()}
                first,second = (result['weak_master'][order] for order in QUADRATURES)
                result['quadrature_differences'] = moment_differences(first,second)
                sources = metric_rate_sources(link,data['state'],data['velocity'])
                result['metric_rate_budget'] = {
                    order:metric_rate_budget(values,data['state'],data['velocity'],result['q'],result['p'],sources)
                    for order,values in operators.items()}
                result['kinetic_null_check'] = null_check
                q,p = result['q'],result['p']
                momentum = data['state'][p:p+q,:]
                error = mul(restricted,sources['kinetic_momentum'])-momentum
                result['kinetic_solve'] = dict(residual=norms(error),momentum=norms(momentum))
            gauges[gauge] = result
        report['meshes'][mesh] = gauges
        del link,restricted
        a,b = (gauges[gauge] for gauge in GAUGES)
        if 'weak_master' in a and 'weak_master' in b:
            report.setdefault('gauge_differences',{})[mesh] = {
                k:moment_differences(a['weak_master'][k],b['weak_master'][k]) for k in QUADRATURES}
    cross = {}
    for gauge in GAUGES:
        a,b = (report['meshes'][mesh][gauge] for mesh in (64,128))
        cross[gauge] = {name:norms(mp.matrix(a[name])-mp.matrix(b[name]))
                        for name in ('pairing','seam_data')}
        if 'weak_master' in a and 'weak_master' in b:
            cross[gauge]['weak_master'] = {
                k:moment_differences(a['weak_master'][k],b['weak_master'][k]) for k in QUADRATURES}
    report['mesh_differences'] = cross
    report['native_endpoint_difference'] = norms(endpoint_matrices[64]-endpoint_matrices[128])
    differences = report['native_endpoint_difference'] + [
        value for record in cross.values() for key in ('pairing','seam_data') for value in record[key]]
    report['same_physical_data_within_tolerance'] = max(map(mp.mpf,differences)) <= tolerance
    write_report(args.work/'admitted-master.json',report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase',choices=('prepare','probes','replay','compare'))
    parser.add_argument('--mesh',type=int,choices=(64,128),default=128)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--inputs',type=Path)
    parser.add_argument('--gauges',nargs='+',choices=GAUGES,default=GAUGES)
    parser.add_argument('--stages',type=int,default=20)
    args = parser.parse_args()
    if (args.phase == 'prepare' or (args.phase == 'probes' and args.mesh == 128)) and args.inputs is None:
        parser.error('Prepare and the native 128-panel probes require the recovered inputs')
    if args.stages < ADMISSION_STAGE:
        parser.error('Replay requires at least fourteen stages')
    args.work.mkdir(exist_ok=True,parents=True)
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            {'prepare':prepare,'probes':probes,'replay':replay,'compare':compare}[args.phase](args)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
