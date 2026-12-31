"""Fit a shared strong momentum phase and replay the original ADM preservation rows."""

import argparse
import gc
import json
from pathlib import Path

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_admitted_master_replay import (
    ADMISSION_STAGE, NATIVE_ORDER, QUADRATURES, chart_path, settings,
)
from einstein_common_junction_momentum import multiplier_velocity
from einstein_compact_lapse_refinement import write_report
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, as_report, edges_of_phase, gauge_frame, horizontal, mul, norms, preservation_stages,
)
from einstein_master_kinetic_audit import combined_constraint_norm, continuum_rates, probe_whitener
from einstein_master_weak_moments import INTERVAL, probe_jets, signed_moments, weak_readout
from einstein_junction_radial_norm import gauss_nodes
from einstein_stage_fifteen_nested import load, save
from einstein_strong_wave_basis import (
    compact_mode_slice, endpoint_flux, face_modes, face_profiles, independent_pointwise_constraints, sample_face_family,
)


MESHES = (64,128)
STOP = 16
FIT_CUTOFF = '1e-10'


def samplers_path(work, mesh):
    return work/f'samples{mesh}.pkl'


def packet_flux(tensors, cuts, order):
    inner,outer = tensors
    a,b = cuts
    return adm.stack(endpoint_flux(inner,a,order,a[-1]),endpoint_flux(outer,b,order,b[0]))


def pack(columns):
    return adm.stack(*(columns[:,i] for i in range(columns.cols)))


def unpack(vector, width, count):
    return horizontal(*(vector[i*width:(i+1)*width,:] for i in range(count)))


def packed_rows(matrix, count):
    return adm.diagonal(*(matrix for _ in range(count)))


def pairing_system(metric, modes, original):
    """Preserve exactly the six antisymmetric pairings, with the metric slots fixed."""
    count = metric.cols
    all_pairs = mul(metric.T,modes)
    target = mul(metric.T,original)
    rows,values = [],[]
    for i in range(count):
        for j in range(i+1,count):
            row = mp.zeros(1,count*modes.cols)
            row[:,j*modes.cols:(j+1)*modes.cols] = all_pairs[i,:]
            row[:,i*modes.cols:(i+1)*modes.cols] = -all_pairs[j,:]
            rows.append(row)
            values.append(target[i,j]-target[j,i])
    return adm.stack(*rows),mp.matrix(values)


def build_face_cache(work, mesh):
    """Assemble readouts while the original ADM time link is being rebuilt."""
    reference,_,_ = settings(mesh)
    samplers,cuts = load(samplers_path(work,mesh))
    raw,targets,tensor_leaks,mode_widths = sample_face_family(
        samplers,cuts,NATIVE_ORDER,reference['boundary_panels'])
    mode_scales = [mp.norm(raw[:,i]) for i in range(raw.cols)]
    if min(mode_scales) == 0:
        raise ArithmeticError('The analytic trial contains an empty native column')
    cutoff = mp.mpf(FIT_CUTOFF)
    tensor_gates = []
    for side,loss in enumerate(tensor_leaks):
        lo,hi = (0,mode_widths[0]) if side == 0 else (mode_widths[0],sum(mode_widths))
        scaled = mul(loss,mp.diag([1/value for value in mode_scales[lo:hi]]))
        if mp.norm(scaled) > mp.mpf('1e-35'):
            rows = adm.row_span(scaled,cutoff)[0]
            tensor_gates.append(horizontal(mp.zeros(rows.rows,lo),mul(rows,mp.diag(mode_scales[lo:hi])),
                                           mp.zeros(rows.rows,raw.cols-hi)))
    inner_flux = endpoint_flux(targets[0],cuts[0],NATIVE_ORDER,cuts[0][-1])
    outer_flux = endpoint_flux(targets[1],cuts[1],NATIVE_ORDER,cuts[1][0])
    flux = horizontal(adm.diagonal(inner_flux,outer_flux),mp.zeros(4,2))
    errors = [norms(error) for error in tensor_leaks]
    del targets,tensor_leaks
    master = {order:weak_readout(samplers[0],cuts[0],NATIVE_ORDER,order) for order in QUADRATURES}
    data = dict(raw=raw,tensor_gates=tensor_gates,mode_widths=mode_widths,
                flux=flux,master=master,tensor_trial_error=errors)
    save(work/f'strong-face-{mesh}.pkl',data)
    print(f'{mesh} panels: cached analytic face modes and master readouts',flush=True)
    return data


def native_problem(work, mesh):
    reference,_,_ = settings(mesh)
    path = work/f'strong-face-{mesh}.pkl'
    face = load(path) if path.exists() else build_face_cache(work,mesh)
    link,frozen,metadata = load(chart_path(work,mesh))
    samplers,cuts = load(samplers_path(work,mesh))
    tangent = link.comparison_geometry[1]
    q,p,tail = edges_of_phase(link)
    width = samplers[0].cols
    raw = face['raw']
    reduced = mul(tangent.T,raw)
    lapse_leak = raw-mul(tangent,reduced)
    compact = reduced[:,compact_mode_slice(reference['boundary_panels'])]
    compact_kinetic_error = mul(link.comparison_geometry[-1],32*compact)-compact
    kinetic_control = max((mp.norm(compact_kinetic_error[:,i])/mp.norm(compact[:,i])
                           for i in range(compact.cols)),default=mp.mpf(0))
    loss_rows = adm.stack(lapse_leak,*face['tensor_gates'])
    candidate = mp.zeros(frozen.rows,reduced.cols)
    candidate[p:p+q,:] = reduced
    base = frozen.copy()
    base[p:p+q,:] = mp.zeros(q,frozen.cols)
    old_momentum = frozen[p:p+q,:]
    lifted = mul(tangent,old_momentum)
    inner_momentum = mul(samplers[0],lifted[:width,:])
    outer_momentum = mul(samplers[1],lifted[width+1:lifted.rows-1,:])
    physical_flux = packet_flux((inner_momentum,outer_momentum),cuts,NATIVE_ORDER)
    basis_flux = face['flux']
    wall = endpoint_flux(samplers[1],cuts[1],NATIVE_ORDER,cuts[1][-1])
    wall_native = mul(wall,tangent[width+1:tangent.rows-1,:])
    master = {order:[mul(row,tangent[:width,:]) for row in rows] for order,rows in face['master'].items()}
    def lock(matrix, values):
        return packed_rows(matrix,frozen.cols),pack(values)
    old_edges = adm.stack(lifted[width:width+1,:],lifted[lifted.rows-1:,:])
    edge_modes = adm.stack(raw[width:width+1,:],raw[raw.rows-1:,:])
    locks = dict(
        seam=lock(mul(link.seam_observables,candidate),mul(link.seam_observables,frozen-base)),
        face_flux=lock(basis_flux,physical_flux),
        wall_flux=lock(mul(wall_native,reduced),mul(wall_native,old_momentum)),
        embedding_momentum=lock(edge_modes,old_edges),
        master=lock(mul(master[32][1],reduced),mul(master[32][1],old_momentum)),
        pairing=pairing_system(frozen[:q,:],reduced,old_momentum))
    data = dict(candidate=candidate,base=base,frozen=frozen,raw=raw,loss_rows=loss_rows,locks=locks,
                master=master,mode_widths=face['mode_widths'],q=q,p=p,tail=tail,metadata=metadata,
                tensor_trial_error=face['tensor_trial_error'],compact_kinetic_control=as_report(kinetic_control))
    save(work/f'strong-problem-{mesh}.pkl',data)
    print(f'{mesh} panels: cached {candidate.cols} analytic momentum modes',flush=True)


def gauge_problem(work, mesh, gauge):
    reference,_,tolerance = settings(mesh)
    link,_,_ = load(chart_path(work,mesh))
    data = load(work/f'strong-problem-{mesh}.pkl')
    primary,multiplier,row_cutoff = (mp.mpf(reference['cutoffs'][k]) for k in ('primary','multiplier','row'))
    print(f'{mesh} {gauge}: assembling the original constrained frame',flush=True)
    frame = gauge_frame(link,gauge,primary)
    base = mul(frame.pull,data['base'])
    candidate = mul(frame.pull,data['candidate'])
    original = mul(frame.pull,data['frozen'])
    coordinates = horizontal(base,candidate,original)
    def target(rows, values):
        return mul(rows,candidate),values-mul(rows,base),mul(rows,original)-values
    endpoint = target(frame.endpoint_rows,frame.endpoint_values)
    initial = target(frame.rows,frame.offsets)
    stages = {}
    for number,stage in enumerate(preservation_stages(frame,multiplier,row_cutoff,steps=STOP),1):
        stages[number] = dict(data=target(stage.new,stage.new_offsets),rank=stage.new.rows,
                              multiplier_rank=stage.resolved.rows)
        if number == ADMISSION_STAGE:
            velocity,free = multiplier_velocity(frame,stage,coordinates)
            native = mul(frame.push,velocity)
            q,p = data['q'],data['p']
            rates = {order:(mul(metric,native[:q,:]),mul(momentum,native[p:p+q,:]))
                     for order,(metric,momentum,_) in data['master'].items()}
            free_native = mul(frame.push,free)
            free_metric = mul(data['master'][32][0],free_native[:q,:])
            tangent = mul(stage.inherited,velocity)
        if number in (4,8,12,14,15,16):
            print(f'{mesh} {gauge}: preserved operator through row {number}',flush=True)
    if len(stages) != STOP:
        raise ArithmeticError('The preserved operator did not reach stage sixteen')
    save(work/f'strong-gauge-{mesh}-{gauge}.pkl',
         dict(endpoint=endpoint,initial=initial,stages=stages,rates=rates,free_metric=norms(free_metric),
              tangent=tangent,tolerance=as_report(tolerance)))


def conditioned_fit(rows, targets, value, allowed, cutoff):
    """Continue only in the null space of earlier rows."""
    if not allowed.cols:
        return value,allowed,0
    response = mul(rows,allowed)
    correction,rank = adm.fit_null_seam(response,targets-mul(rows,value),cutoff)
    normals = adm.row_span(response,cutoff)[0]
    return value+mul(allowed,correction),mul(allowed,adm.complement(normals)),rank


def late_stage_control(gauges, physical_basis, value, allowed, count, cutoff):
    """Test the reach of the remaining strong momentum directions after stage fourteen."""
    grouped = {n:[case['stages'][n]['data'] for trials in gauges.values() for case in trials.values()]
               for n in (15,16)}
    baseline = mul(physical_basis,value)
    matrices = {n:adm.stack(*(packed_rows(item[0],count) for item in items))
                for n,items in grouped.items()}
    rhs = {n:adm.stack(*(pack(item[1]) for item in items)) for n,items in grouped.items()}
    physical_tangent = mul(physical_basis,allowed)
    fifteenth,_,rank = conditioned_fit(mul(matrices[15],physical_basis),rhs[15],value,allowed,cutoff)
    corrected = mul(physical_basis,fifteenth)
    # This extra solve is a feasibility diagnostic. Stage sixteen never enters the fit.
    return dict(stage_15_rank=rank,stage_16_free_momentum_norm=as_report(mp.norm(mul(matrices[16],physical_tangent))),
                momentum_correction=as_report(mp.norm(fifteenth-value)),
                before={n:as_report(mp.norm(mul(a,baseline)-rhs[n])) for n,a in matrices.items()},
                after={n:as_report(mp.norm(mul(a,corrected)-rhs[n])) for n,a in matrices.items()})


def common_fit(problems, gauges, *, physical_only, tangent_fit=False):
    cutoff = mp.mpf(FIT_CUTOFF)
    q,p = problems[64]['q'],problems[64]['p']
    candidate = problems[64]['candidate'][p:p+q,:]
    count = problems[64]['frozen'].cols
    if any(data['mode_widths'] != problems[64]['mode_widths'] or data['frozen'].cols != count
           for data in problems.values()):
        raise ValueError('Both meshes must use the same analytic modes and phase columns')
    width = candidate.cols
    scales = mp.diag([1/mp.norm(problems[64]['raw'][:,i]) for i in range(width)])
    overlap = adm.stack(*(mul(d['loss_rows'],scales) for d in problems.values()))
    excluded = adm.row_span(overlap,cutoff)[0]
    one_column = mul(scales,adm.complement(excluded))
    common = mul(candidate,one_column)
    independent = adm.row_span(common,cutoff)[0].T
    one_column = mul(one_column,independent)
    common = mul(common,independent)
    one_column = mul(one_column,adm.whitener(mul(common.T,common)))
    physical_basis = packed_rows(one_column,count)
    old = problems[64]['frozen'][p:p+q,:]
    value = pack(mul(mul(candidate,one_column).T,old))
    allowed = mp.eye(value.rows)
    history = {}
    for group in ('face_flux','wall_flux','master','pairing','seam'):
        rows,rhs = (adm.stack(*(d['locks'][group][i] for d in problems.values())) for i in (0,1))
        value,allowed,rank = conditioned_fit(mul(rows,physical_basis),rhs,value,allowed,cutoff)
        history[group] = dict(rank=rank,residual=as_report(mp.norm(mul(rows,mul(physical_basis,value))-rhs)))
    if not physical_only:
        # Rows through stage fourteen can be matched. Stages fifteen and sixteen are held out.
        gel = [item for options in gauges.values() for item in options.values()]
        packed = [item['endpoint'] for item in gel]+[item['initial'] for item in gel]
        for number in range(1,ADMISSION_STAGE+1):
            packed.extend(item['stages'][number]['data'] for item in gel)
        if tangent_fit:
            packed.extend((item['tangent'][:,count:count+width],-item['tangent'][:,:count],None)
                          for item in gel)
        rows = adm.stack(*(item[0] for item in packed))
        targets = adm.stack(*(item[1] for item in packed))
        native_response = mul(rows,one_column)
        # All packet columns see the same rows. Compress the common row image
        # before applying the four-column canonical pairing constraints.
        left = adm.row_span(native_response.T,mp.mpf('1e-22'))[0]
        response = mul(left,native_response)
        drive = mul(left,targets)
        value,allowed,rank = conditioned_fit(packed_rows(response,count),pack(drive),value,allowed,cutoff)
        fitted = unpack(value,one_column.cols,count)
        history['through_14'] = dict(rank=rank,image_rank=left.rows,
                                    residual=as_report(mp.norm(mul(native_response,fitted)-targets)),
                                    omitted_rhs=norms(targets-mul(left.T,drive)),
                                    image_defect=as_report(mp.norm(native_response-mul(left.T,response))))
    packed = mul(physical_basis,value)
    rows,rhs = (adm.stack(*(d['locks']['embedding_momentum'][i] for d in problems.values())) for i in (0,1))
    response = mul(rows,mul(physical_basis,allowed))
    history['embedding_momentum'] = dict(rank=adm.row_span(response,cutoff)[0].rows,
                                         response_norm=as_report(mp.norm(response)),
                                         residual=as_report(mp.norm(mul(rows,packed)-rhs)))
    coefficients = unpack(packed,width,count)
    late = None if physical_only else late_stage_control(gauges,physical_basis,value,allowed,count,cutoff)
    return coefficients,dict(excluded=excluded.rows,available=one_column.cols,
                             remaining=allowed.cols,fit_history=history,late_stage_control=late)


def audit_locks(problem, coefficients):
    packed = pack(coefficients)
    locks = {key:as_report(mp.norm(mul(rows,packed)-rhs))
             for key,(rows,rhs) in problem['locks'].items()}
    locks['analytic_to_lapse_chart'] = as_report(mp.norm(mul(problem['loss_rows'],coefficients)))
    return locks


def replay_report(gauge, problem, coefficients):
    q,p = problem['q'],problem['p']
    trial = problem['base']+mul(problem['candidate'],coefficients)
    pulse = trial[p:p+q,:]
    count = trial.cols
    k = coefficients.rows
    flows = {}
    for order,(measured_q,measured_p) in gauge['rates'].items():
        metric,momentum,spatial = problem['master'][order]
        def read(matrix):
            return matrix[:,:count]+mul(matrix[:,count:count+k],coefficients)

        force = mp.mpf(3)/8*mul(spatial,trial[:q,:])
        expected = (mp.mpf(8)/3*mul(momentum,pulse),force)
        original_expected = (mp.mpf(8)/3*mul(momentum,problem['frozen'][p:p+q,:]),force)
        flows[order] = {}
        for key,matrix,target,old_target in zip(('psi','momentum'),(measured_q,measured_p),expected,original_expected):
            measured = read(matrix)
            original = matrix[:,count+k:]
            def errors(rate, ref):
                diff = rate-ref
                return dict(expected=norms(ref),error=norms(diff),
                            relative=[as_report(mp.norm(diff[:,i])/mp.norm(ref[:,i]))
                                      if mp.norm(ref[:,i]) else None for i in range(count)])
            flows[order][key] = dict(reconstructed=errors(measured,target),
                                     frozen=errors(original,old_target))
    def residual(data):
        matrix,rhs,old = data
        return mul(matrix,coefficients)-rhs,old
    new,old = residual(gauge['initial'])
    powers = [mp.fdot(new[:,i],new[:,i]) for i in range(count)]
    levels = {}
    tolerance = mp.mpf(gauge['tolerance'])
    for stage,value in gauge['stages'].items():
        x,y = residual(value['data'])
        powers = [v+mp.fdot(x[:,i],x[:,i]) for i,v in enumerate(powers)]
        cumulative = list(map(mp.sqrt,powers))
        levels[stage] = dict(rank=value['rank'],multiplier_rank=value['multiplier_rank'],
                             original=norms(y),strong_candidate=norms(x),
                             cumulative=list(map(as_report,cumulative)),within_tolerance=max(cumulative)<=tolerance)
    endpoint,old_endpoint = residual(gauge['endpoint'])
    time = gauge['tangent']
    tangent = time[:,:count]+mul(time[:,count:count+k],coefficients)
    return dict(endpoint=norms(endpoint),original_endpoint=norms(old_endpoint),primary=norms(new),
                original_primary=norms(old),stage_14_admitted=max(map(mp.mpf,levels[14]['cumulative']+norms(endpoint)))<=tolerance,
                stages=levels,flow_tangent=norms(tangent),weak_rates=flows,
                momentum_change=norms(pulse-problem['frozen'][p:p+q,:]))


def analytic_master_moments(samples, cuts):
    """Integrate the independently reconstructed scalar against the original probes."""
    rule = adm.radial_rule(cuts,*gauss_nodes(NATIVE_ORDER,mp.mp.prec))
    lower,upper = map(adm.scalar,INTERVAL)
    evaluate = probe_jets(12)
    probes = mp.zeros(len(rule),12)
    for i,(r,w) in enumerate(rule):
        if lower < r < upper:
            probes[i,:] = mp.sqrt(w)*mp.matrix([evaluate((r-lower)/(upper-lower))[0]])
    basis = mul(probes,probe_whitener(mul(probes.T,probes),8))
    return mul(basis.T,samples)


def validate_held_out(work, mesh, problem, coefficients):
    reference,_,_ = settings(mesh)
    link,_,_ = load(chart_path(work,mesh))
    samplers,cuts = load(samplers_path(work,mesh))
    p,q = problem['p'],problem['q']
    width = samplers[0].cols
    tangent = link.comparison_geometry[1]
    old = mul(tangent,problem['frozen'][p:p+q,:])
    new = mul(tangent,mul(problem['candidate'][p:p+q,:],coefficients))
    faces = (slice(0,width),slice(width+1,width+1+samplers[1].cols))
    baseline,updated = ([mul(sampler,slot[face,:]) for sampler,face in zip(samplers,faces)]
                        for slot in (old,new))
    split = problem['mode_widths'][0]
    columns = (slice(0,split),slice(split,sum(problem['mode_widths'])))
    pairs = [face_modes(edges,NATIVE_ORDER,face_profiles(side==0,reference['boundary_panels']),
                        coefficients[slots,:]) for side,(edges,slots) in enumerate(zip(cuts,columns))]
    ideal,direct_scalar = zip(*pairs)
    independent_master = analytic_master_moments(direct_scalar[0],cuts[0])
    labels = ('frozen','analytic','represented')
    count = old.cols
    selected = {label:slice(i*count,(i+1)*count) for i,label in enumerate(labels)}
    joined = tuple(horizontal(*triplet) for triplet in zip(baseline,ideal,updated))
    result = {}
    for order in (32,40):
        all_rates = continuum_rates(joined[0],cuts[0],NATIVE_ORDER,order,count=12,prefix=8)
        result[order] = {}
        for label,columns in selected.items():
            rates = {name:block[:,columns] for name,block in all_rates.items()}
            result[order][label] = dict(original_probes=combined_constraint_norm(rates,0,8),
                                        held_out=combined_constraint_norm(rates,8,12))
        numeric_master = mp.mpf(3)/8*all_rates['momentum_pullback'][:,selected['analytic']]
        result[order]['direct_master_consistency'] = norms(independent_master-numeric_master)
    points = {label:{} for label in labels}
    for order in (12,18):
        both = [independent_pointwise_constraints(field,edges,NATIVE_ORDER,order)
                for field,edges in zip(joined,cuts)]
        for label,columns in selected.items():
            points[label][order] = [{name:[row[columns] for row in values] for name,values in side.items()}
                                    for side in both]
    actual_flux = packet_flux(updated,cuts,NATIVE_ORDER)-packet_flux(baseline,cuts,NATIVE_ORDER)
    wall = [endpoint_flux(field[1],cuts[1],NATIVE_ORDER,cuts[1][-1]) for field in (baseline,updated)]
    return dict(representation=[norms(a-b) for a,b in zip(updated,ideal)],probes=result,pointwise=points,
                face_flux_change=norms(actual_flux),
                wall_flux_change=norms(wall[1]-wall[0]))


def compare(work, output, *, test_flow_tangency=False):
    reference,_,tolerance = settings(128)
    problems = {mesh:load(work/f'strong-problem-{mesh}.pkl') for mesh in MESHES}
    gauges = {mesh:{g:load(work/f'strong-gauge-{mesh}-{g}.pkl') for g in GAUGES} for mesh in MESHES}
    report = dict(half_width=str(adm.HALF_WIDTH),initial_charges=reference['charge_reference'],
                  tolerance=as_report(tolerance),phases=PHASE_COLUMNS,variants={},
                  compact_kinetic_control={mesh:d['compact_kinetic_control'] for mesh,d in problems.items()})
    fitted = {}
    cases = [('locked_physical_data',True,False),('fit_through_14',False,False)]
    if test_flow_tangency:
        cases.append(('fit_through_14_tangency',False,True))
    for label,physical_only,tangent in cases:
        coefficients,fit = common_fit(problems,gauges,physical_only=physical_only,tangent_fit=tangent)
        fitted[label] = coefficients
        paths = {mesh:dict(locks=audit_locks(problem,coefficients),locks_pass=None,
                           gauges={name:replay_report(data,problem,coefficients)
                                   for name,data in gauges[mesh].items()})
                 for mesh,problem in problems.items()}
        report['variants'][label] = dict(fit=fit,coefficients=signed_moments(coefficients),meshes=paths)
        write_report(output,report)
        print(f'{label}: preservation and master rates evaluated on both meshes',flush=True)
    for label,coefficients in fitted.items():
        values = report['variants'][label]['meshes']
        if label == 'fit_through_14_tangency' and any(
            max(map(mp.mpf,r['flow_tangent'])) > tolerance for value in values.values()
            for r in value['gauges'].values()
        ):
            continue
        for mesh,problem in problems.items():
            value = values[mesh]
            checks = value['locks']
            validation = validate_held_out(work,mesh,problem,coefficients)
            representation = [change for side in validation['representation'] for change in side]
            closure = [v for name,v in checks.items() if name != 'embedding_momentum']
            closure.extend(representation+validation['face_flux_change']+validation['wall_flux_change'])
            value.update(locks_pass=max(map(mp.mpf,closure))<=tolerance,held_out=validation,
                         embedding_momentum_within_tolerance=mp.mpf(checks['embedding_momentum'])<=tolerance)
            write_report(output,report)
            print(f'{label}: {mesh}-panel constraints verified on independent nodes',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase',choices=('face','prepare','replay','compare'))
    parser.add_argument('--mesh',type=int,choices=MESHES,default=64)
    parser.add_argument('--gauge',choices=GAUGES,default='average')
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--test-flow-tangency',action='store_true',
                        help='also fit the inherited velocity tangency conditions')
    args = parser.parse_args()
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            if args.phase == 'face':
                build_face_cache(args.work,args.mesh)
            elif args.phase == 'prepare':
                native_problem(args.work,args.mesh)
            elif args.phase == 'replay':
                gauge_problem(args.work,args.mesh,args.gauge)
            else:
                output = args.output or args.work/'strong-wave-replay.json'
                output.parent.mkdir(parents=True,exist_ok=True)
                compare(args.work,output,test_flow_tangency=args.test_flow_tangency)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
