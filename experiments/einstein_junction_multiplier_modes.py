"""Compare stage-two multiplier directions across the radial junction refinement."""

import argparse
import json
from dataclasses import dataclass, replace
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp

import einstein_compact_link_precision as adm


REFERENCE = Path(__file__).with_name('checkpoints')/'adm-stage-six-multiplier-refinements.json'
PACKETS = ('smooth','even')
GAUGES = ('average','inner')
PHASE_COLUMNS = tuple(f'{packet}_{slot}' for packet in PACKETS for slot in ('q','p'))
FIXED_LINK_EDGES = tuple(Fraction(r) for r in ('0','1/3','1/2','2/3','5/6','1'))
mul = adm.product


def horizontal(*blocks):
    return adm.transpose(adm.stack(*(adm.transpose(block) for block in blocks)))


def project_off(rows, columns):
    return columns-mul(adm.transpose(rows),mul(rows,columns))


def orthogonal_columns(columns):
    return mul(columns,adm.whitener(mul(columns.T,columns)))


def as_report(value):
    return mp.nstr(value,16)


def norms(block):
    return [as_report(mp.norm(block[:,i])) for i in range(block.cols)]


def edges_of_phase(link):
    q = link.master_momentum_rows.cols
    p = link.charge_start-q
    return q,p,p+q+6


def embed_native_phase(base, refined):
    """Embed both canonical slots with the same isometry in a matched quadrature chart."""
    old,basis,old_lapse,old_compact,_ = base.comparison_geometry
    new,refined_basis,new_lapse,new_compact,_ = refined.comparison_geometry
    if any(u.rows != v.rows for u,v in zip(old,new)):
        raise ArithmeticError('The tensor samples must use one common quadrature rule')
    faces = [mul(v.T,u) for u,v in zip(old,new)]
    tensor = adm.diagonal(faces[0],mp.eye(1),faces[1],mp.eye(1))
    lift = mul(tensor,basis)
    tangent = mul(refined_basis.T,lift)
    old_q,_,tail_start = edges_of_phase(base)
    if old_q != tangent.cols:
        raise ArithmeticError('The phase slots do not match the underlying lapse tangent')
    tail = base.identity.rows-tail_start
    if tail != refined.identity.rows-edges_of_phase(refined)[2]:
        raise ArithmeticError('The two phase spaces must use identical explicit shift variables')
    mapping = adm.diagonal(tangent,mp.eye(6),tangent,mp.eye(6),mp.eye(tail))
    return mapping,dict(
        phase_isometry=as_report(mp.norm(mul(mapping.T,mapping)-base.identity)),
        tangent_embedding=as_report(mp.norm(lift-mul(refined_basis,tangent))),
        coarse_lapse_intertwiner=as_report(mp.norm(mul(new_lapse,tensor)-old_lapse)),
        compact_lapse_intertwiner=as_report(mp.norm(mul(new_compact,tensor)-old_compact)),
        face_embedding=[as_report(mp.norm(u-mul(v,t))) for u,v,t in zip(old,new,faces)],
    )


@dataclass
class Frame:
    link: object
    push: object
    pull: object
    drift: object
    flow: object
    rows: object
    offsets: object
    phase: object
    reference: object
    equations: object
    groups: tuple
    endpoint_rows: object
    endpoint_values: object


def frame_drift(drift, push, pull, shear, gauge):
    """Apply the coordinate shear through its changed rows and columns only."""
    if gauge == 'average':
        # The frozen link can come from an archive at higher working precision.
        return 1*drift
    columns = sorted({j for _,j in shear._matrix__data})
    rows = sorted({i for i,_ in shear._matrix__data})
    through_push = 1*drift
    if not columns:
        return 1*through_push
    changed = mul(drift,horizontal(*(push[:,j] for j in columns)))
    for i,j in enumerate(columns):
        through_push[:,j] = changed[:,i]
    changed = mul(adm.stack(*(pull[i,:] for i in rows)),through_push)
    result = 1*through_push
    for i,j in enumerate(rows):
        result[j,:] = changed[i,:]
    return result


def gauge_frame(link, gauge, cutoff):
    push,pull,gauge_rows,_,slots,_ = adm.prepare_phase(link,gauge,cutoff)
    gauge_conditions = (link.frames[:3,:]+link.frames[3:,:])/2 if gauge=='average' else link.frames[:3,:]
    levels = mul(link.charge_levels,push[slots,:])
    constraints = adm.stack(gauge_rows,levels)
    rows = adm.row_span(constraints,cutoff)[0]
    endpoint_rows = mul(adm.stack(link.frames,link.identity[slots,:]),push)
    primary = adm.row_span(adm.stack(gauge_rows,endpoint_rows),cutoff)[0]
    shifted_packet = project_off(primary,mul(pull,link.alternate_packet[0]-link.phase))
    smooth = mul(pull,link.fixed_phase)
    phase = horizontal(smooth,smooth+shifted_packet)
    levels_rhs = mul(link.charge_levels,link.fixed_phase[slots,:])
    offsets,residual = adm.affine_offsets(
        constraints,rows,adm.stack(mp.zeros(gauge_rows.rows,4),horizontal(levels_rhs,levels_rhs)))
    if residual > cutoff:
        raise ArithmeticError('The two packets do not share compatible initial charge sums')
    groups = (*link.primary_groups,('frame_gauge',3),('charge_sums',3))
    equations = adm.stack(mul(adm.stack(link.dressed_primary,gauge_conditions),push),levels)
    reference = mul(pull,horizontal(link.master_rates['smooth'],link.alternate_packet[1]['smooth']))
    return Frame(link,push,pull,frame_drift(link.hamiltonian_drift,push,pull,link.shear,gauge),
                 orthogonal_columns(mul(pull,link.multiplier_flow)),rows,offsets,phase,reference,
                 equations,groups,endpoint_rows,mul(endpoint_rows,phase))


@dataclass
class Stage:
    inherited: object
    offsets: object
    mapping: object
    resolved: object
    new: object
    new_offsets: object
    raw_residual: object
    lift: object
    multiplier_bounds: tuple
    row_bounds: tuple


def replay(frame, cutoff, row_cutoff, blocked=None, steps=6, *, previous=None):
    """Rebuild the preservation chain or extend a stage computed with the same flow."""
    return list(preservation_stages(frame,cutoff,row_cutoff,blocked,steps,previous=previous))


def preservation_stages(frame, cutoff, row_cutoff, blocked=None, steps=6, *, previous=None):
    """Keep the high-precision drift factor across successive preservation steps."""
    flow = frame.flow if blocked is None else mul(frame.flow,adm.complement(blocked.T))
    rows,offsets = frame.rows,frame.offsets
    if previous is not None:
        rows = adm.stack(previous.inherited,previous.new)
        offsets = adm.stack(previous.offsets,previous.new_offsets)
    derivative = adm.multiply_right(frame.drift)
    apply_flow = adm.multiply_right(flow)
    derivatives,mapping = derivative(rows),apply_flow(rows)
    for _ in range(steps):
        resolved,discarded_multiplier,retained_multiplier = adm.row_span(mapping.T,cutoff)
        total = derivatives-mul(resolved.T,mul(resolved,derivatives))
        inherited = mul(total,rows.T)
        rhs = -mul(inherited,offsets)
        remainder = total-mul(inherited,rows)
        new,discarded_row,retained_row = adm.row_span(remainder,row_cutoff)
        if new.rows:
            new = orthogonal_columns(project_off(rows,new.T)).T
        lift = adm.preservation_origin_lift(remainder,new,resolved) if new.rows else mp.zeros(0,rows.rows)
        values = adm.affine_offsets(remainder,new,rhs)[0]
        yield Stage(rows,offsets,mapping,resolved,new,values,mul(remainder,frame.phase)-rhs,lift,
                    (discarded_multiplier,retained_multiplier),(discarded_row,retained_row))
        if new.rows:
            rows,offsets = adm.stack(rows,new),adm.stack(offsets,values)
            derivatives,mapping = adm.stack(derivatives,derivative(new)),adm.stack(mapping,apply_flow(new))


def increment(stages, cutoff):
    """Stage-two right subspace that is already tangent to the primary equations."""
    second = stages[1]
    retained = orthogonal_columns(mul(second.mapping.T,second.resolved.T))
    primary = mul(stages[0].mapping,retained)
    existing = adm.row_span(primary,cutoff)[0]
    return mul(retained,adm.complement(existing))


def additional_directions(base, refined, old, new, embed, cutoff):
    old_inc = increment(old,cutoff)
    new_inc = increment(new,cutoff)
    old_native = mul(embed,mul(base.push,mul(base.flow,old_inc)))
    new_native = mul(refined.push,mul(refined.flow,new_inc))
    old_native = orthogonal_columns(old_native)
    new_native = orthogonal_columns(new_native)
    alignment = mul(old_native.T,new_native)
    # Choose the orthogonal quotient in the multiplier coefficient coordinates.
    overlap = mul(old_native.T,mul(refined.push,mul(refined.flow,new_inc)))
    shared = adm.row_span(overlap,cutoff)[0]
    if shared.rows != old_inc.cols:
        raise ArithmeticError('The old stage-two increment has lost rank in the refined span')
    extra = mul(new_inc,adm.complement(shared))
    response = mul(new[1].mapping,extra)
    eigenvalues,rotation = mp.eigsy(mul(response.T,response))
    return mul(extra,rotation),dict(
        base_increment=old_inc.cols, refined_increment=new_inc.cols, shared=shared.rows,
        overlap_singular_values=[as_report(mp.sqrt(max(0,x))) for x in mp.eigsy(mul(alignment,alignment.T),eigvals_only=True)],
        oriented_response=[as_report(mp.sqrt(x)) for x in eigenvalues],
        persistent_overlap=as_report(mp.norm(mul(overlap,adm.complement(shared)))),
    )


def master_components(link, native):
    """Sample the displacement and momentum in their native canonical slots."""
    q,p,_ = edges_of_phase(link)
    return mul(link.master_field[:,:q],native[:q,:]),mul(link.master_momentum_rows,native[p:p+q,:])


def generator_trace(link, native, cutoff):
    """Resolve the canonical source of a multiplier in the dressed primary equations."""
    _,p,tail = edges_of_phase(link)
    count = (link.identity.rows-tail)//2
    columns = adm.canonical_rows(link.dressed_primary.T,p,count)
    active = link.active_velocity
    columns = project_off(active.T,columns)
    coefficients,rank = adm.fit_null_seam(columns,native,cutoff)
    grouped = {}
    start = 0
    for name,width in link.primary_groups:
        stop = start+width
        grouped[name] = dict(coefficient_norm=norms(coefficients[start:stop,:]),
                             generated_norm=norms(mul(columns[:,start:stop],coefficients[start:stop,:])))
        start = stop
    return dict(rank=rank,groups=grouped,defect=norms(native-mul(columns,coefficients)))


def mode_trace(frame, stages, extra, cutoff, primary_cutoff):
    """Separate direct primary equations from their Hamiltonian preservation."""
    link = frame.link
    first,second,final = stages[0],stages[1],stages[-1]
    velocity = mul(frame.flow,extra)
    native = mul(frame.push,velocity)
    _,tangent,lapse,compact,kinetic = link.comparison_geometry
    q,p,tail = edges_of_phase(link)
    metric_rate = native[:q,:]
    full_metric = mul(tangent,metric_rate)
    displacement,momentum = master_components(link,native)
    transform = mul(frame.equations,frame.rows.T)
    inverse_map = mul(adm.inverse(mul(transform.T,transform)),transform.T)
    coefficients = mul(first.lift,inverse_map)
    time_derivative = mul(frame.drift,project_off(first.inherited,velocity))
    master_drift_q,master_drift_p = master_components(link,mul(frame.push,time_derivative))
    primary_rates = mul(frame.equations,time_derivative)
    original = mul(link.raw_primary,native)
    corrected = mul(link.dressed_primary,native)
    drag = corrected-original
    geometry = mul(link.seam_observables,native)
    charges = native[p+q:tail,:]
    reconstructed = mp.zeros(first.new.rows,extra.cols)
    by_group = {}
    start = 0
    for name,count in frame.groups:
        end = start+count
        part = mul(coefficients[:,start:end],primary_rates[start:end,:])
        by_group[name] = dict(preserved_norm=norms(part))
        if end <= original.rows:
            by_group[name].update(raw_norm=norms(original[start:end,:]),
                                  null_correction_norm=norms(drag[start:end,:]),
                                  dressed_norm=norms(corrected[start:end,:]))
        reconstructed += part
        start = end
    expected = mul(first.new,velocity)
    drive = -mul(second.inherited,mul(frame.drift,frame.phase))
    amplitudes = mul(extra.T,adm.fit_null_seam(second.mapping,drive,cutoff)[0])
    final_parent = mul(final.lift,final.inherited)
    # The flux-matching equations act on the difference of these paired face rows.
    flux = geometry[2:4,:]-geometry[4:6,:]
    radial = []
    row = 0
    for name,count in link.primary_groups:
        if name == 'flux_matching':
            radial = [[as_report(x) for x in line] for line in corrected[row:row+count,:].tolist()]
        row += count
    return dict(
        primary_tangency=norms(mul(first.inherited,velocity)),
        differentiated_primary=norms(expected),
        stage2_packet_coefficients=[[as_report(x) for x in line] for line in amplitudes.tolist()],
        stage6_parent_response=norms(mul(final_parent,velocity)),
        stage1_reconstruction=as_report(mp.norm(reconstructed-expected)),
        raw_primary_representation=as_report(mp.norm(mul(inverse_map,frame.equations)-frame.rows)),
        lapse_coarse=norms(mul(lapse,full_metric)),
        lapse_compact=norms(mul(compact,full_metric)),
        kinetic_image=norms(mul(kinetic,metric_rate)),
        metric=norms(metric_rate), metric_momentum=norms(native[p:p+q,:]),
        frame=norms(native[q:p,:]), explicit_shift=norms(native[tail:,:]),
        master_displacement=norms(displacement),master_momentum=norms(momentum),
        master_displacement_after_drift=norms(master_drift_q),
        master_momentum_after_drift=norms(master_drift_p),
        charge_rates=[[as_report(x) for x in line] for line in charges.tolist()],
        seam_rates=[[as_report(x) for x in line] for line in geometry.tolist()],
        geometric_flux_difference=[[as_report(x) for x in line] for line in flux.tolist()],
        dressed_flux_rows=radial,
        groups=by_group,
        canonical_generator=generator_trace(link,native,primary_cutoff),
    )


def packet_tangency(frame, stages, cutoff):
    """Follow both displacement and momentum data at the same flat charged endpoints."""
    initial = mul(frame.push,frame.phase)
    q0,p0 = master_components(frame.link,initial)
    qcols,pcols = (0,2),(1,3)
    qtemplate = orthogonal_columns(horizontal(*(q0[:,i] for i in qcols)))
    ptemplate = orthogonal_columns(horizontal(*(p0[:,i] for i in pcols)))
    q,p,_ = edges_of_phase(frame.link)
    position = mul(qtemplate.T,frame.link.master_field)
    momentum = mp.zeros(2,frame.link.identity.rows)
    momentum[:,p:p+q] = mul(ptemplate.T,frame.link.master_momentum_rows)
    probes = mul(adm.stack(position,momentum),frame.push)
    controls = []
    for name,constraints,rhs in (
        ('primary',frame.rows,frame.offsets),
        ('stage2',adm.stack(stages[1].inherited,stages[1].new),
         adm.stack(stages[1].offsets,stages[1].new_offsets)),
        ('stage6',adm.stack(stages[-1].inherited,stages[-1].new),
         adm.stack(stages[-1].offsets,stages[-1].new_offsets)),
    ):
        rows = adm.stack(constraints,frame.endpoint_rows)
        target = adm.stack(rhs,frame.endpoint_values)
        basis = adm.row_span(rows,cutoff)[0]
        offsets,defect = adm.affine_offsets(rows,basis,target)
        delta = mul(basis.T,offsets-mul(basis,frame.phase))
        candidate = mul(frame.push,frame.phase+delta)
        dq,dp = master_components(frame.link,candidate-initial)
        q_errors = [mp.norm(dq[:,i])/mp.norm(q0[:,i]) for i in qcols]
        p_errors = [mp.norm(dp[:,i])/mp.norm(p0[:,i]) for i in pcols]
        tangent = project_off(basis,probes.T)
        gram = mul(tangent.T,tangent)
        pair0 = mul(initial[:q,:].T,initial[p:p+q,:])
        pair = mul(candidate[:q,:].T,candidate[p:p+q,:])
        rank = adm.row_span(tangent.T,cutoff)[0].rows
        matched = None
        if rank == probes.rows:
            matched_correction = delta-mul(tangent,mul(adm.inverse(gram),mul(probes,delta)))
            matched = dict(correction=norms(matched_correction),
                           amplitude_error=norms(mul(probes,matched_correction)),
                           equation_error=norms(mul(rows,frame.phase+matched_correction)-target))
        controls.append(dict(
            stage=name, affine_defect=as_report(defect), prepared_correction=norms(delta),
            displacement_relative=[as_report(v) for v in q_errors],
            momentum_relative=[as_report(v) for v in p_errors],
            bulk_pairing_change=as_report(mp.norm((pair-pair.T)-(pair0-pair0.T))),
            endpoint_change=norms(mul(frame.endpoint_rows,delta)),
            reachable_rank=rank, fixed_master_amplitudes=matched,
            reachable_singular_values=[as_report(mp.sqrt(max(0,s)))
                                       for s in mp.eigsy(gram,eigvals_only=True)],
        ))
    return controls


def replay_report(frame, stages):
    rows = []
    for number,stage in enumerate(stages,1):
        values = mul(stage.new,frame.phase)-stage.new_offsets
        inherited = mul(stage.inherited,frame.phase)-stage.offsets
        entry = dict(stage=number, multiplier_rank=stage.resolved.rows, added=stage.new.rows,
                     multiplier_bounds=[as_report(v) for v in stage.multiplier_bounds],
                     row_bounds=[as_report(v) for v in stage.row_bounds],
                     raw_qp=norms(stage.raw_residual), normalized_qp=norms(values),
                     cumulative_qp=norms(adm.stack(inherited,values)))
        if number==6 and stage.new.rows:
            parent = mul(stage.lift,stage.inherited)
            inherited_error = mul(stage.inherited,frame.phase)-stage.offsets
            state = frame.phase-mul(stage.inherited.T,inherited_error)
            adm_acceleration = mul(frame.drift,horizontal(state[:,0],state[:,2]))
            reference = horizontal(frame.reference[:,1],frame.reference[:,3])
            entry.update(adm_acceleration=norms(mul(parent,adm_acceleration)),
                         master_acceleration=norms(mul(parent,reference)),
                         acceleration_difference=norms(mul(parent,adm_acceleration-reference)))
        rows.append(entry)
    return rows


def analyze_gauge(base_link, refined_link, gauge, cutoffs, embed, progress=None):
    primary,multiplier,row = (mp.mpf(cutoffs[k]) for k in ('primary','multiplier','row'))
    base,refined = (gauge_frame(link,gauge,primary) for link in (base_link,refined_link))
    old,new = (replay(frame,multiplier,row) for frame in (base,refined))
    print(f'{gauge}: full preservation ranks {[s.resolved.rows for s in old]} and '
          f'{[s.resolved.rows for s in new]}',flush=True)
    extra,alignment = additional_directions(base,refined,old,new,embed,multiplier)
    mode = mode_trace(refined,new,extra,multiplier,primary)
    phase_match = dict(phase=norms(refined.phase-mul(refined.pull,mul(embed,mul(base.push,base.phase)))),
        master_displacement=norms(master_components(refined.link,mul(refined.push,refined.phase))[0]
                                  -master_components(base.link,mul(base.push,base.phase))[0]),
        master_momentum=norms(master_components(refined.link,mul(refined.push,refined.phase))[1]
                              -master_components(base.link,mul(base.push,base.phase))[1]))
    variants = [('direction_'+str(i+1),extra[:,i:i+1]) for i in range(extra.cols)]
    variants.append(('all_extra',extra))
    report = dict(gauge=gauge,alignment=alignment,mode_trace=mode,phase_match=phase_match,
                  baseline=replay_report(base,old),refined=replay_report(refined,new),
                  endpoint_master_baseline=packet_tangency(base,old,primary),
                  endpoint_master_refined=packet_tangency(refined,new,primary),withheld={})
    if progress:
        progress(report)
    for name,columns in variants:
        result = replay_report(refined,replay(refined,multiplier,row,columns))
        report['withheld'][name] = result
        if progress:
            progress(report)
        print(f'{gauge}: withheld {name} {json.dumps(result[-1])}',flush=True)
    report['retained_extra_only'] = single_retained_controls(refined,extra,multiplier,row)
    native = mul(refined.push,mul(refined.flow,extra))
    return report,native


def single_retained_controls(frame, extra, multiplier, row):
    """Compare each direction starting from the common part of the multiplier space."""
    result = {}
    for i in range(extra.cols):
        other = horizontal(extra[:,:i],extra[:,i+1:])
        series = replay_report(frame,replay(frame,multiplier,row,other))
        result['direction_'+str(i+1)] = series
        print(f'{i+1}: only extra direction retained {json.dumps(series[-1])}',flush=True)
    return result


def compare_links(base, refined, cutoffs):
    embed,coordinates = embed_native_phase(base,refined)
    if max(mp.mpf(coordinates[key]) for key in ('phase_isometry','tangent_embedding')) > mp.mpf(cutoffs['primary']):
        raise ArithmeticError('The common chart does not embed the baseline lapse tangent isometrically')
    print(f'common tensor embedding {coordinates}',flush=True)
    results,native = {},[]
    for gauge in GAUGES:
        result,modes = analyze_gauge(base,refined,gauge,cutoffs,embed)
        results[gauge] = result
        native.append(modes)
    axes = [orthogonal_columns(x) for x in native]
    overlap = mul(axes[0].T,axes[1])
    gauge_comparison = dict(
        signed_mode_overlap=[[as_report(x) for x in line] for line in overlap.tolist()],
        span_defect=as_report(mp.norm(project_off(axes[0].T,axes[1]))),
    )
    return dict(coordinates=coordinates,gauges=results,gauge_comparison=gauge_comparison)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--digits',type=int,default=52)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if args.digits < 1:
        parser.error('Working precision must be positive')
    reference = json.loads(REFERENCE.read_text())
    with mp.workdps(args.digits):
        base,old_preparation = assemble_fixed_link(reference,None,args.digits)
        refined,new_preparation = assemble_fixed_link(reference,'radial',args.digits)
        report = compare_links(base,refined,reference['cutoffs'])
    report.update({key:reference[key] for key in ('panels','boundary_panels','order','collar_half_width',
                                                'charge_reference','cutoffs')})
    report.update(digits=args.digits,phase_columns=PHASE_COLUMNS,
                  baseline_preparation=old_preparation,refined_preparation=new_preparation)
    args.output.write_text(json.dumps(report,indent=2)+'\n')


def assemble_fixed_link(reference, variant, digits, *, subdivisions=0, shared_subdivisions=0,
                        matched_tests=False, trace_collar=False, return_faces=False, action_probe=None,
                        sampled_action=False, faces_only=False, geometry_only=False):
    edges = list(FIXED_LINK_EDGES)
    coefficients = [float.fromhex(s) for s in reference['momentum_hex']]
    args = SimpleNamespace(
        boundary_panels=reference['boundary_panels'], chart_cutoff=reference['cutoffs']['chart'],
        primary_cutoff=reference['cutoffs']['primary'], compare_master=True, compact_lapse=True,
        compare_boundary=True, smooth_initial=True, exact_smooth_lift=True, shared_smooth_lifts=True,
        analytic_momentum_lifts=True, trace_rows=False, junction_flux_trial=variant,
        shared_junction_rule=True, skip_boundary_baseline=True,
        junction_subdivisions=subdivisions,shared_junction_subdivisions=shared_subdivisions,
        match_junction_multipliers=matched_tests,trace_collar=trace_collar,action_probe=action_probe,
        sampled_action=sampled_action,
    )
    shell_cache = {}
    assembled = adm.assemble_case(edges,coefficients,reference['panels'],reference['order'],digits,args,
                                  shell_cache,faces_only=faces_only,geometry_only=geometry_only)
    if faces_only or geometry_only or action_probe is not None:
        return assembled
    inner,link,_ = assembled
    result = fixed_charge_reference(link,reference)
    return (*result,(inner,next(iter(shell_cache.values()))[-1])) if return_faces else result


def fixed_charge_reference(link,reference):
    """Install the same initial charges after any trial-space change."""
    # The reference was saved at the original charge preparation precision.
    target = mp.matrix(reference['charge_reference']['levels'])
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    fixed,preparation = adm.fixed_charge_link(link,link,cutoff,target,True)
    return replace(fixed,charge_levels=adm.common_charge_sums()),preparation


if __name__=='__main__':
    main()
