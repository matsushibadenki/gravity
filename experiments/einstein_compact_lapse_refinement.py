"""Separate compact lapse tests from the tensor chart at fixed ADM initial data."""

import argparse
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction
import gc
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from types import SimpleNamespace

import mpmath as mp
import numpy as np

import einstein_compact_link_precision as adm
from einstein_junction_multiplier_modes import (
    FIXED_LINK_EDGES, GAUGES, REFERENCE, as_report, edges_of_phase,
    fixed_charge_reference, gauge_frame, horizontal, mul, norms, orthogonal_columns, preservation_stages, project_off,
)
from einstein_junction_radial_norm import gauss_nodes, transfer_tensor_samples
from einstein_stage_fifteen_fixed_state import normalized_constraint_residual, weighted_face_fields
from einstein_stage_fifteen_nested import (
    face_embedding, get_link, load, radial_cuts, save, state_pairs,
)
from einstein_stage_fifteen_tangent import sampled_face_overlap


MESHES = (64,128)
LOCAL_KNOTS = (Fraction(97,256),Fraction(113,256))
FROZEN_REFERENCE = REFERENCE.with_name('adm-stage-fifteen-nested-128-shape-state.json')


def write_report(path, report):
    """Make a completed progress record available to a concurrent reader."""
    with NamedTemporaryFile(dir=path.parent,mode='w',encoding='utf-8',delete=False) as pending:
        json.dump(report,pending,indent=2)
        pending.write('\n')
    Path(pending.name).replace(path)


def frozen_input(work):
    state,_,_,fit = load(work/'shared-state.pkl')
    reference = json.loads(FROZEN_REFERENCE.read_text())
    if mp.mp.dps != reference['working_digits'] or mp.matrix(reference['values']) != state:
        raise ValueError('The work directory has a different frozen state')
    if not set(MESHES).issubset(fit['panels']):
        raise ValueError('The frozen input must contain both radial meshes')
    return state,fit


def check_native_preservation(work, output, reference):
    """Check the original charts against the archived cumulative stage-fourteen rows."""
    state,fit = frozen_input(work)
    tolerance = mp.mpf(fit['tolerance'])
    report = dict(half_width=str(adm.HALF_WIDTH),working_digits=mp.mp.dps,
                  frozen_fit_tolerance=fit['tolerance'],initial_charges=reference['charge_reference'],meshes={})
    for mesh in MESHES:
        charts = report['meshes'][mesh] = {}
        for chart in ('baseline','paired4'):
            mapping,normals,_,pulled = load(work/f'problem-{mesh}-{chart}.pkl')
            del mapping,normals
            gauges = charts[chart] = {}
            for gauge in GAUGES:
                item = pulled[gauge]
                residual = mul(item['rows'],state)-item['offsets']
                count = item['primary_rank']
                amounts = dict(endpoints=norms(mul(item['endpoint'],state)-item['endpoint_values']),
                               primary=norms(residual[:count,:]),accumulated_through_14=norms(residual),
                               stage_14=norms(mul(item['fourteenth'],state)-item['fourteenth_targets']))
                maximum = max(mp.mpf(value) for group in amounts.values() for value in group)
                gauges[gauge] = dict(residuals=amounts,passes_stage_14=maximum <= tolerance,
                                    accumulated_rows=item['rows'].rows,primary_rows=count)
                print(f'{mesh} {chart} {gauge} maximum residual {as_report(maximum)}',flush=True)
            del pulled,item
            write_report(output,report)


def hessian_samples(panels, cuts, order):
    """Evaluate the original compact spline lapse Hessians in the tensor measure."""
    packet = sorted(set(FIXED_LINK_EDGES) | adm.compact_panel_edges(panels,Fraction(0)))
    knots = adm.spline_knots(packet[:-1],4,3)
    rule = adm.radial_rule(cuts,*gauss_nodes(order,mp.mp.prec))
    count = len(knots)-9
    components = len(adm.TENSOR_ANGULAR_WEIGHTS)
    columns = mp.zeros(components*len(rule),count)
    for i,(r,w) in enumerate(rule):
        if r >= adm.scalar(packet[-2]):
            break
        s = r*r
        g,g1,g2,g3 = adm.spline_jet(knots,s,4,3,drop=4)
        block = adm.lapse_tensor(s,(3*g+s*g1)/16,(4*g1+s*g2)/16,(5*g2+s*g3)/16)
        for k,angular in enumerate(adm.TENSOR_ANGULAR_WEIGHTS):
            root = r*mp.sqrt(mp.mpf('.8')*angular*w)
            for j in np.flatnonzero(block[k,:]):
                columns[k*len(rule)+i,int(j)] = root*block[k,j]
    return columns


def relative_norm(value, denominator):
    return as_report(mp.norm(value)/denominator) if denominator else '0.0'


def image_defect(samples, chart, coefficients):
    return relative_norm(samples-mul(chart,coefficients),mp.norm(samples))


def ward_checks(face, compact):
    # Global shift generators can have nonzero face terms. Test the compact
    # proper generators, whose surface terms vanish.
    proper = face.shift[:,adm.smearing_lifts(3,rational_mesh=True).shift_count:]
    ward = {}
    for name,operator in [('lapse',face.lapse),('compact_lapse',compact),('spatial',face.spatial)]:
        ward[name] = relative_norm(mul(operator,proper),mp.norm(operator)*mp.norm(proper))
    return ward


def load_frozen(work, mesh, chart, coarse_state):
    file = work/f'problem-{mesh}-{chart}.pkl'
    mapping,_,_,pulled = load(file)
    targets = {gauge:pulled[gauge]['endpoint_values'] for gauge in GAUGES}
    return mul(mapping,coarse_state),targets


def covariant_embed(source, target, tensor_map, frozen):
    """Use the same tensor transfer in the two canonical slots."""
    lift_source = source.comparison_geometry[1]
    lift_target = target.comparison_geometry[1]
    q,p,tail = edges_of_phase(source)
    new_q,new_p,new_tail = edges_of_phase(target)
    tail_size = frozen.rows-tail
    if tail_size != target.identity.rows-new_tail:
        raise ValueError('The explicit shift coordinates must match')
    count = frozen.cols
    physical = mul(lift_source,horizontal(frozen[:q,:],frozen[p:p+q,:]))
    if tensor_map is not None:
        physical = mul(tensor_map,physical)
    reduced = mul(lift_target.T,physical)
    mapped = adm.stack(reduced[:,:count],frozen[q:p,:],reduced[:,count:],frozen[p+q:,:])
    loss = physical-mul(lift_target,reduced)
    residuals = dict(metric=norms(loss[:,:count]),momentum=norms(loss[:,count:]),
                     charge=norms(mapped[new_p+new_q:new_tail,:]-frozen[p+q:tail,:]),
                     pairing=as_report(mp.norm(state_pairs(target,mapped)-state_pairs(source,frozen))))
    return mapped,residuals


def projected_face(face, basis, compact):
    """Pull the original face action and exact boundary traces into a new basis."""
    test = basis.T
    def vector(x):
        return mul(test,x)

    def row(x):
        return mul(x,basis)

    def form(x):
        return mul(test,mul(x,basis))

    def rates(values):
        return {name:vector(value) for name,value in values.items()} if values else values

    alternate = face.alternate_packet
    if alternate is not None:
        q,p,velocities,*metadata = alternate
        alternate = (vector(q),vector(p),rates(velocities),*metadata)
    collar = tuple(form(item) for item in face.collar_forms) if face.collar_forms else None
    return replace(face,mass=form(face.mass),spatial=form(face.spatial),lapse=row(face.lapse),
                   shift=vector(face.shift),compact_lapse=row(compact),trace=row(face.trace),
                   radial=row(face.radial),tangential=row(face.tangential),energy=row(face.energy),
                   embedding=row(face.embedding),displacement=vector(face.displacement),
                   momentum=vector(face.momentum),master_rates=rates(face.master_rates),
                   master_probes=row(face.master_probes),master_field=row(face.master_field),
                   alternate_packet=alternate,tensor_samples=row(face.tensor_samples),collar_forms=collar)


def add_hessian_directions(coarse, fine_hessians, count):
    """Add orthonormal directions in the fine Hessian image outside the coarse chart."""
    missing = project_off(coarse.T,fine_hessians.T)
    _,singular,right = np.linalg.svd(adm.as_double(missing.T),full_matrices=False)
    if count > np.count_nonzero(singular > 1e-9*singular[0]):
        raise ArithmeticError('Too few independent compact Hessian directions')
    seeds = adm.matrix(right[:count,:].T)
    basis = orthogonal_columns(project_off(coarse.T,seeds))
    return adm.stack(coarse.T,basis.T).T, list(map(float,singular[:count]))


def donor_screen(overlap, fine_hessians):
    """Measure the Hessian image in binary64 before the exact transfer gate."""
    missing = fine_hessians-overlap @ (overlap.T @ fine_hessians)
    left,singular,_ = np.linalg.svd(missing,full_matrices=False)
    added = left[:,:2]
    scale = np.linalg.norm(fine_hessians)
    return dict(original_dimension=overlap.shape[1],enriched_dimension=overlap.shape[1]+added.shape[1],
                relative_image_defect_before=float(np.linalg.norm(missing)/scale),
                relative_image_defect_after=float(np.linalg.norm(missing-added @ (added.T @ missing))/scale),
                leading_singular_values=singular[:2].tolist(),
                cross_gram_defect=float(np.linalg.norm(overlap.T @ overlap-np.eye(overlap.shape[1]))))


def verify_chain(mesh, link, frozen, endpoints, reference, tolerance, publish, *, observe=None):
    """Record the frozen-state test on each successive computed constraint space."""
    result = {}
    for gauge in GAUGES:
        frame = gauge_frame(link,gauge,mp.mpf(reference['cutoffs']['primary']))
        candidate = mul(frame.pull,frozen)
        endpoint = norms(mul(frame.endpoint_rows,candidate)-endpoints[gauge])
        primary_residual = mul(frame.rows,candidate)-frame.offsets
        primary = norms(primary_residual)
        cumulative = [mp.fdot(primary_residual[:,i],primary_residual[:,i]) for i in range(candidate.cols)]
        checks = dict(endpoint=endpoint,primary=primary,stages={},passes_stage_14=False)
        result[gauge] = checks
        print(f'{mesh} panels {gauge}: fixed endpoint and primary checks',flush=True)
        if max(map(mp.mpf,endpoint+primary)) > tolerance:
            checks['blocked_at'] = 'endpoint_or_primary'
        publish(result)
        stages = preservation_stages(frame,mp.mpf(reference['cutoffs']['multiplier']),
                                     mp.mpf(reference['cutoffs']['row']),steps=14)
        for number,stage in enumerate(stages,1):
            residual = mul(stage.new,candidate)-stage.new_offsets
            for i in range(candidate.cols):
                cumulative[i] += mp.fdot(residual[:,i],residual[:,i])
            cumulative_norms = list(map(mp.sqrt,cumulative))
            values = norms(residual)
            checks['stages'][number] = dict(residual=values,rank=stage.new.rows,
                                            cumulative_residual=list(map(as_report,cumulative_norms)),
                                            multiplier_rank=stage.resolved.rows,
                                            row_bounds=list(map(as_report,stage.row_bounds)),
                                            multiplier_bounds=list(map(as_report,stage.multiplier_bounds)))
            if max(cumulative_norms) > tolerance and 'blocked_at' not in checks:
                checks['blocked_at'] = number
                print(f'{mesh} panels {gauge}: frozen input failed stage {number}',flush=True)
            checks['passes_stage_14'] = number == 14 and 'blocked_at' not in checks
            publish(result)
            if observe is not None:
                observe(gauge,frame,number,stage,checks)
                publish(result)
        del frame
    return result


def record_preservation(mesh, link, frozen, endpoints, reference, tolerance, case, report, output,
                        checkpoint=None):
    def publish(gauges):
        case['gauges'] = gauges
        case['response_eligible'] = all(gauges.get(gauge,{}).get('passes_stage_14',False) for gauge in GAUGES)
        write_report(output,report)

    if checkpoint is not None:
        name = next(name for name,value in report['cases'].items() if value is case)
        save(checkpoint,(mesh,link,frozen,endpoints,name,report))
    publish({})
    verify_chain(mesh,link,frozen,endpoints,reference,tolerance,publish)


def embedding_gate(embedding, tolerance):
    residuals = [value for slot in ('metric','momentum','charge') for value in embedding[slot]]
    return max(map(mp.mpf,residuals+[embedding['pairing']])) <= tolerance


def ward_gate(check, original, cutoff):
    """Require the proper-generator operator identities before using a new chart."""
    failures = [name for name,value in check.items()
                if mp.mpf(value) > max(cutoff,10*mp.mpf(original[name]))]
    return dict(compatible=not failures, failed=failures)


def assemble_control(inner, outer, reference, cutoff):
    """Assemble the complete link without exporting unused regional drift matrices."""
    return fixed_charge_reference(adm.assemble_link(
        (inner,outer),cutoff,attach_seam=True,keep_lapse_geometry=True,keep_master_field=False),reference)[0]


def strip_samples(face):
    """Drop sample tables after all image and Ward checks are complete."""
    return replace(face,collar_forms=None,tensor_samples=None,master_field=None)


def phase_lift_only(link):
    q,_,_ = edges_of_phase(link)
    return SimpleNamespace(comparison_geometry=(None,link.comparison_geometry[1]),
                           master_momentum_rows=SimpleNamespace(cols=q),
                           charge_start=link.charge_start,identity=SimpleNamespace(rows=link.identity.rows))


def local_hessian_ward(reference, order):
    """Test the added Hessian rows against the compact shift generators directly."""
    edges = FIXED_LINK_EDGES[:-1]
    compact = adm.compact_panel_edges(64,Fraction(0))
    knots = adm.spline_knots(sorted(set(edges)|compact|set(LOCAL_KNOTS)),4,3)
    added = [knots.index(adm.scalar(edge**2)) for edge in LOCAL_KNOTS]
    shift_knots = (adm.spline_knots(edges,5,1),adm.spline_knots(edges,4,0))
    smooth = [adm.smooth_compact_jets(mp.eps**2,name) for name in ('smooth','even')]
    cuts = sorted(set(radial_cuts(64,reference['boundary_panels'],True))|set(LOCAL_KNOTS))
    rule = adm.radial_rule(cuts,*gauss_nodes(order,mp.mp.prec))

    def trial(s, *, left=False):
        jets = adm.spline_jet(knots,s,4,4,left=left)
        return adm.compact_lapse_columns(s,*(values[added] for values in jets))

    # The original radial columns are smooth at the newly inserted knots.
    jumps = mp.matrix([list((trial(knots[i])-trial(knots[i],left=True))[4]) for i in added])
    result = scale = None
    for r,w in rule:
        s = r*r
        if not any(knots[i] <= s <= knots[i+5] for i in added):
            continue
        hessian = trial(s)
        analytic = tuple(np.concatenate(pair) for pair in zip(*(f(s) for f in smooth)))
        shift = adm.shift_columns(s,*adm.compact_shift_jets(s,*shift_knots,analytic))
        left,right = map(np.asarray,adm.spatial_bilinear_factors(*hessian))
        shift_left,shift_right = map(np.asarray,adm.spatial_bilinear_factors(*shift))
        directional = np.concatenate((left[:,:,None]*shift_right[:,None,:],
                                      right[:,:,None]*shift_left[:,None,:]),axis=0)
        signed = -w*mp.mpf('.8')/16*np.sum(directional,axis=0)
        unsigned = w*mp.mpf('.8')/16*np.sum(abs(directional),axis=0)
        result = signed if result is None else result+signed
        scale = unsigned if scale is None else scale+unsigned
    relative = [abs(value)/weight for value,weight in zip(result.flat,scale.flat) if weight]
    return dict(order=order,rows=result.shape[0],compact_shift_columns=result.shape[1],
                angular_trace_radial_derivative_jumps=[[as_report(value) for value in row] for row in jumps.tolist()],
                nonzero_pair_scales=len(relative),maximum_absolute=as_report(max(map(abs,result.flat))),
                maximum_relative=as_report(max(relative)))


def frozen_face_samples(source, native):
    """Retain the frozen columns and seam data without carrying the archived link."""
    q,p,tail = edges_of_phase(source)
    samplers,lift,*_ = source.comparison_geometry
    coefficients = mul(lift,adm.stack(native[:q,:].T,native[p:p+q,:].T).T)
    edges = (coefficients[samplers[0].cols:samplers[0].cols+1,:],
             coefficients[coefficients.rows-1:,:])
    auxiliary = adm.stack(native[q:p,:],native[p+q:tail,:],native[tail:,:])
    return tuple(weighted_face_fields(source,native)),edges,auxiliary


def transport_face_fields(fields, edges, faces, source_cuts, destination_cuts, order):
    """Transfer the four frozen fields without assuming that whole trial spaces nest."""
    fitted,errors = [],[]
    for face,samples,a,b,edge in zip(faces,fields,source_cuts,destination_cuts,edges):
        values = transfer_tensor_samples(samples,a,b,order,order)
        width = values.cols//len(adm.TENSOR_ANGULAR_WEIGHTS)
        ordered = adm.stack(*(values[:,k*width:(k+1)*width] for k in range(len(adm.TENSOR_ANGULAR_WEIGHTS))))
        fit = mul(face.tensor_samples.T,ordered)
        errors.extend(norms(ordered-mul(face.tensor_samples,fit)))
        fitted.append(adm.stack(fit,edge))
    return adm.stack(*fitted),errors


def local_face(reference, inner, *, geometry_only=False):
    """Assemble or sample the tensor control with identical native trial polynomials."""
    order = reference['order']
    boundary = reference['boundary_panels']
    coarse_edges = tuple(FIXED_LINK_EDGES)
    tests = adm.smearing_lifts(3,rational_mesh=True)
    local_tests = adm.junction_smearings(boundary,4)
    shift_count = tests.shift_count+local_tests.shift_count+2+sum(
        len(adm.spline_knots(coarse_edges[:-1],degree,continuity))-degree-1-drop
        for degree,continuity,drop in ((5,1,2),(4,0,1)))
    nodes,weights = gauss_nodes(order,mp.mp.prec)
    options = dict(compare_boundary=True,boundary_panels=boundary,shared_junction_rule=True,
                   junction_subdivisions=4,shared_junction_subdivisions=4,local_tests=local_tests,
                   keep_master_field=False,geometry_only=geometry_only)
    cutoff = mp.mpf(reference['cutoffs']['chart'])
    if not inner:
        shell = [2-r for r in reversed(coarse_edges)]
        return adm.assemble_face(shell,shell,[],tests,shift_count,nodes,weights,cutoff,**options)
    packet_edges = sorted(set(coarse_edges)|adm.compact_panel_edges(64,Fraction(0)))
    coefficients = [float.fromhex(value) for value in reference['momentum_hex']]
    return adm.assemble_face(
        coarse_edges,packet_edges,coefficients,tests,shift_count,nodes,weights,cutoff,
        compare_master=True,compact_lapse=True,smooth_initial=True,
        exact_smooth_lift=True,shared_smooth_lifts=True,analytic_momentum_lifts=True,
        compact_hessian_refinement=LOCAL_KNOTS,**options)


def local_refinement(archive, work, state, reference, tolerance, output, report, checkpoint=None):
    """Bisect two compact Hessian cells directly in the original coarse tensor family."""
    mesh = 64
    order = reference['order']
    boundary = reference['boundary_panels']
    info = dict(knots=list(map(str,LOCAL_KNOTS)),direct_spatial_ward=[local_hessian_ward(reference,order)])
    report['cases']['coarse_local_hessian_tensors'] = info
    output.write_text(json.dumps(report,indent=2)+'\n')
    coarse = get_link(archive,mesh,'paired4')
    native,endpoints = load_frozen(work,mesh,'paired4',state)
    original = phase_lift_only(coarse)
    fields,edges,auxiliary = frozen_face_samples(coarse,native)
    del coarse
    outer = local_face(reference,False)
    print('Assembling two local Hessian spline functions on the original coarse chart',flush=True)
    inner = local_face(reference,True)
    source_cuts = tuple(radial_cuts(mesh,boundary,side) for side in (True,False))
    refined_cuts = (sorted(set(source_cuts[0])|set(LOCAL_KNOTS)),source_cuts[1])
    raw,trial_errors = transport_face_fields(fields,edges,(inner,outer),source_cuts,refined_cuts,order)
    del fields,edges
    info.update(compact_test_rows=inner.compact_lapse.rows,tensor_dimension=inner.tensor_samples.cols,
                physical_trial_errors=trial_errors,ward=ward_checks(inner,inner.compact_lapse))
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    info['ward_gate'] = ward_gate(info['ward'],dict.fromkeys(info['ward'],'0.0'),cutoff)
    output.write_text(json.dumps(report,indent=2)+'\n')
    if not info['ward_gate']['compatible'] or max(map(mp.mpf,trial_errors)) > tolerance:
        info['blocked_at'] = 'ward_or_physical_trial'
    else:
        inner,outer = strip_samples(inner),strip_samples(outer)
        print('Reassembling the locally enriched coarse link',flush=True)
        link = assemble_control(inner,outer,reference,cutoff)
        lift = link.comparison_geometry[1]
        count = native.cols
        reduced = mul(lift.T,raw)
        errors = norms(raw-mul(lift,reduced))
        mapped = adm.stack(reduced[:,:count],auxiliary[:6,:],reduced[:,count:],auxiliary[6:,:])
        pairing = as_report(mp.norm(state_pairs(link,mapped)-state_pairs(original,native)))
        q,p,tail = edges_of_phase(link)
        q0,p0,tail0 = edges_of_phase(original)
        info['embedding'] = dict(metric=errors[:count],momentum=errors[count:],pairing=pairing,
                                 charge=norms(mapped[p+q:tail,:]-native[p0+q0:tail0,:]))
        if embedding_gate(info['embedding'],tolerance):
            record_preservation(mesh,link,mapped,endpoints,reference,tolerance,info,report,output,checkpoint)
        else:
            info['blocked_at'] = 'frozen_phase_embedding'
    output.write_text(json.dumps(report,indent=2)+'\n')


def evaluate(archive, work, output, fixtures, case, checkpoint=None):
    reference = json.loads(REFERENCE.read_text())
    if case == 'native':
        check_native_preservation(work,output,reference)
        return
    if case == 'resume':
        mesh,link,mapped,endpoints,name,report = load(checkpoint)
        if (report['working_digits'] != mp.mp.dps or report['half_width'] != str(adm.HALF_WIDTH)
                or report['initial_charges'] != reference['charge_reference']):
            raise ValueError('The saved link has different precision, half-width or initial charges')
        record_preservation(mesh,link,mapped,endpoints,reference,mp.mpf(report['frozen_fit_tolerance']),
                            report['cases'][name],report,output)
        return
    state,fit = frozen_input(work)
    tolerance = mp.mpf(fit['tolerance'])
    result = dict(meshes=MESHES,half_width=str(adm.HALF_WIDTH),working_digits=mp.mp.dps,
                  frozen_fit_tolerance=str(tolerance),frozen_phase_error=fit['maximum_residual'],
                  initial_charges=reference['charge_reference'],cases={})
    if case == 'local':
        local_refinement(archive,work,state,reference,tolerance,output,result,checkpoint)
        return
    if fixtures.exists():
        faces,shared,samples64,samples128 = load(fixtures)
    else:
        print('Loading the archived fine true ADM face action',flush=True)
        faces = load(archive/'refinement15-128-paired4-faces.pkl')
        cuts = radial_cuts(128,reference['boundary_panels'],True)
        order = reference['order']
        samples64 = hessian_samples(64,cuts,order)
        inner = faces[0]
        physical = mul(samples64.T,inner.tensor_samples)
        shared = adm.stack(physical,inner.compact_lapse[inner.compact_lapse.rows-2:,:])
        samples128 = hessian_samples(128,cuts,order)
        agreement = mp.norm(mul(samples128.T,inner.tensor_samples)-inner.compact_lapse[:samples128.cols,:])
        if agreement > mp.mpf('1e-38'):
            raise ArithmeticError(f'The original compact Hessian quadrature did not replay: {agreement}')
        save(fixtures,(faces,shared,samples64,samples128))
    print('Available independent compact lapse tests and original face action',flush=True)
    inner,outer = faces
    result['cases']['fine_native'] = dict(ward=ward_checks(inner,inner.compact_lapse),
        spline_image=image_defect(samples128,inner.tensor_samples,inner.compact_lapse[:samples128.cols,:].T))
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    if case == 'tests':
        fine = phase_lift_only(get_link(archive,128,'paired4'))
        native,endpoints = load_frozen(work,128,'paired4',state)
        q,p,_ = edges_of_phase(fine)
        lift = fine.comparison_geometry[1]
        modified = replace(inner,compact_lapse=shared)
        common = dict(ward=ward_checks(inner,shared),
            spline_image=image_defect(samples64,inner.tensor_samples,shared[:samples64.cols,:].T),
            compact_metric=normalized_constraint_residual(shared,mul(lift,native[:q,:])[:inner.mass.rows,:]),
            compact_momentum=normalized_constraint_residual(shared,mul(lift,native[p:p+q,:])[:inner.mass.rows,:]))
        common['ward_gate'] = ward_gate(common['ward'],result['cases']['fine_native']['ward'],cutoff)
        result['cases']['fine_common_tests'] = common
        output.write_text(json.dumps(result,indent=2)+'\n')
        if not common['ward_gate']['compatible']:
            return
        modified,outer = strip_samples(modified),strip_samples(outer)
        del faces,inner,samples64,samples128
        print('Reassembling the fine link with common compact tests only',flush=True)
        link = assemble_control(modified,outer,reference,cutoff)
        mapped,embedded = covariant_embed(fine,link,None,native)
        common['embedding'] = embedded
        if embedding_gate(embedded,tolerance):
            record_preservation(128,link,mapped,endpoints,reference,tolerance,common,result,output,checkpoint)
        else:
            common['blocked_at'] = 'frozen_phase_embedding'
    else:
        print('Loading the original coarse tensor chart',flush=True)
        coarse = get_link(archive,64,'paired4')
        old = coarse.comparison_geometry[0][0]
        coarse_cuts,fine_cuts = (radial_cuts(n,reference['boundary_panels'],True) for n in MESHES)
        fine_hessians = inner.compact_lapse[:samples128.cols,:]
        cross = sampled_face_overlap(old,inner.tensor_samples,coarse_cuts,fine_cuts,reference['order'])
        result['donor_screen_binary64'] = donor_screen(cross,adm.as_double(fine_hessians.T))
        output.write_text(json.dumps(result,indent=2)+'\n')
        projection,transfer_error = face_embedding(old,inner.tensor_samples,
                                                     coarse_cuts,fine_cuts,reference['order'])
        if transfer_error > mp.mpf('1e-18'):
            result['cases']['coarse_donor_trial'] = dict(
                blocked_at='whole_chart_transfer',raw_transfer=as_report(transfer_error))
            output.write_text(json.dumps(result,indent=2)+'\n')
            return
        count = 2
        enriched,singular = add_hessian_directions(projection,fine_hessians,count)
        baseline = projected_face(inner,projection,shared)
        enriched_face = projected_face(inner,enriched,shared)
        result['cases']['coarse_original_tensors'] = dict(ward=ward_checks(baseline,baseline.compact_lapse),
            fine_spline_image=image_defect(samples128,baseline.tensor_samples,mul(samples128.T,baseline.tensor_samples).T),
            shared_spline_image=image_defect(samples64,baseline.tensor_samples,baseline.compact_lapse[:samples64.cols,:].T))
        new = dict(ward=ward_checks(enriched_face,enriched_face.compact_lapse),basis_dimension=enriched.cols,
                   singular_values=singular,raw_transfer=as_report(transfer_error),
                   fine_spline_image=image_defect(samples128,enriched_face.tensor_samples,
                                                   mul(samples128.T,enriched_face.tensor_samples).T),
                   shared_spline_image=image_defect(samples64,enriched_face.tensor_samples,
                                                    enriched_face.compact_lapse[:samples64.cols,:].T))
        result['cases']['coarse_enriched_tensors'] = new
        new['ward_gate'] = ward_gate(new['ward'],result['cases']['coarse_original_tensors']['ward'],cutoff)
        output.write_text(json.dumps(result,indent=2)+'\n')
        if not new['ward_gate']['compatible']:
            return
        # Retain the original compact smearing family on the coarse mesh.
        coarse_samples = coarse.comparison_geometry[0][1]
        outer_projection,outer_error = face_embedding(coarse_samples,outer.tensor_samples,
                            radial_cuts(64,reference['boundary_panels'],False),
                            radial_cuts(128,reference['boundary_panels'],False),reference['order'])
        if outer_error > mp.mpf('1e-18'):
            raise ArithmeticError('The raw outer chart failed the nested transfer gate')
        matrix = adm.diagonal(mul(enriched.T,projection),mp.eye(1),outer_projection,mp.eye(1))
        coarse = phase_lift_only(coarse)
        enriched_face,outer = strip_samples(enriched_face),strip_samples(outer)
        del faces,inner,old,coarse_samples,baseline,samples64,samples128
        print('Reassembling the coarse link with two added Hessian directions only',flush=True)
        link = assemble_control(enriched_face,outer,reference,cutoff)
        native,endpoints = load_frozen(work,64,'paired4',state)
        mapped,embedded = covariant_embed(coarse,link,matrix,native)
        new['embedding'] = embedded
        if embedding_gate(embedded,tolerance):
            record_preservation(64,link,mapped,endpoints,reference,tolerance,new,result,output,checkpoint)
        else:
            new['blocked_at'] = 'frozen_phase_embedding'
    output.write_text(json.dumps(result,indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case',choices=('native','tests','tensors','local','local-ward','resume'))
    parser.add_argument('--archive',type=Path)
    parser.add_argument('--work',type=Path)
    parser.add_argument('--fixtures',type=Path,help='Cache of the fine face action for the tests and donor controls')
    parser.add_argument('--link-checkpoint',type=Path,help='Save or resume the reassembled link and embedded phase')
    parser.add_argument('--certified-products',action='store_true',
                        help='Use interval-certified products with exact rounding and integer fallback')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if args.case == 'local-ward':
        reference = json.loads(REFERENCE.read_text())
        with mp.workdps(52):
            result = [local_hessian_ward(reference,order) for order in (20,reference['order'])]
        args.output.write_text(json.dumps(result,indent=2)+'\n')
        return
    if args.case == 'resume' and args.link_checkpoint is None:
        parser.error('resume requires --link-checkpoint')
    if args.case != 'resume' and (args.work is None or (args.case != 'native' and args.archive is None)):
        parser.error('--work is required and the modified time-link controls also require --archive')
    if args.case in ('tests','tensors') and args.fixtures is None:
        parser.error('--fixtures is required for the fine-test and donor controls')
    gc.disable()
    try:
        products = adm.certified_ball_products() if args.certified_products else nullcontext()
        with mp.workdps(52),products:
            evaluate(args.archive,args.work,args.output,args.fixtures,args.case,args.link_checkpoint)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
