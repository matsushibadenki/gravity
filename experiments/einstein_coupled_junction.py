"""Refine the ADM junction tensor and its proper lapse and shift tests together."""

import argparse
from dataclasses import replace
import json
from pathlib import Path

import mpmath as mp
import numpy as np

import einstein_compact_link_precision as adm
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, REFERENCE, as_report, assemble_fixed_link, edges_of_phase, fixed_charge_reference, gauge_frame,
    horizontal, increment, master_components, mode_trace, mul, norms, orthogonal_columns,
    packet_tangency, project_off, replay, replay_report,
)
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, face_breakpoints, gauss_nodes, transfer_tensor_samples


VARIANTS = {
    'baseline': (None, 0, False),
    'radial': ('radial', 0, False),
    'tensor2': (None, 2, False),
    'tensor4': (None, 4, False),
    'lapse4': (None, 4, ('lapse',)),
    'shift4': (None, 4, ('shift',)),
    'paired2': (None, 2, True),
    'paired4': (None, 4, True),
}


def project_junction_multiplier_tests(faces,reference,subdivisions):
    """Project the proper lapse and shift tests onto the frozen collar tensors."""
    if subdivisions < 4 or subdivisions%4:
        raise ValueError('The local multiplier subdivision count must be a positive multiple of four')
    boundary_panels,order = (reference[key] for key in ('boundary_panels','order'))
    original = adm.junction_smearings(boundary_panels,4)
    refined = adm.junction_smearings(boundary_panels,subdivisions)
    nodes,weights = gauss_nodes(order,mp.mp.prec)
    updated,audits = [],{}
    for inner,face in zip((True,False),faces):
        native = face_breakpoints(reference['panels'],boundary_panels,inner)
        cell = adm.junction_cell_edges(boundary_panels,4,inner)
        first,last = (native.index(end)*order for end in (cell[0],cell[-1]))
        points = (len(native)-1)*order
        sampler = face.tensor_samples
        if sampler.rows != len(ANGULAR_WEIGHTS)*points:
            raise ValueError('The frozen tensor sampler does not use the four-subdivision native rule')
        local = adm.stack(*(sampler[k*points+first:k*points+last,:] for k in range(len(ANGULAR_WEIGHTS))))
        outside = adm.stack(*(part for k in range(len(ANGULAR_WEIGHTS)) for part in (
            sampler[k*points:k*points+first,:],sampler[k*points+last:(k+1)*points,:])))
        cuts = sorted({r for r in native if cell[0] <= r <= cell[-1]}
                      |set(adm.junction_cell_edges(boundary_panels,subdivisions,inner)))
        source = [r for r in native if cell[0] <= r <= cell[-1]]
        weighted = transfer_tensor_samples(local,source,cuts,order,order)
        columns = sampler.cols
        weighted = adm.stack(*(weighted[:,k*columns:(k+1)*columns] for k in range(len(ANGULAR_WEIGHTS))))
        rule = adm.radial_rule(cuts,nodes,weights)
        roots = np.array([r*mp.sqrt(mp.mpf(4)/5*angular*w) for angular in ANGULAR_WEIGHTS for r,w in rule],
                         dtype=object)

        def project(tests, *, audit_rank=False):
            lapse,shift = [],[]
            for r,_ in rule:
                normals,vectors = tests(r*r)
                lapse.append(adm.lapse_tensor(r*r,*normals))
                shift.append(adm.shift_columns(r*r,*vectors)[:4])
            blocks = (adm.matrix(np.stack(values,axis=1).reshape(len(roots),-1)*roots[:,None])
                      for values in (lapse,shift))
            result = []
            for samples in blocks:
                projection = mul(weighted.T,samples)
                local_error = samples-mul(weighted,projection)
                outside_error = mul(outside,projection)
                relative_error = mp.sqrt(mp.norm(local_error)**2+mp.norm(outside_error)**2)/mp.norm(samples)
                audit = dict(relative_error=as_report(relative_error))
                if audit_rank:
                    # The shared test list also contains zero columns supported on the other face.
                    gram = mul(samples.T,samples)
                    active = [i for i in range(gram.rows) if gram[i,i]]
                    normalize = adm.whitener(mp.matrix([[gram[i,j] for j in active] for i in active]))
                    residual = mul(local_error.T,local_error)+mul(outside_error.T,outside_error)
                    gram = mp.matrix([[residual[i,j] for j in active] for i in active])
                    squared = mul(normalize.T,mul(gram,normalize))
                    cutoff = mp.mpf(reference['cutoffs']['primary'])**2
                    values = mp.eigsy((squared+squared.T)/2,eigvals_only=True)
                    retained = sum(value < cutoff for value in values)
                    audit.update(representable=retained,total=len(active),
                                 residual_cutoff=as_report(mp.sqrt(cutoff)),
                                 retained_bound=as_report(mp.sqrt(max(0,values[retained-1]))) if retained else None,
                                 lost_bound=as_report(mp.sqrt(values[retained])) if retained < len(active) else None)
                result.append((projection,audit))
            return result

        (old_lapse,_),(old_shift,_) = project(original)
        lapse_index = face.lapse.rows-original.lapse_count
        shift_index = face.shift.cols-original.shift_count
        errors = (mp.norm(old_lapse-face.lapse[lapse_index:,:].T),mp.norm(old_shift-face.shift[:,shift_index:]))
        if max(errors) > 100*mp.eps**mp.mpf('.6')*max(1,mp.norm(old_lapse),mp.norm(old_shift)):
            raise ArithmeticError('The common collar quadrature did not recover the original multiplier tests')
        (new_lapse,lapse_audit),(new_shift,shift_audit) = project(refined,audit_rank=subdivisions>4)
        lapse = adm.stack(face.lapse[:lapse_index,:],new_lapse.T)
        shift = horizontal(face.shift[:,:shift_index],new_shift)
        lapse_ward = mp.norm(mul(lapse,new_shift))
        spatial_ward = mp.norm(mul(face.spatial,new_shift))
        shift_norm = mp.norm(new_shift)
        audit = dict(original_projection_errors=list(map(as_report,errors)),tensor_modes=columns,
                     lapse_tests=new_lapse.cols,shift_tests=new_shift.cols,
                     junction_lapse_image_leak=lapse_audit['relative_error'],
                     junction_shift_image_leak=shift_audit['relative_error'],
                     lapse_image_rank=lapse_audit,shift_image_rank=shift_audit,
                     junction_shift_lapse_ward=as_report(lapse_ward),
                     junction_shift_spatial_ward=as_report(spatial_ward),
                     relative_shift_lapse_ward=as_report(lapse_ward/(mp.norm(lapse)*shift_norm)),
                     relative_shift_spatial_ward=as_report(spatial_ward/(mp.norm(face.spatial)*shift_norm)))
        name = 'inner' if inner else 'outer'
        audit['original_tests'] = {key:face.boundary_tests[key] for key in audit if key in face.boundary_tests}
        audits[name] = audit
        updated.append(replace(face,lapse=lapse,shift=shift,boundary_tests={**face.boundary_tests,**audit}))
    return updated,audits


def refine_junction_multiplier_space(faces,reference,subdivisions):
    """Rebuild the fixed-charge link after changing only the collar tests."""
    updated,audits = project_junction_multiplier_tests(faces,reference,subdivisions)
    cutoff = mp.mpf(reference['cutoffs']['primary'])
    tests = ('junction_lapse_image_leak','junction_shift_image_leak',
             'relative_shift_lapse_ward','relative_shift_spatial_ward')
    report = dict(tests=audits,subdivisions=subdivisions,cutoff=as_report(cutoff))
    if any(mp.mpf(audit[test]) > cutoff for audit in audits.values() for test in tests):
        report['blocked'] = 'The refined tests violate the frozen tensor image or the shift Ward identities'
        return None,report
    link = adm.assemble_link(updated,cutoff,attach_seam=True)
    fixed,preparation = fixed_charge_reference(link,reference)
    report['preparation'] = preparation
    return fixed,report


def embed_junction(base, refined, cutoff, *, face_transfer=None):
    """Embed the old tensor and explicit shift slots, then restrict the lapse tangent."""
    old, basis, old_lapse, old_compact, _ = base.comparison_geometry
    new, tangent, new_lapse, new_compact, _ = refined.comparison_geometry
    if face_transfer is None:
        if any(a.rows != b.rows for a,b in zip(old,new)):
            raise ArithmeticError('Both tensor charts must share quadrature nodes')
        maps = [mul(v.T,u) for u,v in zip(old,new)]
        errors = [mp.norm(u-mul(v,t)) for u,v,t in zip(old,new,maps)]
    else:
        maps,errors = face_transfer
    tensor = adm.diagonal(maps[0],mp.eye(1),maps[1],mp.eye(1))
    lifted = mul(tensor,basis)
    projected = mul(tangent.T,lifted)
    discarded = lifted-mul(tangent,projected)
    normals = adm.row_span(discarded,cutoff)[0]
    shared = adm.complement(normals)
    q,_,tail = edges_of_phase(base)
    fine_q,_,fine_tail = edges_of_phase(refined)
    if projected.cols != q or projected.rows != fine_q:
        raise ArithmeticError('The lapse tangent and native phase dimensions disagree')
    old_n = (base.identity.rows-tail)//2
    new_n = (refined.identity.rows-fine_tail)//2
    if new_n < old_n:
        raise ArithmeticError('The inherited explicit shifts are missing')
    shifts = mp.zeros(new_n,old_n)
    shifts[:old_n,:] = mp.eye(old_n)
    mapping = adm.diagonal(projected,mp.eye(6),projected,mp.eye(6),shifts,shifts)
    dropped = mp.zeros(normals.rows,base.identity.rows-q)
    q_rows = horizontal(normals,dropped)
    p_rows = mp.zeros(normals.rows,base.identity.rows)
    p_rows[:,q+6:q+6+q] = normals
    diagnostic = dict(
        face_embedding=list(map(as_report,errors)),
        coarse_lapse_intertwiner=as_report(mp.norm(mul(new_lapse[:old_lapse.rows,:],tensor)-old_lapse)),
        compact_lapse_intertwiner=as_report(mp.norm(mul(new_compact,tensor)-old_compact)),
        full_lapse_tangent_loss=as_report(mp.norm(discarded)),
        common_tangent_loss=as_report(mp.norm(mul(discarded,shared))),
        common_tangent_isometry=as_report(
            mp.norm(mul(shared.T,mul(mul(projected.T,projected)-mp.eye(q),shared)))),
        excluded_lapse_rank=normals.rows,
        added_shift_count=new_n-old_n,
        added_lapse_count=new_lapse.rows-old_lapse.rows,
    )
    canonical_normals = adm.stack(q_rows,p_rows) if normals.rows else mp.zeros(0,base.identity.rows)
    return mapping,canonical_normals,diagnostic


def native_increment(frame, stages, cutoff):
    coefficients = increment(stages,cutoff)
    velocities = mul(frame.push,mul(frame.flow,coefficients))
    whitener = adm.whitener(mul(velocities.T,velocities))
    return mul(velocities,whitener),mul(coefficients,whitener)


def weak_anchor(base_axes, radial_axes, radial_map):
    """Fix the baseline direction using the h-only comparison once per gauge."""
    overlap = mul(mul(radial_map,base_axes).T,radial_axes)
    values,rotation = mp.eigsy(mul(overlap,overlap.T))
    return mul(base_axes,rotation[:,0]),[as_report(mp.sqrt(max(0,x))) for x in values]


def track_anchor(base_axes, anchor, mapping, axes, coefficients):
    lifted = mul(mapping,anchor)
    overlap = mul(axes.T,lifted)
    projection = mp.norm(overlap)
    lift_norm = mp.norm(lifted)
    angles = mul(mul(mapping,base_axes).T,axes)
    principal = mp.eigsy(mul(angles,angles.T),eigvals_only=True)
    mode = mul(coefficients,overlap)
    return mode,dict(
        increment_rank=axes.cols,
        two_baseline_overlaps=[as_report(mp.sqrt(max(0,x))) for x in principal],
        weak_anchored_overlap=as_report(projection),
        weak_lapse_survival=as_report(lift_norm),
        weak_conditional_overlap=as_report(projection/lift_norm) if lift_norm else None,
    )


def momentum_covectors(link):
    q,p,_ = edges_of_phase(link)
    rows = mp.zeros(link.master_momentum_rows.rows,link.identity.rows)
    rows[:,p:p+q] = link.master_momentum_rows
    return rows


def fit_affine_rows(equations, targets, span, seed):
    """Correct a prepared packet in the resolved row space."""
    remaining = targets-mul(equations,seed)
    offsets,_ = adm.affine_offsets(equations,span,remaining)
    correction = mul(span.T,offsets)
    return seed+correction,mul(equations,correction)-remaining


def extend_joint_span(span, equations, cutoff):
    """Resolve weak rows in the quotient of the strong right and left spaces."""
    remainder = project_off(span,equations.T).T
    columns = mul(equations,span.T)
    scales = mp.diag([1/mp.norm(columns[:,i]) for i in range(columns.cols)])
    image = orthogonal_columns(mul(columns,scales)).T
    quotient = project_off(image,remainder)
    weak,discarded,retained = adm.row_span(quotient,cutoff)
    if weak.rows:
        weak = orthogonal_columns(project_off(span,weak.T)).T
        span = adm.stack(span,weak)
    return span,(discarded,retained)


def common_inherited(base, fine, old, new, embed, normals, cutoff, *, return_state=False):
    """Evaluate both new row sets on one affine tangent at fixed endpoints."""
    mapping = mul(fine.pull,mul(embed,base.push))
    old_native = mul(base.push,base.phase)
    q0,p0 = master_components(base.link,old_native)
    q_basis = orthogonal_columns(horizontal(q0[:,0],q0[:,2]))
    p_basis = orthogonal_columns(horizontal(p0[:,1],p0[:,3]))
    base_moments = mul(momentum_covectors(base.link),base.push)
    position = mul(q_basis.T,mul(base.link.master_field,base.push))
    probes = adm.stack(position,mul(p_basis.T,base_moments))
    fine_moments = mul(momentum_covectors(fine.link),mul(fine.push,mapping))
    both_moments = adm.stack(base_moments,fine_moments)
    targets_moments = adm.stack(p0,p0)
    normal_rows = mul(normals,base.push)
    inherited = adm.stack(old.inherited,mul(new.inherited,mapping))
    inherited_targets = adm.stack(old.offsets,new.offsets)
    endpoints = adm.stack(normal_rows,base.endpoint_rows,mul(fine.endpoint_rows,mapping))
    endpoint_targets = adm.stack(mp.zeros(normals.rows,4),base.endpoint_values,fine.endpoint_values)
    rows = adm.stack(inherited,endpoints)
    targets = adm.stack(inherited_targets,endpoint_targets)
    tangent = adm.row_span(rows,cutoff)[0]
    physical_rank = adm.row_span(project_off(tangent,probes.T).T,cutoff)[0].rows
    rows = adm.stack(rows,probes)
    targets = adm.stack(targets,mul(probes,base.phase))
    span = adm.row_span(rows,cutoff)[0]
    offsets,defect = adm.affine_offsets(rows,span,targets)
    candidate = base.phase+mul(span.T,offsets-mul(span,base.phase))
    refined_candidate = mul(mapping,candidate)
    q1,p1 = master_components(fine.link,mul(fine.push,refined_candidate))
    moment_equations = project_off(span,both_moments.T).T
    moment_span = adm.row_span(moment_equations,cutoff)[0]
    locked_rows = adm.stack(endpoints,probes,both_moments)
    locked_targets = adm.stack(endpoint_targets,mul(probes,base.phase),targets_moments)
    locked = adm.row_span(locked_rows,cutoff)[0]
    anchored,anchor_error = fit_affine_rows(locked_rows,locked_targets,locked,candidate)
    joint_rows = project_off(locked,inherited.T).T
    joint_span,discarded,retained = adm.row_span(joint_rows,cutoff)
    coarse_rank = locked.rows+joint_span.rows
    coarse_fit,_ = fit_affine_rows(inherited,inherited_targets,joint_span,anchored)
    joint_cutoff = max(min(cutoff,mp.mpf('1e-18')),
                       mp.eps**mp.mpf('.6')*max(1,mp.norm(joint_rows)))
    if discarded >= joint_cutoff and joint_cutoff < cutoff:
        joint_span,(discarded,retained) = extend_joint_span(joint_span,joint_rows,joint_cutoff)
    # Reapply the static projection before fitting so weak directions cannot move the endpoints.
    joint_span = orthogonal_columns(project_off(locked,joint_span.T)).T
    matched,_ = fit_affine_rows(inherited,inherited_targets,joint_span,anchored)
    refined_matched = mul(mapping,matched)
    q2,p2 = master_components(fine.link,mul(fine.push,refined_matched))
    report = dict(
        affine_defect=as_report(defect),
        inherited_rank=tangent.rows,
        accessible_master_rank=physical_rank,
        fixed_amplitude_defect=norms(mul(probes,candidate-base.phase)),
        displacement_shift=norms(q1-q0),
        momentum_shift=norms(p1-p0),
        coarse=norms(mul(old.new,candidate)-old.new_offsets),
        refined=norms(mul(new.new,refined_candidate)-new.new_offsets),
        all_weak_momentum=dict(
            additional_rank=moment_span.rows, affine_defect=as_report(mp.norm(anchor_error)),
            joint_rank=dict(initial=coarse_rank,resolved=locked.rows+joint_span.rows,
                            cutoff=as_report(joint_cutoff),
                            bounds=[as_report(discarded),as_report(retained)],
                            correction=norms(matched-coarse_fit),
                            initial_equation_error=norms(mul(rows,coarse_fit)-targets)),
            equation_error=norms(mul(rows,matched)-targets),
            moment_equation_error=norms(mul(both_moments,matched)-targets_moments),
            amplitude_error=norms(mul(probes,matched-base.phase)),
            displacement_shift=norms(q2-q0),momentum_shift=norms(p2-p0),
            coarse=norms(mul(old.new,matched)-old.new_offsets),
            refined=norms(mul(new.new,refined_matched)-new.new_offsets),
        ),
    )
    if return_state:
        return report,matched,mapping,adm.stack(locked,joint_span),joint_cutoff
    return report


def prepare_gauge(link, gauge, cutoffs, *, steps=6):
    primary,multiplier,row = (mp.mpf(cutoffs[k]) for k in ('primary','multiplier','row'))
    frame = gauge_frame(link,gauge,primary)
    return frame,replay(frame,multiplier,row,steps=steps)


def compare_gauge(baseline, radial_control, refined, gauge, cutoffs, *, trace=True):
    primary,multiplier = (mp.mpf(cutoffs[k]) for k in ('primary','multiplier'))
    base,old = baseline
    radial,control = radial_control
    fine,new = refined
    base_link,radial_link,refined_link = base.link,radial.link,fine.link
    print(f'{gauge}: embedding both canonical slots',flush=True)
    radial_mapping,_,_ = embed_junction(base_link,radial_link,primary)
    mapping,normals,coordinates = embed_junction(base_link,refined_link,primary)
    base_axes,_ = native_increment(base,old,multiplier)
    radial_axes,_ = native_increment(radial,control,multiplier)
    fine_axes,coefficients = native_increment(fine,new,multiplier)
    anchor,radial_overlaps = weak_anchor(base_axes,radial_axes,radial_mapping)
    mode,alignment = track_anchor(base_axes,anchor,mapping,fine_axes,coefficients)
    defects = coordinates['face_embedding']+[coordinates[key] for key in (
        'common_tangent_loss','common_tangent_isometry','coarse_lapse_intertwiner',
        'compact_lapse_intertwiner')]
    if max(map(mp.mpf,defects)) > primary:
        raise ArithmeticError('The coarse tensor trial does not embed on the common lapse tangent')
    initial_baseline = master_components(base_link,mul(base.push,base.phase))
    initial_refined = master_components(refined_link,mul(fine.push,fine.phase))
    initial_error = [norms(a-b) for a,b in zip(initial_baseline,initial_refined)]
    report = dict(coordinates=coordinates,radial_anchor_overlaps=radial_overlaps,
                  alignment=alignment,initial_master_difference=initial_error,
                  baseline=replay_report(base,old),refined=replay_report(fine,new))
    print(f'{gauge}: stage 6 {report["refined"][-1]} and alignment {alignment}',flush=True)
    report['same_inherited_data'] = common_inherited(base,fine,old[-1],new[-1],mapping,normals,primary)
    report['baseline_packet_tangency'] = packet_tangency(base,old,primary)
    report['refined_packet_tangency'] = packet_tangency(fine,new,primary)
    if trace and mp.norm(mode) > multiplier:
        unit_mode = mode/mp.norm(mode)
        report['tracked_mode'] = mode_trace(fine,new,unit_mode,multiplier,primary)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--variant',choices=VARIANTS,default='paired2')
    parser.add_argument('--gauge',choices=GAUGES,nargs='+',default=GAUGES)
    parser.add_argument('--panels',type=int)
    parser.add_argument('--order',type=int)
    parser.add_argument('--digits',type=int,default=52)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    reference = json.loads(REFERENCE.read_text())
    if args.panels is not None:
        reference['panels'] = args.panels
    if args.order is not None:
        reference['order'] = args.order
    if min(args.digits,reference['order'],reference['panels']) < 1:
        parser.error('Interior panels, working precision and Gauss order must be positive')
    with mp.workdps(args.digits):
        models = {}
        for name in dict.fromkeys(('baseline','radial',args.variant)):
            variant,subdivisions,matched = VARIANTS[name]
            models[name] = assemble_fixed_link(reference,variant,args.digits,subdivisions=subdivisions,
                                               shared_subdivisions=4,matched_tests=matched)
        base,radial,fine = (models[name][0] for name in ('baseline','radial',args.variant))
        report = {}
        cutoffs = reference['cutoffs']
        for gauge in args.gauge:
            print(f'{gauge}: replaying preservation conditions',flush=True)
            baseline = prepare_gauge(base,gauge,cutoffs)
            radial_control = prepare_gauge(radial,gauge,cutoffs,steps=6 if fine is radial else 2)
            refined = (baseline if fine is base else radial_control if fine is radial
                       else prepare_gauge(fine,gauge,cutoffs))
            report[gauge] = compare_gauge(baseline,radial_control,refined,gauge,cutoffs)
    result = {key:reference[key] for key in ('panels','boundary_panels','order','collar_half_width',
                                            'charge_reference','cutoffs')}
    result.update(digits=args.digits,variant=args.variant,phase_columns=PHASE_COLUMNS,
                  junction_tests=fine.junction_test_audits,preparation=models[args.variant][1],gauges=report)
    args.output.write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
