"""Test the full sampled master displacement rate on the common ADM junction."""

import argparse
from itertools import combinations
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import mpmath as mp
import numpy as np

import einstein_compact_link_precision as adm
from einstein_common_junction_momentum import (
    append_locked_rows, common_blocks, master_rate_probes, multiplier_model, stack_blocks,
)
from einstein_coupled_junction import (
    VARIANTS, embed_junction, extend_joint_span, fit_affine_rows, momentum_covectors, prepare_gauge,
)
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, REFERENCE, as_report, assemble_fixed_link, edges_of_phase, horizontal,
    master_components, mul, norms, orthogonal_columns, project_off,
)


def locked_prefix(base, fine, embedding, cutoff, weak_cutoff):
    """Build the affine stage-five state with the fixed data imposed first."""
    a,old = base
    b,new = fine
    mapping = mul(b.pull,mul(embedding[0],a.push))
    _,fixed,_,_ = common_blocks(a,b,old[:1],new[:1],*embedding)
    rows,targets = stack_blocks(fixed)
    rows = mul(rows,a.push)
    locked = adm.row_span(rows,cutoff)[0]
    anchor,_ = fit_affine_rows(rows,targets,locked,a.phase)
    inherited = adm.stack(old[5].inherited,mul(new[5].inherited,mapping))
    rhs = adm.stack(old[5].offsets,new[5].offsets)
    response = project_off(locked,inherited.T).T
    span,discarded,_ = adm.row_span(response,cutoff)
    if discarded >= weak_cutoff:
        span,_ = extend_joint_span(span,response,weak_cutoff)
    span = orthogonal_columns(project_off(locked,span.T)).T
    state,_ = fit_affine_rows(inherited,rhs,span,anchor)
    return state,adm.stack(locked,span),mapping,mul(embedding[1],a.push)


def seeded_span(rows, cutoff):
    """Use a binary64 seed for the strong rows and measure the discarded part in MP."""
    left,singular,_ = np.linalg.svd(adm.as_double(rows),full_matrices=False)
    floor = 8*np.finfo(float).eps*max(rows.rows,rows.cols)*max(singular,default=0.)
    count = np.count_nonzero(singular > max(floor,float(cutoff)))
    if not count:
        return mp.zeros(0,rows.cols),mp.norm(rows)
    coefficients = adm.matrix(left[:,:count].T/singular[:count,None])
    span = orthogonal_columns(mul(coefficients,rows).T).T
    return span,mp.norm(project_off(span,rows.T))


def unit_columns(values):
    normalized = mp.zeros(values.rows,values.cols)
    for i in range(values.cols):
        magnitude = mp.norm(values[:,i])
        if magnitude:
            normalized[:,i] = values[:,i]/magnitude
    return normalized


def fit_sampled_rate(response, residual, rtol, *, return_span=False):
    """Resolve the sampled response span before testing its affine right side."""
    scale = max(1,mp.norm(response))
    cutoff = rtol*scale
    strong_cutoff = max(rtol,mp.mpf('1e-10'))*scale
    span,discarded,retained = adm.row_span(response,strong_cutoff,tight_bounds=True)
    strong_rank = span.rows
    weak_bounds = None
    if discarded >= cutoff and strong_cutoff > cutoff:
        if span.rows:
            span,weak_bounds = extend_joint_span(span,response,cutoff)
        else:
            span,discarded,retained = adm.row_span(response,cutoff)
    change,_ = fit_affine_rows(response,-residual,span,mp.zeros(response.cols,residual.cols))
    leftover = residual+mul(response,change)
    witness = unit_columns(leftover)
    report = dict(rank=span.rows,strong_rank=strong_rank,
                  rank_bounds=[as_report(discarded),as_report(retained)],
                  weak_quotient_bounds=list(map(as_report,weak_bounds)) if weak_bounds else None,
                  cutoff=as_report(cutoff),residual=norms(leftover),
                  left_null_error=norms(mul(response.T,witness)))
    return (change,witness,report,span) if return_span else (change,witness,report)


def keep_sampled_rate(rows, targets, profile_rows, state, locked, cutoff):
    """Try the added ADM rows in the tangent that already preserves the fitted profile."""
    candidate,span,_ = append_locked_rows(rows,targets,locked,state,cutoff)
    step = candidate-state
    precision = 100*mp.eps**mp.mpf('.6')
    static_error = mp.norm(mul(rows,candidate)-targets)
    rate_error = mp.norm(mul(profile_rows,step))
    if (static_error > precision*max(1,mp.norm(rows)*mp.norm(candidate),mp.norm(targets))
            or rate_error > precision*max(1,mp.norm(profile_rows)*mp.norm(step))):
        return None
    return candidate,span


def bulk_pairing(frame, state):
    """Pull the bulk canonical pairing back to the four packet columns."""
    q,p,_ = edges_of_phase(frame.link)
    native = mul(frame.push,state)
    pair = mul(native[:q,:].T,native[p:p+q,:])
    return pair-pair.T


def pairing_covectors(frame, state):
    """Pair each supplied state with a variation in the last argument."""
    q,p,_ = edges_of_phase(frame.link)
    native = mul(frame.push,state)
    rows = mp.zeros(native.cols,native.rows)
    rows[:,:q] = -native[p:p+q,:].T
    rows[:,p:p+q] = native[:q,:].T
    return mul(rows,frame.push)


def restore_pairing(a, b, mapping, state, locked, profile_rows, cutoff, *, return_state=False, targets=None):
    """Try the prepared canonical pairing on the full rate-preserving tangent."""
    if targets is None:
        targets = bulk_pairing(a,a.phase),bulk_pairing(b,b.phase)
    candidate = state.copy()
    fits = []
    for column in range(1,state.cols):
        previous = candidate[:,:column]
        rows = adm.stack(pairing_covectors(a,previous),
                         mul(pairing_covectors(b,mul(mapping,previous)),mapping))
        rhs = adm.stack(*(target[:column,column] for target in targets))
        candidate[:,column],_,info = append_locked_rows(rows,rhs,locked,state[:,column],cutoff)
        fits.append(info)
    delta = candidate-state
    pairs = bulk_pairing(a,candidate),bulk_pairing(b,mul(mapping,candidate))
    report = dict(pairing_error=[as_report(mp.norm(value-target)) for value,target in zip(pairs,targets)],
                  correction=norms(delta), previously_locked_change=norms(mul(locked,delta)),
                  profile_change=norms(mul(profile_rows,delta)), column_fits=fits)
    return (candidate,report) if return_state else report


def restore_pairing_together(a, b, mapping, state, locked, targets, cutoff, *, iterations_limit=6):
    """Correct every column with the minimum-norm solution of the linearized pairing."""
    pairs = tuple(combinations(range(state.cols),2))
    candidate = state.copy()
    iterations = []

    def residuals(trial):
        defects = (targets[0]-bulk_pairing(a,trial),targets[1]-bulk_pairing(b,mul(mapping,trial)))
        return mp.matrix([defect[i,j] for defect in defects for i,j in pairs])

    remaining = residuals(candidate)
    tolerance = mp.eps**mp.mpf('.85')*max(1,*(mp.norm(target) for target in targets))
    for _ in range(iterations_limit):
        error = mp.norm(remaining)
        if error <= tolerance:
            break
        covectors = (pairing_covectors(a,candidate),mul(pairing_covectors(b,mul(mapping,candidate)),mapping))
        jacobian = mp.matrix(len(remaining),state.rows*state.cols)
        for group,rows in enumerate(covectors):
            tangent = project_off(locked,rows.T).T
            for index,(i,j) in enumerate(pairs,start=group*len(pairs)):
                jacobian[index,i*state.rows:(i+1)*state.rows] = -tangent[j,:]
                jacobian[index,j*state.rows:(j+1)*state.rows] = tangent[i,:]
        span,discarded,retained = adm.row_span(jacobian,cutoff)
        change,leftover = fit_affine_rows(jacobian,remaining,span,mp.zeros(jacobian.cols,1))
        delta = horizontal(*(change[i*state.rows:(i+1)*state.rows,:] for i in range(state.cols)))
        trial = candidate+project_off(locked,delta)
        after = residuals(trial)
        accepted = mp.norm(after) < error
        iterations.append(dict(rank=span.rows,bounds=list(map(as_report,(discarded,retained))),
                               before=as_report(error),after=as_report(mp.norm(after)),
                               linear_residual=as_report(mp.norm(leftover)),accepted=accepted))
        if not accepted:
            break
        candidate,remaining = trial,after
    return candidate,dict(iterations=iterations,target_reached=mp.norm(remaining)<=tolerance,
                          tolerance=as_report(tolerance))


def rate_action(frame, model, state):
    correction,drive,_ = model
    drift = mul(frame.drift,state)
    return drift-mul(correction,mul(drive,drift))


def physical_rate_errors(frame, stage, model, reference, state):
    """Sample the full master rate and check static and time-preservation equations."""
    velocity = rate_action(frame,model,state)
    displacement,momentum = master_components(frame.link,mul(frame.push,velocity-reference))
    return dict(full_displacement_rate=norms(displacement), weak_momentum_rate=norms(momentum),
                endpoints=norms(mul(frame.endpoint_rows,state)-frame.endpoint_values),
                inherited_rows=norms(mul(stage.inherited,state)-stage.offsets),
                added_rows=norms(mul(stage.new,state)-stage.new_offsets),
                time_preservation=norms(mul(stage.inherited,velocity)),
                bulk_pairing=as_report(mp.norm(bulk_pairing(frame,state)-bulk_pairing(frame,frame.phase))))


def audit_stage_eight(a, b, stages, mapping, profile_solution, profile_rows, models, references, cutoff,
                      *, return_state=False):
    """Continue the paired state and compare the two actual multiplier prescriptions."""
    first,locked = profile_solution
    paired_seven,pairing = restore_pairing(a,b,mapping,first,locked,profile_rows,cutoff,return_state=True)
    rows = adm.stack(stages[0].new,mul(stages[1].new,mapping))
    targets = adm.stack(*(stage.new_offsets for stage in stages))
    static,extended,fit = append_locked_rows(rows,targets,locked,paired_seven,cutoff)
    paired_eight,updated_pairing = restore_pairing(
        a,b,mapping,static,extended,profile_rows,cutoff,return_state=True)
    result = dict(stage_seven_pairing=pairing, stage_eight_rows=[stage.new.rows for stage in stages],
                  stage_eight_initial_residual=norms(mul(rows,paired_seven)-targets),
                  stage_eight_fit=fit, stage_eight_pairing=updated_pairing, charts={})
    chart_inputs = (
        ('baseline',a,stages[0],models[0],references[0],first,paired_seven,paired_eight),
        ('refined',b,stages[1],models[1],references[1],mul(mapping,first),
         mul(mapping,paired_seven),mul(mapping,paired_eight)),
    )
    for name,frame,stage,model,reference,unpaired,before,after in chart_inputs:
        next_model = multiplier_model(frame,stage)
        rate_change = rate_action(frame,model,before-unpaired)
        displacement,_ = master_components(frame.link,mul(frame.push,rate_change))
        _,initial_momentum = master_components(frame.link,mul(frame.push,frame.phase))
        _,final_momentum = master_components(frame.link,mul(frame.push,after))
        result['charts'][name] = dict(
            stage_seven_pairing_full_rate_change=norms(displacement),
            stage_seven_paired=physical_rate_errors(frame,stage,model,reference,before),
            stage_eight_previous_multiplier=physical_rate_errors(frame,stage,model,reference,after),
            stage_eight_updated_multiplier=physical_rate_errors(frame,stage,next_model,reference,after),
            initial_momentum_error=norms(final_momentum-initial_momentum),
            determined_multiplier_ranks=[model[0].cols,next_model[0].cols])
    return (result,paired_eight,extended) if return_state else result


def fixed_configuration(a,b,mapping,locked,cutoff):
    """Keep the existing bulk configuration while redistributing the pairing update."""
    q_a,_,_ = edges_of_phase(a.link)
    q_b,_,_ = edges_of_phase(b.link)
    rows = adm.stack(a.push[:q_a,:],mul(b.push[:q_b,:],mapping))
    tangent = project_off(locked,rows.T).T
    span,discarded = seeded_span(tangent,cutoff)
    strong_rank = span.rows
    weak_bounds = None
    if discarded >= cutoff:
        if span.rows:
            span,weak_bounds = extend_joint_span(span,tangent,cutoff)
        else:
            span = adm.row_span(tangent,cutoff)[0]
    span = orthogonal_columns(project_off(locked,span.T)).T
    return adm.stack(locked,span),dict(
        added_rank=span.rows,strong_rank=strong_rank,
        projection_residual=as_report(mp.norm(project_off(span,tangent.T))),
        weak_bounds=list(map(as_report,weak_bounds)) if weak_bounds is not None else None)


def sampled_configuration_space(a,b,mapping,locked,configuration,cutoff):
    """Resolve the two displacement samplers inside the configuration row space."""
    basis = configuration[locked.rows:,:]
    directions = (basis.T,mul(mapping,basis.T))
    samples = []
    for frame,variation in zip((a,b),directions):
        q,_,_ = edges_of_phase(frame.link)
        samples.append(mul(frame.link.master_field[:,:q],mul(frame.push[:q,:],variation)))
    response = adm.stack(*samples)
    span,discarded = seeded_span(response,cutoff)
    if discarded >= cutoff:
        if span.rows:
            span,_ = extend_joint_span(span,response,cutoff)
        else:
            span = adm.row_span(response,cutoff)[0]
    report = dict(added_rank=span.rows,
                  projection_residual=as_report(mp.norm(project_off(span,response.T))))
    return basis,response,span,report


def fixed_master_displacement(a,b,mapping,locked,configuration,cutoff):
    """Restrict only the sampled master displacement."""
    basis,_,span,report = sampled_configuration_space(a,b,mapping,locked,configuration,cutoff)
    return adm.stack(locked,mul(span,basis)),report


def match_master_input(a,b,mapping,static,locked,configuration,cutoff,displacement):
    """Fit prescribed sample values and lock their tangent for pairing restoration."""
    basis,response,span,report = sampled_configuration_space(a,b,mapping,locked,configuration,cutoff)
    current = [master_components(frame.link,mul(frame.push,state))[0]
               for frame,state in ((a,static),(b,mul(mapping,static)))]
    if any((sample.rows,sample.cols) != (displacement.rows,displacement.cols) for sample in current):
        raise ValueError('The shared displacement must have the same samples and packet columns in both charts')
    target = adm.stack(displacement,displacement)
    difference = target-adm.stack(*current)
    update,leftover = fit_affine_rows(response,difference,span,mp.zeros(basis.rows,static.cols))
    adjusted = static+mul(basis.T,update)
    tolerance = 100*mp.eps**mp.mpf('.6')*max(1,mp.norm(displacement))
    witness = unit_columns(leftover)
    report.update(target_tolerance=as_report(tolerance),mismatch_before=norms(difference),
                  best_linear_mismatch=norms(leftover),left_null_error=norms(mul(response.T,witness)),
                  witness_target_contraction=[as_report(mp.fdot(witness[:,i],difference[:,i]))
                                              for i in range(difference.cols)])
    return adjusted,adm.stack(locked,mul(span,basis)),tolerance,report


def stage_nine_diagnostics(a,b,stages,mapping,anchor,locked,references,candidate,pairing_targets,static,models):
    """Use native samplers and the updated multiplier model to verify one update."""
    report = dict(correction=norms(candidate-anchor), correction_norm=as_report(mp.norm(candidate-anchor)),
                  after_linear_fit=norms(candidate-static),
                  locked_change=norms(mul(locked,candidate-anchor)),charts={})
    for index,(name,frame,state,start) in enumerate((
            ('baseline',a,candidate,anchor),('refined',b,mul(mapping,candidate),mul(mapping,anchor)))):
        checks = physical_rate_errors(frame,stages[index],models[index],references[index],state)
        change = mul(frame.push,state-start)
        displacement,momentum = master_components(frame.link,change)
        checks.update(phase_change=norms(change), displacement_change=norms(displacement),
                      momentum_change=norms(momentum),
                      pairing_change=as_report(mp.norm(bulk_pairing(frame,state)-pairing_targets[index])))
        report['charts'][name] = checks
    return report


def audit_stage_nine(a, b, stages, mapping, anchor, locked, profile_rows, references, cutoff, *, sample_lock=False):
    """Compare ordered and simultaneous updates from the same paired stage-eight state."""
    rows = adm.stack(stages[0].new,mul(stages[1].new,mapping))
    rhs = adm.stack(*(stage.new_offsets for stage in stages))
    static,extended,fit = append_locked_rows(rows,rhs,locked,anchor,cutoff)
    pairing_targets = (bulk_pairing(a,anchor),bulk_pairing(b,mul(mapping,anchor)))
    ordered,ordered_report = restore_pairing(a,b,mapping,static,extended,profile_rows,cutoff,
                                             return_state=True,targets=pairing_targets)
    joint,joint_report = restore_pairing_together(a,b,mapping,static,extended,pairing_targets,cutoff)
    models = tuple(multiplier_model(frame,stage) for frame,stage in zip((a,b),stages))
    result = dict(added_rows=[stage.new.rows for stage in stages],linear_fit=fit,
                  anchor_residual=norms(mul(rows,anchor)-rhs),
                  determined_multiplier_ranks=[model[0].cols for model in models],
                  ordered=ordered_report,simultaneous=joint_report)
    for label,candidate in (('linear',static),('ordered',ordered),('simultaneous',joint)):
        result.setdefault(label,{}).update(stage_nine_diagnostics(
            a,b,stages,mapping,anchor,locked,references,candidate,pairing_targets,static,models))
    configuration = fixed_configuration(a,b,mapping,extended,cutoff)
    result['fixed_configuration'] = audit_fixed_configuration(
        a,b,stages,mapping,anchor,locked,references,cutoff,static=static,extended=extended,
        models=models,configuration=configuration)
    if sample_lock:
        result['fixed_master_displacement'] = audit_fixed_configuration(
            a,b,stages,mapping,anchor,locked,references,cutoff,static=static,extended=extended,
            models=models,configuration=configuration,sample_only=True)
    return result


def audit_fixed_configuration(a,b,stages,mapping,anchor,locked,references,cutoff,
                              *,static=None,extended=None,models=None,configuration=None,sample_only=False,
                              return_state=False,physical_target=None):
    """Compare updates that also fix the bulk configuration or its master displacement."""
    if static is None:
        rows = adm.stack(stages[0].new,mul(stages[1].new,mapping))
        rhs = adm.stack(*(stage.new_offsets for stage in stages))
        static,extended,_ = append_locked_rows(rows,rhs,locked,anchor,cutoff)
    if models is None:
        models = tuple(multiplier_model(frame,stage) for frame,stage in zip((a,b),stages))
    if configuration is None:
        configuration = fixed_configuration(a,b,mapping,extended,cutoff)
    configuration,lock_report = configuration
    if physical_target is not None:
        displacement,pairing = physical_target
        full_configuration = configuration
        static,configuration,tolerance,lock_report = match_master_input(
            a,b,mapping,static,extended,configuration,cutoff,displacement)
        targets = pairing,pairing
    else:
        targets = bulk_pairing(a,anchor),bulk_pairing(b,mul(mapping,anchor))
    if sample_only and physical_target is None:
        configuration,lock_report = fixed_master_displacement(a,b,mapping,extended,configuration,cutoff)
    joint,info = restore_pairing_together(a,b,mapping,static,configuration,targets,cutoff,
                                         iterations_limit=6 if sample_only else 1)
    sampled_pairing = None
    if physical_target is not None and not info['target_reached']:
        # Locking the remaining configuration makes the pairing affine in momentum.
        sampled_pairing = info
        joint,info = restore_pairing_together(a,b,mapping,joint,full_configuration,targets,cutoff,
                                             iterations_limit=2)
    report = dict(configuration_lock=lock_report,**info,**stage_nine_diagnostics(
        a,b,stages,mapping,anchor,locked,references,joint,targets,static,models))
    if physical_target is not None:
        differences = {}
        for name,frame,state in (('baseline',a,joint),('refined',b,mul(mapping,joint))):
            sampled,_ = master_components(frame.link,mul(frame.push,state))
            differences[name] = sampled-displacement
        matched = max(map(mp.norm,differences.values())) <= tolerance
        report.update(common_input_matched=matched,
                      pairing_target_reached=report['target_reached'],
                      common_displacement_residual={k:norms(v) for k,v in differences.items()})
        if sampled_pairing is not None:
            report['sampled_pairing_before_configuration_lock'] = sampled_pairing
        report['target_reached'] = report['target_reached'] and matched
    return (report,joint,configuration) if return_state else report


def paired_stage_affine_fit(stages,mapping,anchor,locked,cutoff):
    rows = adm.stack(stages[0].new,mul(stages[1].new,mapping))
    targets = adm.stack(*(stage.new_offsets for stage in stages))
    static,extended,fit = append_locked_rows(rows,targets,locked,anchor,cutoff)
    return static,extended,dict(linear_fit=fit,anchor_residual=norms(mul(rows,anchor)-targets))


def audit_paired_stage(a,b,previous,stages,mapping,anchor,locked,references,cutoff,
                       *,previous_stage,return_state=False,radial_reference=None,origin_histories=None,
                       measure_pairing_radially=False):
    """Continue the displacement-preserving state and test the previous rows' velocity."""
    static,extended,fit = paired_stage_affine_fit(stages,mapping,anchor,locked,cutoff)
    pairing_targets = bulk_pairing(a,anchor),bulk_pairing(b,mul(mapping,anchor))
    candidate,pairing = restore_pairing_together(a,b,mapping,static,extended,pairing_targets,cutoff)
    models = tuple(multiplier_model(frame,stage) for frame,stage in zip((a,b),stages))
    report = stage_nine_diagnostics(
        a,b,stages,mapping,anchor,locked,references,candidate,pairing_targets,static,models)
    report.update(added_rows=[stage.new.rows for stage in stages],pairing=pairing,**fit,
                  determined_multiplier_ranks=[model[0].cols for model in models])
    if radial_reference is not None:
        from einstein_junction_radial_norm import affine_radial_report
        report['radial_affine'] = affine_radial_report(a,b,mapping,static-anchor,radial_reference)
        if measure_pairing_radially:
            report['radial_pairing'] = affine_radial_report(a,b,mapping,candidate-static,radial_reference)
    if origin_histories is not None:
        from einstein_junction_correction_origin import audit_correction_origin
        report['affine_origin'] = audit_correction_origin(a,b,origin_histories,mapping,anchor,locked,static-anchor,cutoff)
    chart_states = ((anchor,static,candidate),
                    (mul(mapping,anchor),mul(mapping,static),mul(mapping,candidate)))
    for name,frame,prior,stage,model,(start,affine,final) in zip(
            ('baseline','refined'),(a,b),previous,stages,models,chart_states):
        old_model = multiplier_model(frame,prior)
        checks = report['charts'][name]
        velocity = rate_action(frame,model,horizontal(start,affine,final))
        derivative = mul(prior.new,velocity)
        width = final.cols
        checks.update({
            f'{previous_stage}_rows':norms(mul(prior.new,final)-prior.new_offsets),
            f'{previous_stage}_derivative_at_anchor':norms(derivative[:,:width]),
            f'{previous_stage}_derivative_after_linear_fit':norms(derivative[:,width:2*width]),
            f'{previous_stage}_derivative_after_pairing':norms(derivative[:,2*width:]),
            f'{previous_stage}_derivative_with_previous_multipliers':norms(
                mul(prior.new,rate_action(frame,old_model,final))),
            'added_row_rank_bounds':list(map(as_report,stage.row_bounds)),
        })
    return (report,candidate,extended) if return_state else report


def audit_stage_ten(a,b,previous,stages,mapping,anchor,locked,references,cutoff,*,return_state=False,
                    radial_reference=None,origin_histories=None):
    return audit_paired_stage(a,b,previous,stages,mapping,anchor,locked,references,cutoff,
                              previous_stage='stage_nine',return_state=return_state,radial_reference=radial_reference,
                              origin_histories=origin_histories)


def audit_stage_eleven(a,b,previous,stages,mapping,anchor,locked,references,cutoff,*,return_state=False):
    return audit_paired_stage(a,b,previous,stages,mapping,anchor,locked,references,cutoff,
                              previous_stage='stage_ten',return_state=return_state)


def audit_stage_twelve(a,b,previous,stages,mapping,anchor,locked,references,cutoff,*,return_state=False):
    return audit_paired_stage(a,b,previous,stages,mapping,anchor,locked,references,cutoff,
                              previous_stage='stage_eleven',return_state=return_state)


def audit_stage_thirteen(a,b,previous,stages,mapping,anchor,locked,references,cutoff,*,return_state=False):
    return audit_paired_stage(a,b,previous,stages,mapping,anchor,locked,references,cutoff,
                              previous_stage='stage_twelve',return_state=return_state)


def audit_stage_fourteen(a,b,previous,stages,mapping,anchor,locked,references,cutoff,*,return_state=False):
    return audit_paired_stage(a,b,previous,stages,mapping,anchor,locked,references,cutoff,
                              previous_stage='stage_thirteen',return_state=return_state)


def audit_stage_fifteen(a,b,previous,stages,mapping,anchor,locked,references,cutoff,*,return_state=False,
                        radial_reference=None,origin_histories=None):
    return audit_paired_stage(a,b,previous,stages,mapping,anchor,locked,references,cutoff,
                              previous_stage='stage_fourteen',return_state=return_state,
                              radial_reference=radial_reference,measure_pairing_radially=True,
                              origin_histories=origin_histories)


def native_rate_terms(frame, model, reference, state, basis, witness):
    """Contract a profile witness with the native canonical drift and multiplier terms."""
    link = frame.link
    q,p,_ = edges_of_phase(link)
    native = mul(frame.push,state)
    native_drift = mul(link.hamiltonian_drift[:q,:],native)
    sample = link.master_field[:,:q]
    momentum_rate = mul(link.hamiltonian_drift[:q,p:p+q],native[p:p+q,:])
    null = link.null_velocity[:q,:]
    seam_velocity = mul(null,mul(null.T,native_drift))
    kinetic = project_off(null.T,momentum_rate)
    determined = mul(frame.push[:q,:],rate_action(frame,model,state))-native_drift
    target = mul(frame.push[:q,:],reference)
    terms = {'lapse_projected_kinetic':kinetic, 'legendre_null_seam':seam_velocity,
             'other_canonical_slots':native_drift-kinetic-seam_velocity,
             'determined_multipliers':determined, 'reference':-target}
    observed = {name:project_off(basis,mul(sample,value)) for name,value in terms.items()}
    contractions = {name:[as_report(mp.fdot(witness[:,i],term[:,i])) for i in range(state.cols)]
                    for name,term in observed.items()}
    _,tangent,lapse,compact,_ = link.comparison_geometry
    lifted = mul(tangent,kinetic)
    return dict(witness_contractions=contractions, norms={k:norms(v) for k,v in observed.items()},
                lapse_on_kinetic_rate=norms(mul(lapse,lifted)),
                compact_lapse_on_kinetic_rate=norms(mul(compact,lifted)))


def rate_covector(frame, model, basis, witness):
    q,_,_ = edges_of_phase(frame.link)
    sample_dual = mul(project_off(basis,witness).T,frame.link.master_field[:,:q])
    probes = mul(sample_dual,frame.push[:q,:])
    correction,drive,_ = model
    return mul(probes-mul(mul(probes,correction),drive),frame.drift)


def profile_operator(frame, model, reference):
    """Compress the independent sample image while preserving its Euclidean norm."""
    q,_,_ = edges_of_phase(frame.link)
    sample = frame.link.master_field[:,:q]
    expected = mul(sample,mul(frame.push[:q,:],reference))
    amplitudes = orthogonal_columns(horizontal(expected[:,1],expected[:,3])).T
    perpendicular = project_off(amplitudes,sample)
    # Certify the span of the sampler itself, independent of the constrained state.
    scale = max(1,mp.norm(perpendicular))
    cutoff = max(mp.mpf('1e-30'),mp.eps**mp.mpf('.6'))*scale
    samples = perpendicular.T
    basis,discarded = seeded_span(samples,cutoff)
    if discarded >= cutoff:
        if basis.rows:
            basis,_ = extend_joint_span(basis,samples,cutoff)
        else:
            basis = adm.row_span(samples,cutoff)[0]
    basis = orthogonal_columns(project_off(amplitudes,basis.T)).T
    compression_error = mp.norm(project_off(basis,perpendicular))
    probes = mul(mul(basis,sample),frame.push[:q,:])
    correction,drive,_ = model
    rows = mul(probes-mul(mul(probes,correction),drive),frame.drift)
    return rows,mul(basis,expected),amplitudes,basis,dict(rank=basis.rows, sampler_error=as_report(compression_error))


def hard_row_trace(blocks, locked, gradient, delta):
    """Lift a sampled left witness to the original groups of hard affine rows."""
    rows = adm.stack(*(values for _,values in blocks))
    design = mul(rows,locked.T)
    target = mul(locked,gradient.T)
    weights = mul(design,mul(adm.inverse(mul(design.T,design)),target))
    reconstructed = mul(rows.T,weights)
    shifts = mul(rows,delta)
    contributions = {}
    start = 0
    for name,block in blocks:
        stop = start+block.rows
        contributions[name] = [as_report(mp.fdot(weights[start:stop,i],shifts[start:stop,i]))
                               for i in range(delta.cols)]
        start = stop
    return dict(covector_reconstruction=norms(reconstructed-gradient.T),
                source_contractions=contributions,
                reconstructed=[as_report(mp.fdot(reconstructed[:,i],delta[:,i])) for i in range(delta.cols)])


def audit_profile(base, fine, prefix, cutoff, rank_rtol, *, profile_stages=(5,6,7), match_pairing=False,
                  stage_eight=False,stage_nine=False,sample_lock=False,stage_ten=False,stage_eleven=False,
                  stage_twelve=False,stage_thirteen=False,stage_fourteen=False,radial_reference=None,
                  trace_stage_ten=False,stage_fifteen=False,stage_nine_target=None,save_stage_nine_input=False,
                  return_paired_state=False):
    """Test compatibility after each of stages five, six, and seven."""
    paired_stages = (
        ('stage_ten',audit_stage_ten),
        ('stage_eleven',audit_stage_eleven),
        ('stage_twelve',audit_stage_twelve),
        ('stage_thirteen',audit_stage_thirteen),
        ('stage_fourteen',audit_stage_fourteen),
        ('stage_fifteen',audit_stage_fifteen),
    )
    paired_steps = max((number for number,requested in enumerate(
        (stage_ten,stage_eleven,stage_twelve,stage_thirteen,stage_fourteen,stage_fifteen),start=1) if requested),default=0)
    a,old = base
    b,new = fine
    state,locked,mapping,common_normals = prefix
    chart_models = (multiplier_model(a,old[6]),multiplier_model(b,new[6]))
    coarse_rows,coarse_rhs,ref_a = master_rate_probes(a,old[6],model=chart_models[0])
    fine_rows,fine_rhs,ref_b = master_rate_probes(b,new[6],model=chart_models[1])
    rates = adm.stack(coarse_rows,mul(fine_rows,mapping))
    rate_rhs = adm.stack(coarse_rhs,fine_rhs)
    state,locked,rate_lock = append_locked_rows(rates,rate_rhs,locked,state,cutoff)
    print(f'  weak rate rank {rate_lock["added_rank"]}, compressing both profile samplers',flush=True)
    op_a,target_a,basis_a,compression_a,operator_a = profile_operator(a,chart_models[0],ref_a)
    op_b,target_b,basis_b,compression_b,operator_b = profile_operator(b,chart_models[1],ref_b)
    profile_rows = adm.stack(op_a,mul(op_b,mapping))
    profile_targets = adm.stack(target_a,target_b)
    print(f'  sample ranks {op_a.rows}/{op_b.rows}',flush=True)
    initial_q,momentum_targets = master_components(a.link,mul(a.push,a.phase))
    q_basis = orthogonal_columns(horizontal(initial_q[:,0],initial_q[:,2])).T
    q,_,_ = edges_of_phase(a.link)
    positions = mul(mul(q_basis,a.link.master_field[:,:q]),a.push[:q,:])
    blocks = [
        ('common_lapse',common_normals),
        ('endpoints',adm.stack(a.endpoint_rows,mul(b.endpoint_rows,mapping))),
        ('initial_displacement_amplitudes',positions),
        ('initial_momentum_moments',adm.stack(mul(momentum_covectors(a.link),a.push),
                                              mul(momentum_covectors(b.link),mul(b.push,mapping)))),
        ('primary',adm.stack(old[0].inherited,mul(new[0].inherited,mapping))),
        ('weak_rates',rates),
    ]
    for i in range(5):
        blocks.append((f'stage_{i+1}',adm.stack(old[i].new,mul(new[i].new,mapping))))
    checkpoints = {}
    profile_solution = None
    for number in (5,6,7):
        static = None
        continued = None
        if number > 5:
            old_row,new_row = old[number-1],new[number-1]
            rows = adm.stack(old_row.new,mul(new_row.new,mapping))
            targets = adm.stack(old_row.new_offsets,new_row.new_offsets)
            state,locked,static = append_locked_rows(rows,targets,locked,state,cutoff)
            blocks.append((f'stage_{number}',rows))
            if profile_solution is not None:
                continued = keep_sampled_rate(rows,targets,profile_rows,*profile_solution,cutoff)
        if number not in profile_stages:
            profile_solution = continued
            continue
        print(f'  stage {number}: {locked.rows} locked directions',flush=True)
        fine_state = mul(mapping,state)
        if continued is None:
            response = project_off(locked,profile_rows.T).T
            error = mul(profile_rows,state)-profile_targets
            change,witness,rank,span = fit_sampled_rate(response,error,rank_rtol,return_span=True)
            delta = project_off(locked,change)
            corrected = state+delta
            span = orthogonal_columns(project_off(locked,span.T)).T
            profile_solution = corrected,adm.stack(locked,span)
            rank['method'] = 'sampled_response_factorization'
        else:
            corrected,span = profile_solution = continued
            delta = corrected-state
            error = mul(profile_rows,corrected)-profile_targets
            witness = unit_columns(error)
            rank = dict(rank=span.rows-locked.rows,method='continued_in_profile_nullspace',
                        residual=norms(error),
                        left_null_error=norms(project_off(locked,mul(profile_rows.T,witness))))
        checkpoint = dict(tangent_dimension=locked.cols-locked.rows, static_residual_after=norms(mul(locked,delta)),
                          correction=norms(delta), weak_rate_residual_after=norms(mul(rates,corrected)-rate_rhs),
                          added_static_lock=static,
                          **rank)
        if (stage_nine or paired_steps) and not match_pairing:
            checkpoints[str(number)] = checkpoint
            continue
        left_a,left_b = mul(compression_a.T,witness[:op_a.rows,:]),mul(compression_b.T,witness[op_a.rows:,:])
        chart_data = (
            ('baseline',a,old[number-1],chart_models[0],ref_a,basis_a,compression_a,state,corrected,left_a),
            ('refined',b,new[number-1],chart_models[1],ref_b,basis_b,compression_b,fine_state,
             mul(mapping,corrected),left_b),
        )
        for name,frame,stage,model,reference,basis,compression,initial,final,left in chart_data:
            derivatives = rate_action(frame,model,horizontal(initial,final))-horizontal(reference,reference)
            qerr,perr = master_components(frame.link,mul(frame.push,derivatives))
            initial_error = project_off(basis,qerr[:,:state.cols])
            final_error = qerr[:,state.cols:]
            missed = project_off(compression,project_off(basis,final_error))
            _,momentum = master_components(frame.link,mul(frame.push,final))
            preservation = adm.stack(mul(stage.inherited,final)-stage.offsets,
                                     mul(stage.new,final)-stage.new_offsets)
            checkpoint[name] = dict(initial_profile_error=norms(initial_error), full_rate_error=norms(final_error),
                                    profile_compression_error=norms(missed),
                                    momentum_rate_error=norms(perr[:,state.cols:]),
                                    momentum_error=norms(momentum-momentum_targets),
                                    endpoint_error=norms(mul(frame.endpoint_rows,final)-frame.endpoint_values),
                                    preservation_error=norms(preservation),
                                    pairing_change=as_report(mp.norm(bulk_pairing(frame,final)-bulk_pairing(frame,initial))),
                                    pairing_change_from_prepared=as_report(mp.norm(bulk_pairing(frame,final)
                                                                                  -bulk_pairing(frame,frame.phase))),
                                    trace=native_rate_terms(frame,model,reference,final,basis,left))
            if number == 7:
                checkpoint[name]['initial_trace'] = native_rate_terms(frame,model,reference,initial,basis,
                                                                      unit_columns(initial_error))
        checkpoints[str(number)] = checkpoint
        print(f'  stage {number}: profile rank {rank["rank"]}, residual {rank["residual"]}',flush=True)
        if number == 7:
            gradient = rate_covector(a,chart_models[0],basis_a,left_a)
            gradient += mul(rate_covector(b,chart_models[1],basis_b,left_b),mapping)
            checkpoint['hard_row_witness'] = hard_row_trace(blocks,locked,gradient,corrected-a.phase)
            if match_pairing:
                checkpoint['pairing_attempt'] = restore_pairing(a,b,mapping,*profile_solution,profile_rows,cutoff)
    report = dict(rate_lock=rate_lock, sample_operators=dict(baseline=operator_a,refined=operator_b), stages=checkpoints)
    if trace_stage_ten:
        from einstein_junction_correction_origin import lapse_flux_overlap
        report['lapse_flux_overlap'] = lapse_flux_overlap(a,old[9],common_normals,cutoff)
    if stage_eight or stage_nine or paired_steps:
        print('  stage 8: continuing the paired state',flush=True)
        stage_eight_result = audit_stage_eight(a,b,(old[7],new[7]),mapping,profile_solution,profile_rows,
                                               chart_models,(ref_a,ref_b),cutoff,
                                               return_state=bool(stage_nine or paired_steps))
        if paired_steps:
            report['stage_eight'],anchor,locked = stage_eight_result
            prior = old[8],new[8]
            print('  stage 9: reconstructing the displacement-preserving state',flush=True)
            sampled,anchor,locked = audit_fixed_configuration(
                a,b,prior,mapping,anchor,locked,(ref_a,ref_b),cutoff,sample_only=True,return_state=True,
                physical_target=stage_nine_target)
            report['stage_nine'] = dict(fixed_master_displacement=sampled)
            if save_stage_nine_input and sampled['target_reached']:
                displacement,_ = master_components(a.link,mul(a.push,anchor))
                pairing = bulk_pairing(a,anchor)
                report['stage_nine_input'] = {
                    name:[[mp.nstr(value,mp.mp.dps+4) for value in row] for row in matrix.tolist()]
                    for name,matrix in (('displacement',displacement),('pairing',pairing))
                }
            previous_fit = sampled
            pairing = sampled
            for index,(key,audit) in enumerate(paired_stages[:paired_steps],start=9):
                row_residuals = (mp.mpf(value) for chart in previous_fit['charts'].values()
                                 for value in chart['added_rows'])
                if not pairing['target_reached'] or max(row_residuals,default=0) >= cutoff:
                    report[f'{key}_blocked'] = (
                        'The prescribed master displacement is incompatible with the retained tangent'
                        if previous_fit.get('common_input_matched') is False
                        else 'The previous state did not meet the affine and pairing targets')
                    break
                current = old[index],new[index]
                print(f'  stage {index+1}: continuing the paired state',flush=True)
                options = {}
                if index in (9,14):
                    options['radial_reference'] = radial_reference
                if index == 9:
                    options['origin_histories'] = (old[:10],new[:10]) if trace_stage_ten else None
                previous_fit,anchor,locked = audit(
                    a,b,prior,current,mapping,anchor,locked,(ref_a,ref_b),cutoff,return_state=True,**options)
                report[key] = previous_fit
                prior,pairing = current,previous_fit['pairing']
        elif stage_nine:
            report['stage_eight'],anchor,locked = stage_eight_result
            print('  stage 9: comparing the paired corrections',flush=True)
            report['stage_nine'] = audit_stage_nine(a,b,(old[8],new[8]),mapping,anchor,locked,profile_rows,
                                                   (ref_a,ref_b),cutoff,sample_lock=sample_lock)
        else:
            report['stage_eight'] = stage_eight_result
    if return_paired_state:
        if not paired_steps or paired_stages[paired_steps-1][0] not in report or not pairing['target_reached']:
            raise ArithmeticError('The requested paired preservation stage did not pass')
        return report,(mapping,anchor,locked,(ref_a,ref_b))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--variant',choices=('tensor4','lapse4','shift4','paired2','paired4'),default='paired4',
                        help='Choose the collar tensor and constraint test spaces')
    parser.add_argument('--panels',type=int,required=True)
    parser.add_argument('--order',type=int,default=28)
    parser.add_argument('--digits',type=int,default=52)
    parser.add_argument('--gauge',choices=GAUGES,nargs='+',default=GAUGES)
    parser.add_argument('--rank-rtol',default='1e-18')
    parser.add_argument('--match-pairing',action='store_true')
    parser.add_argument('--stage-eight',action='store_true')
    parser.add_argument('--stage-nine',action='store_true')
    parser.add_argument('--stage-ten',action='store_true',help='Continue the displacement-preserving fit through stage ten')
    parser.add_argument('--stage-eleven',action='store_true',
                        help='Continue the displacement-preserving fit through stage eleven')
    parser.add_argument('--stage-twelve',action='store_true',
                        help='Continue the displacement-preserving fit through stage twelve')
    parser.add_argument('--stage-thirteen',action='store_true',
                        help='Continue the displacement-preserving fit through stage thirteen')
    parser.add_argument('--stage-fourteen',action='store_true',
                        help='Continue the displacement-preserving fit through stage fourteen')
    parser.add_argument('--stage-fifteen',action='store_true',
                        help='Continue the displacement-preserving fit through stage fifteen')
    parser.add_argument('--radial-norm',action='store_true',
                        help='Measure stage-ten and stage-fifteen corrections on a common radial integration grid')
    parser.add_argument('--trace-stage-ten',action='store_true',
                        help='Trace the stage-ten affine correction to the original ADM equations')
    parser.add_argument('--stage-nine-input',type=Path,
                        help='Use the saved average-frame displacement and pairing as common stage-nine targets')
    parser.add_argument('--save-stage-nine-input',action='store_true',
                        help='Save the fitted displacement samples and pairing in the output report')
    parser.add_argument('--sample-lock',action='store_true',help='Also hold the sampled initial master displacement')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    paired_requested = any((args.stage_ten,args.stage_eleven,args.stage_twelve,args.stage_thirteen,
                            args.stage_fourteen,args.stage_fifteen))
    if args.sample_lock and not (args.stage_nine or paired_requested):
        parser.error('--sample-lock requires a stage from nine through fifteen')
    if any((args.radial_norm,args.trace_stage_ten,args.stage_nine_input,args.save_stage_nine_input)) and not paired_requested:
        parser.error('Stage-ten diagnostics require a stage from ten through fifteen')
    if args.save_stage_nine_input and 'average' not in args.gauge:
        parser.error('--save-stage-nine-input requires the average gauge')
    reference = json.loads(REFERENCE.read_text())
    reference.update(panels=args.panels,order=args.order)
    with mp.workdps(args.digits):
        stage_nine_target = None
        if args.stage_nine_input:
            saved = json.loads(args.stage_nine_input.read_text())
            sample_keys = ('panels','order','boundary_panels','collar_half_width','charge_reference')
            if any(saved.get(key) != reference[key] for key in sample_keys):
                parser.error('The shared input must use the same radial quadrature, collar and charges')
            if saved.get('phase_columns') != list(PHASE_COLUMNS):
                parser.error('The shared input must use the same packet columns')
            physical_input = saved.get('gauges',{}).get('average',{}).get('stage_nine_input')
            if physical_input is None:
                parser.error('The supplied report needs a saved average-frame stage-nine input')
            stage_nine_target = tuple(mp.matrix(physical_input[key]) for key in ('displacement','pairing'))
        rank_rtol = mp.mpf(args.rank_rtol)
        if not 0 < rank_rtol < 1:
            parser.error('The relative rank tolerance must be between zero and one')
        cutoff = mp.mpf(reference['cutoffs']['primary'])
        weak_cutoff = mp.mpf('1e-18')
        base,_ = assemble_fixed_link(reference,None,args.digits,shared_subdivisions=4)
        variant,pieces,matched = VARIANTS[args.variant]
        fine,_ = assemble_fixed_link(reference,variant,args.digits,subdivisions=pieces,
                                     shared_subdivisions=4,matched_tests=matched)
        embed,normals,geometry = embed_junction(base,fine,cutoff)
        data = {k:reference[k] for k in ('panels','boundary_panels','order','collar_half_width','charge_reference','cutoffs')}
        data.update(digits=args.digits,phase_columns=PHASE_COLUMNS,geometry=geometry,variant=args.variant,
                    rate_rank_rtol=args.rank_rtol,match_pairing=args.match_pairing,gauges={})
        for gauge in args.gauge:
            print(f'{gauge}: preparing common ADM profile',flush=True)
            steps = max(number for number,requested in (
                (7,True),(8,args.stage_eight),(9,args.stage_nine),(10,args.stage_ten),(11,args.stage_eleven),
                (12,args.stage_twelve),(13,args.stage_thirteen),(14,args.stage_fourteen),(15,args.stage_fifteen))
                        if requested)
            a,b = (prepare_gauge(link,gauge,reference['cutoffs'],steps=steps)
                   for link in (base,fine))
            prefix = locked_prefix(a,b,(embed,normals),cutoff,weak_cutoff)
            data['gauges'][gauge] = audit_profile(a,b,prefix,weak_cutoff,rank_rtol,
                                                 match_pairing=args.match_pairing,stage_eight=args.stage_eight,
                                                 stage_nine=args.stage_nine,sample_lock=args.sample_lock,
                                                 stage_ten=args.stage_ten,stage_eleven=args.stage_eleven,
                                                 stage_twelve=args.stage_twelve,stage_thirteen=args.stage_thirteen,
                                                 stage_fourteen=args.stage_fourteen,
                                                 stage_fifteen=args.stage_fifteen,
                                                 radial_reference=reference if args.radial_norm else None,
                                                 trace_stage_ten=args.trace_stage_ten,stage_nine_target=stage_nine_target,
                                                 save_stage_nine_input=args.save_stage_nine_input)
            with NamedTemporaryFile(mode='w',dir=args.output.parent,delete=False,encoding='utf-8') as checkpoint:
                json.dump(data,checkpoint,indent=2)
                checkpoint.write('\n')
            Path(checkpoint.name).replace(args.output)


if __name__ == '__main__':
    main()
