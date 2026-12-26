"""Trace a failed ADM preservation row into the compact lapse quotient."""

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
from einstein_compact_lapse_refinement import (
    REFERENCE, assemble_control, covariant_embed, embedding_gate, frozen_input, load_frozen,
    strip_samples, write_report,
)
from einstein_junction_correction_origin import matrix_report, preservation_surface
from einstein_junction_multiplier_modes import (
    FIXED_LINK_EDGES, GAUGES, as_report, edges_of_phase, gauge_frame, mul, norms, preservation_stages, project_off,
)
from einstein_stage_fifteen_action_replay import LocalCheckpointUnpickler
from einstein_stage_fifteen_nested import load, save


STAGE = 9


class ActionOnlyUnpickler(LocalCheckpointUnpickler):
    """Read the fixed-resolution face action without retaining tall sample maps."""

    def find_class(self, module, name):
        if (module,name) == ('einstein_stage_fifteen_action_replay','LocalCheckpointUnpickler.restore_matrix'):
            return self.restore_matrix
        return super().find_class(module,name)

    @staticmethod
    def restore_matrix(rows, cols, entries):
        if rows > 1024 and rows > cols:
            return None
        result = mp.matrix(rows,cols)
        result._matrix__data = entries
        return result


def compact_in_raw_chart(compact, raw_width):
    result = mp.zeros(compact.rows,raw_width)
    result[:,:compact.cols] = compact
    return result


def omitted_quotient(fine_rows, common_lift, cutoff):
    """Resolve the fine covectors on the common kinetic configuration tangent."""
    normalized = fine_rows.copy()
    scales = []
    for i in range(normalized.rows):
        scale = mp.norm(normalized[i,:]) or 1
        scales.append(scale)
        normalized[i,:] /= scale
    omitted = mul(normalized,common_lift)
    basis,discarded,retained = adm.row_span(omitted,cutoff,tight_bounds=True)
    if not basis.rows:
        raise ArithmeticError('The common tangent has no discarded fine lapse directions')
    design = mul(omitted,basis.T)
    dual = mul(adm.inverse(mul(design.T,design)),design.T)
    return omitted,basis,dual,scales,dict(rank=basis.rows,bounds=list(map(as_report,(discarded,retained))))


def phase_transfer(values, source, chart_map):
    """Transfer both canonical tensor slots and preserve every auxiliary slot."""
    q,p,_ = edges_of_phase(source)
    return adm.stack(mul(chart_map,values[:q,:]),values[q:p,:],
                     mul(chart_map,values[p:p+q,:]),values[p+q:,:])


def normal_contraction(parent, rates, omitted, basis, dual, q, p):
    """Resolve the contraction in the minimum-norm dual of the original tests."""
    regular = parent.copy()
    pieces = []
    coefficients = []
    for start in (0,p):
        slots = slice(start,start+q)
        response = mul(parent[:,slots],basis.T)
        weights = mul(response,dual)
        normal = mul(weights,omitted)
        samples = mul(omitted,rates[slots,:])
        pieces.append(mp.matrix([[weights[0,i]*samples[i,j] for j in range(rates.cols)]
                                  for i in range(omitted.rows)]))
        coefficients.append(weights)
        regular[:,slots] -= normal
    return pieces,coefficients,mul(regular,rates)


def discarded_spline_jumps():
    """Label the quotient by jumps of the fourth derivative at removed knots."""
    anchors = set(FIXED_LINK_EDGES[:-1])
    coarse,fine = (anchors|adm.compact_panel_edges(n,Fraction(0)) for n in (64,128))
    removed = sorted(fine-coarse)
    knots = adm.spline_knots(sorted(fine),4,3)
    rows = []
    for r in removed:
        s = adm.scalar(r*r)
        right = adm.spline_jet(knots,s,4,4,drop=4)[4]
        left = adm.spline_jet(knots,s,4,4,drop=4,left=True)[4]
        rows.append([*(right-left),0,0])  # Both analytic test functions are retained.
    return removed,knots,mp.matrix(rows)


def jump_dual(jumps, scales):
    """Represent the same lapse quotient in physical knot coordinates."""
    scaled = mul(jumps,mp.diag([mp.mpf(1)/scale for scale in scales]))
    for i in range(scaled.rows):
        scaled[i,:] /= mp.norm(scaled[i,:])
    inverse = adm.inverse(mul(scaled,scaled.T))
    dual = mul(inverse,scaled)
    return scaled,dual,as_report(mp.norm(mul(dual,scaled.T)-mp.eye(scaled.rows)))


def integrated_quotient(faces, shared):
    """Verify the removed knot coordinates on the integrated ADM lapse covectors."""
    ordinary = adm.ordinary_lapse_rows(faces)
    fine = compact_in_raw_chart(faces[0].compact_lapse,ordinary.cols)
    common = compact_in_raw_chart(shared,ordinary.cols)
    cutoff = mp.mpf('1e-12')
    retained,audit = adm.lapse_normal_span(ordinary,common,cutoff,tight_bounds=True)
    scales = [mp.norm(fine[i,:]) for i in range(fine.rows)]
    normalized = mul(mp.diag([1/scale for scale in scales]),fine)
    omitted = project_off(retained,normalized.T).T
    span,discarded,bound = adm.row_span(omitted,cutoff,tight_bounds=True)
    _,_,raw = discarded_spline_jumps()
    jumps,dual,jump_error = jump_dual(raw,scales)
    defect = omitted-mul(jumps.T,mul(dual,omitted))
    return dict(working_digits=mp.mp.dps,raw_tensor_dimension=fine.cols,ordinary_lapse_rank=audit['baseline_rank'],
                common_compact_rank=audit['added_rank'],omitted_integrated_rank=span.rows,
                omitted_bounds=list(map(as_report,(discarded,bound))),
                knot_image_reconstruction=as_report(mp.norm(defect)),
                relative_knot_image_reconstruction=as_report(mp.norm(defect)/mp.norm(omitted)),
                analytic_rows_in_quotient=as_report(mp.norm(omitted[omitted.rows-2:,:])),knot_dual_error=jump_error)


def preservation_parent(frame, stage, row):
    """Express a normalized preservation parent in native canonical coordinates."""
    return mul(mul(stage.lift[row:row+1,:],stage.inherited),frame.pull)


def trace_stage(frame, final_stage, frozen, native_frame, native_stage, native_frozen, source, chart_map,
                omitted, basis, dual, fine_knots, removed, jumps, knot_dual, expected, tolerance,
                *, row=0, orientation=1, keep_vectors=False):
    """Compare the same parent covector on common and restored-lapse velocities."""
    x = mul(frame.pull,frozen)
    x_native = mul(native_frame.pull,native_frozen)
    actual = mul(final_stage.new[row:row+1,:],x)-final_stage.new_offsets[row:row+1,:]
    sign = orientation if expected is None else mp.sign(actual[0,1])*mp.sign(expected[1])
    residual = sign*actual
    replay_error = None
    if expected is not None:
        if final_stage.new.rows != 1:
            raise ArithmeticError('Expected a single ninth-stage preservation row in the control')
        replay_error = mp.norm(mp.matrix(list(map(abs,residual.T)))-mp.matrix(expected))
        if replay_error > mp.mpf('1e-23'):
            raise ArithmeticError(f'The ninth-stage residual did not reproduce the recorded failure: {replay_error}')
    parent = sign*preservation_parent(frame,final_stage,row)
    native_errors = norms(mul(native_stage.new,x_native)-native_stage.new_offsets)
    native_prefix = norms(mul(native_stage.inherited,x_native)-native_stage.offsets)
    if max(map(mp.mpf,native_errors+native_prefix)) > tolerance:
        raise ArithmeticError('The restored lapse link did not preserve the archived frozen state')
    common_surface = preservation_surface(final_stage,x)
    native_surface = preservation_surface(native_stage,x_native)
    velocity,free = multiplier_velocity(frame,final_stage,common_surface)
    native_velocity,native_free = multiplier_velocity(native_frame,native_stage,native_surface)
    rates = mul(frame.push,velocity)
    restored = phase_transfer(mul(native_frame.push,native_velocity),source,chart_map)
    difference = rates-restored
    q,p,_ = edges_of_phase(frame.link)
    parts,weights,within = normal_contraction(parent,difference,omitted,basis,dual,q,p)
    outside = parts[0]+parts[1]
    omitted_total = mp.matrix([[mp.fsum(outside[:,i]) for i in range(outside.cols)]])
    restored_term = mul(parent,restored)
    closure = residual-(omitted_total+within+restored_term)
    if mp.norm(closure) > mp.mpf('1e-30'):
        raise ArithmeticError(f'The projected velocity did not reconstruct the preservation row: {mp.norm(closure)}')
    influences = sorted(range(outside.rows),key=lambda i: abs(outside[i,1]),reverse=True)
    strongest = [dict(fine_spline_index=i,support=[as_report(mp.sqrt(fine_knots[i+k])) for k in (0,5)],
                      metric=matrix_report(parts[0][i:i+1,:])[0],
                      momentum=matrix_report(parts[1][i:i+1,:])[0]) for i in influences[:8]]
    knot_terms = mp.zeros(len(removed),difference.cols)
    for weight,start in zip(weights,(0,p)):
        rates_by_knot = mul(knot_dual,mul(omitted,difference[start:start+q,:]))
        parent_by_knot = mul(weight,jumps.T)
        for i in range(len(removed)):
            knot_terms[i,:] += parent_by_knot[i]*rates_by_knot[i,:]
    knot_sum = mp.matrix([[mp.fsum(knot_terms[:,i]) for i in range(knot_terms.cols)]])
    knot_error = mp.norm(knot_sum-omitted_total)
    if knot_error > mp.mpf('1e-30'):
        raise ArithmeticError(f'The removed knots do not reconstruct the lapse-normal contribution: {knot_error}')
    largest_knots = sorted(range(len(removed)),key=lambda i: abs(knot_terms[i,1]),reverse=True)[:8]
    free_native = mul(frame.push,free)
    restored_free = phase_transfer(mul(native_frame.push,native_free),source,chart_map)
    free_omitted = sum((mul(weight,mul(omitted,free_native[start:start+q,:]))
                        for weight,start in zip(weights,(0,p))),mp.zeros(1,free.cols))
    report = dict(residual=matrix_report(residual)[0],
                native_stage_residual=native_errors,native_prefix_residual=native_prefix,
                surface_projection=norms(common_surface-x),native_surface_projection=norms(native_surface-x_native),
                omitted_normal=matrix_report(omitted_total)[0],within_restored_tangent=matrix_report(within)[0],
                restored_velocity=matrix_report(restored_term)[0],closure=norms(closure),
                free_multiplier_on_omitted_contraction=as_report(mp.norm(free_omitted)),
                free_multiplier_on_total=as_report(mp.norm(mul(parent,free_native))),
                restored_free_multiplier_on_parent=as_report(mp.norm(mul(parent,restored_free))),
                restored_velocity_lapse_residual=as_report(mp.norm(mul(omitted,restored[:q,:]))
                                                          +mp.norm(mul(omitted,restored[p:p+q,:]))),
                dominant_fine_splines=strongest,knot_reconstruction_error=as_report(knot_error),
                removed_knot_contributions={str(radius):list(map(as_report,row))
                                            for radius,row in zip(removed,knot_terms.tolist())},
                dominant_removed_knots=[dict(radius=str(removed[i]),contribution=matrix_report(knot_terms[i:i+1,:])[0])
                                        for i in largest_knots])
    if replay_error is not None:
        report['replay_error'] = as_report(replay_error)
    return (report,parent,rates) if keep_vectors else report


def compact_inputs(fixtures, cache):
    if cache.exists():
        return load(cache)
    with fixtures.open('rb') as stream:
        faces,shared,_,_ = ActionOnlyUnpickler(stream).load()
    if shared is None or any(face.mass is None or face.lapse is None for face in faces):
        raise ValueError('The face checkpoint is missing the ADM action blocks')
    result = tuple(map(strip_samples,faces)),shared
    del faces
    save(cache,result)
    return result


def evaluate(args):
    reference = json.loads(REFERENCE.read_text())
    historical = json.loads(args.record.read_text())
    expected = historical['cases']['fine_common_tests']['gauges']
    if (historical['half_width'] != str(adm.HALF_WIDTH) or historical['working_digits'] != mp.mp.dps
            or historical['initial_charges'] != reference['charge_reference']
            or any(expected[gauge]['blocked_at'] != STAGE for gauge in GAUGES)):
        raise ValueError('The historical control does not match the fixed ninth-stage failure')
    state,fit = frozen_input(args.work)
    archived_native,_ = load_frozen(args.work,128,'paired4',state)
    faces,shared = compact_inputs(args.fixtures,args.compact_inputs)
    ordinary = adm.ordinary_lapse_rows(faces)
    fine = compact_in_raw_chart(faces[0].compact_lapse,ordinary.cols)
    fine_lift,_ = adm.extend_lapse_span(ordinary,fine,mp.mpf('1e-12'))
    print('Reconstructed the native fine lapse tangent',flush=True)
    write_report(args.output,dict(progress='native_lapse_tangent',half_width=str(adm.HALF_WIDTH),
                                  initial_charges=reference['charge_reference'],stage=STAGE,
                                  native_lapse_tangent_dimension=fine_lift.cols))
    native_q = fine_lift.cols
    source = SimpleNamespace(comparison_geometry=(None,fine_lift),master_momentum_rows=mp.zeros(0,native_q),
                             charge_start=2*native_q+6)
    if args.link_checkpoint.exists():
        link = load(args.link_checkpoint)
    else:
        modified = replace(faces[0],compact_lapse=shared)
        link = assemble_control(modified,faces[1],reference,mp.mpf(reference['cutoffs']['primary']))
        save(args.link_checkpoint,link)
    del faces,shared
    lift = link.comparison_geometry[1]
    frozen,embedding = covariant_embed(source,link,None,archived_native)
    if not embedding_gate(embedding,mp.mpf(fit['tolerance'])):
        raise ArithmeticError(f'The reassembled frozen phase does not pass the embedding gate: {embedding}')
    chart_map = mul(lift.T,fine_lift)
    cutoff = mp.mpf('1e-12')
    omitted,basis,dual,scales,bounds = omitted_quotient(fine,lift,cutoff)
    dimension_loss = lift.cols-fine_lift.cols
    old_tangent_error = mp.norm(fine_lift-mul(lift,chart_map))
    quotient_overlap = mp.norm(mul(basis,chart_map))
    if bounds['rank'] != dimension_loss or max(old_tangent_error,quotient_overlap) > mp.mpf('1e-30'):
        raise ArithmeticError('The fine lapse quotient does not reconstruct the original tangent complement')
    removed,knots,jump_rows = discarded_spline_jumps()
    jumps,knot_dual,knot_error = jump_dual(jump_rows,scales)
    report = dict(half_width=str(adm.HALF_WIDTH),stage=STAGE,initial_charges=reference['charge_reference'],
                  embedding=embedding,omitted_quotient=bounds,old_tangent_error=as_report(old_tangent_error),
                  quotient_overlap=as_report(quotient_overlap),removed_knots=len(removed),
                  knot_dual_error=knot_error,gauges={})
    write_report(args.output,report)
    for gauge in GAUGES:
        native_frame,history = load(args.archive/f'refinement15-128-paired4-{gauge}-through15.pkl')
        native_stage = history[STAGE-1]
        del history
        frame = gauge_frame(link,gauge,mp.mpf(reference['cutoffs']['primary']))
        for common in preservation_stages(frame,mp.mpf(reference['cutoffs']['multiplier']),
                                          mp.mpf(reference['cutoffs']['row']),steps=STAGE):
            pass
        report['gauges'][gauge] = trace_stage(
            frame,common,frozen,native_frame,native_stage,archived_native,source,chart_map,
            omitted,basis,dual,knots,removed,jumps,knot_dual,
            list(map(mp.mpf,expected[gauge]['stages'][str(STAGE)]['residual'])),mp.mpf(fit['tolerance']),
        )
        write_report(args.output,report)
        print(f'{gauge}: traced the ninth preservation row',flush=True)
        del native_frame,native_stage,frame,common


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('fixtures','compact-inputs','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    for name in ('archive','work','link-checkpoint','record'):
        parser.add_argument('--'+name,type=Path)
    parser.add_argument('--geometry-only',action='store_true',help='Verify the removed-test quotient before dynamic replay')
    args = parser.parse_args()
    if not args.geometry_only and not all((args.archive,args.work,args.link_checkpoint,args.record)):
        parser.error('The dynamic trace requires --archive, --work, --link-checkpoint and --record')
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            if args.geometry_only:
                faces,shared = compact_inputs(args.fixtures,args.compact_inputs)
                write_report(args.output,integrated_quotient(faces,shared))
            else:
                evaluate(args)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
