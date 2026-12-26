"""Separate the finite-mesh ADM response and bulk pairing effects on one frozen phase."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp

from einstein_coupled_junction import fit_affine_rows
from einstein_stage_fifteen_fixed_state import common_samples, recover_native
from einstein_stage_fifteen_nested import (
    ANGULAR_WEIGHTS, CHARTS, GAUGES, REFERENCE, adm, as_report, edges_of_phase,
    fit_native_preservation_rows, fits_at_fixed_pairing, get_chain, get_link, horizontal,
    load, mul, norms, pairing_rows, phase_geometry, project_off,
    radial_cuts, state_pairs,
)


PROFILE_NAMES = ('matched', 'sequential', 'simultaneous')
TERM_NAMES = ('row', 'tangent', 'scale')


def simultaneous_pairing(link, state, target, locked, cutoff):
    """Use the least-norm Newton step across all packet columns at each iteration."""
    pairs = tuple(combinations(range(state.cols), 2))
    current = state.copy()
    history = []
    tolerance = mp.eps**mp.mpf('.85')*max(1, mp.norm(target))
    for _ in range(7):
        defect = target-state_pairs(link,current)
        if mp.norm(defect) <= tolerance:
            return current,history
        covectors = project_off(locked,pairing_rows(link,current).T).T
        jacobian = mp.zeros(len(pairs),current.rows*current.cols)
        for k,(i,j) in enumerate(pairs):
            jacobian[k,i*state.rows:(i+1)*state.rows] = -covectors[j,:]
            jacobian[k,j*state.rows:(j+1)*state.rows] = covectors[i,:]
        span,_,_ = adm.row_span(jacobian,cutoff)
        rhs = mp.matrix([defect[i,j] for i,j in pairs])
        solution,residual = fit_affine_rows(jacobian,rhs,span,mp.zeros(jacobian.cols,1))
        step = horizontal(*(solution[i*state.rows:(i+1)*state.rows,:] for i in range(state.cols)))
        trial = current+project_off(locked,step)
        after = mp.norm(target-state_pairs(link,trial))
        if after >= mp.norm(defect):
            break
        history.append(dict(rank=span.rows, residual=as_report(mp.norm(residual)), defect=as_report(after)))
        current = trial
    raise ArithmeticError('The simultaneous pairing did not reach the working-precision target')


def native_response_input(archive, work, mesh, state):
    """Load the native baseline chart, frozen phase and matched constraint map."""
    path = archive/f'refinement15-{mesh}-paired4-stage14.pkl'
    if not path.exists():
        path = archive/f'stage15-origin-input-{mesh}-average.pkl'
    matched_map,_,locked,*_ = load(path)
    mapping,*_ = load(work/f'problem-{mesh}-baseline.pkl')
    frozen = mul(mapping,state)
    del mapping
    link = phase_geometry(get_link(archive,mesh,'baseline'))
    link.identity = SimpleNamespace(rows=frozen.rows)
    return link,frozen,matched_map,locked


def native_response_rows(archive, work, mesh, gauge, reference, matched_map):
    rows,targets = [],[]
    for chart in CHARTS:
        frame,(_,stage) = get_chain(archive,work,mesh,chart,gauge,reference)
        row = stage.new if gauge == 'average' else mul(stage.new,frame.pull)
        rows.append(row if chart == 'baseline' else mul(row,matched_map))
        targets.append(stage.new_offsets)
        del frame,stage
    return adm.stack(*rows),adm.stack(*targets)


def even_momentum_drive(equations, rhs, baseline, tangent):
    """Normalize the matched row and factor its even-momentum response."""
    row = equations[1:2,:].T
    drive = (rhs[1:2,:]-mul(row.T,baseline))[0,3]
    if not drive:
        raise ArithmeticError('The even momentum drive vanished')
    projected_norm = mp.norm(project_off(tangent,row))
    row_norm = mp.norm(row)
    return mp.sign(drive)*row/row_norm,abs(drive)*row_norm/projected_norm**2,projected_norm


def native_models(archive, work, mesh, state, reference, cutoff):
    """Replay both gauges on the same prepared phase, then vary only the pairing solver."""
    link,frozen,matched_map,locked = native_response_input(archive,work,mesh,state)
    target = state_pairs(link,frozen)
    models = {}
    for gauge in GAUGES:
        equations,rhs = native_response_rows(archive,work,mesh,gauge,reference,matched_map)
        both,baseline,affine = fit_native_preservation_rows(locked,frozen,equations,rhs,cutoff)
        sequential,_,_ = fits_at_fixed_pairing(link,affine.copy(),target,both,cutoff)
        simultaneous,history = simultaneous_pairing(link,affine,target,both,cutoff)
        tangent = both[:both.rows-1,:]
        direction,scale,size = even_momentum_drive(equations,rhs,baseline,tangent)
        matched = affine-baseline
        expected = scale*project_off(tangent,direction)
        if mp.norm(expected-matched[:,3:4]) > mp.mpf('1e-40'):
            raise ArithmeticError('The row and tangent did not reconstruct the affine response')
        methods = {'sequential':sequential,'simultaneous':simultaneous}
        checks = {}
        for name,restored in methods.items():
            checks[name] = dict(pairing=as_report(mp.norm(state_pairs(link,restored)-target)),
                                phase_update=norms(restored-affine),
                                phase_update_total=as_report(mp.norm(restored-affine)),
                                locked_change=norms(mul(locked,restored-frozen)),
                                preservation_error=norms(mul(equations,restored)-rhs))
            limits = [checks[name]['pairing'],*checks[name]['locked_change'],*checks[name]['preservation_error']]
            if max(map(mp.mpf,limits)) > mp.mpf('1e-35'):
                raise ArithmeticError('Pairing recovery changed a locked equation')
        models[gauge] = SimpleNamespace(
            direction=direction, tangent=tangent, scale=scale,
            profiles=horizontal(matched[:,3],(sequential-frozen)[:,3],(simultaneous-frozen)[:,3]),
            report=dict(projected_row_norm=as_report(size), input_scale=as_report(scale),
                        affine_pairing_defect=as_report(mp.norm(state_pairs(link,affine)-target)),
                        checks=checks, simultaneous_iterations=history),
        )
        print(f'{mesh} panels, {gauge}: replayed both pairing methods',flush=True)
    return link,models


def transport_row(source, target, row, source_ref, target_ref, unions, order):
    """Apply the adjoint of the target sampler to a source canonical covector."""
    q,p,_ = edges_of_phase(source)
    samplers,lift,*_ = source.comparison_geometry
    fields = mul(lift,horizontal(row[:q,:],row[p:p+q,:]))
    edges = (fields[samplers[0].cols:samplers[0].cols+1,:],fields[fields.rows-1:,:])
    auxiliary = adm.stack(row[q:p,:],row[p+q:,:])
    values = common_samples(source,row,source_ref,unions,order)
    pulled,_ = recover_native(target,values,target_ref,unions,order,edges,auxiliary)
    return pulled


def split_response(coarse, fine, fine_in_coarse, coarse_in_fine):
    """Use midpoint identities for the row, projector and scalar differences."""
    average_scale = (coarse.scale+fine.scale)/2
    half_scale_change = (fine.scale-coarse.scale)/2
    a,b = coarse.direction,fine.direction
    project_a = lambda v: project_off(coarse.tangent,v)
    project_b = lambda v: project_off(fine.tangent,v)
    return (
        horizontal(average_scale*project_a(fine_in_coarse-a)/2,
                   -average_scale*project_a(fine_in_coarse+a)/2,
                   half_scale_change*project_a(a)),
        horizontal(average_scale*project_b(b-coarse_in_fine)/2,
                   average_scale*project_b(b+coarse_in_fine)/2,
                   half_scale_change*project_b(b)),
    )


def momentum_vector(faces, width, column):
    return adm.stack(*(face[:,(2*k+1)*width+column]
                       for face in faces for k in range(len(ANGULAR_WEIGHTS))))


def angular_trace_band(faces, union, order, width, column):
    lo,hi = Fraction(1,4),Fraction(1,2)
    if lo not in union or hi not in union:
        raise ValueError('The common quadrature must resolve both angular-trace band edges')
    return adm.stack(*(faces[0][order*i:order*(i+1),5*width+column]
                       for i,(a,b) in enumerate(zip(union,union[1:]))
                       if lo <= a and b <= hi))


def term_budget(gap, terms):
    denominator = mp.fdot(gap,gap)
    if not denominator:
        raise ArithmeticError('No profile gap for this response decomposition')
    closure = mp.norm(sum(terms,mp.zeros(gap.rows,1))-gap)/mp.sqrt(denominator)
    return dict(norm=as_report(mp.sqrt(denominator)), closure=as_report(closure),
                terms={name:dict(norm_ratio=as_report(mp.norm(term)/mp.sqrt(denominator)),
                                 signed_share=as_report(mp.fdot(gap,term)/denominator))
                       for name,term in zip(TERM_NAMES,terms)})


def evaluate(archive, work, path, cutoff):
    reference = json.loads(REFERENCE.read_text())
    state,_,_,fit = load(work/'shared-state.pkl')
    if not {64,128}.issubset(fit['panels']) or tuple(fit['charts']) != CHARTS:
        raise ValueError('The frozen phase must cover both finest meshes and both collar charts')
    meshes = (64,128)
    unions = tuple(sorted(set().union(*(radial_cuts(n,reference['boundary_panels'],inner) for n in meshes)))
                   for inner in (True,False))
    refs = [dict(reference,panels=n) for n in meshes]
    (base,coarse),(refined,fine) = [native_models(archive,work,n,state,reference,cutoff) for n in meshes]
    report = dict(working_digits=mp.mp.dps, rank_cutoff=str(cutoff), half_width=str(adm.HALF_WIDTH),
                  meshes=meshes, frozen_phase_fit=fit, gauges={})
    samples = {}
    for gauge in GAUGES:
        a,b = coarse[gauge],fine[gauge]
        a_in_b = transport_row(base,refined,a.direction,*refs,unions,reference['order'])
        b_in_a = transport_row(refined,base,b.direction,*refs[::-1],unions,reference['order'])
        adjoint_error = abs(mp.fdot(a.direction,b_in_a)-mp.fdot(b.direction,a_in_b))
        if adjoint_error > mp.mpf('1e-40'):
            raise ArithmeticError('The two transfers are not adjoints in the physical norm')
        terms_a,terms_b = split_response(a,b,b_in_a,a_in_b)
        gauge_report = dict(meshes={64:a.report,128:b.report},
                            row_overlap=as_report(mp.fdot(b.direction,a_in_b)),
                            transport_adjoint_error=as_report(adjoint_error), quadratures={})
        for order in (24,32):
            fields_a = common_samples(base,horizontal(a.profiles,terms_a),refs[0],unions,order)
            fields_b = common_samples(refined,horizontal(b.profiles,terms_b),refs[1],unions,order)
            gap = tuple(y-x for x,y in zip(fields_a,fields_b))
            # The coarse contribution to each term already carries its sign.
            terms = tuple(x+y for x,y in zip(fields_a,fields_b))
            width = len(PROFILE_NAMES)+len(TERM_NAMES)
            vectors = [momentum_vector(gap,width,j) for j in range(len(PROFILE_NAMES))]
            whole = term_budget(vectors[0],[momentum_vector(terms,width,j)
                                          for j in range(len(PROFILE_NAMES),width)])
            band = angular_trace_band(gap,unions[0],order,width,0)
            localized = term_budget(band,[angular_trace_band(terms,unions[0],order,width,j)
                                         for j in range(len(PROFILE_NAMES),width)])
            if max(mp.mpf(whole['closure']),mp.mpf(localized['closure'])) > mp.mpf('1e-30'):
                raise ArithmeticError('The projected response budgets did not reconstruct the gap')
            gauge_report['quadratures'][order] = dict(
                profile_gaps={name:as_report(mp.norm(value)/mp.norm(momentum_vector(fields_b,width,j)))
                              for j,(name,value) in enumerate(zip(PROFILE_NAMES,vectors))},
                budgets=dict(all_momentum=whole,angular_trace_inner_band=localized),
                band_fraction=as_report(mp.fdot(band,band)/mp.fdot(vectors[0],vectors[0])),
            )
            if order == 24:
                samples[gauge] = tuple(tuple(momentum_vector(f,width,j) for j in range(len(PROFILE_NAMES)))
                                       for f in (fields_a,fields_b))
        report['gauges'][gauge] = gauge_report
        print(f'{gauge}: finished the common radial budgets',flush=True)
    report['gauge_difference'] = {
        n:{name:as_report(mp.norm(a-b)) for name,a,b in zip(PROFILE_NAMES,first,second)}
        for n,first,second in zip(meshes,samples['average'],samples['inner'])
    }
    path.write_text(json.dumps(report,indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--cutoff',default='1e-18')
    args = parser.parse_args()
    with mp.workdps(52):
        cutoff = mp.mpf(args.cutoff)
        if not 0 < cutoff < 1:
            parser.error('The rank cutoff must lie between zero and one')
        evaluate(args.archive,args.work,args.output,cutoff)


if __name__ == '__main__':
    main()
