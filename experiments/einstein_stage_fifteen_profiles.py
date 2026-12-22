"""Compare the stage-fifteen momentum profiles at fixed charges and collar width."""

import argparse
from dataclasses import replace
from itertools import combinations
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import mpmath as mp

import einstein_common_junction_profile as profile
from einstein_coupled_junction import embed_junction, prepare_gauge, refine_junction_multiplier_space
from einstein_junction_correction_origin import momentum_kinetic_balance
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, REFERENCE, as_report, assemble_fixed_link, edges_of_phase, horizontal,
    master_components, mul, norms, project_off,
)
from einstein_junction_radial_norm import (
    COMPARISON_PANELS, momentum_update_profiles, radial_profile_difference, regional_norms,
)
from einstein_stage_fifteen_transport import compare_collar_grids, sample_collar_modes
from einstein_stage_fifteen_action_replay import save_local_checkpoint


def evaluate_stage_fifteen(charts, prepared, reference, cutoff, orders, *, trace=True):
    """Replay from the same native stage-fourteen state and sample both ADM charts."""
    (a,old),(b,new) = charts
    native_map,native,locked,native_rates = prepared
    mapping = mul(b.pull,mul(native_map,a.push))
    anchor = mul(a.pull,native)
    tolerance = 100*mp.eps**mp.mpf('.6')
    if mp.norm(project_off(locked,a.link.frames.T)) > tolerance:
        raise ArithmeticError('The locked tangent does not fix the native frame data')
    if mp.norm(project_off(locked,mul(locked,a.push).T)) > tolerance:
        raise ArithmeticError('The gauge map does not preserve the locked row space')
    rates = tuple(mul(frame.pull,ref) for frame,ref in zip((a,b),native_rates))
    previous,current = (old[13],new[13]),(old[14],new[14])
    transfer = {}
    for name,frame,stage,state,expected,rate in zip(
            ('baseline','refined'),(a,b),previous,(anchor,mul(mapping,anchor)),
            (native,mul(native_map,native)),rates):
        actual = mul(frame.push,state)
        _,_,tail = edges_of_phase(frame.link)
        charges = slice(tail-6,tail)
        fixed = frame.link.fixed_phase[charges,:]
        checks = profile.physical_rate_errors(frame,stage,profile.multiplier_model(frame,stage),rate,state)
        transfer[name] = dict(physical_input_difference=norms(actual-expected),
                              initial_charge_error=norms(actual[charges,:]-horizontal(fixed,fixed)),**checks)
        keys = ('physical_input_difference','initial_charge_error','endpoints','inherited_rows',
                'added_rows','full_displacement_rate','weak_momentum_rate')
        if max(mp.mpf(error) for key in keys for error in transfer[name][key]) > tolerance:
            raise ArithmeticError(f'The {name} stage-fourteen state fails the native input check')
    static,_,_ = profile.paired_stage_affine_fit(current,mapping,anchor,locked,cutoff)
    result,final,_ = profile.audit_stage_fifteen(
        a,b,previous,current,mapping,anchor,locked,rates,cutoff,return_state=True,
        origin_histories=(old[:15],new[:15]) if trace else None)
    if not result['pairing']['target_reached']:
        raise ArithmeticError('The common stage-fifteen pairing target was not attained')
    keys = ('endpoints','inherited_rows','added_rows','stage_fourteen_derivative_after_pairing',
            'displacement_change','momentum_change')
    if max(mp.mpf(error) for chart in result['charts'].values() for key in keys for error in chart[key]) > tolerance:
        raise ArithmeticError('The stage-fifteen correction does not preserve the locked physical data')
    affine,pairing = static-anchor,final-static
    samples = {}
    for name,frame,linear,restore in (('baseline',a,affine,pairing),
                                    ('refined',b,mul(mapping,affine),mul(mapping,pairing))):
        for order in orders:
            samples[name,order] = momentum_update_profiles(frame,linear,restore,reference,order)
    balance = {name:momentum_kinetic_balance(frame,stage,state,reference) for name,frame,stage,state in (
        ('baseline',a,current[0],anchor),('refined',b,current[1],mul(mapping,anchor)))}
    if max(mp.mpf(error) for check in balance.values() for error in check['kinetic_reconstruction']) > tolerance:
        raise ArithmeticError('The independently integrated kinetic regions do not reproduce the native action')
    return dict(input_transfer=transfer,stage_fifteen=result,momentum_kinetic_balance=balance),samples


def compare_profiles(first,second):
    regions,left = first
    if regions != second[0]:
        raise ValueError('The momentum profiles must share the same radial intervals')
    return {name:radial_profile_difference(values,second[1][name],regions) for name,values in left.items()}


def summarize_profiles(samples):
    """Measure gauge and mesh differences at each quadrature order independently."""
    result = {}
    for order in sorted({key[-1] for key in samples}):
        at_order = {key[:-1]:value for key,value in samples.items() if key[-1] == order}
        amplitudes = {
            f'{gauge}-{chart}-{n}':{name:regional_norms(value,regions) for name,value in blocks.items()}
            for (n,gauge,chart),(regions,blocks) in at_order.items()
        }
        differences = dict(gauge={},radial={},chart={})
        for (n,gauge,chart),(m,other,face) in combinations(sorted(at_order),2):
            first,second = at_order[n,gauge,chart],at_order[m,other,face]
            if gauge == other and chart == face:
                differences['radial'][f'{gauge}-{chart}-{n}-{m}'] = compare_profiles(first,second)
            elif n == m and chart == face:
                differences['gauge'][f'{chart}-{n}'] = compare_profiles(first,second)
            elif n == m and gauge == other:
                differences['chart'][f'{gauge}-{n}'] = compare_profiles(first,second)
        result[str(order)] = dict(amplitudes=amplitudes,**differences)
    return result


def evaluate_resolution(links,reference,orders,cutoff,*,coarse_input=None,transport=None,action_checkpoints=None):
    """Prepare one shared stage-fourteen state for the two gauge replays."""
    primary = mp.mpf(reference['cutoffs']['primary'])
    embed,normals,geometry = embed_junction(*links,primary)
    report = dict(geometry=geometry,gauges={})
    samples = {}
    if any(link.drift_parts for link in links):
        report['action_reconstruction'] = {}
        for name,link in zip(('baseline','refined'),links):
            if link.drift_parts:
                drift = sum((part for _,part in link.drift_parts),mp.zeros(link.identity.rows))
                report['action_reconstruction'][name] = as_report(mp.norm(drift-link.hamiltonian_drift))
    if coarse_input is not None:
        report['coarse_input_lapse_defect'] = norms(mul(normals,coarse_input[1]))
        report['coarse_input_compatibility'] = {}
    for gauge in GAUGES:
        charts = [prepare_gauge(link,gauge,reference['cutoffs'],steps=15) for link in links]
        if coarse_input is not None:
            report['coarse_input_compatibility'][gauge] = collar_input_compatibility(charts,embed,coarse_input[1])
        if gauge == 'average':
            prefix = profile.locked_prefix(*charts,(embed,normals),primary,cutoff)
            history,prepared = profile.audit_profile(*charts,prefix,cutoff,cutoff,stage_fourteen=True,
                                                      return_paired_state=True)
            if prepared is None:
                report['blocked_preparation'] = history
                return report,samples,None
            if coarse_input is not None:
                delta = prepared[1]-coarse_input[1]
                displacement,momentum = master_components(links[0],delta)
                report['baseline_anchor_change'] = dict(phase=norms(delta),master_displacement=norms(displacement),
                                                        master_momentum=norms(momentum))
        try:
            evaluated,sampled = evaluate_stage_fifteen(charts,prepared,reference,cutoff,orders)
        except ArithmeticError as error:
            report['gauges'][gauge] = dict(blocked=str(error))
            return report,samples,None
        report['gauges'][gauge] = evaluated
        samples.update({(gauge,*key):value for key,value in sampled.items()})
        if transport is not None:
            transport[gauge] = sample_collar_modes(charts,prepared,reference,cutoff,sampled)
        if action_checkpoints is not None:
            n = reference['panels']
            if gauge=='average':
                save_local_checkpoint(action_checkpoints/f'refinement15-{n}-paired4-stage14.pkl',prepared)
            for variant,(frame,history) in zip(('baseline','paired4'),charts):
                save_local_checkpoint(action_checkpoints/f'refinement15-{n}-{variant}-{gauge}-through15.pkl',
                                      (replace(frame,link=None),history))
            save_local_checkpoint(action_checkpoints/f'transport15-{n}-{gauge}.pkl',transport[gauge])
    return report,samples,prepared


def collar_input_compatibility(charts,embedding,native):
    """Measure the old input's defect in the refined affine constraint equations."""
    results = {}
    for name,(frame,history),physical in zip(('baseline','refined'),charts,(native,mul(embedding,native))):
        state = mul(frame.pull,physical)
        stage = history[13]
        results[name] = dict(inherited=norms(mul(stage.inherited,state)-stage.offsets),
                             stage_fourteen=norms(mul(stage.new,state)-stage.new_offsets),
                             endpoints=norms(mul(frame.endpoint_rows,state)-frame.endpoint_values))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panels',nargs='+',type=int,default=COMPARISON_PANELS)
    parser.add_argument('--orders',nargs='+',type=int,default=(24,32))
    parser.add_argument('--trace-collar',action='store_true',help='Split the final ADM derivative by action term')
    parser.add_argument('--collar-test-subdivisions',type=int,
                        help='Refine only the lapse and shift trial functions on the finest verified radial grid')
    parser.add_argument('--transport-collar',action='store_true',
                        help='Separate the stage-fifteen drive and response on two fixed-collar grids')
    parser.add_argument('--action-checkpoints',type=Path,
                        help='Export trusted local inputs for the original-action replay')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if min(args.orders) < 1 or min(args.panels) < 1:
        parser.error('The radial panel counts and comparison quadrature orders must be positive')
    if args.collar_test_subdivisions is not None and (
            args.collar_test_subdivisions <= 4 or args.collar_test_subdivisions%4):
        parser.error('The collar refinement must be a multiple of four greater than four')
    if args.transport_collar and len(set(args.panels)) != 2:
        parser.error('Collar transport requires two distinct exterior panel counts')
    if args.action_checkpoints is not None:
        if not args.transport_collar or 24 not in args.orders:
            parser.error('Action checkpoints require collar transport and comparison order 24')
        args.action_checkpoints.mkdir(parents=True,exist_ok=True)
    reference = json.loads(REFERENCE.read_text())
    if reference['collar_half_width'] != str(profile.adm.HALF_WIDTH):
        raise ValueError('The charge reference and ADM collar must use the same proper half-width')
    digits = 52
    with mp.workdps(digits):
        cutoff = mp.mpf('1e-18')
        data = {key:reference[key] for key in ('boundary_panels','collar_half_width','charge_reference','cutoffs')}
        data.update(native_order=28,digits=digits,phase_columns=PHASE_COLUMNS,panels={})
        panels_set = sorted(set(args.panels))
        samples = {}
        transported = {}
        finest = None

        def checkpoint():
            data['profile_comparisons'] = summarize_profiles(samples)
            with NamedTemporaryFile(mode='w',dir=args.output.parent,delete=False,encoding='utf-8') as stream:
                json.dump(data,stream,indent=2)
                stream.write('\n')
            Path(stream.name).replace(args.output)

        for panels in panels_set:
            reference.update(panels=panels,order=28,comparison_panels=panels_set)
            models = [assemble_fixed_link(reference,None,digits,subdivisions=pieces,shared_subdivisions=4,
                                          matched_tests=bool(pieces),trace_collar=args.trace_collar,
                                          return_faces=bool(pieces and args.collar_test_subdivisions))
                      for pieces in (0,4)]
            links = tuple(model[0] for model in models)
            transport = {} if args.transport_collar else None
            if args.action_checkpoints is not None:
                for variant,model in zip(('baseline','paired4'),models):
                    save_local_checkpoint(args.action_checkpoints/f'refinement15-{panels}-{variant}-link.pkl',
                                          model[:2])
            grid,sampled,prepared = evaluate_resolution(links,reference,args.orders,cutoff,transport=transport,
                                                      action_checkpoints=args.action_checkpoints)
            grid.update(grid.pop('gauges'))
            data['panels'][str(panels)] = grid
            samples.update({(panels,*key):value for key,value in sampled.items()})
            if prepared is not None and args.collar_test_subdivisions:
                finest = panels,links[0],models[1][2],prepared,sampled
            if args.transport_collar:
                transported[panels] = transport
                if len(transported) == 2:
                    if any(set(model) != set(GAUGES) for model in transported.values()):
                        data['collar_transport'] = dict(blocked='The common stage-fifteen state was not verified in both gauges')
                    else:
                        data['collar_transport'] = compare_collar_grids(*(transported[n] for n in panels_set))
            checkpoint()

        if finest is not None:
            panels,baseline,faces,coarse_input,coarse_samples = finest
            reference['panels'] = panels
            tested,projection = refine_junction_multiplier_space(faces,reference,args.collar_test_subdivisions)
            control = dict(panels=panels,projection=projection)
            if tested is not None:
                comparison,sampled,_ = evaluate_resolution((baseline,tested),reference,args.orders,cutoff,
                                                         coarse_input=coarse_input)
                control.update(comparison,profile_differences={
                    '-'.join(map(str,key)):compare_profiles(coarse_samples[key],value)
                    for key,value in sampled.items()})
            data['collar_test_refinement'] = control
            checkpoint()


if __name__ == '__main__':
    main()
