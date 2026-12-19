"""Compare the stage-fifteen momentum profiles at fixed charges and collar width."""

import argparse
from itertools import combinations
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import mpmath as mp

import einstein_common_junction_profile as profile
from einstein_coupled_junction import embed_junction, prepare_gauge
from einstein_junction_correction_origin import momentum_kinetic_balance
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, REFERENCE, as_report, assemble_fixed_link, edges_of_phase, horizontal, mul, norms,
    project_off,
)
from einstein_junction_radial_norm import (
    COMPARISON_PANELS, momentum_update_profiles, radial_profile_difference, regional_norms,
)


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panels',nargs='+',type=int,choices=COMPARISON_PANELS,default=COMPARISON_PANELS)
    parser.add_argument('--orders',nargs='+',type=int,default=(24,32))
    parser.add_argument('--trace-collar',action='store_true',help='Split the final ADM derivative by action term')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if min(args.orders) < 1:
        parser.error('The comparison quadrature orders must be positive')
    reference = json.loads(REFERENCE.read_text())
    if reference['collar_half_width'] != str(profile.adm.HALF_WIDTH):
        raise ValueError('The charge reference and ADM collar must use the same proper half-width')
    digits = 52
    with mp.workdps(digits):
        cutoff = mp.mpf('1e-18')
        primary = mp.mpf(reference['cutoffs']['primary'])
        data = {key:reference[key] for key in ('boundary_panels','collar_half_width','charge_reference','cutoffs')}
        data.update(native_order=28,digits=digits,phase_columns=PHASE_COLUMNS,panels={})
        samples = {}
        for panels in sorted(set(args.panels)):
            reference.update(panels=panels,order=28)
            links = [assemble_fixed_link(reference,None,digits,subdivisions=pieces,shared_subdivisions=4,
                                         matched_tests=bool(pieces),trace_collar=args.trace_collar)[0]
                     for pieces in (0,4)]
            embed,normals,_ = embed_junction(*links,primary)
            grid = data['panels'][str(panels)] = {}
            if args.trace_collar:
                grid['action_reconstruction'] = {}
                for name,link in zip(('baseline','refined'),links):
                    drift = sum((part for _,part in link.drift_parts),mp.zeros(link.identity.rows))
                    grid['action_reconstruction'][name] = as_report(mp.norm(drift-link.hamiltonian_drift))
            for gauge in GAUGES:
                charts = [prepare_gauge(link,gauge,reference['cutoffs'],steps=15) for link in links]
                if gauge == 'average':
                    prefix = profile.locked_prefix(*charts,(embed,normals),primary,cutoff)
                    _,prepared = profile.audit_profile(*charts,prefix,cutoff,cutoff,stage_fourteen=True,
                                                        return_paired_state=True)
                report,sampled = evaluate_stage_fifteen(charts,prepared,reference,cutoff,args.orders)
                grid[gauge] = report
                samples.update({(panels,gauge,*key):value for key,value in sampled.items()})
            data['profile_comparisons'] = summarize_profiles(samples)
            with NamedTemporaryFile(mode='w',dir=args.output.parent,delete=False,encoding='utf-8') as checkpoint:
                json.dump(data,checkpoint,indent=2)
                checkpoint.write('\n')
            Path(checkpoint.name).replace(args.output)


if __name__ == '__main__':
    main()
