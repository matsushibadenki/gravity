"""Compare signed ADM quadrature and grid changes in the even-packet collar update."""

import argparse
import json
from pathlib import Path

import mpmath as mp

from einstein_junction_correction_origin import normalized_contractions
from einstein_junction_multiplier_modes import as_report, horizontal, mul
from einstein_stage_fifteen_action_replay import load_local_checkpoint
from einstein_stage_fifteen_comparison import ARCHIVE


def kinetic_crosscheck(raw, reference):
    """Compare with the independently evaluated native momentum kinetic forms."""
    discrepancies = []
    for (panels,variant),record in raw.items():
        label = 'baseline' if variant=='baseline' else 'refined'
        for order in record['orders'].values():
            for gauge,case in order.items():
                old = reference['panels'][str(panels)]['gauges'][gauge]['momentum_kinetic_balance'][label]
                for i,column in enumerate((1,3)):
                    orientation = mp.sign(mp.mpf(case['original'][i])*mp.mpf(old['parent'][0][column]))
                    for region in ('collar','exterior','corner'):
                        expected = orientation*mp.mpf(old['terms'][region+'_kinetic'][0][column])
                        error = abs(mp.mpf(case['regions'][region]['kinetic'][i])-expected)
                        discrepancies.append(error)
    return dict(comparisons=len(discrepancies),max_absolute_difference=as_report(max(discrepancies)))


def maximum_replay_errors(raw):
    gauge_errors,reconstruction = [],[]
    for record in raw.values():
        for order in record['orders'].values():
            average,inner = order['average'],order['inner']
            for case in (average,inner):
                reconstruction.extend(abs(mp.mpf(v)) for v in case['reconstruction'])
            gauge_errors.extend(abs(mp.mpf(a)-mp.mpf(b)) for a,b in zip(average['seam'],inner['seam']))
            for face in average['faces']:
                for region,terms in average['faces'][face].items():
                    for name,values in terms.items():
                        others = inner['faces'][face][region][name]
                        gauge_errors.extend(abs(mp.mpf(a)-mp.mpf(b)) for a,b in zip(values,others))
    return dict(max_action_difference_between_gauges=as_report(max(gauge_errors)),
                max_original_row_reconstruction_error=as_report(max(reconstruction)))


def direct_control(raw, directory):
    """Compare native-sample integration with direct evaluations on the same grids."""
    errors = {}
    for (panels,variant),record in raw.items():
        path = directory/f'{panels}-{variant}.json'
        if not path.exists():
            continue
        direct = json.loads(path.read_text(encoding='utf-8'))
        if any(direct[key]!=record[key] for key in ('panels','variant','half_width','initial_charges')):
            raise ValueError('The direct control uses different physical data')
        error = mp.mpf(0)
        for order,by_gauge in record['orders'].items():
            for gauge,case in by_gauge.items():
                for face,regions in case['faces'].items():
                    for region,terms in regions.items():
                        for name,values in terms.items():
                            expected = direct['orders'][order][gauge]['faces'][face][region][name]
                            error = max(error,*(abs(mp.mpf(x)-mp.mpf(y)) for x,y in zip(values,expected)))
        errors[f'{panels}-{variant}'] = as_report(error)
    return errors


def budget(columns):
    """Measure cancellation of signed vectors without treating refinements as random draws."""
    first, second = columns
    a,b = mp.norm(first),mp.norm(second)
    return dict(norms=list(map(as_report,(a,b,mp.norm(first+second)))),
                cosine=as_report(mp.fdot(first,second)/(a*b)) if a*b else None,
                surviving_fraction=as_report(mp.norm(first+second)/(a+b)) if a+b else None)


def response(sample, original):
    """Map oriented original row drives to the archived common-collar momentum profile."""
    axes = []
    for i,label in enumerate(('baseline','refined')):
        column = max(range(original.cols),key=lambda k: abs(original[i,k]))
        direction = sample['charts'][label]['native_drive'][:,column]/original[i,column]
        axes.append(direction/mp.norm(direction))
    shapes = sample['charts']['baseline']['orders'][24]
    return mul(shapes['direction'],mul(mp.diag([1/s for s in sample['singular']]),horizontal(*axes))), shapes


def grid_inputs(raw, models, archive, panels, gauge, order):
    index = archive['panels'].index(panels)
    side = ('low','high')[index]
    rows = archive['gauges'][gauge]['baseline']['24']['original_row_drive']
    original = mp.matrix(rows[side])
    fitted, shapes = response(models[panels,gauge],original)
    parts = {'seam':mp.zeros(2,1)}
    drive = mp.zeros(2,1)
    for i,variant in enumerate(('baseline','paired4')):
        data = raw[panels,variant]['orders'][order][gauge]
        drive[i] = mp.mpf(data['original'][1])
        parts['seam'][i] = mp.mpf(data['seam'][1])
        for region,terms in data['regions'].items():
            for term,value in terms.items():
                key = region+'_'+term
                parts.setdefault(key,mp.zeros(2,1))[i] = mp.mpf(value[1])
    return fitted,shapes,drive,parts


def signed_changes(first, second, fitted):
    change = {name: second[name]-value for name,value in first.items()}
    contribution = {name:mul(fitted,value) for name,value in change.items()}
    totals = {}
    for region in ('collar','exterior','corner','seam'):
        totals[region] = sum((value for name,value in contribution.items() if name.startswith(region)),
                             mp.zeros(fitted.rows,1))
    complement = totals['exterior']+totals['corner']+totals['seam']
    return change,contribution,totals,budget((totals['collar'],complement))


def row_cancellation(changes):
    """Report signed cancellation before mapping the drives into a physical profile."""
    inside = sum((value for name,value in changes.items() if name.startswith('collar')),mp.zeros(2,1))
    outside = sum(changes.values(),mp.zeros(2,1))-inside
    return {name:dict(collar=as_report(inside[i]),complement=as_report(outside[i]),
                      net=as_report(inside[i]+outside[i]),
                      surviving_fraction=budget((inside[i:i+1,:],outside[i:i+1,:]))['surviving_fraction'])
            for i,name in enumerate(('baseline','matched'))}


def compare(raw, models, archive):
    low,high = archive['panels']
    orders = sorted(raw[low,'baseline']['orders'],key=int)
    for (panels,variant),record in raw.items():
        if (record['panels'] != panels or record['variant'] != variant
                or record['half_width'] != archive['collar_half_width']
                or record['initial_charges'] != archive['charge_reference']
                or set(record['orders']) != set(orders)):
            raise ValueError('The original ADM replays must share the prescribed data and quadrature orders')
    output = {}
    for gauge in ('average','inner'):
        fitted_a,shapes_a,drive_a,_ = grid_inputs(raw,models,archive,low,gauge,orders[-1])
        fitted_b,shapes_b,drive_b,_ = grid_inputs(raw,models,archive,high,gauge,orders[-1])
        fitted = (fitted_a+fitted_b)/2
        operator = mul(fitted_b-fitted_a,(drive_a+drive_b)/2)
        observed = shapes_b['correction'][:,3:4]-shapes_a['correction'][:,3:4]
        previous = archive['gauges'][gauge]['baseline']['24']
        pairing = previous['pairing_change'][3]
        if 'pairing' in shapes_a and 'pairing' in shapes_b:
            pairing = as_report(mp.norm(shapes_b['pairing'][:,3:4]-shapes_a['pairing'][:,3:4]))
        out = dict(observed=as_report(mp.norm(observed)),operator=as_report(mp.norm(operator)),
                   pairing=pairing,full_observed=previous['full_change'][3],
                   pairing_full_signed_share=previous['full_signed_shares']['pairing'][3],
                   grid={},quadrature={})
        for order in orders:
            a,b = (grid_inputs(raw,models,archive,n,gauge,order)[-1] for n in (low,high))
            changes,contribution,totals,cancellation = signed_changes(a,b,fitted)
            regional = sum(totals.values(),mp.zeros(fitted.rows,1))
            raw_change = sum(changes.values(),mp.zeros(2,1))
            row_effects = {'baseline':fitted[:,0:1]*raw_change[0],
                           'matched':fitted[:,1:2]*raw_change[1]}
            out['grid'][order] = dict(
                changes={key:list(map(as_report,value)) for key,value in changes.items()},
                collar_vs_complement=cancellation,
                original_row_cancellation=row_cancellation(changes),
                projected_norms={key:as_report(mp.norm(v)) for key,v in contribution.items()},
                regional_norms={key:as_report(mp.norm(v)) for key,v in totals.items()},
                net_drive_norm=as_report(mp.norm(regional)),
                signed_original_row_shares={key:normalized_contractions(observed,v)[0]
                                           for key,v in row_effects.items()},
                signed_shares={key:normalized_contractions(observed,v)[0]
                               for key,v in dict(totals,net_drive=regional,operator=operator).items()},
                drive_replay_error=as_report(mp.norm(regional-mul(fitted,drive_b-drive_a))),
                affine_replay_error=as_report(mp.norm(regional+operator-observed)))
        for panels in (low,high):
            local_fitted = fitted_a if panels==low else fitted_b
            drives = {o:grid_inputs(raw,models,archive,panels,gauge,o)[-1] for o in orders}
            out['quadrature'][str(panels)] = {}
            for first,second in zip(orders,orders[1:]):
                changes,_,_,bounds = signed_changes(drives[first],drives[second],local_fitted)
                out['quadrature'][str(panels)][first+'-'+second] = dict(
                    signed_row_changes={key:list(map(as_report,value)) for key,value in changes.items()},
                    original_row_cancellation=row_cancellation(changes),
                    collar_vs_complement=bounds)
        output[gauge] = out
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('integrals',type=Path)
    parser.add_argument('directory',type=Path,help='Directory of trusted local transport checkpoints')
    parser.add_argument('--direct-control',type=Path,help='Optional direct spline integrals on the same rules')
    parser.add_argument('--include-integrals',action='store_true',help='Include the original regional records')
    args = parser.parse_args()
    archive = json.loads(ARCHIVE.read_text(encoding='utf-8'))
    with mp.workdps(archive['digits']):
        raw = {(n,v):json.loads((args.integrals/f'{n}-{v}.json').read_text(encoding='utf-8'))
               for n in archive['panels'] for v in ('baseline','paired4')}
        models = {(n,g):load_local_checkpoint(args.directory/f'transport15-{n}-{g}.pkl')
                  for g in ('average','inner') for n in archive['panels']}
        previous = ARCHIVE.with_name('adm-stage-fifteen-independent-refinements.json')
        result = dict(gauges=compare(raw,models,archive),
                      kinetic_control=kinetic_crosscheck(raw,json.loads(previous.read_text(encoding='utf-8'))),
                      **maximum_replay_errors(raw))
        if args.direct_control is not None:
            result['direct_control'] = direct_control(raw,args.direct_control)
            direct = {}
            for panels,variant in raw:
                path = args.direct_control/f'{panels}-{variant}.json'
                if path.exists():
                    direct[panels,variant] = json.loads(path.read_text(encoding='utf-8'))
            if direct:
                checked = compare(raw | direct,models,archive)
                result['direct_quadrature'] = {
                    gauge:{str(n):data['quadrature'][str(n)] for n in archive['panels']
                           if all((n,v) in direct for v in ('baseline','paired4'))}
                    for gauge,data in checked.items()}
        if args.include_integrals:
            result['integrals'] = {f'{n}-{v}':record for (n,v),record in raw.items()}
        print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
