"""Compare shared Galerkin norms while keeping the native ADM equations fixed."""

import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import svd

from einstein_stage_fifteen_rotation import (
    CHARTS, GAUGES, MESHES, REFERENCE, adm, fit_native_preservation_rows, get_chain, load, mul,
    native_response_rows, project_off,
)

PENALTIES = (.01,.1,1.,10.,100.,1000.)


def constrained_response(basis, initial, modes, strength):
    """Solve the same affine row in a common positive-definite discrete norm.

    The native unweighted increment is proportional to the projected row.
    Rescaling with its pairing against the new increment preserves the drive.
    """
    coefficients = basis.T @ initial
    reduced = modes.T @ coefficients
    reweighted = modes @ (strength/(1+strength)*reduced)
    trial = initial-basis @ reweighted
    return trial*((initial @ initial)/(initial @ trial))


def phase_gap(pair, cross):
    coarse,fine = pair
    squared = coarse @ coarse+fine @ fine-2*fine @ (cross @ coarse)
    return np.sqrt(max(0.,squared))


def metrics(data, gauge, pair):
    base = [data[f'{gauge}_actual_{side}'][:,0] for side in ('coarse','fine')]
    correction = [np.linalg.norm(x-y)/np.linalg.norm(y) for x,y in zip(pair,base)]
    residual,locked = [],[]
    for i,(side,update) in enumerate(zip(('coarse','fine'),pair)):
        row = data[f'{gauge}_matched_row_{i}'][0]
        drive = data[f'{gauge}_matched_drive_{i}'][0]
        residual.append(abs(row @ update-drive)/abs(drive))
        locked.append(float(np.linalg.norm(data[f'{gauge}_{side}_lock'] @ update)))
    return dict(band_gap={order:float(np.linalg.norm(data[f'band_{order}_1'] @ pair[1]
                                                      -data[f'band_{order}_0'] @ pair[0]))
                          for order in (24,32)},
                coupled_phase_gap=float(phase_gap(pair,data['cross'])),
                relative_change=correction, matched_row_relative_residual=residual, locked_residual=locked)


def penalties(data, old, new, singular):
    rotation = data['band_24_1'] @ new-data['band_24_0'] @ old
    _,sizes,right = svd(rotation,full_matrices=False)
    # The angular penalty uses the trace sampler and tangent geometry alone.
    angles = np.maximum(0.,1-singular)
    return {'angle':(np.eye(len(singular)),angles/(angles.max() or 1.)),
            'angular_trace':(right.T,(sizes/(sizes[0] or 1.))**2)}


def scan(data):
    """Rank the norms using the physical band and a separate full-phase check."""
    reports = {}
    for gauge in GAUGES:
        old,new = (data[f'{gauge}_{side}'] for side in ('old','new'))
        singular = data[f'{gauge}_singular']
        initial = [data[f'{gauge}_actual_{side}'][:,0] for side in ('coarse','fine')]
        models = penalties(data,old,new,singular)
        baseline = metrics(data,gauge,initial)
        baseline['relative_phase_resolution'] = [
            baseline['coupled_phase_gap']/float(np.linalg.norm(update)) for update in initial]
        trials = {}
        for name,(directions,weights) in models.items():
            trials[name] = {}
            for strength in PENALTIES:
                pair = [constrained_response(basis,start,directions,strength*weights)
                        for basis,start in zip((old,new),initial)]
                result = metrics(data,gauge,pair)
                if max(result['matched_row_relative_residual']) > 1e-6 or max(result['locked_residual']) > 1e-12:
                    raise ArithmeticError('The discrete norm changed a locked ADM equation')
                trials[name][strength] = result
        reports[gauge] = dict(baseline=baseline,trials=trials)

    candidates = {}
    for name in ('angle','angular_trace'):
        for strength in PENALTIES:
            trials = [(entry['baseline'],entry['trials'][name][strength]) for entry in reports.values()]
            band_ratio = max(test['band_gap'][32]/baseline['band_gap'][32] for baseline,test in trials)
            phase_ratio = max(test['coupled_phase_gap']/baseline['coupled_phase_gap'] for baseline,test in trials)
            perturbation = max(change/resolution for baseline,test in trials for change,resolution in zip(
                test['relative_change'],baseline['relative_phase_resolution']))
            if phase_ratio <= 1 and perturbation <= 1:
                candidates[name,strength] = band_ratio
    selected = min(candidates,key=candidates.get) if candidates else None
    return dict(gauges=reports,selected=selected,
                selection=('Smallest order-32 angular-trace gap in both gauges with no larger phase gap '
                           'and a phase change within the original mesh discrepancy'))


def normalized_action(rows, update):
    samples = mul(rows,update)
    scales = [mp.norm(rows[i,:]) for i in range(rows.rows)]
    return max((abs(value)/scale for value,scale in zip(samples,scales) if scale),default=mp.mpf(0))


def validate_selected(data, selected, archive, work):
    """Put the selected increments back on the original native rows in working precision."""
    name,strength = selected
    reference = json.loads(REFERENCE.read_text())
    state,_,_,fit = load(work/'shared-state.pkl')
    if not set(MESHES).issubset(fit['panels']) or tuple(fit['charts']) != CHARTS:
        raise ValueError('The frozen phase must cover both meshes and collar charts')
    results = {}
    for gauge in GAUGES:
        old,new = (data[f'{gauge}_{side}'] for side in ('old','new'))
        modes,weights = penalties(data,old,new,data[f'{gauge}_singular'])[name]
        pair,checks = [],{}
        for i,(mesh,basis,side) in enumerate(zip(MESHES,(old,new),('coarse','fine'))):
            path = archive/f'refinement15-{mesh}-paired4-stage14.pkl'
            if not path.exists():
                path = archive/f'stage15-origin-input-{mesh}-average.pkl'
            mapping,_,locked,*_ = load(path)
            transfer,*_ = load(work/f'problem-{mesh}-baseline.pkl')
            frozen = mul(transfer,state)
            del transfer
            rows,targets = native_response_rows(archive,work,mesh,gauge,reference,mapping)
            both,baseline,matched = fit_native_preservation_rows(locked,frozen,rows,targets,mp.mpf('1e-18'))
            lock = both[:both.rows-1,:]
            initial = (matched-baseline)[:,3:4]
            expected = data[f'{gauge}_actual_{side}']
            if mp.norm(initial-adm.matrix(expected)) > mp.mpf('1e-12')*mp.norm(initial):
                raise ArithmeticError('The scan cache does not match the frozen ADM replay')
            guess = constrained_response(basis,expected[:,0],modes,strength*weights)
            trial = project_off(lock,adm.matrix(guess))
            row = rows[1:2,:]
            update = trial*(mul(row,initial)[0]/mul(row,trial)[0])
            result = dict(locked_change=str(mp.norm(mul(lock,update))),
                          matched_row_change=str(mp.norm(mul(rows,update-initial))),
                          original_equations={})
            for chart in CHARTS:
                frame,(_,stage) = get_chain(archive,work,mesh,chart,gauge,reference)
                native = update if chart == CHARTS[0] else mul(mapping,update)
                local = native if gauge == GAUGES[0] else mul(frame.pull,native)
                actions = dict(endpoint=normalized_action(frame.endpoint_rows,local),
                               primary=normalized_action(frame.equations,local),
                               inherited=normalized_action(stage.inherited,local))
                if max(actions.values()) > mp.mpf('1e-30'):
                    raise ArithmeticError('The selected correction changes an original ADM or endpoint row')
                result['original_equations'][chart] = {key:str(value) for key,value in actions.items()}
                del frame,stage
            checks[mesh] = result
            pair.append(adm.as_double(update)[:,0])
        results[gauge] = dict(metrics=metrics(data,gauge,pair),checks=checks)
        print(f'{gauge}: checked the selected norm against the original ADM and endpoint rows',flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--archive',type=Path)
    parser.add_argument('--work',type=Path)
    args = parser.parse_args()
    if (args.archive is None) != (args.work is None):
        parser.error('Pass both --archive and --work for the working-precision validation')
    with np.load(args.cache) as data:
        arrays = dict(data.items())
    result = scan(arrays)
    if args.archive is not None and result['selected'] is not None:
        with mp.workdps(52):
            result['validation'] = validate_selected(arrays,result['selected'],args.archive,args.work)
        for gauge,checked in result['validation'].items():
            measured = checked['metrics']
            baseline = result['gauges'][gauge]['baseline']
            if (measured['coupled_phase_gap'] > baseline['coupled_phase_gap']
                    or any(gap >= baseline['band_gap'][order] for order,gap in measured['band_gap'].items())):
                raise ArithmeticError('The improvement did not survive the working-precision replay')
    args.output.write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
