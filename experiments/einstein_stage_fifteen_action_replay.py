"""Reintegrate the stage-fifteen ADM action on the union of the two radial meshes."""

import argparse
import copyreg
from dataclasses import replace
from functools import partial
import json
from pathlib import Path
import pickle
from tempfile import TemporaryDirectory

import mpmath as mp

from einstein_junction_multiplier_modes import GAUGES, REFERENCE, as_report, assemble_fixed_link, horizontal, mul
from einstein_stage_fifteen_action import action_inputs, evaluate_face
from einstein_stage_fifteen_comparison import ARCHIVE
from einstein_stage_fifteen_sampled_action import evaluate_from_native_samples


class LocalCheckpointUnpickler(pickle.Unpickler):
    """Read the established matrix layout in locally generated checkpoints."""

    def find_class(self, module, name):
        if (module,name) == ('resume_checkpoint','load_matrix'):
            return self.restore_matrix
        return super().find_class(module,name)

    @staticmethod
    def restore_matrix(rows, cols, entries):
        result = mp.matrix(rows,cols)
        # Retain the original precision of each stored matrix element.
        result._matrix__data.update(entries)
        return result


def load_local_checkpoint(path):
    with path.open('rb') as stream:
        return LocalCheckpointUnpickler(stream).load()


def save_local_checkpoint(path,value):
    """Export a native replay checkpoint without serializing matrices in decimal."""
    def matrix_payload(matrix):
        return LocalCheckpointUnpickler.restore_matrix,(matrix.rows,matrix.cols,matrix._matrix__data)

    with TemporaryDirectory(dir=path.parent) as directory:
        pending = Path(directory)/path.name
        with pending.open('wb') as stream:
            writer = pickle.Pickler(stream,protocol=5)
            writer.dispatch_table = dict(copyreg.dispatch_table)
            writer.dispatch_table[type(mp.zeros(0))] = matrix_payload
            writer.dump(value)
        pending.replace(path)


def report_terms(terms):
    return {name:digits(values) for name,values in terms.items()}


def digits(values):
    return [mp.nstr(x,48) for x in values]


def rerun(panels, variant, directory, orders, archive, *, sampled=False):
    reference = dict(archive, panels=panels, order=archive['native_order'])
    # The geometry and charge constants come from the same input as the native checkpoint.
    reference['momentum_hex'] = json.loads(REFERENCE.read_text(encoding='utf-8'))['momentum_hex']
    primary_cutoff = mp.mpf(reference['cutoffs']['primary'])
    print(f'{panels} {variant}: loading native link',flush=True)
    link,_ = load_local_checkpoint(directory/f'refinement15-{panels}-{variant}-link.pkl')
    prepared = load_local_checkpoint(directory/f'refinement15-{panels}-paired4-stage14.pkl')
    side = 'low' if panels == archive['panels'][0] else 'high'
    index = int(variant == 'paired4')
    inputs = {}
    charges = mp.matrix(archive['charge_reference']['levels'])
    expected_charges = horizontal(charges[:,1:2],charges[:,1:2])
    for gauge in GAUGES:
        print(f'{panels} {variant}: preparing {gauge} preservation row',flush=True)
        frame,history = load_local_checkpoint(directory/f'refinement15-{panels}-{variant}-{gauge}-through15.pkl')
        mapping,native,*_ = prepared
        if index:
            native = mul(mapping,native)
        native = horizontal(native[:,1:2],native[:,3:4])
        if mp.norm(native[link.charge_start:link.charge_start+6,:]-expected_charges) > mp.mpf('1e-34'):
            raise ArithmeticError('The prescribed initial charges changed')
        state = mul(frame.pull,native)
        stage = history[14]
        stage = replace(stage,offsets=horizontal(stage.offsets[:,1:2],stage.offsets[:,3:4]),
                        new_offsets=horizontal(stage.new_offsets[:,1:2],stage.new_offsets[:,3:4]))
        case = action_inputs(replace(frame,link=link),stage,state,primary_cutoff)
        expected = mp.matrix(archive['gauges'][gauge]['baseline']['24']['original_row_drive'][side])
        sign = mp.sign(expected[index,3]*case['residual'][0,1])
        for slot in ('seam','total','residual'):
            case[slot] *= sign
        if mp.norm(case['total']-case['residual']) > mp.mpf('1e-34'):
            raise ArithmeticError('The native action and preservation row do not agree')
        if abs(case['residual'][0,1]/mp.mpf(expected[index,3])-1) > mp.mpf('1e-13'):
            raise ArithmeticError('The stage-fifteen drive changed from the archived comparison')
        # Orient the dual while leaving the two physical packet columns fixed.
        for values in (*case['fields'],case['shifts']):
            values[:,0] *= sign
        inputs[gauge] = case
        del frame,history
    samplers = link.comparison_geometry[0]
    del link,prepared
    probe = partial(evaluate_face,inputs=inputs,comparison_panels=archive['panels'],
                    boundary_panels=reference['boundary_panels'],orders=orders,samplers=samplers)
    if sampled:
        probe = partial(evaluate_from_native_samples,source_order=reference['order'],**probe.keywords)
    pieces = 4 if index else 0
    print(f'{panels} {variant}: evaluating original face action',flush=True)
    inner,outer = assemble_fixed_link(reference,None,mp.mp.dps,subdivisions=pieces,
                                     shared_subdivisions=4,matched_tests=bool(pieces),action_probe=probe,
                                     sampled_action=sampled)
    result = dict(panels=panels,variant=variant,digits=mp.mp.dps,half_width=reference['collar_half_width'],
                  initial_charges=archive['charge_reference'],
                  evaluation='native_samples' if sampled else 'original_splines',
                  native_chart_errors=None if sampled else [as_report(f[1]) for f in (inner,outer)],
                  orders={})
    for order in orders:
        result['orders'][order] = {}
        for gauge in GAUGES:
            case = inputs[gauge]
            faces = {label:{region:{name:-v for name,v in terms.items()} for region,terms in entry[0][order][gauge].items()}
                     for label,entry in (('inner',inner),('outer',outer))}
            regional = {region:{name:terms[name]+faces['outer'][region][name] for name in terms}
                        for region,terms in faces['inner'].items()}
            total = sum((v for terms in regional.values() for v in terms.values()),case['seam'].copy())
            result['orders'][order][gauge] = dict(
                regions={key:report_terms(terms) for key,terms in regional.items()},
                faces={key:{region:report_terms(terms) for region,terms in face.items()} for key,face in faces.items()},
                seam=digits(case['seam']),original=digits(case['residual']),
                reconstruction=digits(total-case['residual']))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path,help='Directory of trusted local ADM replay checkpoints')
    parser.add_argument('panels',type=int,choices=(96,128))
    parser.add_argument('variant',choices=('baseline','paired4'))
    parser.add_argument('--orders',type=int,nargs='+',default=(24,28,32))
    parser.add_argument('--from-native-samples',action='store_true',
                        help='Independently reconstruct jets from the native Gauss samples')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if min(args.orders)<1 or len(set(args.orders))!=len(args.orders):
        parser.error('Quadrature orders must be positive and distinct')
    archive = json.loads(ARCHIVE.read_text(encoding='utf-8'))
    with mp.workdps(archive['digits']):
        result = rerun(args.panels,args.variant,args.directory,args.orders,archive,
                       sampled=args.from_native_samples)
    with TemporaryDirectory(dir=args.output.parent) as directory:
        pending = Path(directory)/args.output.name
        pending.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        pending.replace(args.output)


if __name__ == '__main__':
    main()
