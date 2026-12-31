"""Recover the ADM face action and portable frozen phase without refitting the state."""

import argparse
import gc
import json
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_compact_lapse_refinement import FROZEN_REFERENCE, hessian_samples, strip_samples
from einstein_junction_multiplier_modes import REFERENCE, assemble_fixed_link, mul
from einstein_stage_fifteen_fixed_state import radial_cuts
from einstein_stage_fifteen_nested import CHARTS, AVAILABLE_PANELS, load, nested_embedding, read_frozen_phase, save


def geometry(faces):
    tangent,_,_,_ = adm.link_lapse_geometry(faces)
    field_size = tangent.cols
    size = 2*(field_size+6+faces[0].shift.cols)
    # The nested embedding needs the tensor quadrature and the canonical dimensions.
    geometry_data = (tuple(face.tensor_samples for face in faces),tangent,size,None)
    source = SimpleNamespace(comparison_geometry=(None,tangent),charge_start=2*field_size+6,
                             master_momentum_rows=SimpleNamespace(cols=field_size),
                             identity=SimpleNamespace(rows=size))
    return geometry_data,source


def rebuild(mesh, work, *, save_samples=False):
    reference = dict(json.loads(REFERENCE.read_text()),panels=mesh,order=28)
    base_path = work/'base-geometry.pkl'
    if mesh == 16:
        faces = assemble_fixed_link(reference,None,52,shared_subdivisions=4,faces_only=True)
        save(base_path,geometry(faces)[0])
        print('Saved the 16-panel coordinate chart',flush=True)
        return
    if not base_path.exists():
        raise ValueError('Build the 16-panel coordinate chart first')
    faces = assemble_fixed_link(reference,None,52,subdivisions=4,shared_subdivisions=4,
                                matched_tests=True,faces_only=True)
    inner,_ = faces
    cuts = radial_cuts(128,reference['boundary_panels'],True)
    coarse = read_frozen_phase(FROZEN_REFERENCE,AVAILABLE_PANELS,CHARTS)
    samples = hessian_samples(64,cuts,28)
    shared = adm.stack(mul(samples.T,inner.tensor_samples),
                       inner.compact_lapse[inner.compact_lapse.rows-2:,:])
    save(work/'origin-inputs.pkl',(tuple(map(strip_samples,faces)),shared))
    print('Saved the 128-panel ADM faces and common tests',flush=True)
    fine,source = geometry(faces)
    if save_samples:
        outer_cuts = radial_cuts(128,reference['boundary_panels'],False)
        save(work/'samples128.pkl',(fine[0],(cuts,outer_cuts)))
    del faces,inner,samples
    mapping,_,audit = nested_embedding(load(base_path),fine,128,reference,mp.mpf('1e-18'))
    save(work/'frozen-native.pkl',(source,mul(mapping,coarse),audit))
    print('Saved the unchanged portable phase in 128-panel coordinates',audit,flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panels',required=True,type=int,choices=(16,128))
    parser.add_argument('--work',required=True,type=Path)
    parser.add_argument('--save-samples',action='store_true',help='retain the native 128-panel tensor samplers')
    args = parser.parse_args()
    args.work.mkdir(parents=True,exist_ok=True)
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            rebuild(args.panels,args.work,save_samples=args.save_samples)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
