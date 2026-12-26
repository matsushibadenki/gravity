"""Follow the fixed ADM preservation row across the two finest correction spaces."""

import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import block_diag, qr, svd

from einstein_junction_radial_norm import weighted_panel_maps
from einstein_stage_fifteen_response import (
    ANGULAR_WEIGHTS, CHARTS, GAUGES, REFERENCE, adm, angular_trace_band, as_report, common_samples,
    edges_of_phase, even_momentum_drive, fit_native_preservation_rows, horizontal, load, momentum_vector,
    mul, native_response_input, native_response_rows, norms, project_off, radial_cuts,
    transport_row,
)

MESHES = (64,128)
OVERLAP_CUTOFFS = (1e-9,1e-8,1e-7)
PARTS = ('new_fine','rotation','reweighting','lost_coarse')


def sampled_face_overlap(coarse, fine, cuts_c, cuts_f, order):
    """Assemble the cross Gram matrix on the fine radial quadrature in binary64."""
    components = len(ANGULAR_WEIGHTS)
    if (cuts_c[0],cuts_c[-1]) != (cuts_f[0],cuts_f[-1]):
        raise ValueError('The two radial samplers must cover the same face')
    if (coarse.rows,fine.rows) != tuple(components*order*(len(cuts)-1) for cuts in (cuts_c,cuts_f)):
        raise ValueError('The sample counts must match their radial quadratures')
    old = adm.as_double(coarse).reshape(components,-1,coarse.cols)
    new = adm.as_double(fine)
    interpolated = np.empty((components,new.shape[0]//components,coarse.cols))
    for source,target,stencil in weighted_panel_maps(cuts_c,cuts_f,order,order):
        interpolated[:,target,:] = adm.as_double(stencil) @ old[:,source,:]
    return new.T @ interpolated.reshape(-1,coarse.cols)


def tensor_overlap(coarse, fine, reference):
    """Cross Gram matrix before imposing the native lapse restrictions."""
    samplers_c = coarse.comparison_geometry[0]
    samplers_f = fine.comparison_geometry[0]
    order = reference['order']
    boundary = reference['boundary_panels']
    faces = []
    for i,(a,b) in enumerate(zip(samplers_c,samplers_f)):
        cuts_c,cuts_f = (radial_cuts(n,boundary,i == 0) for n in MESHES)
        faces.append(sampled_face_overlap(a,b,cuts_c,cuts_f,order))
    return block_diag(faces[0],np.eye(1),faces[1],np.eye(1))


def phase_overlap(coarse, fine, reference):
    """Cross Gram matrix of the native charts, including identical auxiliary slots."""
    lift_c = adm.as_double(coarse.comparison_geometry[1])
    lift_f = adm.as_double(fine.comparison_geometry[1])
    basis = lift_f.T @ tensor_overlap(coarse,fine,reference) @ lift_c
    tails = [link.identity.rows-edges_of_phase(link)[2] for link in (coarse,fine)]
    if tails[0] != tails[1]:
        raise ValueError('Expected common explicit shift slots on the two meshes')
    return block_diag(basis,np.eye(6),basis,np.eye(6),np.eye(tails[0]))


def overlap_spectrum(cross, coarse_lock, fine_lock):
    """Resolve the overlap on the two kernels before testing its action in MP."""
    def kernel(rows):
        if not rows.rows:
            return np.eye(rows.cols)
        vectors,_ = qr(adm.as_double(rows).T,mode='full')
        return vectors[:,rows.rows:]

    uc,uf = kernel(coarse_lock),kernel(fine_lock)
    left,singular,right = svd(uf.T @ cross @ uc,full_matrices=False)
    ranks = [int(np.count_nonzero(singular > cutoff)) for cutoff in OVERLAP_CUTOFFS]
    rank = ranks[1]
    if not rank:
        raise ArithmeticError('No paired admissible directions on the two meshes')
    report = dict(coarse_dimension=uc.shape[1],fine_dimension=uf.shape[1],
                  ranks={str(cutoff):n for cutoff,n in zip(OVERLAP_CUTOFFS,ranks)},
                  smallest_retained=float(singular[rank-1]),largest_discarded=(
                      float(singular[rank]) if rank < len(singular) else None),
                  largest=float(singular[0]),
                  maximum_angle_deg=float(np.degrees(np.arccos(min(1.,singular[rank-1])))))
    return uc @ right[:rank,:].T,uf @ left[:,:rank],singular[:rank,None],report


def paired_responses(cross, coarse_lock, fine_lock, coarse_drive, fine_drive):
    """Find the inherited projection and polar alignment using the resolved overlap."""
    old,new,singular,report = overlap_spectrum(cross,coarse_lock,fine_lock)
    old_components = old.T @ adm.as_double(coarse_drive)
    fine_components = new.T @ adm.as_double(fine_drive)
    preimage = project_off(coarse_lock,adm.matrix(old @ (fine_components/singular)))
    inherited = project_off(coarse_lock,adm.matrix(old @ old_components))
    aligned = project_off(fine_lock,adm.matrix(new @ old_components))
    return preimage,inherited,aligned,report


def native_system(archive, work, mesh, gauge, reference, cutoff, frozen, mapping, locked):
    rows,targets = native_response_rows(archive,work,mesh,gauge,reference,mapping)
    both,baseline,matched = fit_native_preservation_rows(locked,frozen,rows,targets,cutoff)
    lock = both[:both.rows-1,:]
    direction,scale,_ = even_momentum_drive(rows,targets,baseline,lock)
    return lock,direction,scale,(matched-baseline)[:,3:4]


def profile_budget(gap, terms):
    denominator = mp.fdot(gap,gap)
    if not denominator:
        raise ArithmeticError('No fixed-row response gap in the measured sector')
    return dict(norm=as_report(mp.sqrt(denominator)),
                closure=as_report(mp.norm(sum(terms,mp.zeros(gap.rows,1))-gap)/mp.sqrt(denominator)),
                terms={name:dict(norm_ratio=as_report(mp.norm(value)/mp.sqrt(denominator)),
                                 signed_share=as_report(mp.fdot(gap,value)/denominator))
                       for name,value in zip(PARTS,terms)})


def radial_budget(coarse, fine, ref_c, ref_f, unions, report, a, b):
    """Measure the inherited and new contributions with the physical angular weights."""
    samples = {}
    for order in (24,32):
        ca = common_samples(coarse,a,ref_c,unions,order)
        fb = common_samples(fine,b,ref_f,unions,order)
        # Axis zero is the matched response with one fixed input row.
        gaps = tuple(y-x for x,y in zip(ca,fb))
        width = a.cols
        whole = [momentum_vector(gaps,width,j) for j in range(width)]
        band = [angular_trace_band(gaps,unions[0],order,width,j) for j in range(width)]
        budgets = dict(all_momentum=profile_budget(whole[0],whole[1:5]),
                       angular_trace_inner_band=profile_budget(band[0],band[1:5]))
        if max(mp.mpf(value['closure']) for value in budgets.values()) > mp.mpf('1e-35'):
            raise ArithmeticError('The radial decomposition did not reconstruct the fixed-row gap')
        report[order] = dict(budgets=budgets,
                            relative_gap=as_report(mp.norm(whole[0])/mp.norm(momentum_vector(fb,width,0))),
                            original_gap=as_report(mp.norm(whole[5])),
                            angular_trace_fraction=as_report(mp.fdot(band[0],band[0])/mp.fdot(whole[0],whole[0])))
        samples[order] = whole
    return samples


def evaluate(archive, work, cutoff, output):
    reference = json.loads(REFERENCE.read_text())
    state,_,_,fit = load(work/'shared-state.pkl')
    if not set(MESHES).issubset(fit['panels']) or tuple(fit['charts']) != CHARTS:
        raise ValueError('The frozen phase must cover both meshes and collar charts')
    ref_c,ref_f = (dict(reference,panels=n) for n in MESHES)
    unions = tuple(sorted(set().union(*(radial_cuts(n,reference['boundary_panels'],inner) for n in MESHES)))
                   for inner in (True,False))
    inputs = []
    for mesh in MESHES:
        print(f'Loading the {mesh}-panel frozen ADM data',flush=True)
        link,*data = native_response_input(archive,work,mesh,state)
        systems = [native_system(archive,work,mesh,gauge,reference,cutoff,*data) for gauge in GAUGES]
        inputs.append((link,systems))
    (coarse,sys_c),(fine,sys_f) = inputs
    cross = phase_overlap(coarse,fine,reference)
    print('Assembled the cross Gram matrix',flush=True)
    v = horizontal(*(row for _,row,_,_ in sys_f))
    order = reference['order']
    pulled = transport_row(fine,coarse,v,ref_f,ref_c,unions,order)
    cross_error = mp.norm(pulled-adm.matrix(cross.T @ adm.as_double(v)))
    if cross_error > mp.mpf('1e-12'):
        raise ArithmeticError('The sampled overlap disagrees with the MP adjoint')
    coarse_drive = [project_off(system[0],pulled[:,j]) for j,system in enumerate(sys_c)]
    fine_drive = [project_off(system[0],v[:,j]) for j,system in enumerate(sys_f)]
    candidates = [paired_responses(cross,c[0],f[0],a,b)
                  for c,f,a,b in zip(sys_c,sys_f,coarse_drive,fine_drive)]
    print('Resolved the overlap in both gauges',flush=True)
    lifted = transport_row(coarse,fine,horizontal(*(item[0] for item in candidates)),
                           ref_c,ref_f,unions,order)
    inherited_fine = [project_off(system[0],lifted[:,j]) for j,system in enumerate(sys_f)]
    extra = [b-i for b,i in zip(fine_drive,inherited_fine)]
    residual = transport_row(fine,coarse,horizontal(*extra),ref_f,ref_c,unions,order)
    report = dict(working_digits=mp.mp.dps,assembly_cutoff=str(cutoff),half_width=str(adm.HALF_WIDTH),
                  action_order=order,meshes=MESHES,overlap_check=as_report(cross_error),
                  frozen_phase_error=fit['maximum_residual'],gauges={})
    samples = []
    for j,gauge in enumerate(GAUGES):
        lock_c,_,_,actual_c = sys_c[j]
        lock_f,_,scale,actual_f = sys_f[j]
        _,inherited_c,aligned,spectrum = candidates[j]
        a,b,i,n = coarse_drive[j],fine_drive[j],inherited_fine[j],extra[j]
        orthogonality = mp.norm(project_off(lock_c,residual[:,j]))
        resolved_error = orthogonality/(mp.mpf(spectrum['smallest_retained'])*mp.norm(b))
        if resolved_error > mp.mpf('1e-7'):
            raise ArithmeticError('The retained overlap could not certify the inherited response')
        zero = mp.zeros(a.rows,1)
        coarse_terms = horizontal(a,zero,inherited_c,zero,a-inherited_c,actual_c/scale)
        zero = mp.zeros(b.rows,1)
        fine_terms = horizontal(b,n,aligned,i-aligned,zero,actual_f/scale)
        locked = max(mp.norm(mul(lock_c,coarse_terms)),mp.norm(mul(lock_f,fine_terms)))
        if locked > mp.mpf('1e-35'):
            raise ArithmeticError('A response component violates a locked ADM row')
        quadratures = {}
        report['gauges'][gauge] = dict(overlap=spectrum,relative_projection_bound=as_report(resolved_error),
            inherited_adjoint_defect=as_report(orthogonality),locked_residual=as_report(scale*locked),
            quadratures=quadratures)
        samples.append(radial_budget(coarse,fine,ref_c,ref_f,unions,quadratures,scale*coarse_terms,scale*fine_terms))
        print(f'{gauge}: finished the fixed-row radial budgets',flush=True)
    report['gauge_difference_order24'] = norms(horizontal(*(a-b for a,b in zip(
        samples[0][24],samples[1][24]))))
    output.write_text(json.dumps(report,indent=2)+'\n')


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
        evaluate(args.archive,args.work,cutoff,args.output)


if __name__ == '__main__':
    main()
