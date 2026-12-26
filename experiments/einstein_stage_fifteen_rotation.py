"""Trace the angular-trace rotation through the original ADM constraint groups."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp
import numpy as np
from scipy.linalg import block_diag, svd
from scipy.optimize import linear_sum_assignment

from einstein_junction_radial_norm import weighted_panel_maps
from einstein_stage_fifteen_response import (
    CHARTS, GAUGES, REFERENCE, adm, edges_of_phase, get_chain, get_link, horizontal,
    load, mul, fit_native_preservation_rows, native_response_input, native_response_rows,
    phase_geometry, project_off, radial_cuts, transport_row,
)
from einstein_stage_fifteen_tangent import MESHES, native_system, overlap_spectrum, tensor_overlap


def phase_lift(link):
    tensor = adm.as_double(link.comparison_geometry[1])
    tail = link.identity.rows-edges_of_phase(link)[2]
    return block_diag(tensor,np.eye(6),tensor,np.eye(6),np.eye(tail))


def band_maps(link, reference, union, order):
    """Return the weighted angular trace on the inner band before the lapse restriction."""
    sampler = link.comparison_geometry[0][0]
    cuts = radial_cuts(reference['panels'],reference['boundary_panels'],True)
    size = (len(cuts)-1)*reference['order']
    angular = 2
    values = adm.as_double(sampler[angular*size:(angular+1)*size,:])
    bounds = Fraction(1,4),Fraction(1,2)
    lo,hi = (union.index(bound)*order for bound in bounds)
    trace = np.zeros((hi-lo,sampler.cols))
    for source,target,stencil in weighted_panel_maps(cuts,union,reference['order'],order):
        left,right = max(lo,target.start),min(hi,target.stop)
        if left < right:
            trace[left-lo:right-lo] = adm.as_double(stencil[left-target.start:right-target.start,:]) @ values[source]
    raw_q = link.comparison_geometry[1].rows
    native_q = edges_of_phase(link)[0]
    raw_dim = link.identity.rows+2*(raw_q-native_q)
    raw_band = np.zeros((hi-lo,raw_dim))
    raw_band[:,raw_q+6:raw_q+6+sampler.cols] = trace
    return raw_band


def independent_rows(rows, cutoff=1e-10, *, scales=None):
    lengths = np.linalg.norm(rows,axis=1) if scales is None else scales
    normalized = rows[lengths>0]/lengths[lengths>0,None]
    if not normalized.size:
        return np.empty((0,rows.shape[1]))
    _,singular,right = svd(normalized,full_matrices=False)
    return right[singular>cutoff]


def native_group_space(groups, locked, incoming, *, reverse=False):
    """Decompose a native lock normal without counting overlapping equations twice."""
    remainder = np.eye(locked.shape[0])
    parts = {}
    order = tuple(reversed(groups)) if reverse else tuple(groups)
    for name in order:
        rows = groups[name]
        coefficients = rows @ locked.T
        # Normalize before taking the quotient so old rows do not regain rank.
        scales = np.linalg.norm(rows,axis=1)
        active = scales>0
        quotient = (coefficients[active]/scales[active,None]) @ remainder
        _,singular,right = svd(quotient,full_matrices=False)
        axes = right[singular>1e-10]
        image = axes @ locked
        remainder -= axes.T @ axes
        parts[name] = image.T @ (image @ incoming)
    parts['other_prepared_locks'] = locked.T @ (remainder @ (locked @ incoming))
    return parts


def stage_equations(archive, work, mesh, chart, gauge, reference):
    """Recover preserved row blocks from the archived original ADM evolution."""
    path = archive/f'refinement15-{mesh}-{chart}-{gauge}-through15.pkl'
    if path.exists():
        frame,history = load(path)
        stages = [stage.new for stage in history]
    else:
        frame,(fourteen,fifteen) = get_chain(archive,work,mesh,chart,gauge,reference)
        from einstein_stage_fifteen_nested import archive_stem
        earlier = archive/f'{archive_stem(mesh,chart)}-{gauge}-through-twelve.pkl'
        _,history = load(earlier)
        through_twelve = history[-1].inherited.rows+history[-1].new.rows
        stages = [stage.new for stage in history]
        stages += [fourteen.inherited[through_twelve:,:],fourteen.new,fifteen.new]
    if len(stages) != 15:
        raise ValueError('The complete ADM preservation chain is required')
    return frame,stages


def original_groups(archive, work, mesh, gauge, reference, mapping):
    groups = {name:[] for name in ('endpoints','shift','seam_primary','other_primary',
                                   *(f'preservation_{i:02d}' for i in range(1,16)))}
    for chart in CHARTS:
        frame,stages = stage_equations(archive,work,mesh,chart,gauge,reference)
        pull = adm.as_double(frame.pull) if gauge == 'inner' else np.eye(frame.pull.cols)
        if chart != CHARTS[0]:
            pull = pull @ adm.as_double(mapping)
        groups['endpoints'].append(adm.as_double(frame.endpoint_rows) @ pull)
        start = 0
        for name,width in frame.groups:
            end = start+width
            category = ('shift' if name in ('shift','shift_momentum') else
                        'seam_primary' if name in ('face_charges','flux_matching','energy_matching','relative_frame',
                                                   'charge_sums','frame_gauge') else 'other_primary')
            groups[category].append(adm.as_double(frame.equations[start:end,:]) @ pull)
            start = end
        for index,rows in enumerate(stages,1):
            if rows.rows and (index < 15 or chart == CHARTS[0]):
                groups[f'preservation_{index:02d}'].append(adm.as_double(rows) @ pull)
        del frame,stages
    return {name:np.vstack(rows) for name,rows in groups.items() if rows}


def lapse_split(link, raw, native, lift):
    """Split the eliminated normal using the original lapse equations and their quotient."""
    _,_,baseline,compact,_ = link.comparison_geometry
    tail = link.identity.rows-edges_of_phase(link)[2]
    def canonical(rows):
        values = adm.as_double(rows)
        return np.pad(block_diag(values,np.zeros((0,6)),values,np.zeros((0,6))),((0,0),(0,tail)))

    first = independent_rows(canonical(baseline))
    coarse = first.T @ (first @ raw)
    # The last two rows are the analytic smooth/even Hessian lifts.
    pieces = {'lapse':coarse}
    split = compact.rows-2
    for label,rows in (('compact_spline_lapse',compact[:split,:]),('compact_analytic_lapse',compact[split:,:])):
        tests = canonical(rows)
        quotient = tests-(tests @ first.T) @ first
        offset = independent_rows(quotient,scales=np.linalg.norm(tests,axis=1))
        pieces[label] = offset.T @ (offset @ raw)
        first = np.vstack((first,offset))
    residual = raw-lift @ native-sum(pieces.values(),np.zeros_like(raw))
    if np.linalg.norm(residual) > 1e-8*np.linalg.norm(raw):
        raise ArithmeticError('The original lapse equations did not reconstruct the eliminated normal')
    return dict(pieces,unresolved_lapse=residual)


def contributions(rejected, rotation):
    denom = rotation @ rotation
    return {name:dict(signed_share=float(value @ rotation/denom),
                      norm_ratio=float(np.linalg.norm(value)/np.sqrt(denom)))
            for name,value in rejected.items()}


def track_principal_pairs(reference_pairs, candidate_pairs, indices, physical_overlaps):
    """Match the same coarse and fine directions when singular-value order changes."""
    overlaps = []
    for reference,candidate,transfer in zip(reference_pairs,candidate_pairs,physical_overlaps):
        selected = reference[:,indices]
        if transfer is not None:
            selected = transfer @ selected
        overlaps.append(selected.T @ candidate)
    scores = np.abs((overlaps[0]+overlaps[1])/2)
    rows,columns = linear_sum_assignment(scores,maximize=True)
    if len(rows) != len(indices):
        raise ArithmeticError('The candidate overlap has lost a dominant principal pair')
    return [dict(original_index=int(indices[i]),candidate_index=int(j),
                 pair_overlap=float(scores[i,j]),
                 side_overlaps=[float(abs(side[i,j])) for side in overlaps],
                 largest_pair_overlap=float(np.max(scores[i])),
                 paired_projection=float(np.linalg.norm(scores[i])),
                 side_projections=[float(np.linalg.norm(side[i])) for side in overlaps])
            for i,j in zip(rows,columns)]


def original_norm_rotation(pairs, cosines, weights, angular_maps, actual, matched):
    """Read the tracked directions and the affine gap in the existing radial norm."""
    coarse,fine = (sample @ pair for sample,pair in zip(angular_maps,pairs))
    modes = (fine-coarse)*weights.ravel()
    observed = modes.sum(axis=1)
    scale = observed @ observed
    band_c,band_f = (sample @ column for sample,column in zip(angular_maps,actual))
    report = dict(angular_trace_gap=float(np.linalg.norm(band_f-band_c)),
                  angular_trace_rotation=float(np.sqrt(scale)),dominant_pairs=[])
    for pair in matched:
        index = pair['candidate_index']
        cosine = float(cosines.ravel()[index])
        report['dominant_pairs'].append(dict(
            pair,cosine=cosine,angle_deg=float(np.degrees(np.arccos(np.clip(cosine,-1,1)))),
            band_rotation=float(np.linalg.norm(modes[:,index])),
            signed_rotation_share=float(modes[:,index] @ observed/scale) if scale else None))
    return report


def confirm_original_lapse(archive, cache, output):
    """Replay only the dominant normal terms against the original lapse test matrices."""
    reference = json.loads(REFERENCE.read_text())
    refs = [dict(reference,panels=n) for n in MESHES]
    links = []
    with np.load(cache) as arrays:
        for i,(mesh,side) in enumerate(zip(MESHES,('coarse','fine'))):
            link = phase_geometry(get_link(archive,mesh,'baseline'))
            link.identity = SimpleNamespace(rows=arrays[f'{GAUGES[0]}_actual_{side}'].shape[0])
            links.append(link)
            print(f'{mesh} panels: loaded the original lapse tests',flush=True)
        lifts = [phase_lift(link) for link in links]
        tensor = tensor_overlap(*links,reference)
        raw_cross = block_diag(tensor,np.eye(6),tensor,np.eye(6),
                               np.eye(links[0].identity.rows-edges_of_phase(links[0])[2]))
        union = tuple(sorted(set().union(*(radial_cuts(n,reference['boundary_panels'],True) for n in MESHES))))
        raw_band = [band_maps(link,ref,union,32) for link,ref in zip(links,refs)]
        report = {}
        for gauge in GAUGES:
            old,new = (arrays[f'{gauge}_{side}'] for side in ('old','new'))
            weights = arrays[f'{gauge}_weights']
            ratios = arrays[f'{gauge}_singular']
            a,b = (lift @ (basis @ (weights/(1+ratios))) for lift,basis in zip(lifts,(old,new)))
            raw = [raw_cross.T @ b,raw_cross @ a]
            normal = [lapse_split(link,point,lift.T @ point,lift)
                      for link,point,lift in zip(links,raw,lifts)]
            observed = (arrays['band_32_1'] @ new-arrays['band_32_0'] @ old) @ weights
            pieces = {label:raw_band[0] @ normal[0][label]-raw_band[1] @ normal[1][label]
                      for label in normal[0]}
            report[gauge] = dict(terms=contributions(pieces,observed),
                                 unresolved_norm=float(np.linalg.norm(pieces['unresolved_lapse'])))
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')


def evaluate(archive, work, output, cache):
    reference = json.loads(REFERENCE.read_text())
    cutoff = mp.mpf('1e-18')
    state,_,_,fit = load(work/'shared-state.pkl')
    if not set(MESHES).issubset(fit['panels']) or tuple(fit['charts']) != CHARTS:
        raise ValueError('The frozen phase must cover both meshes and collar charts')
    refs = [dict(reference,panels=n) for n in MESHES]
    unions = tuple(sorted(set().union(*(radial_cuts(n,reference['boundary_panels'],inner) for n in MESHES)))
                   for inner in (True,False))
    links,data,systems = [],[],[]
    for n in MESHES:
        print(f'Loading {n}-panel ADM system',flush=True)
        link,*entry = native_response_input(archive,work,n,state)
        links.append(link)
        data.append(entry)
        systems.append([native_system(archive,work,n,gauge,reference,cutoff,*entry) for gauge in GAUGES])
    coarse,fine = links
    lifts = [phase_lift(link) for link in links]
    tensor = tensor_overlap(coarse,fine,reference)
    raw_cross = block_diag(tensor,np.eye(6),tensor,np.eye(6),np.eye(coarse.identity.rows-edges_of_phase(coarse)[2]))
    cross = lifts[1].T @ raw_cross @ lifts[0]
    bands = {order:[band_maps(link,ref,unions[0],order) for link,ref in zip(links,refs)]
             for order in (24,32)}
    v = horizontal(*(item[1] for item in systems[1]))
    pulled = transport_row(fine,coarse,v,*refs[::-1],unions,reference['order'])
    report = dict(meshes=MESHES,half_width=str(adm.HALF_WIDTH),frozen_phase_error=fit['maximum_residual'],
                  gauge_results={})
    arrays = {f'band_{order}_{i}':matrix @ lifts[i] for order,pair in bands.items()
              for i,matrix in enumerate(pair)}
    arrays['cross'] = cross
    for j,gauge in enumerate(GAUGES):
        a,b = (systems[i][j] for i in range(2))
        old,new,singular,overlap = overlap_spectrum(cross,a[0],b[0])
        weights = (old.T @ adm.as_double(project_off(a[0],pulled[:,j])))[:,0] * float(b[2])
        sig = singular[:,0]
        z = [basis @ (weights/(1+sig)) for basis in (old,new)]
        incoming = [raw_cross.T @ (lifts[1] @ z[1]),raw_cross @ (lifts[0] @ z[0])]
        native = [lift.T @ value for lift,value in zip(lifts,incoming)]
        rotation = [lift @ (basis @ weights) for lift,basis in zip(lifts,(old,new))]
        groups = [original_groups(archive,work,n,gauge,reference,item[1]) for n,item in zip(MESHES,data)]
        raw_parts = [lapse_split(link,raw,local,lift)
                     for link,raw,local,lift in zip(links,incoming,native,lifts)]
        budgets = {}
        for reverse in (False,True):
            split = [native_group_space(group,adm.as_double(system[0]),response,reverse=reverse)
                     for group,system,response in zip(groups,(a,b),native)]
            result = {}
            for order,(band_c,band_f) in bands.items():
                rot = band_f @ rotation[1]-band_c @ rotation[0]
                observed = np.zeros_like(rot)
                pieces = {'geometric_trial':band_f @ (lifts[1] @ z[1])+band_f @ incoming[1]
                                            -band_c @ (lifts[0] @ z[0])-band_c @ incoming[0]}
                for label in raw_parts[0]:
                    pieces[label] = band_c @ raw_parts[0][label]-band_f @ raw_parts[1][label]
                for label in split[0].keys() | split[1].keys():
                    vals = [parts.get(label,np.zeros(len(response))) for parts,response in zip(split,native)]
                    pieces[label] = arrays[f'band_{order}_0'] @ vals[0]-arrays[f'band_{order}_1'] @ vals[1]
                observed = sum(pieces.values(),observed)
                closure = np.linalg.norm(observed-rot)/np.linalg.norm(rot)
                if closure > 1e-6:
                    raise ArithmeticError(f'The original ADM rows failed to reconstruct the rotation: {closure}')
                result[order] = dict(norm=float(np.linalg.norm(rot)),closure=float(closure),
                                     terms=contributions(pieces,rot))
            budgets['reverse' if reverse else 'forward'] = result
        band_c,band_f = arrays['band_32_0'],arrays['band_32_1']
        modes = ((band_f @ new)-(band_c @ old))*weights
        signed = (modes.T @ modes.sum(axis=1))/(np.linalg.norm(modes.sum(axis=1))**2)
        most_active = np.argsort(np.abs(signed))[-12:][::-1]
        matched = track_principal_pairs((old,new),(old,new),most_active[:2],(None,None))
        original_norm = {
            order: original_norm_rotation((old,new),sig,weights,
                                          (arrays[f'band_{order}_0'],arrays[f'band_{order}_1']),
                                          (adm.as_double(a[3]),adm.as_double(b[3])),matched)
            for order in bands
        }
        report['gauge_results'][gauge] = dict(overlap=overlap,budgets=budgets,original_norm=original_norm,
             active_modes=[dict(index=int(k),cosine=float(sig[k]),signed_share=float(signed[k])) for k in most_active])
        arrays.update({f'{gauge}_{name}':value for name,value in dict(
            old=old,new=new,singular=sig,weights=weights,
            coarse_lock=adm.as_double(a[0]),fine_lock=adm.as_double(b[0]),
            fine_row=adm.as_double(b[1]),fine_scale=float(b[2]),
            actual_coarse=adm.as_double(a[3]),actual_fine=adm.as_double(b[3])).items()})
        for i,mesh in enumerate(MESHES):
            rows,rhs = native_response_rows(archive,work,mesh,gauge,reference,data[i][1])
            _,baseline,_ = fit_native_preservation_rows(data[i][2],data[i][0],rows,rhs,cutoff)
            arrays[f'{gauge}_matched_row_{i}'] = adm.as_double(rows[1:2,:])
            arrays[f'{gauge}_matched_drive_{i}'] = np.array([float(rhs[1,3]-mul(rows[1:2,:],baseline)[0,3])])
        print(f'{gauge}: traced both orders of the original ADM groups',flush=True)
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    np.savez(cache,**arrays)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--work',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--confirm-lapse',action='store_true')
    args = parser.parse_args()
    with mp.workdps(52):
        if args.confirm_lapse:
            confirm_original_lapse(args.archive,args.cache,args.output)
        elif args.work is None:
            parser.error('--work is required to assemble the rotation comparison')
        else:
            evaluate(args.archive,args.work,args.output,args.cache)


if __name__ == '__main__':
    main()
