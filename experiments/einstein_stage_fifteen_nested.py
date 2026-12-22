"""Compare stage-fifteen drives on a shared state in nested exterior spaces."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp
import numpy as np

import einstein_compact_link_precision as adm
from einstein_junction_correction_origin import momentum_kinetic_balance, named_primary_groups
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, REFERENCE, as_report, edges_of_phase, horizontal, master_components,
    mul, norms, orthogonal_columns, project_off, replay,
)
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, regional_norms
from einstein_stage_fifteen_action_replay import load_local_checkpoint as load, save_local_checkpoint as save
from einstein_stage_fifteen_fixed_state import (
    common_weighted_samples, physical_difference, radial_cuts, weighted_face_fields,
)
from einstein_junction_radial_norm import transfer_tensor_samples

PANELS = (16, 32, 64)
AVAILABLE_PANELS = (*PANELS, 128)
CHARTS = ('baseline', 'paired4')


def face_embedding(old, new, old_cuts, new_cuts, order):
    """Transfer the coarse splines panel by panel before taking the fine overlap."""
    if not set(old_cuts).issubset(new_cuts):
        raise ValueError('Expected nested rational radial breakpoints')
    old_count, new_count = order*(len(old_cuts)-1), order*(len(new_cuts)-1)
    components = len(ANGULAR_WEIGHTS)
    if (old.rows, new.rows) != (components*old_count, components*new_count):
        raise ValueError('Quadrature dimensions differ from the radial breakpoints')
    if old_cuts == new_cuts:
        if old.cols == new.cols and old._matrix__data == new._matrix__data:
            return mp.eye(old.cols),mp.mpf(0)
        overlap = mul(adm.transpose(new),old)
        batches = (slice(i,min(i+256,old.rows)) for i in range(0,old.rows,256))
        measure = adm.product_residual_norm(overlap)
        defect = mp.fsum(measure(new[rows,:],old[rows,:])**2 for rows in batches)
        return overlap,mp.sqrt(defect)
    indices = {edge:i for i,edge in enumerate(new_cuts)}
    edges = list(zip(old_cuts,old_cuts[1:]))

    def panel_batches():
        unchanged = [(i,indices[a]) for i,(a,b) in enumerate(edges) if indices[b]-indices[a] == 1]
        for k in range(components):
            for start in range(0,len(unchanged),12):
                panels = unchanged[start:start+12]
                coarse = adm.stack(*(old[k*old_count+i*order:k*old_count+(i+1)*order,:] for i,_ in panels))
                fine = adm.stack(*(new[k*new_count+j*order:k*new_count+(j+1)*order,:] for _,j in panels))
                yield fine,coarse
        for i,(a,b) in enumerate(edges):
            lo,hi = indices[a],indices[b]
            if hi-lo == 1:
                continue
            coarse = adm.stack(*(old[k*old_count+i*order:k*old_count+(i+1)*order,:] for k in range(components)))
            fine = adm.stack(*(new[k*new_count+lo*order:k*new_count+hi*order,:] for k in range(components)))
            values = transfer_tensor_samples(coarse,(a,b),new_cuts[lo:hi+1],order,order)
            transferred = adm.stack(*(values[:,k*old.cols:(k+1)*old.cols] for k in range(components)))
            yield fine,transferred

    overlap = mp.zeros(new.cols,old.cols)
    for fine,coarse in panel_batches():
        overlap += mul(adm.transpose(fine),coarse)
    measure = adm.product_residual_norm(overlap)
    defect = mp.fsum(measure(fine,coarse)**2 for fine,coarse in panel_batches())
    return overlap,mp.sqrt(defect)


def nested_embedding(base, target, panels, reference, cutoff):
    old,source_tangent,base_dimension,_ = base
    fine,target_tangent,target_dimension,_ = target
    maps, errors = zip(*(face_embedding(a,b,radial_cuts(PANELS[0],reference['boundary_panels'],inner),
                                      radial_cuts(panels,reference['boundary_panels'],inner),reference['order'])
                         for a,b,inner in zip(old,fine,(True,False))))
    if max(errors) >= cutoff:
        raise ArithmeticError(f'Tensor trial spaces do not embed to the required accuracy: {errors}')
    tensor = adm.diagonal(maps[0],mp.eye(1),maps[1],mp.eye(1))
    lifted = mul(tensor,source_tangent)
    projected = mul(target_tangent.T,lifted)
    discarded = lifted-mul(target_tangent,projected)
    normals,_,_ = adm.row_span(discarded,cutoff,tight_bounds=True)
    q = source_tangent.cols
    p = q+6
    old_count = (base_dimension-2*p)//2
    fine_count = (target_dimension-2*(target_tangent.cols+6))//2
    if fine_count < old_count:
        raise ValueError('The refined link lost an inherited explicit shift slot')
    shifts = mp.zeros(fine_count,old_count)
    shifts[:old_count,:] = mp.eye(old_count)
    mapping = adm.diagonal(projected,mp.eye(6),projected,mp.eye(6),shifts,shifts)
    rows = mp.zeros(2*normals.rows,mapping.cols)
    rows[:normals.rows,:q] = normals
    rows[normals.rows:,p:p+q] = normals
    remaining = mp.norm(project_off(normals,discarded.T))
    return mapping,rows,dict(tensor_reconstruction=list(map(as_report,errors)),
                             lapse_normal_rank=normals.rows,lapse_projection_error=as_report(remaining))


def archive_stem(panels, chart):
    return f'tenth-64-28-52-{chart}' if panels == 64 else f'{chart}-{panels}'


def get_link(archive, panels, chart):
    exported = archive/f'refinement15-{panels}-{chart}-link.pkl'
    path = exported if exported.exists() else archive/f'{archive_stem(panels,chart)}.pkl'
    return load(path)[0]


def phase_geometry(link):
    return SimpleNamespace(comparison_geometry=link.comparison_geometry,charge_start=link.charge_start,
                           master_field=link.master_field,master_momentum_rows=link.master_momentum_rows)


def kinetic_link(link):
    geometry = phase_geometry(link)
    geometry.fixed_phase = link.fixed_phase
    geometry.identity = SimpleNamespace(rows=link.identity.rows)
    geometry.null_velocity = link.null_velocity
    geometry.hamiltonian_drift = link.hamiltonian_drift
    return geometry



def geometry_input(archive,panels,chart):
    link = get_link(archive,panels,chart)
    return (*link.comparison_geometry[:2],link.identity.rows,link.frames)


@lru_cache(maxsize=1)
def coarse_geometry(archive):
    return geometry_input(archive,PANELS[0],CHARTS[0])


def get_chain(archive, work, panels, chart, gauge, reference):
    key = f'{panels}-{chart}-{gauge}'
    target = work/f'chain-{key}.pkl'
    if target.exists():
        return load(target)
    exported = archive/f'refinement15-{panels}-{chart}-{gauge}-through15.pkl'
    if exported.exists():
        frame,history = load(exported)
        return frame,tuple(history[13:15])
    stem = archive_stem(panels,chart)
    if panels == 64:
        frame,history = load(archive/f'{stem}-{gauge}-through-twelve.pkl')
        previous = history[-1]
    else:
        frame,_ = load(archive/f'{stem}-{gauge}.pkl')
        previous = load(archive/f'twelfth-{chart}-{panels}-{gauge}-rows.pkl')
    mult,row = (mp.mpf(reference['cutoffs'][name]) for name in ('multiplier','row'))
    chain = tuple(replay(frame,mult,row,steps=3,previous=previous)[-2:])
    result = replace(frame,link=None),chain
    save(target,result)
    return result


def pullback_rows(rows, mapping, q, fine_q):
    """Use the two equal canonical blocks and the inherited explicit slots."""
    p,fine_p = q+6,fine_q+6
    coarse_tail,fine_tail = 2*p,2*fine_p
    old_shifts = (mapping.cols-coarse_tail)//2
    fine_shifts = (mapping.rows-fine_tail)//2
    fields = mul(adm.stack(rows[:,:fine_q],rows[:,fine_p:fine_p+fine_q]),mapping[:fine_q,:q])
    return horizontal(fields[:rows.rows,:],rows[:,fine_q:fine_p],
                      fields[rows.rows:,:],rows[:,fine_p+fine_q:fine_tail],
                      rows[:,fine_tail:fine_tail+old_shifts],
                      rows[:,fine_tail+fine_shifts:fine_tail+fine_shifts+old_shifts])


def relative_frame_translation(pull, relative):
    """Recover the translation in the frame shear from independent trace slots."""
    from scipy.linalg import qr

    _,_,indices = qr(adm.as_double(relative),mode='economic',pivoting=True)
    slots = tuple(map(int,indices[:relative.rows]))
    trace = horizontal(*(relative[:,j] for j in slots))
    difference = horizontal(*(pull[:,j] for j in slots))
    for i,j in enumerate(slots):
        difference[j,i] -= 1
    return mul(difference,adm.inverse(trace))


def make_problem(archive, work, panels, chart, reference, cutoff):
    path = work/f'problem-{panels}-{chart}.pkl'
    if path.exists():
        return
    print(f'Building nested transfer and pulled rows for {panels} {chart}',flush=True)
    base = coarse_geometry(archive)
    q = base[1].cols
    if (panels,chart) == (PANELS[0],CHARTS[0]):
        dimension,frames = base[2:]
        fine_q = q
        mapping,normals,geometry = mp.eye(dimension),mp.zeros(0,dimension),{}
    else:
        target = geometry_input(archive,panels,chart)
        fine_q,frames = target[1].cols,target[3]
        mapping,normals,geometry = nested_embedding(base,target,panels,reference,cutoff)
        del target
    del base
    print(f'Checked {panels} {chart} geometry {geometry}',flush=True)
    relative = frames[:3,:]-frames[3:,:]
    pulled = {}
    for gauge in GAUGES:
        frame,(fourteen,fifteen) = get_chain(archive,work,panels,chart,gauge,reference)
        print(f'Pulling {panels} {chart} {gauge} rows',flush=True)
        if fourteen.new.rows != 1 or fifteen.new.rows != 1:
            raise ArithmeticError('Expected one preservation row at each of stages fourteen and fifteen')
        norm = mp.norm(fifteen.lift)
        parent = mul(fifteen.lift/norm,fifteen.inherited)
        original = mul(parent,frame.drift)
        rows = adm.stack(fifteen.inherited,frame.endpoint_rows,fourteen.new,fifteen.new,original)
        if gauge == 'inner':
            translation = relative_frame_translation(frame.pull,relative)
            rows += mul(mul(rows,translation),relative)
        rows = pullback_rows(rows,mapping,q,fine_q)
        i = fifteen.inherited.rows
        j = i+frame.endpoint_rows.rows
        pulled[gauge] = dict(rows=rows[:i,:],offsets=fifteen.offsets,
                             endpoint=rows[i:j,:],endpoint_values=frame.endpoint_values,
                             primary_rank=frame.rows.rows,
                             fourteenth=rows[j:j+1,:],fourteenth_targets=fourteen.new_offsets,
                             final=rows[j+1:j+2,:],final_targets=fifteen.new_offsets,
                             raw=rows[j+2:j+3,:],normalization=norm)
    save(path,(mapping,normals,geometry,pulled))
    print(f'Wrote {path.name}',flush=True)


def incremental_span(locked, equations, cutoff):
    """Resolve successive smaller singular scales in MP after projecting hard rows."""
    added = mp.zeros(0,equations.cols)
    if not equations.rows:
        return added
    projected = project_off(locked,equations.T) if locked.rows else equations.T
    for _ in range(10):
        response = (project_off(added,projected) if added.rows else projected).T
        if mp.norm(response) <= cutoff:
            return added
        left,singular,_ = np.linalg.svd(adm.as_double(response),full_matrices=False)
        floor = 8*np.finfo(float).eps*max(response.rows,response.cols)*singular[0]
        rank = int(np.count_nonzero(singular > max(floor,float(cutoff))))
        if not rank:
            tail = adm.spectral_norm_bound(response)
            if tail <= cutoff:
                return added
            weak,_,_ = adm.row_span(response,cutoff,tight_bounds=True)
        else:
            weak = mul(adm.matrix(left[:,:rank].T/singular[:rank,None]),response)
        columns = project_off(locked,weak.T) if locked.rows else weak.T
        if added.rows:
            columns = project_off(added,columns)
        added = adm.stack(added,orthogonal_columns(columns).T)
    raise ArithmeticError('The common affine row space did not stabilize')


def fit_block(locked, seed, equations, targets, cutoff):
    """Fit independent equations without squaring their condition number."""
    from scipy.linalg import qr

    added = incremental_span(locked,equations,cutoff)
    if added.rows:
        design = mul(equations,added.T)
        rhs = targets-mul(equations,seed)
        # Choose an independent square block with column equilibration only for
        # pivoting. The selected equations are solved at the original precision.
        scales = [mp.norm(design[:,i]) for i in range(design.cols)]
        _,_,pivots = qr(adm.as_double(mul(design,mp.diag([1/value for value in scales])).T),
                        mode='economic',pivoting=True)
        pivots = pivots[:added.rows]
        square = adm.stack(*(design[int(i):int(i)+1,:] for i in pivots))
        selected_rhs = adm.stack(*(rhs[int(i):int(i)+1,:] for i in pivots))
        seed = seed+mul(added.T,mul(adm.inverse(square),selected_rhs))
        locked = adm.stack(locked,added)
    return locked,seed,norms(mul(equations,seed)-targets)


def master_amplitudes(link, seed):
    """Choose the two displacement and two momentum projections before the fit."""
    q0,p0 = master_components(link,seed)
    q_basis = orthogonal_columns(horizontal(q0[:,0],q0[:,2]))
    p_basis = orthogonal_columns(horizontal(p0[:,1],p0[:,3]))
    _,p,_ = edges_of_phase(link)
    probes = mp.zeros(4,seed.rows)
    probes[:2,:] = mul(q_basis.T,link.master_field)
    probes[2:,p:p+link.master_momentum_rows.cols] = mul(p_basis.T,link.master_momentum_rows)
    return probes


def state_pairs(link,state):
    q,p,_ = edges_of_phase(link)
    pair = mul(state[:q,:].T,state[p:p+q,:])
    return pair-pair.T


def pairing_rows(link,state):
    """Map a variation of the second argument to its bulk canonical pairing."""
    q,p,_ = edges_of_phase(link)
    rows = mp.matrix(state.cols,state.rows)
    rows[:,:q] = -adm.transpose(state[p:p+q,:])
    rows[:,p:p+q] = adm.transpose(state[:q,:])
    return rows


def fits_at_fixed_pairing(link, state, target, locked, cutoff):
    """Hold inherited rows and master probes while recovering the bulk pairing."""
    original = state.copy()
    to_locked = adm.multiply_right(locked.T)
    from_locked = adm.multiply_right(locked)
    for j in range(1,state.cols):
        covectors = pairing_rows(link,state[:,:j])
        tangent = covectors-from_locked(to_locked(covectors))
        residual = target[:j,j:j+1]-mul(covectors,state[:,j:j+1])
        _,delta,_ = fit_block(mp.zeros(0,state.rows),mp.zeros(state.rows,1),tangent,residual,cutoff)
        state[:,j:j+1] += delta
    return state,norms(state-original),as_report(mp.norm(state_pairs(link,state)-target))


def constraint_blocks(work, panels, charts, columns):
    """Yield the equations in the coarse physical coordinates."""
    for n in panels:
        for chart in charts:
            _,normals,geometry,pulled = load(work/f'problem-{n}-{chart}.pkl')
            yield f'{n}/{chart}/geometry',normals,mp.zeros(normals.rows,columns),geometry
            for gauge,data in pulled.items():
                rows = adm.stack(data['endpoint'],data['rows'])
                rhs = adm.stack(data['endpoint_values'],data['offsets'])
                yield f'{n}/{chart}/{gauge}',rows,rhs,None


def save_frozen_state(work, state, locked, probes, report):
    """Persist the phase-space input separately from the large operator caches."""
    digits = mp.mp.dps+9
    phase = dict(working_digits=mp.mp.dps, coordinate_chart='16-panel baseline average frame',
                 phase_columns=PHASE_COLUMNS,panels=report['panels'], charts=report['charts'],
                 values=[[mp.nstr(value,digits) for value in row] for row in state.tolist()])
    if mp.matrix(phase['values']) != state:
        raise ArithmeticError('The portable frozen state lost working precision')
    save(work/'shared-state.pkl',(state,locked,probes,report))
    (work/'frozen-state.json').write_text(json.dumps(phase,separators=(',',':'))+'\n')


def read_frozen_phase(path, panels, charts):
    phase = json.loads(path.read_text())
    if (phase['working_digits'] != mp.mp.dps
            or phase['coordinate_chart'] != '16-panel baseline average frame'
            or tuple(phase['phase_columns']) != PHASE_COLUMNS
            or phase['panels'] != list(panels)
            or tuple(phase['charts']) != tuple(charts)):
        raise ValueError('The portable frozen phase does not match this sweep')
    return mp.matrix(phase['values'])


def fit_common(archive, work, panels, charts, reference, cutoff, frozen_phase=None):
    base = get_link(archive,PANELS[0],CHARTS[0])
    exported = archive/'refinement15-16-paired4-stage14.pkl'
    seed_path = exported if exported.exists() else archive/'stage15-origin-input-16-average.pkl'
    _,initial,old_locked,*_ = load(seed_path)
    probes = master_amplitudes(base,initial)
    _,_,tail = edges_of_phase(base)
    charges = base.identity[tail-6:tail,:]
    values = horizontal(base.fixed_phase,base.fixed_phase)[tail-6:tail,:]
    base = phase_geometry(base)
    print('Assembling one affine system in the 16-panel native coordinates',flush=True)
    if frozen_phase is None:
        locked,state,_ = fit_block(mp.zeros(0,initial.rows),initial,charges,values,cutoff)
    else:
        state = read_frozen_phase(frozen_phase,panels,charts)
        if (state.rows,state.cols) != (initial.rows,initial.cols):
            raise ValueError('The portable phase has the wrong canonical dimensions')
        locked = incremental_span(mp.zeros(0,state.rows),charges,cutoff)
    blocks = []
    for name,rows,rhs,geometry in constraint_blocks(work,panels,charts,initial.cols):
        if frozen_phase is None:
            locked,state,defect = fit_block(locked,state,rows,rhs,cutoff)
        else:
            locked = adm.stack(locked,incremental_span(locked,rows,cutoff))
            defect = norms(mul(rows,state)-rhs)
        if geometry is not None:
            print(name,geometry,flush=True)
        print(name,'rank',locked.rows,'residual',defect,flush=True)
        blocks.append((name,rows,rhs))

    maximum = max(1,mp.norm(state))
    tolerance = 100*cutoff*maximum
    fit_rank = locked.rows
    if frozen_phase is None:
        tested,state_with_probes,defect = fit_block(locked,state,probes,mul(probes,initial),cutoff)
        if max(map(mp.mpf,defect)) < tolerance:
            locked,state = tested,state_with_probes
            probe_mode = 'four anchored projections'
        else:
            probe_mode = 'closest on the joint ADM surface'
        state,pairing_update,pair_error = fits_at_fixed_pairing(base,state,state_pairs(base,initial),locked,cutoff)
    else:
        tested = adm.stack(locked,incremental_span(locked,probes,cutoff))
        locked = tested
        probe_mode = 'unchanged portable phase'
        pairing_update = norms(state-state)
        pair_error = as_report(mp.norm(state_pairs(base,state)-state_pairs(base,initial)))
    residuals = {name:norms(mul(rows,state)-rhs) for name,rows,rhs in blocks}
    worst = max(mp.mpf(x) for group in residuals.values() for x in group)
    q0,p0 = master_components(base,initial)
    q1,p1 = master_components(base,state)
    report = dict(panels=panels,charts=charts,cutoff=as_report(cutoff),rank=fit_rank,
                  anchored_rank=locked.rows,master_amplitude_rank=tested.rows-fit_rank,
                  tolerance=as_report(tolerance),maximum_residual=as_report(worst),
                  condition_residuals=residuals,charge_error=norms(mul(charges,state)-values),
                  packet_change=norms(state-initial),master_position=norms(q1),master_momenta=norms(p1),
                  seed_master_position=norms(q0),seed_master_momenta=norms(p0),
                  master_position_change=norms(q1-q0),master_momenta_change=norms(p1-p0),
                  amplitude_mode=probe_mode,amplitude_defect=norms(mul(probes,state-initial)),
                  pairing_error=pair_error,pairing_update=pairing_update,
                  pairing_strength=as_report(mp.norm(state_pairs(base,state))),
                  archived_tangent_rank=old_locked.rows)
    (work/'shared-fit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)
    largest = max(worst,*map(mp.mpf,report['charge_error']))
    if frozen_phase is not None:
        largest = max(largest,mp.mpf(pair_error),*map(mp.mpf,report['amplitude_defect']))
    if largest > tolerance:
        raise ArithmeticError('The frozen state does not meet the joint stage-fourteen test')
    save_frozen_state(work,state,locked,probes,report)


def frozen_mesh_checks(work, panels, charts, state, tolerance):
    """Check the transported input before any affine correction on the new meshes."""
    checks = {}
    for n in panels:
        for chart in charts:
            _,normal,geometry,pulled = load(work/f'problem-{n}-{chart}.pkl')
            gauges = {}
            lapse = mul(normal,state)
            half = normal.rows//2
            lapse_metric = norms(lapse[:half,:])
            lapse_momentum = norms(lapse[half:,:])
            physical_residuals = norms(lapse)
            for gauge,data in pulled.items():
                inherited = mul(data['rows'],state)-data['offsets']
                # Replay appends the stage-fourteen row last in the inherited block.
                earlier = norms(inherited[:inherited.rows-1,:])
                fourteen = norms(mul(data['fourteenth'],state)-data['fourteenth_targets'])
                endpoints = norms(mul(data['endpoint'],state)-data['endpoint_values'])
                raw = -mul(data['raw'],state)
                drive = data['final_targets']-mul(data['final'],state)
                physical_residuals.extend((*earlier,*fourteen,*endpoints))
                gauges[gauge] = dict(through_stage_thirteen=earlier,stage_fourteen=fourteen,
                                     endpoints=endpoints,
                                     raw_drive_reconstruction=norms(raw-drive/data['normalization']))
                if 'primary_rank' in data:
                    gauges[gauge]['primary'] = norms(inherited[:data['primary_rank'],:])
            maximum = max(map(mp.mpf,physical_residuals))
            checks[f'{n}/{chart}'] = dict(geometry=geometry,lapse_metric=lapse_metric,
                                         lapse_momentum=lapse_momentum,gauges=gauges,
                                         maximum=as_report(maximum),compatible=maximum <= tolerance)
    return checks


def trace_input(archive,work,panels,charts,source):
    """Locate the first defects of an untouched input in archived ADM equations."""
    state,_,_,_ = load(source)
    report = {}
    for n in panels:
        for chart in charts:
            mapping,_,_,_ = load(work/f'problem-{n}-{chart}.pkl')
            native = mul(mapping,state)
            gauges = {}
            for gauge in GAUGES:
                frame,history = load(archive/f'refinement15-{n}-{chart}-{gauge}-through15.pkl')
                phase = native if gauge == 'average' else mul(frame.pull,native)
                first = history[0]
                primary = mul(first.inherited,phase)-first.offsets
                primary_reference = mul(adm.transpose(first.inherited),first.offsets)
                physical = mul(frame.equations,phase-primary_reference)
                groups = {}
                for name,indices in named_primary_groups(frame.groups):
                    rows = range(indices.start,indices.stop)
                    scales = [mp.norm(frame.equations[i,:]) or 1 for i in rows]
                    groups[name] = [
                        as_report(max((abs(physical[i,k])/scale for i,scale in zip(rows,scales)),default=0))
                        for k in range(state.cols)]
                sequence = [{'stage':i,'new':norms(mul(stage.new,phase)-stage.new_offsets)}
                            for i,stage in enumerate(history[:14],1)]
                gauges[gauge] = dict(primary=norms(primary),primary_groups=groups,stage_sequence=sequence)
                del frame,history
            report[f'{n}/{chart}'] = gauges
            print(f'Traced original input on {n} {chart}',flush=True)
    (work/'frozen-input-trace.json').write_text(json.dumps(report,indent=2)+'\n')


def extend_common(archive, work, panels, charts, source, cutoff):
    """Test the frozen input and, if necessary, extend the joint affine solve."""
    if source.resolve() == (work/'shared-state.pkl').resolve():
        raise ValueError('Keep the original preparation in a separate checkpoint')
    frozen,locked,probes,previous = load(source)
    inherited_panels = list(previous['panels'])
    if list(panels[:len(inherited_panels)]) != inherited_panels or tuple(charts) != tuple(previous['charts']):
        raise ValueError('The refinement must extend the saved mesh and chart sequence')
    if as_report(cutoff) != previous['cutoff']:
        raise ValueError('Use the saved phase with its preparation rank cutoff')
    extra = panels[len(inherited_panels):]
    if not extra:
        raise ValueError('Provide at least one additional mesh')
    tolerance = mp.mpf(previous['tolerance'])
    before = frozen_mesh_checks(work,extra,charts,frozen,tolerance)
    (work/'extension-check.json').write_text(json.dumps(before,indent=2)+'\n')
    print(json.dumps(before,indent=2),flush=True)
    compatible = all(data['compatible'] for data in before.values())
    state = frozen.copy()
    old_rank = locked.rows
    pairing_error = '0.0'
    pairing_update = norms(state-frozen)
    base = phase_geometry(get_link(archive,PANELS[0],CHARTS[0]))
    # Lock the larger homogeneous space even when the frozen point already
    # meets the new equations. Subsequent corrections must preserve those rows.
    locked = adm.stack(locked,incremental_span(locked,probes,cutoff))
    for name,rows,rhs,_ in constraint_blocks(work,extra,charts,state.cols):
        if compatible:
            locked = adm.stack(locked,incremental_span(locked,rows,cutoff))
        else:
            locked,state,defect = fit_block(locked,state,rows,rhs,cutoff)
            print(name,'extended rank',locked.rows,'residual',defect,flush=True)
    if not compatible:
        pair = state_pairs(base,frozen)
        state,pairing_update,pairing_error = fits_at_fixed_pairing(base,state,pair,locked,cutoff)

    residuals = {name:norms(mul(rows,state)-rhs)
                 for name,rows,rhs,_ in constraint_blocks(work,panels,charts,state.cols)}
    maximum = max(mp.mpf(x) for group in residuals.values() for x in group)
    _,_,tail = edges_of_phase(base)
    charges = norms((state-frozen)[tail-6:tail,:])
    amplitudes = norms(mul(probes,state-frozen))
    q,p = master_components(base,state-frozen)
    report = dict(previous,panels=list(panels),rank=previous['rank']+locked.rows-old_rank,
                  anchored_rank=locked.rows,condition_residuals=residuals,
                  maximum_residual=as_report(maximum),
                  extension=dict(source_panels=inherited_panels,frozen_compatible=compatible,
                                 before=before,extra_locked_rank=locked.rows-old_rank,
                                 phase_change=norms(state-frozen),charge_change=charges,
                                 amplitude_change=amplitudes,master_position_change=norms(q),
                                 master_momenta_change=norms(p),pairing_update=pairing_update,
                                 pairing_error=pairing_error))
    (work/'extended-fit.json').write_text(json.dumps(report,indent=2)+'\n')
    largest = max(maximum,mp.mpf(pairing_error),*map(mp.mpf,(*charges,*amplitudes)))
    if largest > tolerance:
        raise ArithmeticError('The enlarged joint preparation is incompatible at the saved tolerance')
    save_frozen_state(work,state,locked,probes,report)


def probe_master_shape(archive,work,source,cutoff,damping=None,candidate_work=None):
    """Test regularized displacement changes at fixed constraints and bulk pairing."""
    previous,_,_,_ = load(source)
    fixed,locked,probes,fit = load(work/'shared-state.pkl')
    base = phase_geometry(get_link(archive,PANELS[0],CHARTS[0]))
    _,_,tail = edges_of_phase(base)
    field = base.master_field
    double_field = adm.as_double(field)
    initial,_ = master_components(base,fixed-previous)
    pair = state_pairs(base,fixed)
    checks = []
    dampings = (damping,) if damping is not None else (1e-2,1e-3,1e-4)
    for damping in dampings:
        state = fixed.copy()
        scales = []
        for j in (0,2):
            others = horizontal(*(state[:,i] for i in range(state.cols) if i != j))
            pairs = pairing_rows(base,others)
            tangent = adm.stack(locked,incremental_span(locked,pairs,cutoff))
            double_tangent = adm.as_double(tangent)
            response = double_field-(double_field@double_tangent.T)@double_tangent
            left,singular,right = np.linalg.svd(response,full_matrices=False)
            scale = damping*singular[0]
            error = adm.as_double(mul(field,previous[:,j:j+1]-state[:,j:j+1]))
            gain = singular/(singular**2+scale**2)
            delta = adm.matrix(right.T@(gain[:,None]*(left.T@error)))
            state[:,j:j+1] += project_off(tangent,delta)
            scales.append(float(scale))
        displacement,momentum = master_components(base,state-previous)
        change = state-fixed
        defect = mp.norm(state_pairs(base,state)-pair)
        tolerance = mp.mpf(fit['tolerance'])
        if max(defect,mp.norm(mul(locked,change))) > tolerance:
            raise ArithmeticError('The displacement trial changed a fixed constraint or pairing')
        checks.append(dict(relative_damping=damping,damping=scales,phase_change=norms(change),
                           displacement_error=norms(displacement),momentum_error=norms(momentum),
                           charge_change=norms(change[tail-6:tail,:]),pairing_error=as_report(defect),
                           locked_change=norms(mul(locked,change))))
    report = dict(initial_displacement_error=norms(initial),fixed_phase_norm=norms(fixed),trials=checks)
    if candidate_work is None:
        (work/'master-shape-probe.json').write_text(json.dumps(report,indent=2)+'\n')
    else:
        if candidate_work.resolve() == work.resolve() or len(checks) != 1:
            raise ValueError('Materialize one displacement trial in a separate work directory')
        residuals = {name:norms(mul(rows,state)-rhs)
                     for name,rows,rhs,_ in constraint_blocks(work,fit['panels'],fit['charts'],state.cols)}
        maximum = max(mp.mpf(value) for group in residuals.values() for value in group)
        if maximum > mp.mpf(fit['tolerance']):
            raise ArithmeticError('The displacement candidate fails an original ADM row')
        candidate_work.mkdir(parents=True,exist_ok=True)
        info = dict(fit,shape_control=checks[0],maximum_residual=as_report(maximum),
                    condition_residuals=residuals)
        save_frozen_state(candidate_work,state,locked,probes,info)
        (candidate_work/'shape-fit.json').write_text(json.dumps(info,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


def response_summary(row, state, locked, sign):
    final = sign*row['final']
    rhs = sign*row['final_targets']
    residual = rhs-mul(final,state)
    response = mp.norm(project_off(locked,final.T))
    raw = -sign*mul(row['raw'],state)
    return dict(normalized_drive=[as_report(v) for v in residual],
                raw_adm_drive=[as_report(v) for v in raw],
                projected_response=as_report(response),
                drive_reconstruction=norms(raw-residual/row['normalization']),
                minimum_single_row_correction=[as_report(v/response) for v in residual] if response else None)


def relative_difference(reference, difference):
    return [as_report(mp.mpf(b)/mp.mpf(a)) if mp.mpf(a) else None for a,b in zip(reference,difference)]


def profile_shape_fraction(coarse, fine, difference):
    """Resolve squared profile differences into change of norm and direction."""
    fractions = []
    for a,b,residual in zip(coarse,fine,difference):
        separation = mp.mpf(residual)
        amplitude = abs(mp.mpf(b)-mp.mpf(a))
        fractions.append(as_report(max(0,1-(amplitude/separation)**2)) if separation else None)
    return fractions


def audit_common(archive, work, panels, charts, reference, cutoff):
    """Measure the shared tangent and reconstruct the matched ADM drive."""
    if tuple(charts) != CHARTS:
        raise ValueError('The increment compares the baseline and matched collar charts')
    state,locked,probes,fit_report = load(work/'shared-state.pkl')
    if not set(panels).issubset(fit_report['panels']) or tuple(fit_report['charts']) != CHARTS:
        raise ValueError('The requested meshes must be covered by the frozen preparation')
    base = phase_geometry(get_link(archive,PANELS[0],CHARTS[0]))
    q,p,_ = edges_of_phase(base)
    momentum = mp.zeros(base.master_momentum_rows.rows,state.rows)
    momentum[:,p:p+q] = base.master_momentum_rows
    master_rows = adm.stack(probes,momentum)
    locked = adm.stack(locked,incremental_span(locked,master_rows,cutoff))
    reference_base = dict(reference,panels=PANELS[0])
    unions = tuple(sorted(set().union(*(radial_cuts(n,reference['boundary_panels'],inner) for n in panels)))
                   for inner in (True,False))
    previous,anchors,report = {},{},{}
    for n in panels:
        print(f'Reconstructing the stage-fifteen drive on mesh {n}',flush=True)
        _,_,_,baseline_rows = load(work/f'problem-{n}-baseline.pkl')
        mapping,normal,geometry,matched_rows = load(work/f'problem-{n}-paired4.pkl')
        model = kinetic_link(get_link(archive,n,'paired4'))
        frozen = mul(mapping,state[:,3:4])
        tensor_defect = max(map(mp.mpf,geometry['tensor_reconstruction']))
        tangent_defect = mp.mpf(geometry['lapse_projection_error'])
        normal_residual = mp.norm(mul(normal,state[:,3:4]))
        # The stored sampler reconstruction and restricted lapse errors are
        # Frobenius bounds on the tensor transfer applied to this phase column.
        transport_bound = (tensor_defect+tangent_defect)*mp.norm(state[:,3:4])
        transport_bound += (1+tensor_defect)*normal_residual
        samples = {}
        report[n] = {}
        for gauge in GAUGES:
            rows = dict(zip(CHARTS,(baseline_rows[gauge],matched_rows[gauge])))
            signs = {}
            for chart,row in rows.items():
                direction = project_off(locked,row['final'].T)
                anchor = anchors.setdefault(chart,direction)
                signs[chart] = 1 if mp.fdot(anchor,direction) >= 0 else -1
            final = adm.stack(*(row['final'] for row in rows.values()))
            rhs = adm.stack(*(row['final_targets'] for row in rows.values()))
            _,baseline,paired = fit_native_preservation_rows(locked,state,final,rhs,cutoff)
            update = paired[:,3:4]-baseline[:,3:4]
            weights = tuple(weighted_face_fields(base,update))
            profiles = {}
            for order in (24,32):
                values = common_weighted_samples(weights,reference_base,unions,order)
                size = physical_difference(values,tuple(value*0 for value in values),1)
                profiles[order] = {'norms':size}
                if gauge in previous:
                    difference = physical_difference(values,previous[gauge][order],1)
                    profiles[order].update(mesh_difference=difference,
                        relative_momentum_difference=relative_difference(size['momentum'],difference['momentum']))
                samples.setdefault(gauge,{})[order] = values

            frame,(_,stage) = get_chain(archive,work,n,'paired4',gauge,reference)
            frame = replace(frame,link=model)
            gauged = frozen if gauge == 'average' else mul(frame.pull,frozen)
            sign = signs['paired4']
            stage = replace(stage,lift=sign*stage.lift/mp.norm(stage.lift),
                            offsets=stage.offsets[:,3:4],new_offsets=stage.new_offsets[:,3:4])
            balance,terms = momentum_kinetic_balance(
                frame,stage,gauged,dict(reference,panels=n),return_terms=True)
            kinetic = [terms[key][0,0] for key in ('collar_kinetic','exterior_kinetic','corner_kinetic')]
            total = mp.fsum(kinetic)
            raw = -sign*mul(matched_rows[gauge]['raw'],state)[0,3]
            check = abs(raw+mp.fsum(value[0,0] for value in terms.values()))
            report[n][gauge] = dict(
                geometry=geometry,phase_transfer_bound=as_report(transport_bound),
                frame_round_trip=norms(mul(frame.push,gauged)-frozen),
                response={chart:response_summary(row,state,locked,signs[chart]) for chart,row in rows.items()},
                matched_drive_after_baseline=as_report(sign*(rhs[1,3]-mul(final[1:2,:],baseline)[0,3])),
                inherited_error=norms(mul(stage.inherited,gauged)-stage.offsets),
                final_fit_error=norms(mul(final,paired)-rhs),
                master_data_change=norms(mul(master_rows,paired-state)),
                even_kinetic_sum=as_report(total),
                even_kinetic_uncancelled_fraction=as_report(abs(total)/mp.fsum(map(abs,kinetic))),
                original_drive_error=as_report(check),action_balance=balance,
                matched_increment=profiles,
            )
            if max(check,transport_bound) > mp.mpf(fit_report['tolerance']):
                raise ArithmeticError('The matched action or frozen-state transfer failed its consistency check')
            print(n,gauge,'action discrepancy',as_report(check),'uncancelled kinetic fraction',
                  report[n][gauge]['even_kinetic_uncancelled_fraction'],flush=True)
        report[n]['gauge_difference'] = physical_difference(samples['average'][24],samples['inner'][24],1)
        previous = samples
        (work/'nested-stage-fifteen.json').write_text(json.dumps(dict(
            half_width='1/8',quadrature=reference['order'],digits=mp.mp.dps,frozen_fit=fit_report,
            grid_audits=report),indent=2)+'\n')


def fit_native_preservation_rows(locked,state,rows,targets,cutoff):
    """Fit the baseline and matched increments using a single native projection."""
    response = project_off(locked,rows.T)
    first = response[:,0]
    size = mp.norm(first)
    if size <= cutoff:
        raise ArithmeticError('The native tangent lost the baseline row')
    first /= size
    change = mul(first,(targets[:1,:]-mul(rows[:1,:],state))/size)
    baseline = state+change
    second = project_off(first.T,response[:,1])
    size = mp.norm(second)
    if size <= cutoff:
        raise ArithmeticError('The native tangent lost the matched row in the baseline kernel')
    second /= size
    paired = baseline+mul(second,(targets[1:,:]-mul(rows[1:,:],baseline))/size)
    return adm.stack(locked,first.T,second.T),baseline,paired



def momentum_regions(fields, unions, order, boundary_panels, columns):
    seam = adm.HALF_WIDTH/boundary_panels
    regions = ['seam_cell' if abs((a+b)/2-1) < seam else
               'collar_remainder' if abs((a+b)/2-1) < adm.HALF_WIDTH else 'bulk'
               for cuts in unions for a,b in zip(cuts,cuts[1:]) for _ in range(order)]
    momentum = adm.stack(*(horizontal(*(face[:,(2*k+1)*columns:(2*k+2)*columns]
                                        for k in range(len(ANGULAR_WEIGHTS)))) for face in fields))
    return regional_norms(momentum,regions)


def even_momentum_bands(fields,unions,order,columns):
    """Localize the even momentum mismatch in the common physical quadrature."""
    edges = tuple(map(Fraction,('0','1/4','3/8','1/2','5/8','3/4','7/8','9/8','2')))
    if not set(edges).issubset(set().union(*unions)):
        raise ValueError('The common radial quadrature must resolve the diagnostic band edges')
    bands = list(zip(edges,edges[1:]))
    radial = [mp.mpf(0)]*len(bands)
    angular = [mp.mpf(0)]*len(ANGULAR_WEIGHTS)
    for face,cuts in zip(fields,unions):
        for i,(left,right) in enumerate(zip(cuts,cuts[1:])):
            cells = [mp.norm(face[order*i:order*(i+1),(2*k+2)*columns-1])**2
                     for k in range(len(angular))]
            band = next(j for j,(a,b) in enumerate(bands) if a <= left and right <= b)
            radial[band] += mp.fsum(cells)
            angular = [a+b for a,b in zip(angular,cells)]
    total = mp.fsum(radial)
    return dict(squared_norm=as_report(total),
                radial_fractions={f'{a} to {b}':as_report(value/total) if total else None
                                  for (a,b),value in zip(bands,radial)},
                tensor_fractions={name:as_report(value/total) if total else None
                                  for name,value in zip(('h','b','c','d'),angular)})


def audit_native(archive, work, panels, charts, reference, cutoff):
    """Allow the stage-fifteen correction to use the full tangent on each mesh."""
    if tuple(charts) != CHARTS:
        raise ValueError('The increment compares the baseline and matched collar charts')
    state,_,_,fit_report = load(work/'shared-state.pkl')
    if not set(panels).issubset(fit_report['panels']) or tuple(fit_report['charts']) != CHARTS:
        raise ValueError('The requested meshes must be covered by the frozen preparation')
    unions = tuple(sorted(set().union(*(radial_cuts(n,reference['boundary_panels'],inner) for n in panels)))
                   for inner in (True,False))
    previous,previous_norms,report,anchors = {},{},{},{}
    for n in panels:
        print(f'Auditing corrections in the expanded {n}-panel trial space',flush=True)
        path = archive/f'refinement15-{n}-paired4-stage14.pkl'
        if not path.exists():
            path = archive/f'stage15-origin-input-{n}-average.pkl'
        matched_map,_,native_lock,*_ = load(path)
        mapping,_,_,baseline_problem = load(work/f'problem-{n}-baseline.pkl')
        frozen = mul(mapping,state)
        del mapping
        _,_,_,matched_problem = load(work/f'problem-{n}-paired4.pkl')
        problems = dict(zip(CHARTS,(baseline_problem,matched_problem)))
        base = get_link(archive,n,'baseline')
        base = phase_geometry(base)
        sampled_reference = dict(reference,panels=n)
        pair = state_pairs(base,frozen)
        report[n] = {}
        samples,mesh_norms = {},{}
        for gauge in GAUGES:
            rows,targets,parent_conditions,drives,signs = [],[],{},{},{}
            for chart in charts:
                frame,(_,final) = get_chain(archive,work,n,chart,gauge,reference)
                row = final.new if gauge == 'average' else mul(final.new,frame.pull)
                if chart != 'baseline':
                    row = mul(row,matched_map)
                rows.append(row)
                targets.append(final.new_offsets)
                parent_conditions[chart] = final.inherited,final.offsets,frame.pull
                pulled = problems[chart][gauge]
                anchor = anchors.setdefault(chart,pulled['final'])
                sign = 1 if mp.fdot(anchor,pulled['final']) >= 0 else -1
                signs[chart] = sign
                drive = sign*(pulled['final_targets']-mul(pulled['final'],state))
                raw = -sign*mul(pulled['raw'],state)
                drives[chart] = dict(normalized=[as_report(v) for v in drive],
                                     raw=[as_report(v) for v in raw],
                                     reconstruction=norms(raw-drive/pulled['normalization']))
                del frame,final
            rhs = adm.stack(*targets)
            equations = adm.stack(*rows)
            both,baseline,paired = fit_native_preservation_rows(native_lock,frozen,equations,rhs,cutoff)
            drives['paired4']['after_baseline'] = [
                as_report(signs['paired4']*value) for value in rhs[1:,:]-mul(equations[1:,:],baseline)]
            drives['paired4']['response_in_baseline_kernel'] = as_report(
                abs(mul(equations[1:,:],both[both.rows-1:,:].T)[0]))
            restored,_,pair_error = fits_at_fixed_pairing(base,paired.copy(),pair,both,cutoff)
            if both.rows != native_lock.rows+2:
                raise ArithmeticError('The native correction lost rank on the locked tangent')
            updates = dict(matched_increment=paired-baseline,full_with_pairing=restored-frozen)
            samples[gauge] = {}
            mesh_norms[gauge] = {}
            parent_checks = {}
            for chart,(inherited,offset,pull) in parent_conditions.items():
                same_chart = restored if chart == 'baseline' else mul(matched_map,restored)
                chart_phase = same_chart if gauge == 'average' else mul(pull,same_chart)
                parent_checks[chart] = norms(mul(inherited,chart_phase)-offset)
            outcome = dict(rank=2,locked_rank=native_lock.rows,pairing_error=pair_error,
                           native_constraint_residual=parent_checks,drives=drives,
                           final_fit=norms(mul(equations,restored)-rhs),
                           previous_rows_change=norms(mul(native_lock,restored-frozen)), profiles={})
            for name,delta in updates.items():
                outcome['profiles'][name] = {}
                weighted = tuple(weighted_face_fields(base,delta[:,2:4]))
                for order in (24,32):
                    values = common_weighted_samples(weighted,sampled_reference,unions,order)
                    size = physical_difference(values,tuple(value*0 for value in values),2)
                    profile_report = dict(norms=size)
                    mesh_norms[gauge][name,order] = size['momentum']
                    if order == 24:
                        profile_report['momentum_regions'] = momentum_regions(
                            values,unions,order,reference['boundary_panels'],2)
                    outcome['profiles'][name][order] = profile_report
                    if gauge in previous:
                        difference = physical_difference(values,previous[gauge][name,order],2)
                        profile_report.update(mesh_difference=difference,
                            relative_momentum_difference=relative_difference(size['momentum'],difference['momentum']),
                            momentum_shape_fraction=profile_shape_fraction(
                                previous_norms[gauge][name,order],size['momentum'],difference['momentum']))
                        if order == 24 or (n == panels[-1] and name == 'matched_increment'):
                            increment = tuple(a-b for a,b in zip(values,previous[gauge][name,order]))
                        if order == 24:
                            profile_report['mesh_momentum_regions'] = momentum_regions(
                                increment,unions,order,reference['boundary_panels'],2)
                        if n == panels[-1] and name == 'matched_increment':
                            profile_report['even_momentum_bands'] = even_momentum_bands(increment,unions,order,2)
                    samples[gauge][name,order] = values
            report[n][gauge] = outcome
            print(n,gauge,'native matched increment',outcome['profiles']['matched_increment'][24],flush=True)
        report[n]['gauge_difference'] = {
            name:physical_difference(samples['average'][name,24],samples['inner'][name,24],2)
            for name in updates}
        previous,previous_norms = samples,mesh_norms
        (work/'nested-native-stage-fifteen.json').write_text(json.dumps(dict(phase_columns=['even_q','even_p'],
            grid_audits=report),indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase',choices=('transfer','fit','extend','trace-input','probe-shape','audit','audit-native'))
    parser.add_argument('--archive',type=Path,default=Path('.pytest_cache/adm-common-momentum'),
                        help='Trusted local exports from the ADM stage-fifteen calculation')
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--panels',type=int,choices=AVAILABLE_PANELS,nargs='+',default=PANELS)
    parser.add_argument('--charts',choices=CHARTS,nargs='+',default=CHARTS)
    parser.add_argument('--cutoff',default='1e-18')
    parser.add_argument('--source-state',type=Path,help='Local preparation to test before extending it')
    parser.add_argument('--frozen-phase',type=Path,help='Rebuild and check the locks without changing this phase')
    parser.add_argument('--shape-damping',type=float,help='Relative damping of a displacement trial')
    parser.add_argument('--candidate-work',type=Path,help='Save the selected displacement trial separately')
    args = parser.parse_args()
    if args.phase in ('extend','trace-input','probe-shape') and args.source_state is None:
        parser.error(f'The {args.phase} phase requires --source-state')
    if args.frozen_phase is not None and args.phase != 'fit':
        parser.error('Use --frozen-phase with the fit phase')
    if args.shape_damping is not None and (args.phase != 'probe-shape' or not args.shape_damping > 0
                                          or not np.isfinite(args.shape_damping)):
        parser.error('Use a positive finite --shape-damping with probe-shape')
    if args.candidate_work is not None and (args.phase != 'probe-shape' or args.shape_damping is None):
        parser.error('Select a shape damping before saving a candidate')
    args.work.mkdir(parents=True,exist_ok=True)
    with mp.workdps(52):
        ref = json.loads(REFERENCE.read_text())
        cutoff = mp.mpf(args.cutoff)
        if not 0 < cutoff < 1:
            parser.error('The rank cutoff must lie between zero and one')
        if list(args.panels) != sorted(set(args.panels)):
            parser.error('Use distinct mesh counts in increasing order')
        if args.phase == 'transfer':
            for panels in args.panels:
                for chart in args.charts:
                    make_problem(args.archive,args.work,panels,chart,ref,cutoff)
        elif args.phase == 'fit':
            fit_common(args.archive,args.work,args.panels,args.charts,ref,cutoff,args.frozen_phase)
        elif args.phase == 'extend':
            extend_common(args.archive,args.work,args.panels,args.charts,args.source_state,cutoff)
        elif args.phase == 'trace-input':
            trace_input(args.archive,args.work,args.panels,args.charts,args.source_state)
        elif args.phase == 'probe-shape':
            probe_master_shape(args.archive,args.work,args.source_state,cutoff,
                               args.shape_damping,args.candidate_work)
        elif args.phase == 'audit':
            audit_common(args.archive,args.work,args.panels,args.charts,ref,cutoff)
        else:
            audit_native(args.archive,args.work,args.panels,args.charts,ref,cutoff)


if __name__ == '__main__':
    main()
