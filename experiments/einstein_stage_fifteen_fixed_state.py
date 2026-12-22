"""Fixed-state compatibility and ADM ancestry of the projected stage-fifteen row."""

import argparse
from dataclasses import replace
from functools import partial
from fractions import Fraction
import json
from pathlib import Path

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_correction_origin import (
    momentum_kinetic_balance, named_primary_groups, preservation_primary_contributions,
)
from einstein_junction_multiplier_modes import (
    FIXED_LINK_EDGES, GAUGES, REFERENCE, as_report, assemble_fixed_link, edges_of_phase, horizontal,
    master_components, mul, norms, project_off,
)
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, face_breakpoints, gauss_nodes, transfer_tensor_samples
from einstein_stage_fifteen_action import action_inputs
from einstein_stage_fifteen_action_replay import load_local_checkpoint as load, save_local_checkpoint as save
from einstein_stage_fifteen_comparison import ARCHIVE
from einstein_stage_fifteen_sampled_action import barycentric_weights, evaluate_from_native_samples


def original_response(frame, history, locked, reference):
    """Measure the original ADM derivative before and after row normalization and locking."""
    stage = history[-1]
    if stage.new.rows != 1:
        raise ValueError('Expected one stage-fifteen row in the baseline chart')
    unit_lift = stage.lift/mp.norm(stage.lift)
    parent = mul(unit_lift,stage.inherited)
    derivative = mul(parent,frame.drift)
    residual = project_off(stage.inherited,derivative.T)
    restricted = project_off(locked,derivative.T)
    projected = project_off(locked,stage.new.T)
    raw_norm, restricted_norm = mp.norm(residual),mp.norm(restricted)
    if not raw_norm or not restricted_norm:
        raise ArithmeticError('The baseline preservation response is singular')
    witness = projected/mp.norm(projected)
    reconstruction = mp.norm(restricted/raw_norm-projected)
    if reconstruction > mp.mpf('1e-33'):
        raise ArithmeticError('The original ADM derivative does not recover the projected row')

    # The response is a tangent derivative. Its inherited and new right sides are zero.
    homogeneous = replace(stage,offsets=mp.zeros(stage.inherited.rows,1),new_offsets=mp.zeros(1,1))
    history = [*history[:-1],homogeneous]
    _,ancestry = preservation_primary_contributions(frame,history,witness)
    kinetic = momentum_kinetic_balance(frame,homogeneous,witness,reference)
    return dict(projected_norm=as_report(mp.norm(projected)),
                original_derivative_norm=as_report(mp.norm(derivative)),
                before_joint_lock=as_report(raw_norm),after_joint_lock=as_report(restricted_norm),
                inherited_lock_rank=stage.inherited.rows,joint_lock_rank=locked.rows,
                projection_reconstruction=as_report(reconstruction),ancestry=ancestry,
                kinetic=kinetic),witness


def weighted_face_fields(link, native):
    """Apply the stored radial tensor sampler to the metric and canonical momentum."""
    q,p,_ = edges_of_phase(link)
    samplers,tangent,*_ = link.comparison_geometry
    fields = mul(tangent,horizontal(native[:q,:],native[p:p+q,:]))
    start = 0
    for sampler in samplers:
        stop = start+sampler.cols
        yield mul(sampler,fields[start:stop,:])
        start = stop+1


def transpose_face_transfer(common_fields, cuts, union, native_order, order):
    """Apply the transpose of the weighted interpolation to a few common-grid columns."""
    nodes,weights = gauss_nodes(native_order,mp.mp.prec)
    cnodes,cweights = gauss_nodes(order,mp.mp.prec)
    native = adm.radial_rule(cuts,nodes,weights)
    common = adm.radial_rule(union,cnodes,cweights)
    barycentric = [1/mp.fprod(x-y for j,y in enumerate(nodes) if i!=j) for i,x in enumerate(nodes)]
    columns = common_fields.cols//len(ANGULAR_WEIGHTS)
    result = mp.zeros(len(native), common_fields.cols)
    indices = {edge:i*order for i,edge in enumerate(union)}
    for panel,(lo,hi) in enumerate(zip(cuts,cuts[1:])):
        first,stop = indices[lo],indices[hi]
        left,right = adm.scalar(lo),adm.scalar(hi)
        native_start = native_order*panel
        weights = [r*mp.sqrt(w) for r,w in native[native_start:native_start+native_order]]
        interpolation = []
        for r,w in common[first:stop]:
            x = (2*r-left-right)/(right-left)
            coeff,_ = barycentric_weights(nodes,barycentric,x,32*mp.eps/(right-left))
            interpolation.append([value*r*mp.sqrt(w)/scale for value,scale in zip(coeff,weights)])
        result[native_start:native_start+native_order,:] = mul(mp.matrix(interpolation).T,
                                                              common_fields[first:stop,:])
    return adm.stack(*(result[:,k*columns:(k+1)*columns] for k in range(len(ANGULAR_WEIGHTS))))


def radial_cuts(panels, boundary_panels, inner, shared=4):
    return sorted(set(face_breakpoints(panels,boundary_panels,inner))
                  |set(adm.junction_cell_edges(boundary_panels,shared,inner)))


def common_samples(link, native, reference, unions, order):
    return common_weighted_samples(weighted_face_fields(link,native),reference,unions,order)


def common_weighted_samples(fields,reference,unions,order):
    return tuple(transfer_tensor_samples(values,radial_cuts(reference['panels'],reference['boundary_panels'],inner,
                                                             reference.get('shared_subdivisions',4)),
                                         union,reference['order'],order)
                 for values,inner,union in zip(fields,(True,False),unions))


def recover_native(link, source, target_reference, unions, order, edge_data, auxiliary):
    """Fit only the coordinate representation of the same fields and keep edge data fixed."""
    q,p,tail = edges_of_phase(link)
    samplers,tangent,*_ = link.comparison_geometry
    coefficients = []
    for i,(sampler,values,union) in enumerate(zip(samplers,source,unions)):
        cuts = radial_cuts(target_reference['panels'],target_reference['boundary_panels'],i==0,
                          target_reference.get('shared_subdivisions',4))
        pulled = transpose_face_transfer(values,cuts,union,target_reference['order'],order)
        coefficients.append(adm.stack(mul(sampler.T,pulled),edge_data[i]))
    physical = adm.stack(*coefficients)
    reduced = mul(tangent.T,physical)
    width = auxiliary.cols
    state = adm.stack(reduced[:,:width],auxiliary[:6,:],reduced[:,width:],auxiliary[6:12,:],auxiliary[12:,:])
    if (state.rows,state.cols) != (link.identity.rows,width) or tail != p+q+6:
        raise ValueError('Transported phase data have an incompatible layout')
    discarded = physical-mul(tangent,reduced)
    loss = norms(discarded)
    embedded_edges = mul(tangent,reduced)
    edge_loss = [norms(embedded_edges[i:i+1,:]-target) for i,target in
                 zip((samplers[0].cols,physical.rows-1),edge_data)]
    _,_,lapse,compact,_ = link.comparison_geometry
    return state,dict(lapse_tangent_loss=loss,edge_loss=edge_loss,
                      lapse_residual=normalized_constraint_residual(lapse,physical[:,:width]),
                      compact_lapse_residual=normalized_constraint_residual(compact,physical[:,:width]))


def normalized_constraint_residual(rows, columns):
    """Largest signed-test violation per packet in unit row norms."""
    samples = mul(rows,columns)
    scales = [mp.norm(rows[i,:]) for i in range(rows.rows)]
    values = [max((abs(samples[i,j])/scale for i,scale in enumerate(scales) if scale),default=0)
              for j in range(columns.cols)]
    return list(map(as_report,values))


def physical_difference(expected, actual, width):
    """Common radial norms of metric and canonical momentum for every packet."""
    differences = [a-b for a,b in zip(expected,actual)]
    return {name:norms(adm.stack(*(difference[:,2*k*width+offset:2*k*width+offset+width]
                                  for difference in differences for k in range(len(ANGULAR_WEIGHTS)))))
            for name,offset in (('metric',0),('momentum',width))}


def common_master_data(link,native,reference,unions,order):
    """Transfer the master displacement with its radial measure and keep the momentum moments."""
    displacement,momentum = master_components(link,native)
    width = native.cols
    start = 0
    faces = []
    for inner,union in zip((True,False),unions):
        cuts = radial_cuts(reference['panels'],reference['boundary_panels'],inner,
                           reference.get('shared_subdivisions',4))
        old_rule = adm.radial_rule(cuts,*gauss_nodes(reference['order'],mp.mp.prec))
        new_rule = adm.radial_rule(union,*gauss_nodes(order,mp.mp.prec))
        stop = start+len(old_rule)
        # Undo the tensor transfer's extra radius factor after transferring the scalar samples.
        scale = mp.sqrt(mp.mpf('.8'))
        weighted = mp.matrix([[displacement[start+i,j]*r*scale for j in range(width)]
                              for i,(r,_) in enumerate(old_rule)])
        samples = transfer_tensor_samples(adm.stack(weighted,mp.zeros(3*weighted.rows,width)),
                                          cuts,union,reference['order'],order)
        faces.append(mp.matrix([[samples[i,j]/(r*scale) for j in range(width)]
                                for i,(r,_) in enumerate(new_rule)]))
        start = stop
    if start != displacement.rows:
        raise ValueError('The native master displacement does not match the radial rule')
    return adm.stack(*faces),momentum


def collect_original(directory, output, panels, comparison, order):
    """Replay one previously prepared grid and store its exact physical anchor on the union."""
    archive = json.loads(ARCHIVE.read_text(encoding='utf-8'))
    reference = dict(archive,panels=panels,order=archive['native_order'])
    unions = [sorted({r for n in comparison for r in radial_cuts(n,archive['boundary_panels'],inner)})
              for inner in (True,False)]
    native_map,native,locked,_ = load(directory/f'refinement15-{panels}-paired4-stage14.pkl')
    for label in ('baseline','paired4'):
        print(panels,label,'reading native link',flush=True)
        link,_ = load(directory/f'refinement15-{panels}-{label}-link.pkl')
        state = native if label=='baseline' else mul(native_map,native)
        q,p,tail = edges_of_phase(link)
        sampler,tangent,*_ = link.comparison_geometry
        fields = mul(tangent,horizontal(state[:q,:],state[p:p+q,:]))
        edges = (fields[sampler[0].cols:sampler[0].cols+1,:],fields[fields.rows-1:fields.rows,:])
        samples = common_samples(link,state,reference,unions,order)
        auxiliary = adm.stack(state[q:p,:],state[p+q:tail,:],state[tail:,:])
        save(output/f'original-{panels}-{label}-{order}.pkl',(samples,edges,auxiliary))
        report = {}
        for gauge in GAUGES:
            print(panels,label,gauge,'preservation ancestry',flush=True)
            frame,history = load(directory/f'refinement15-{panels}-{label}-{gauge}-through15.pkl')
            local = mul(frame.pull,state)
            defect = mul(history[14].inherited,local)-history[14].offsets
            report[gauge] = dict(inherited=norms(defect))
            if label=='baseline':
                result,_ = original_response(replace(frame,link=link),history[:15],locked,reference)
                report[gauge]['baseline_response'] = result
            del frame,history
        (output/f'ancestry-{panels}-{label}-{order}.json').write_text(json.dumps(report,indent=2)+'\n')
        del link


def compare_frozen_exterior(directory, output, source_panels, target_panels, order):
    """Measure fixed-state transfer and inherited constraints without repairing the state."""
    archive = json.loads(ARCHIVE.read_text(encoding='utf-8'))
    reference = dict(archive,panels=target_panels,order=archive['native_order'])
    unions = [sorted({r for n in archive['panels'] for r in radial_cuts(n,archive['boundary_panels'],inner)})
              for inner in (True,False)]
    result = dict(source_panels=source_panels,target_panels=target_panels,order=order,gauges={})
    mapping,frozen,_,_ = load(directory/f'refinement15-{source_panels}-paired4-stage14.pkl')
    for label in ('baseline','paired4'):
        print(source_panels,target_panels,label,'transferring fixed state',flush=True)
        source_ref = dict(reference,panels=source_panels)
        old,_ = load(directory/f'refinement15-{source_panels}-{label}-link.pkl')
        old_native = frozen if label=='baseline' else mul(mapping,frozen)
        expected_master = common_master_data(old,old_native,source_ref,unions,order)
        if source_panels==target_panels:
            link = old
            del old
        else:
            del old
            link,_ = load(directory/f'refinement15-{target_panels}-{label}-link.pkl')
        expected,edges,auxiliary = load(output/f'original-{source_panels}-{label}-{order}.pkl')
        width = auxiliary.cols
        state,audit = recover_native(link,expected,reference,unions,order,edges,auxiliary)
        actual = common_samples(link,state,reference,unions,order)
        audit['physical_difference'] = physical_difference(expected,actual,width)
        actual_master = common_master_data(link,state,reference,unions,order)
        audit['master_difference'] = {name:norms(a-b) for name,a,b in
                                      zip(('displacement','momentum_moments'),expected_master,actual_master)}
        _,_,tail = edges_of_phase(link)
        charges = mp.matrix(archive['charge_reference']['levels'])
        audit['charge_error'] = norms(state[tail-6:tail,:]-horizontal(charges,charges))
        result['gauges'][label] = {}
        for gauge in GAUGES:
            frame,history = load(directory/f'refinement15-{target_panels}-{label}-{gauge}-through15.pkl')
            result['gauges'][label][gauge] = {**audit,**state_constraints(frame,history,state)}
            del frame,history
        del link
    path = output/f'exterior-{source_panels}-to-{target_panels}-{order}.json'
    path.write_text(json.dumps(result,indent=2)+'\n')


def primary_constraint_groups(frame,local):
    primary = mul(frame.equations,local)
    # Charge sums have nonzero targets. The original ADM equations and gauge rows are homogeneous.
    charge_count = frame.groups[-1][1]
    charge_start = primary.rows-charge_count
    primary[charge_start:,:] -= mul(frame.equations[charge_start:,:],frame.phase)
    groups = {}
    for name,section in named_primary_groups(frame.groups):
        groups[name] = normalized_constraint_residual(frame.equations[section,:],local) if name!='charge_sums' else norms(primary[section,:])
    return groups


def state_constraints(frame, history, state):
    local = mul(frame.pull,state)
    stage = history[13]
    groups = primary_constraint_groups(frame,local)
    inherited = mul(stage.inherited,local)-stage.offsets
    new = mul(stage.new,local)-stage.new_offsets
    previous = [norms(mul(entry.new,local)-entry.new_offsets) for entry in history[:14]]
    return dict(inherited=norms(inherited),
                stage_fourteen=previous[-1],earlier_preservation=previous[:-1],
                minimum_native_repair=norms(adm.stack(inherited,new)),
                endpoints=norms(mul(frame.endpoint_rows,local)-frame.endpoint_values),
                primary_by_group=groups)


def response_action(directory,output,panels):
    """Insert the action against the witnesses for the row normalization and locked response."""
    archive = json.loads(ARCHIVE.read_text(encoding='utf-8'))
    reference = json.loads(REFERENCE.read_text(encoding='utf-8'))
    reference.update(panels=panels,order=archive['native_order'])
    link,_ = load(directory/f'refinement15-{panels}-baseline-link.pkl')
    _,_,locked,_ = load(directory/f'refinement15-{panels}-paired4-stage14.pkl')
    cases,origins,scales = {},{},{}
    for gauge in GAUGES:
        frame,history = load(directory/f'refinement15-{panels}-baseline-{gauge}-through15.pkl')
        frame = replace(frame,link=link)
        stage = history[14]
        projected = project_off(locked,stage.new.T)
        witnesses = horizontal(stage.new.T,projected/mp.norm(projected))
        homogeneous = replace(stage,offsets=mp.zeros(stage.inherited.rows,2),new_offsets=mp.zeros(1,2))
        _,origins[gauge] = preservation_primary_contributions(frame,[*history[:14],homogeneous],witnesses)
        cases[gauge] = action_inputs(frame,homogeneous,-witnesses,mp.mpf(reference['cutoffs']['primary']))
        scales[gauge] = 1/mp.norm(stage.lift)
        del frame,history
    samplers = link.comparison_geometry[0]
    del link
    probe = partial(evaluate_from_native_samples,source_order=reference['order'],inputs=cases,
                    comparison_panels=archive['panels'],boundary_panels=reference['boundary_panels'],
                    orders=(24,32),samplers=samplers)
    inner,outer = assemble_fixed_link(reference,None,mp.mp.dps,shared_subdivisions=4,
                                     action_probe=probe,sampled_action=True)
    result = dict(panels=panels,order_of_witnesses=['before_joint_lock','after_joint_lock'],gauges={})
    for gauge,case in cases.items():
        scale = scales[gauge]
        report = dict(scale=as_report(scale),primary=origins[gauge],orders={})
        for order in (24,32):
            pieces = {}
            for data in (inner[0][order][gauge],outer[0][order][gauge]):
                for region,terms in data.items():
                    for name,values in terms.items():
                        key = region+'_'+name
                        pieces[key] = pieces.get(key,mp.zeros(1,2))-scale*values
            pieces['seam'] = scale*case['seam']
            expected = scale*case['residual']
            rebuilt = sum(pieces.values(),mp.zeros(1,2))
            error = mp.norm(rebuilt-expected)
            if error > mp.mpf('1e-30'):
                raise ArithmeticError('The regional action does not reproduce the response witnesses')
            report['orders'][str(order)] = dict(regions={key:list(map(as_report,value)) for key,value in pieces.items()},
                                                expected=list(map(as_report,expected)),reconstruction=as_report(error))
        result['gauges'][gauge] = report
    (output/f'action-response-{panels}.json').write_text(json.dumps(result,indent=2)+'\n')


def probe_exterior_lapse(output,order):
    """Vary the exterior compact lapse tests without projecting the frozen metric to a new chart."""
    archive = json.loads(ARCHIVE.read_text(encoding='utf-8'))
    source = sorted({r for n in archive['panels'] for r in radial_cuts(n,archive['boundary_panels'],True)})
    saved,_,_ = load(output/f'original-96-paired4-{order}.pkl')
    fields = saved[0]
    width = fields.cols//(2*len(ANGULAR_WEIGHTS))
    length = fields.rows
    weighted = adm.stack(*(fields[:,2*k*width:2*k*width+width] for k in range(len(ANGULAR_WEIGHTS))))
    if weighted.rows != length*4:
        raise ValueError('The frozen metric sampler has an invalid shape')
    result = {}
    for panels in (96,128,192):
        packet = sorted(set(FIXED_LINK_EDGES)|adm.compact_panel_edges(panels,Fraction(0)))
        knots = adm.spline_knots(packet[:-1],4,3)
        support = sorted(set(packet[:-1])|{r for r in source if r < packet[-2]})
        union = sorted(set(source)|set(support))
        metric = transfer_tensor_samples(weighted,source,union,order,order)
        rule = adm.radial_rule(union,*gauss_nodes(order,mp.mp.prec))
        count = len(knots)-9
        outer = adm.scalar(packet[-2])
        overlap = mp.zeros(count,width)
        norm2 = [mp.mpf(0)]*count
        for i,(r,w) in enumerate(rule):
            if r >= outer:
                break
            s = r*r
            g,g1,g2,g3 = adm.spline_jet(knots,s,4,3,drop=4)
            tests = adm.lapse_tensor(s,(3*g+s*g1)/16,(4*g1+s*g2)/16,(5*g2+s*g3)/16)
            for k,weight in enumerate(ANGULAR_WEIGHTS):
                root = r*mp.sqrt(mp.mpf('.8')*weight*w)
                for j,value in enumerate(tests[k]):
                    if value:
                        sample = root*value
                        norm2[j] += sample**2
                        for c in range(width):
                            overlap[j,c] += sample*metric[i,k*width+c]
        rows = [max(abs(overlap[i,j])/mp.sqrt(norm2[i]) for i in range(count) if norm2[i]) for j in range(width)]
        result[str(panels)] = dict(tests=count,normalized_lapse_defect=list(map(as_report,rows)))
        print(panels,result[str(panels)],flush=True)
    (output/f'exterior-test-only-{order}.json').write_text(json.dumps(result,indent=2)+'\n')


def split_norm_change(before, after):
    """Separate the change of the unit-parent derivative from row normalization."""
    n0,n1 = (mp.mpf(case['before_joint_lock']) for case in (before,after))
    b0,b1 = (mp.mpf(case['after_joint_lock']) for case in (before,after))
    change = b1/n1-b0/n0
    normalized = (b1+b0)*(1/n1-1/n0)/2
    derivative = (b1-b0)*(1/n1+1/n0)/2
    return dict(projected_change=as_report(change),normalization_change=as_report(normalized),
                derivative_change=as_report(derivative),
                normalization_fraction=as_report(normalized/change) if change else None,
                reconstruction=as_report(abs(change-normalized-derivative)))


def scale_invariant_replay(directory,archive):
    """Separate the two original-row corrections in the common collar momentum norm."""
    result = {}
    for gauge in GAUGES:
        profiles = []
        cases = {}
        for panels,side in ((96,'low'),(128,'high')):
            model = load(directory/f'transport15-{panels}-{gauge}.pkl')
            original = mp.matrix(archive['gauges'][gauge]['baseline']['24']['original_row_drive'][side])
            axes = []
            for i,label in enumerate(('baseline','refined')):
                values = model['charts'][label]['native_drive']
                column = max(range(original.cols),key=lambda j:abs(original[i,j]))
                axis = values[:,column]/original[i,column]
                axes.append(axis/mp.norm(axis))
            rows = mul(horizontal(*axes).T,mp.diag(model['singular']))
            drive = mul(horizontal(*axes).T,model['drive'][:,3:4])
            scales = [mp.norm(rows[i,:]) for i in range(2)]
            a,b = (rows[i,:].T/scale for i,scale in enumerate(scales))
            rho = mp.fdot(a,b)
            t,u = (drive[i]/scale for i,scale in enumerate(scales))
            baseline = a*t
            match = (b-rho*a)*(u-rho*t)/(1-rho**2)
            shapes = model['charts']['baseline']['orders'][24]
            both = [mul(shapes['direction'],part) for part in (baseline,match)]
            replay_error = mp.norm(both[0]+both[1]-shapes['correction'][:,3:4])
            if replay_error > mp.mpf('1e-33'):
                raise ArithmeticError('The scale-invariant fit does not recover the saved affine profile')
            profiles.append(both)
            cases[str(panels)] = dict(baseline_driving=as_report(t),matched_driving=as_report(u),
                                      row_cosine=as_report(rho),matched_amplitude=as_report((u-rho*t)/mp.sqrt(1-rho**2)),
                                      collar_norms=[as_report(mp.norm(v)) for v in both],
                                      replay_error=as_report(replay_error))
        delta = [b-a for a,b in zip(*profiles)]
        total = delta[0]+delta[1]
        result[gauge] = dict(grids=cases,part_changes=[as_report(mp.norm(v)) for v in delta],
                             affine_change=as_report(mp.norm(total)),
                             signed_shares=[as_report(mp.fdot(total,v)/mp.norm(total)**2) for v in delta])
    return result


def summarize(directory,output,order):
    def read(name):
        return json.loads((output/name).read_text(encoding='utf-8'))

    responses = {n:read(f'ancestry-{n}-baseline-{order}.json') for n in (96,128)}
    action = {n:read(f'action-response-{n}.json') for n in (96,128)}
    attributed = {}
    for gauge in GAUGES:
        before,after = (responses[n][gauge]['baseline_response'] for n in (96,128))
        first,second = (action[n]['gauges'][gauge]['orders']['32']['regions'] for n in (96,128))
        attributed[gauge] = dict(**split_norm_change(before,after),regional_change={
            name:[as_report(mp.mpf(b)-mp.mpf(a)) for a,b in zip(values,second[name])]
            for name,values in first.items()})
    archive = json.loads(ARCHIVE.read_text(encoding='utf-8'))
    pilot = {}
    for n in (8,16):
        for suffix in ('-archived','-archived-depth4','-archived-depth0',''):
            name = f'collar16-fixed-{n}{suffix}.json'
            if (output/name).exists():
                pilot[n] = read(name)
                break
    transfer_path = output/'collar16-archived-transfer.json'
    return dict(responses=responses,action=action,attribution=attributed,
                separately_prepared_profiles=scale_invariant_replay(directory,archive),
                exterior={n:read(f'exterior-96-to-{n}-{order}.json') for n in (96,128)},
                collar=pilot,collar_anchor_transfer=read(transfer_path.name) if transfer_path.exists() else None,
                collar_only_tests=read('collar-tests-at-fixed-96-state.json'),
                exterior_only_tests=read(f'exterior-test-only-{order}.json'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path,help='Trusted original ADM checkpoints')
    parser.add_argument('output',type=Path)
    parser.add_argument('panels',type=int,choices=(96,128))
    parser.add_argument('--order',type=int,default=28)
    parser.add_argument('--target',type=int,choices=(96,128),help='Test the saved state on this exterior grid')
    parser.add_argument('--action-response',action='store_true',help='Trace both norm witnesses to the regional action')
    parser.add_argument('--summary',action='store_true',help='Print the completed regional comparison')
    parser.add_argument('--exterior-tests',action='store_true',help='Vary the exterior lapse tests on the fixed metric')
    args = parser.parse_args()
    with mp.workdps(52):
        if args.summary:
            print(json.dumps(summarize(args.directory,args.output,args.order),indent=2))
        elif args.exterior_tests:
            probe_exterior_lapse(args.output,args.order)
        elif args.action_response:
            response_action(args.directory,args.output,args.panels)
        elif args.target is None:
            collect_original(args.directory,args.output,args.panels,(96,128),args.order)
        else:
            compare_frozen_exterior(args.directory,args.output,args.panels,args.target,args.order)


if __name__ == '__main__':
    main()
