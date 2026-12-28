"""Compare the one- and two-knot ADM links on the fixed phase through stage 13."""

import argparse
from dataclasses import replace
import gc
import json
from pathlib import Path

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_adm_thin_action import adm_action_vectors
from einstein_common_junction_momentum import multiplier_model
from einstein_compact_lapse_refinement import REFERENCE, covariant_embed, embedding_gate, write_report
from einstein_compact_lapse_single_knot import KNOT, native_inputs, raw_phase
from einstein_compact_lapse_stage_eleven import check_stage, inherited_sections
from einstein_compact_lapse_two_knots import ADDED_KNOT, FACTORIAL
from einstein_junction_correction_origin import (
    matrix_report, preservation_primary_contributions, preservation_surface,
)
from einstein_junction_multiplier_modes import GAUGES, PHASE_COLUMNS, as_report, gauge_frame, mul, norms, preservation_stages
from einstein_stage_fifteen_nested import load, save


FIRST = 7
TARGETS = (FIRST,9,11,13)
ACCURACY = '1e-30'


def sum_terms(terms, shape):
    return sum(terms,mp.zeros(*shape))


def check_reconstruction(actual, expected, label):
    error = mp.norm(actual-expected)
    if error > mp.mpf(ACCURACY):
        raise ArithmeticError(f'{label}: reconstruction error {mp.nstr(error,8)}')
    return norms(actual-expected)


def seven_ancestry(history, projections, drift, velocity, orientation):
    """Stop the backward row expansion at the stage-six and stage-seven rows."""
    final = history[-1]
    weights = [orientation*final.lift]
    for index in range(len(history)-2,FIRST-1,-1):
        stage = history[index]
        count = stage.inherited.rows
        reduced = [mp.zeros(final.new.rows,count) for _ in range(len(weights)+1)]
        for order,weight in enumerate(weights):
            increment = weight[:,count:]
            reduced[order] += weight[:,:count]-mul(increment,projections[index])
            reduced[order+1] += mul(increment,stage.lift)
        weights = reduced

    seven = history[FIRST-1]
    rows = adm.stack(seven.inherited,seven.new)
    count = seven.inherited.rows
    before,through = [],[]
    for order,weight in enumerate(weights):
        jet = mul(rows,velocity)
        before.append(mul(weight[:,:count],jet[:count,:]))
        through.append(mul(weight[:,count:],jet[count:,:]))
        if order+1 < len(weights):
            velocity = drift(velocity)
    shape = through[0].rows,through[0].cols
    return sum_terms(before,shape),sum_terms(through,shape),through


def stage_data(frame, history, state, orientation):
    stage = history[-1]
    surface = preservation_surface(stage,state)
    correction,drive,free = multiplier_model(frame,stage)
    bare = mul(frame.drift,surface)
    velocity = bare-mul(correction,mul(drive,bare))
    parent = orientation*mul(stage.lift,stage.inherited)
    effective = parent-mul(mul(parent,correction),drive)
    frozen_drift = mul(frame.drift,state)
    frozen_velocity = frozen_drift-mul(correction,mul(drive,frozen_drift))
    residual = orientation*(mul(stage.new,state)-stage.new_offsets)
    closure = check_reconstruction(mul(parent,velocity),residual,'Preservation parent')
    free_norm = mp.norm(mul(parent,free))
    retained_defect = mul(drive,velocity)
    if mp.norm(retained_defect) > mp.mpf(ACCURACY):
        raise ArithmeticError('The determined velocity violates retained multiplier equations')
    if free_norm > mp.mpf(ACCURACY):
        raise ArithmeticError('The preservation parent acts on the unresolved multiplier directions')
    return dict(parent=parent,effective=effective,surface=surface,bare=bare,velocity=velocity,
                frozen_velocity=frozen_velocity,residual=residual,closure=closure,free_norm=as_report(free_norm),
                retained_multiplier_defect=norms(retained_defect))


def bare_action(frame, faces, data, cutoff):
    link = frame.link
    point = mul(frame.push,data['surface'])
    vectors,rank = adm_action_vectors(link,faces,point,cutoff)
    shape = point.rows,point.cols
    check = check_reconstruction(sum_terms(vectors.values(),shape),mul(frame.push,data['bare']),
                                 'Original ADM action vectors')
    vectors['resolved_multiplier'] = mul(frame.push,data['velocity']-data['bare'])
    return {name:raw_phase(link,term) for name,term in vectors.items()},rank,check


def capture(frame, history, state, checked, faces, cutoff):
    projections = []
    apply_right = adm.multiply_right(frame.drift)
    for stage in history[:-1]:
        projections.append(mul(apply_right(mul(stage.lift,stage.inherited)),stage.inherited.T))
    del apply_right
    apply_transposed = adm.multiply_right(adm.transpose(frame.drift))

    def drift(value):
        return apply_transposed(value.T).T

    output = {}
    for number in TARGETS:
        prefix = history[:number]
        stage = prefix[-1]
        if stage.new.rows != 1 or not checked[number][0,1]:
            raise ArithmeticError(f'A single nonzero smooth momentum row is required at stage {number}')
        orientation = mp.sign(checked[number][0,1])
        data = stage_data(frame,prefix,state,orientation)
        native_parent = mul(data['parent'],frame.pull)
        result = dict(parent=raw_phase(frame.link,native_parent.T).T,
                      velocity=raw_phase(frame.link,mul(frame.push,data['velocity'])),
                      frozen_velocity=raw_phase(frame.link,mul(frame.push,data['frozen_velocity'])),
                      residual=data['residual'],parent_closure=data['closure'],parent_on_free_flow=data['free_norm'],
                      retained_multiplier_defect=data['retained_multiplier_defect'])
        if number == FIRST:
            terms,rank,closure = bare_action(frame,faces,data,cutoff)
            result.update(action_vectors=terms,seam_rank=rank,action_closure=closure)
        else:
            seven = inherited_sections(prefix)[f'stage_{FIRST}']
            before,through,orders = seven_ancestry(prefix,projections,drift,data['velocity'],orientation)
            ancestry_check = check_reconstruction(before+through,data['residual'],'Stage-seven ancestry')
            row_derivative = mul(stage.inherited[seven,:],data['velocity'])
            direct = mul(orientation*stage.lift[:,seven],row_derivative)
            defect = mul(stage.inherited[seven,:],state)-stage.offsets[seven,:]
            affine = -mul(mul(data['effective'],drift(stage.inherited[seven,:].T)),defect)
            result.update(stage_seven_direct=direct,stage_seven_through=through,
                          without_seven_path=before,stage_seven_by_order=orders,
                          stage_seven_affine_subtraction=affine,ancestry_closure=ancestry_check)
        output[number] = result
    del drift,apply_transposed
    seven = history[FIRST-1]
    sign = mp.sign(checked[FIRST][0,1])
    oriented = replace(seven,lift=sign*seven.lift,new=sign*seven.new,new_offsets=sign*seven.new_offsets)
    primary,ancestry = preservation_primary_contributions(frame,[*history[:FIRST-1],oriented],state,
                                                     normalize_primary_rows=True)
    for key in ('primary_reconstruction','last_drift_reconstruction','affine_projection_error'):
        if max(map(mp.mpf,ancestry[key])) > mp.mpf(ACCURACY):
            raise ArithmeticError(f'Original primary equation trace failed: {key}')
    output[FIRST].update(primary_ancestry=ancestry,primary_contributions=primary)
    return output


def reference_data():
    factorial = json.loads(FACTORIAL.read_text())
    two = json.loads(FACTORIAL.with_name('adm-compact-lapse-two-knots.json').read_text())
    one = factorial['cases']['fine_single_knot_restore']
    for key in ('half_width','working_digits','initial_charges','frozen_fit_tolerance'):
        if factorial[key] != two[key]:
            raise ValueError(f'The two archived experiments differ on {key}')
    common = {key:two[key] for key in ('half_width','working_digits','initial_charges','cutoffs','frozen_fit_tolerance')}
    return common,dict(one=one,two=two)


def replay(args):
    common,expected_by_chart = reference_data()
    expected = expected_by_chart[args.chart]
    reference = json.loads(REFERENCE.read_text())
    link,assembly = load(args.link)
    selection = assembly['selection']
    observed_knots = ([selection['radius']] if args.chart == 'one'
                      else [selection['retained_radius'],selection['added_radius']])
    expected_knots = [str(KNOT)] if args.chart == 'one' else [str(KNOT),str(ADDED_KNOT)]
    if (observed_knots != expected_knots or assembly['panels'] != 128
            or assembly['half_width'] != common['half_width'] or assembly['working_digits'] != mp.mp.dps
            or assembly['initial_charges'] != common['initial_charges']
            or reference['cutoffs'] != common['cutoffs']
            or link.comparison_geometry[1].cols != expected['geometry']['tangent_dimension']):
        raise ValueError('The assembled link does not match the archived control')
    tolerance = mp.mpf(common['frozen_fit_tolerance'])
    if args.native_phase:
        source,native,_ = load(args.native_phase)
    else:
        source,native,_,_,native_tolerance = native_inputs(args)
        if tolerance != native_tolerance:
            raise ValueError('The fixed phase has a different tolerance')
    frozen,embedding = covariant_embed(source,link,None,native)
    if not embedding_gate(embedding,tolerance) or any(mp.mpf(x) for x in embedding['charge']):
        raise ArithmeticError('The frozen state or initial charges did not transfer')
    faces,_ = load(args.compact_inputs)
    primary,multiplier,row = (mp.mpf(common['cutoffs'][name]) for name in ('primary','multiplier','row'))
    for gauge in args.gauges:
        output = args.checkpoints/f'{args.chart}-{gauge}.pkl'
        if output.exists():
            continue
        print(f'{args.chart} {gauge}: replaying the fixed-state preservation rows',flush=True)
        frame = gauge_frame(link,gauge,primary)
        state = mul(frame.pull,frozen)
        endpoint = norms(mul(frame.endpoint_rows,state)-frame.endpoint_values)
        primary_residual = norms(mul(frame.rows,state)-frame.offsets)
        if max(map(mp.mpf,endpoint+primary_residual)) > tolerance:
            raise ArithmeticError('The frozen phase does not pass the endpoint and primary checks')
        history,checked = [],{}
        for number,stage in enumerate(preservation_stages(frame,multiplier,row,steps=max(TARGETS)),1):
            history.append(stage)
            checked[number] = check_stage(stage,state,expected,gauge,number)
            if number in TARGETS:
                print(f'{args.chart} {gauge}: verified stage {number}',flush=True)
        stages = capture(frame,history,state,checked,faces,primary)
        save(output,dict(chart=args.chart,gauge=gauge,embedding=embedding,stages=stages,
                         endpoint=endpoint,primary=primary_residual))
        print(f'{args.chart} {gauge}: saved original ADM and stage-seven ancestry budgets',flush=True)
        del frame,history,stage


def signed_parts(parent, velocity, other_parent, other_velocity):
    """Compare at the one-knot parent first, then at the two-knot velocity."""
    before = mul(parent,velocity)
    after = mul(other_parent,other_velocity)
    speed = mul(parent,other_velocity-velocity)
    row = mul(other_parent-parent,other_velocity)
    closure = check_reconstruction(speed+row,after-before,'Velocity/parent split')
    return dict(before=before,after=after,velocity_change=speed,parent_change=row),closure


def signed_values(values):
    return matrix_report(values)[0]


def removed_lapse_normal(one_path, two_path):
    """Get the single normalized raw tensor direction removed by the added test."""
    one,_ = load(one_path)
    _,old_lift,old_lapse,old_tests,_ = one.comparison_geometry
    del one
    two,_ = load(two_path)
    _,new_lift,new_lapse,new_tests,_ = two.comparison_geometry
    del two
    if (new_lift.cols != old_lift.cols-1 or new_lapse != old_lapse
            or new_tests.rows != old_tests.rows+1 or new_tests[:old_tests.rows,:] != old_tests):
        raise ValueError('The two links do not differ by the one archived lapse test')
    normal = mul(old_lift,mul(old_lift.T,new_tests[old_tests.rows:,:].T))
    size = mp.norm(normal)
    normal /= size
    leak = mp.norm(mul(new_lift.T,normal))
    if leak > mp.mpf(ACCURACY):
        raise ArithmeticError('The added lapse normal is present on the two-knot tangent')
    return normal,dict(integrated_test_projection_norm=as_report(size),two_knot_tangent_overlap=as_report(leak))


def common_tangent_parts(parent, velocity, other_parent, other_velocity, normal):
    """Resolve the anchored and midpoint splits after restricting both slots."""
    q = normal.rows
    slots = (slice(0,q),slice(q+6,2*q+6))

    def normal_components(row, rates):
        covector = mp.zeros(row.rows,row.cols)
        vectors = mp.zeros(rates.rows,rates.cols)
        contributions = []
        for sector in slots:
            weight = mul(row[:,sector],normal)
            values = mul(normal.T,rates[sector,:])
            covector[:,sector] = mul(weight,normal.T)
            vectors[sector,:] = mul(normal,values)
            contributions.append(mul(weight,values))
        return covector,vectors,contributions

    a0,v0,contributions = normal_components(parent,velocity)
    a1,v1,_ = normal_components(other_parent,other_velocity)
    if max(mp.norm(a1),mp.norm(v1)) > mp.mpf(ACCURACY):
        raise ArithmeticError('The two-knot parent or velocity has a removed lapse component')
    p0,w0 = parent-a0,velocity-v0
    p1,w1 = other_parent-a1,other_velocity-v1
    shared,closure = signed_parts(p0,w0,p1,w1)
    loss = sum_terms(contributions,(parent.rows,velocity.cols))
    delta = mul(other_parent,other_velocity)-mul(parent,velocity)
    check = check_reconstruction(shared['velocity_change']+shared['parent_change']-loss,
                                 delta,'Shared tangent and discarded direction')
    cross = mul(p1-p0,w1-w0)
    return dict(removed_direction_before=signed_values(loss),
                removed_direction_by_slot=[signed_values(term) for term in contributions],
                shared_velocity_change=signed_values(shared['velocity_change']),
                shared_parent_change=signed_values(shared['parent_change']),
                shared_cross_term=signed_values(cross),
                shared_midpoint_velocity_change=signed_values(shared['velocity_change']+cross/2),
                shared_midpoint_parent_change=signed_values(shared['parent_change']-cross/2),
                shared_closure=closure,full_closure=check,
                two_knot_parent_normal=as_report(mp.norm(a1)),two_knot_velocity_normal=norms(v1))


def compare_stage(one, two, normal=None):
    parent,velocity = one['parent'],one['velocity']
    inner = mul(parent,two['parent'].T)[0]
    sign = mp.sign(inner)
    if not sign:
        raise ArithmeticError('The two preservation parents are orthogonal')
    other_parent,other_velocity = sign*two['parent'],two['velocity']
    terms,closure = signed_parts(parent,velocity,other_parent,other_velocity)
    check_reconstruction(terms['before'],one['residual'],'One-knot residual')
    check_reconstruction(terms['after'],sign*two['residual'],'Two-knot residual')
    frozen = mul(parent,two['frozen_velocity']-one['frozen_velocity'])
    surface = mul(parent,(other_velocity-two['frozen_velocity'])-(velocity-one['frozen_velocity']))
    check_reconstruction(frozen+surface,terms['velocity_change'],'Frozen drive/affine surface split')
    symmetric_velocity = mul((parent+other_parent)/2,other_velocity-velocity)
    symmetric_parent = mul(other_parent-parent,(velocity+other_velocity)/2)
    check_reconstruction(symmetric_velocity+symmetric_parent,terms['after']-terms['before'],'Midpoint split')
    out = dict(**{name:signed_values(term) for name,term in terms.items()},closure=closure,
               midpoint_velocity_change=signed_values(symmetric_velocity),
               midpoint_parent_change=signed_values(symmetric_parent),
               other_parent_sign=int(sign),parent_overlap=as_report(abs(inner)/(mp.norm(parent)*mp.norm(other_parent))),
               parent_relative_change=as_report(mp.norm(other_parent-parent)/mp.norm(parent)),
               velocity_change_norm=norms(other_velocity-velocity),velocity_change_frozen=signed_values(frozen),
               velocity_change_surface_projection=signed_values(surface),
               parent_on_free_flow=[one['parent_on_free_flow'],two['parent_on_free_flow']],
               parent_closure=[one['parent_closure'],two['parent_closure']],
               retained_multiplier_defect=[one['retained_multiplier_defect'],two['retained_multiplier_defect']])
    if normal is not None:
        out['common_tangent'] = common_tangent_parts(parent,velocity,other_parent,other_velocity,normal)
    if 'action_vectors' in one:
        one_action,two_action = one['action_vectors'],two['action_vectors']
        # Form each signed cell at working precision before reporting cancellations.
        pairs = {kind:tuple(f'{face}_{kind}' for face in ('inner','outer'))
                 for kind in ('bulk_kinetic','corner_kinetic','bulk_spatial','corner_spatial')}
        pairs.update({name:(name,) for name in ('bulk_shift','corner_shift','seam_null_velocity','resolved_multiplier')})

        def action_split(groups):
            contributions = {}
            for label,names in groups.items():
                left = sum_terms((one_action[name] for name in names),(velocity.rows,velocity.cols))
                right = sum_terms((two_action[name] for name in names),(velocity.rows,velocity.cols))
                changes,_ = signed_parts(parent,left,other_parent,right)
                contributions[label] = changes
            return contributions

        paired = action_split(pairs)
        for key,expected in terms.items():
            check_reconstruction(sum_terms((row[key] for row in paired.values()),(1,velocity.cols)),
                                 expected,f'ADM paired term {key}')
        per_face = action_split({name:(name,) for name in one_action})
        primary = {}
        for name,before in one['primary_contributions'].items():
            after = sign*two['primary_contributions'][name]
            primary[name] = dict(before=signed_values(before),after=signed_values(after),
                                 change=signed_values(after-before))
        out.update(primary_contributions=primary,
                   action_terms={label:{key:signed_values(value) for key,value in row.items()}
                                 for label,row in per_face.items()},
                   paired_action_terms={label:{key:signed_values(value) for key,value in row.items()}
                                        for label,row in paired.items()},
                   action_closure=[one['action_closure'],two['action_closure']],
                   seam_rank=[one['seam_rank'],two['seam_rank']],
                   primary_ancestry={label:{'alignment_sign':int(orientation),'trace':record['primary_ancestry']}
                                     for label,orientation,record in (('one',1,one),('two',sign,two))})
    else:
        for key in ('stage_seven_direct','stage_seven_through','without_seven_path','stage_seven_affine_subtraction'):
            a,b = one[key],sign*two[key]
            out[key] = dict(before=signed_values(a),after=signed_values(b),change=signed_values(b-a))
        out['stage_seven_through_by_drift_order'] = dict(
            before=[signed_values(x) for x in one['stage_seven_by_order']],
            after=[signed_values(sign*x) for x in two['stage_seven_by_order']])
        out['ancestry_closure'] = [one['ancestry_closure'],two['ancestry_closure']]
    return out


def compare(args):
    common,_ = reference_data()
    report = dict(**common,panels=128,phase_columns=PHASE_COLUMNS,gauges={})
    normal = None
    if args.one_link:
        normal,report['removed_lapse_direction'] = removed_lapse_normal(args.one_link,args.two_link)
    prior = json.loads(FACTORIAL.with_name('adm-compact-lapse-stage-eleven.json').read_text())
    for gauge in GAUGES:
        one,two = (load(args.checkpoints/f'{chart}-{gauge}.pkl') for chart in ('one','two'))
        legacy = prior['gauges'][gauge]['affine_projection']['inherited_subtractions']['stage_7']
        affine = one['stages'][11]['stage_seven_affine_subtraction']
        benchmark = check_reconstruction(affine,mp.matrix([legacy]),'Archived stage-eleven affine subtraction')
        report['gauges'][gauge] = dict(
            archived_affine_check=benchmark,
            fixed_state_checks={item['chart']:{key:item[key] for key in ('embedding','endpoint','primary')}
                                for item in (one,two)},
            stages={n:compare_stage(one['stages'][n],two['stages'][n],normal) for n in TARGETS})
    first,second = (report['gauges'][gauge]['stages'] for gauge in GAUGES)

    def difference(left,right):
        return norms(mp.matrix([left])-mp.matrix([right]))

    gauge_differences = {}
    for number in TARGETS:
        a,b = first[number],second[number]
        differences = {key:difference(a[key],b[key]) for key in ('before','after','velocity_change','parent_change')}
        if normal is not None:
            differences['common_tangent'] = {
                key:difference(a['common_tangent'][key],b['common_tangent'][key])
                for key in ('removed_direction_before','shared_velocity_change','shared_parent_change')}
        if number != FIRST:
            for key in ('stage_seven_direct','stage_seven_through','stage_seven_affine_subtraction'):
                differences[key+'_change'] = difference(a[key]['change'],b[key]['change'])
        gauge_differences[number] = differences
    report['gauge_differences'] = gauge_differences
    write_report(args.output,report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase',choices=('replay','compare'))
    parser.add_argument('--chart',choices=('one','two'))
    parser.add_argument('--gauges',nargs='+',choices=GAUGES,default=GAUGES)
    parser.add_argument('--checkpoints',type=Path,required=True)
    for name in ('link','compact-inputs','native-phase','work','output','one-link','two-link'):
        parser.add_argument('--'+name,type=Path)
    args = parser.parse_args()
    if args.phase == 'replay' and not (args.chart and args.link and args.compact_inputs
                                       and (args.work or args.native_phase)):
        parser.error('Replay requires a chart, link, compact inputs and a fixed-state source')
    if args.phase == 'compare' and args.output is None:
        parser.error('Comparison requires --output')
    if bool(args.one_link) != bool(args.two_link):
        parser.error('Supply both links to resolve the shared tangent')
    # The compact cache contains both faces, so native_inputs needs no fixture fallback.
    args.fixtures = None
    args.checkpoints.mkdir(parents=True,exist_ok=True)
    gc.disable()
    try:
        with mp.workdps(52),adm.certified_ball_products():
            (replay if args.phase == 'replay' else compare)(args)
    finally:
        gc.enable()


if __name__ == '__main__':
    main()
