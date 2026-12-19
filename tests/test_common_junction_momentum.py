from types import SimpleNamespace

import mpmath as mp

from einstein_compact_link_precision import row_span, stack
from einstein_common_junction_momentum import (
    append_locked_rows, master_rate_probes, multiplier_velocity, preserve_in_order, rank_sweep,
)
from einstein_common_junction_profile import (
    audit_stage_eleven, audit_stage_fifteen, audit_stage_fourteen, audit_stage_ten, audit_stage_thirteen,
    audit_stage_twelve, bulk_pairing,
    fit_sampled_rate,
    fixed_configuration,
    fixed_master_displacement, hard_row_trace,
    keep_sampled_rate, match_master_input, physical_rate_errors, profile_operator,
    restore_pairing, restore_pairing_together,
)


def test_paired_continuation_checks_the_previous_row_derivative_at_each_stage():
    with mp.workdps(52):
        identity = mp.eye(16)
        q_row,p_row,next_p_row,last_p_row,final_p_row,extra_p_row,fifteenth_p_row = (
            identity[i:i+1,:] for i in (7,15,14,13,12,11,10))
        anchor = mp.matrix([[identity[i,j] for j in (0,8,1,9)] for i in range(16)])
        anchor[15,0] = mp.mpf('0.25')
        anchor[14,2] = mp.mpf('0.5')
        anchor[13,3] = mp.mpf('0.125')
        anchor[12,1] = mp.mpf('0.0625')
        anchor[11,0] = mp.mpf('0.03125')
        anchor[10,2] = mp.mpf('0.015625')
        zero_rows = mp.zeros(1,4)
        frame = SimpleNamespace(
            link=SimpleNamespace(master_momentum_rows=mp.eye(8),master_field=identity[:8,:],charge_start=16),
            push=identity,phase=anchor,
            drift=q_row.T*p_row+p_row.T*next_p_row+next_p_row.T*last_p_row+last_p_row.T*final_p_row
                  +final_p_row.T*extra_p_row+extra_p_row.T*fifteenth_p_row,
            flow=mp.zeros(16,0),
            endpoint_rows=q_row,endpoint_values=zero_rows)
        ninth = SimpleNamespace(inherited=mp.zeros(0,16),mapping=mp.zeros(0,0),resolved=mp.zeros(0,0),
                                new=q_row,new_offsets=zero_rows)
        tenth = SimpleNamespace(inherited=q_row,offsets=zero_rows,mapping=mp.zeros(1,0),resolved=mp.zeros(0,1),
                               new=p_row,new_offsets=zero_rows,row_bounds=(0,1))
        references = (mp.zeros(16,4),mp.zeros(16,4))
        cutoff = mp.mpf('1e-18')
        report,paired,locked = audit_stage_ten(frame,frame,(ninth,ninth),(tenth,tenth),identity,anchor,
                                               identity[:8,:],references,cutoff,return_state=True)
        assert report['linear_fit']['added_rank'] == 1
        assert report['pairing']['target_reached']
        assert report['correction'] == ['0.25','0.0','0.0','0.0']
        for chart in report['charts'].values():
            assert chart['stage_nine_derivative_at_anchor'] == ['0.25','0.0','0.0','0.0']
            assert chart['stage_nine_derivative_after_pairing'] == ['0.0']*4
            assert chart['displacement_change'] == ['0.0']*4
            assert chart['pairing_change'] == '0.0'
        eleventh = SimpleNamespace(inherited=stack(q_row,p_row),offsets=mp.zeros(2,4),mapping=mp.zeros(2,0),
                                   resolved=mp.zeros(0,2),new=next_p_row,new_offsets=zero_rows,row_bounds=(0,1))
        report,paired,locked = audit_stage_eleven(frame,frame,(tenth,tenth),(eleventh,eleventh),identity,
                                                  paired,locked,references,cutoff,return_state=True)
        assert report['linear_fit']['added_rank'] == 1
        assert report['pairing']['target_reached']
        assert report['correction'] == ['0.0','0.0','0.5','0.0']
        for chart in report['charts'].values():
            assert chart['stage_ten_rows'] == ['0.0']*4
            assert chart['stage_ten_derivative_at_anchor'] == ['0.0','0.0','0.5','0.0']
            assert chart['stage_ten_derivative_after_pairing'] == ['0.0']*4
            assert chart['displacement_change'] == ['0.0']*4
            assert chart['pairing_change'] == '0.0'
        twelfth = SimpleNamespace(inherited=stack(q_row,p_row,next_p_row),offsets=mp.zeros(3,4),
                                  mapping=mp.zeros(3,0),resolved=mp.zeros(0,3),
                                  new=last_p_row,new_offsets=zero_rows,row_bounds=(0,1))
        report,paired,locked = audit_stage_twelve(frame,frame,(eleventh,eleventh),(twelfth,twelfth),identity,
                                                  paired,locked,references,cutoff,return_state=True)
        assert report['linear_fit']['added_rank'] == 1
        assert report['pairing']['target_reached']
        assert report['correction'] == ['0.0','0.0','0.0','0.125']
        for chart in report['charts'].values():
            assert chart['stage_eleven_rows'] == ['0.0']*4
            assert chart['stage_eleven_derivative_at_anchor'] == ['0.0','0.0','0.0','0.125']
            assert chart['stage_eleven_derivative_after_pairing'] == ['0.0']*4
            assert chart['displacement_change'] == ['0.0']*4
            assert chart['pairing_change'] == '0.0'
        thirteenth = SimpleNamespace(inherited=stack(q_row,p_row,next_p_row,last_p_row),offsets=mp.zeros(4,4),
                                     mapping=mp.zeros(4,0),resolved=mp.zeros(0,4),
                                     new=final_p_row,new_offsets=zero_rows,row_bounds=(0,1))
        report,paired,locked = audit_stage_thirteen(frame,frame,(twelfth,twelfth),(thirteenth,thirteenth),identity,
                                                    paired,locked,references,cutoff,return_state=True)
        assert report['linear_fit']['added_rank'] == 1
        assert report['pairing']['target_reached']
        assert report['correction'] == ['0.0','0.0625','0.0','0.0']
        for chart in report['charts'].values():
            assert chart['stage_twelve_rows'] == ['0.0']*4
            assert chart['stage_twelve_derivative_at_anchor'] == ['0.0','0.0625','0.0','0.0']
            assert chart['stage_twelve_derivative_after_pairing'] == ['0.0']*4
            assert chart['displacement_change'] == ['0.0']*4
            assert chart['pairing_change'] == '0.0'
        fourteenth = SimpleNamespace(inherited=stack(q_row,p_row,next_p_row,last_p_row,final_p_row),
                                      offsets=mp.zeros(5,4),mapping=mp.zeros(5,0),resolved=mp.zeros(0,5),
                                      new=extra_p_row,new_offsets=zero_rows,row_bounds=(0,1))
        report,paired,locked = audit_stage_fourteen(frame,frame,(thirteenth,thirteenth),(fourteenth,fourteenth),
                                                    identity,paired,locked,references,cutoff,return_state=True)
        assert report['linear_fit']['added_rank'] == 1
        assert report['pairing']['target_reached']
        assert report['correction'] == ['0.03125','0.0','0.0','0.0']
        for chart in report['charts'].values():
            assert chart['stage_thirteen_rows'] == ['0.0']*4
            assert chart['stage_thirteen_derivative_at_anchor'] == ['0.03125','0.0','0.0','0.0']
            assert chart['stage_thirteen_derivative_after_pairing'] == ['0.0']*4
            assert chart['displacement_change'] == ['0.0']*4
            assert chart['pairing_change'] == '0.0'

        fifteenth = SimpleNamespace(inherited=stack(fourteenth.inherited,extra_p_row),offsets=mp.zeros(6,4),
                                    mapping=mp.zeros(6,0),resolved=mp.zeros(0,6),
                                    new=fifteenth_p_row,new_offsets=zero_rows,row_bounds=(0,1))
        report = audit_stage_fifteen(frame,frame,(fourteenth,fourteenth),(fifteenth,fifteenth),identity,
                                     paired,locked,references,cutoff)
        assert report['linear_fit']['added_rank'] == 1
        assert report['pairing']['target_reached']
        assert report['correction'] == ['0.0','0.0','0.015625','0.0']
        for chart in report['charts'].values():
            assert chart['stage_fourteen_rows'] == ['0.0']*4
            assert chart['stage_fourteen_derivative_at_anchor'] == ['0.0','0.0','0.015625','0.0']
            assert chart['stage_fourteen_derivative_after_pairing'] == ['0.0']*4
            assert chart['displacement_change'] == ['0.0']*4
            assert chart['pairing_change'] == '0.0'


def test_shared_master_target_rejects_a_mismatch_in_a_locked_sample():
    with mp.workdps(52):
        identity = mp.eye(4)
        configuration = identity[:2,:]
        locked = configuration[:1,:]
        link = SimpleNamespace(master_field=configuration,master_momentum_rows=mp.eye(2),charge_start=4)
        frame = SimpleNamespace(link=link,push=identity)
        static = mp.matrix([1,2,0,0])
        cutoff = mp.mpf('1e-18')
        for target,expected in ((mp.matrix([1,3]),0),(mp.matrix([2,3]),mp.sqrt(2))):
            adjusted,span,tolerance,report = match_master_input(
                frame,frame,identity,static,locked,configuration,cutoff,target)
            assert adjusted == mp.matrix([1,3,0,0])
            assert span == configuration
            assert abs(mp.mpf(report['best_linear_mismatch'][0])-expected) < mp.mpf('1e-15')*max(1,expected)
            assert mp.mpf(report['left_null_error'][0]) < tolerance
            assert abs(mp.mpf(report['witness_target_contraction'][0])+expected) < mp.mpf('1e-15')*max(1,expected)


def test_rank_bounds_separate_clusters_when_frobenius_bounds_overlap(monkeypatch):
    with mp.workdps(52):
        high,low = mp.mpf('1.25'),mp.mpf('0.75')
        response = mp.diag([high,high,low,low])
        exact,_,_ = row_span(response,1)

        def unexpected_dense_svd(*args, **kwargs):
            raise AssertionError('The spectral bounds should certify the two directions')

        monkeypatch.setattr(mp,'svd',unexpected_dense_svd)
        span,discarded,retained = row_span(response,1,tight_bounds=True)
        assert span.rows == 2
        assert low <= discarded < 1 < retained <= high
        assert mp.norm(span.T*span-exact.T*exact) < mp.mpf('1e-48')


def test_sweep_distinguishes_weak_rank_from_incompatible_affine_data():
    with mp.workdps(48):
        tiny=mp.mpf('3e-15')
        blocks=[
            ('anchor',mp.matrix([[1,0]]),mp.matrix([0])),
            ('weak',mp.matrix([[1,tiny]]),mp.matrix([tiny])),
            ('same_row_other_source',mp.matrix([[1,tiny]]),mp.matrix([2*tiny])),
        ]
        report=rank_sweep(blocks,mp.zeros(2,1),(mp.mpf('1e-10'),mp.mpf('1e-16')),[])
        coarse,refined=report.values()
        assert (coarse['rank'],refined['rank']) == (1,2)
        assert mp.mpf(refined['residual'][0]) < mp.mpf(coarse['residual'][0])
        assert abs(mp.mpf(refined['residual'][0])-tiny/mp.sqrt(2)) < mp.mpf('1e-29')
        assert mp.mpf(refined['witness']['full_left_check'][0]) < mp.mpf('1e-23')
        signed = mp.fsum(mp.mpf(source[0]) for source in refined['witness']['source_by_group'].values())
        assert abs(signed-mp.mpf(refined['residual'][0])) < mp.mpf('1e-29')


def test_ordered_fit_identifies_the_first_incompatible_new_source():
    with mp.workdps(42):
        base=mp.eye(3)
        fixed=[('master',base[:1,:],mp.matrix([3]))]
        stages=[
            ('primary',[('primary_a',base[1:2,:],mp.matrix([4]))]),
            ('stage_1',[('first_copy',base[1:2,:],mp.matrix([4]))]),
            ('stage_2',[('second_copy',base[1:2,:],mp.matrix([5]))]),
        ]
        report=preserve_in_order(mp.zeros(3,1),fixed,stages,mp.mpf('1e-12'))
        assert report['primary']['added'] == 1
        assert report['stage_1']['added'] == 0
        assert mp.mpf(report['stage_1']['residual'][0]) < mp.mpf('1e-36')
        assert report['stage_2']['groups']['second_copy'] == ['1.0']


def test_adding_a_preservation_row_keeps_the_previously_locked_data():
    with mp.workdps(45):
        locked = mp.matrix([[1,0,0]])
        state = mp.matrix([3,0,7])
        tiny = mp.mpf('4e-16')
        equations = mp.matrix([[1,tiny,0],[1,tiny,0]])
        targets = mp.matrix([3+tiny,3+2*tiny])
        result,span,report = append_locked_rows(equations,targets,locked,state,mp.mpf('1e-18'))
        assert result[0] == state[0] and result[2] == state[2]
        assert abs(result[1]-mp.mpf('1.5')) < mp.mpf('1e-28')
        assert span.rows == 2 and report['added_rank'] == 1
        assert abs(mp.mpf(report['residual'][0])-tiny/mp.sqrt(2)) < mp.mpf('1e-30')


def test_multiplier_velocity_leaves_only_the_unresolved_equations_driven():
    rows = mp.eye(3)[:2,:]
    frame = SimpleNamespace(drift=mp.eye(3),flow=mp.matrix([[1,0],[0,0],[0,1]]))
    stage = SimpleNamespace(inherited=rows,mapping=rows*frame.flow,resolved=mp.matrix([[1,0]]))
    velocity,free = multiplier_velocity(frame,stage,mp.matrix([3,4,5]))
    assert velocity == mp.matrix([0,4,5])
    assert free == mp.matrix([[0,0],[0,0],[0,1]])
    assert rows*free == mp.zeros(2,2)
    batch,batch_free = multiplier_velocity(frame,stage,mp.matrix([[3,8],[4,9],[5,10]]))
    assert batch == mp.matrix([[0,0],[4,9],[5,10]])
    assert batch_free == free


def test_rate_covectors_reproduce_the_master_observables_of_the_solved_flow():
    identity = mp.eye(16)
    link = SimpleNamespace(identity=identity,charge_start=10,master_field=identity[:2,:],
                           master_momentum_rows=mp.eye(2))
    reference = mp.zeros(16,4)
    reference[0,0] = reference[1,2] = 1
    flow = identity[:,0:1]+identity[:,8:9]
    frame = SimpleNamespace(link=link,push=identity,reference=reference,flow=flow,drift=2*identity)
    inherited = identity[:1,:]
    stage = SimpleNamespace(inherited=inherited,mapping=inherited*flow,resolved=mp.eye(1))
    rows,targets,_ = master_rate_probes(frame,stage)
    state = mp.matrix(list(range(1,17)))
    velocity,_ = multiplier_velocity(frame,stage,state)
    assert rows*state == mp.matrix([velocity[i] for i in (0,1,8,9)])
    assert targets[0,1] == targets[1,3] == 1


def test_full_sampled_rate_resolves_the_weak_response_and_certifies_the_remaining_defect():
    with mp.workdps(52):
        tiny = mp.mpf('1e-15')
        response = mp.matrix([[1,0],[0,tiny],[0,0]])
        residual = mp.matrix([1,2*tiny,3*tiny])
        change,witness,report = fit_sampled_rate(response,residual,mp.mpf('1e-18'))
        assert report['rank'] == 2
        assert mp.norm(change-mp.matrix([-1,-2])) < mp.mpf('1e-45')
        assert mp.norm(witness-mp.matrix([0,0,1])) < mp.mpf('1e-44')
        assert abs(mp.mpf(report['residual'][0])-3*tiny) < mp.mpf('1e-29')


def test_sampled_rate_uses_the_complement_of_both_fixed_amplitudes():
    ident = mp.eye(4)
    link = SimpleNamespace(master_field=ident[:3,:],master_momentum_rows=mp.zeros(1,3),charge_start=6)
    frame = SimpleNamespace(link=link,push=ident,drift=ident)
    model = (mp.zeros(4,0),mp.zeros(0,4),mp.zeros(4,0))
    reference = mp.zeros(4)
    reference[0,1] = reference[1,3] = 1
    response,target,_,basis,info = profile_operator(frame,model,reference)
    expected = mp.matrix([[0,0,0,0],[0,0,0,0],[0,0,1,0]])
    assert basis.T*response == expected
    assert target == mp.zeros(1,4)
    assert info == {'rank':1,'sampler_error':'0.0'}


def test_profile_witness_resolves_repeated_hard_rows_without_double_counting():
    row = mp.matrix([[1,0]])
    report = hard_row_trace([('lapse',row),('duplicate',row)],row,mp.matrix([[4,0]]),mp.matrix([3,5]))
    assert report['covector_reconstruction'] == ['0.0']
    assert report['source_contractions'] == {'lapse':['6.0'],'duplicate':['6.0']}
    assert report['reconstructed'] == ['12.0']


def test_wide_working_precision_rank_uses_the_transposed_thin_factor(monkeypatch):
    svd = mp.svd

    def thin_only(value):
        assert value.rows >= value.cols
        return svd(value)

    monkeypatch.setattr(mp,'svd',thin_only)
    with mp.workdps(48):
        equations = mp.zeros(2,40)
        equations[0,1] = 1
        equations[1,38] = mp.mpf('1e-16')
        span,discarded,retained = row_span(equations,mp.mpf('1e-18'))
        assert span.rows == 2 and discarded == 0
        assert retained == mp.mpf('1e-16')
        assert equations*span.T*span == equations


def test_late_adm_lock_uses_only_the_remaining_profile_nullspace():
    ident = mp.eye(3)
    profile = ident[:1,:]
    state = mp.matrix([2,0,1])
    locked = ident[:2,:]
    cutoff = mp.mpf('1e-12')
    result,span = keep_sampled_rate(ident[2:,:],mp.matrix([4]),profile,state,locked,cutoff)
    assert result == mp.matrix([2,0,4]) and span.rows == 3
    assert keep_sampled_rate(profile,mp.matrix([3]),profile,state,locked,cutoff) is None
    assert keep_sampled_rate(profile,mp.matrix([3]),profile,state,ident[1:2,:],cutoff) is None


def test_pairing_can_be_restored_without_changing_the_fitted_profile():
    ident = mp.eye(2)
    locked = ident[:1,:]
    link = SimpleNamespace(master_momentum_rows=mp.eye(1),charge_start=2)
    frame = SimpleNamespace(link=link,push=ident,phase=ident)
    rate = mp.matrix([[1,0]])
    state,report = restore_pairing(frame,frame,ident,mp.diag([1,2]),locked,rate,mp.mpf('1e-12'),
                                   return_state=True)
    assert state == ident
    assert report['pairing_error'] == report['profile_change'] == ['0.0','0.0']
    assert report['correction'] == ['0.0','1.0']


def test_simultaneous_pairing_spreads_the_update_over_conjugate_packets():
    with mp.workdps(52):
        identity = mp.eye(8)
        link = SimpleNamespace(master_momentum_rows=mp.eye(4),master_field=identity[:2,:],charge_start=8)
        frame = SimpleNamespace(link=link,push=identity)
        anchor = mp.matrix([[identity[i,j] for j in (0,4,1,5)] for i in range(8)])
        state = anchor.copy()
        state[1,2] += mp.mpf('0.001')
        locked = identity[:1,:]
        cutoff = mp.mpf('1e-18')
        target = bulk_pairing(frame,anchor)
        ordered,_ = restore_pairing(frame,frame,identity,state,locked,locked,cutoff,
                                    return_state=True,targets=(target,target))
        simultaneous,report = restore_pairing_together(frame,frame,identity,state,locked,(target,target),cutoff)
        assert report['target_reached']
        assert report['iterations'][0]['rank'] == 6
        assert locked*(simultaneous-state) == mp.zeros(1,4)
        assert mp.norm(bulk_pairing(frame,simultaneous)-target) < mp.mpf('1e-43')
        assert mp.norm(simultaneous-state) < mp.mpf('0.72')*mp.norm(ordered-state)
        assert simultaneous[1,2] != state[1,2] and simultaneous[5,3] != state[5,3]

        fixed,info = fixed_configuration(frame,frame,identity,locked,cutoff)
        assert info['added_rank'] == 3
        fixed_result,report = restore_pairing_together(frame,frame,identity,state,fixed,(target,target),cutoff)
        assert report['target_reached']
        assert fixed_result[:4,:] == state[:4,:]
        assert mp.norm(bulk_pairing(frame,fixed_result)-target) < mp.mpf('1e-43')
        sampled,info = fixed_master_displacement(frame,frame,identity,locked,fixed,cutoff)
        assert info['added_rank'] == 1
        sampled_result,report = restore_pairing_together(frame,frame,identity,state,sampled,(target,target),cutoff)
        assert report['target_reached']
        assert sampled_result[:2,:] == state[:2,:]


def test_updated_multiplier_can_change_the_rate_on_a_static_constraint_surface():
    identity = mp.eye(4)
    link = SimpleNamespace(master_field=identity[:2,:],master_momentum_rows=mp.eye(2),charge_start=4)
    state = identity[:,2:3]
    frame = SimpleNamespace(link=link,push=identity,phase=state,
                            drift=identity[:,0:1]*state.T,endpoint_rows=identity[3:4,:],
                            endpoint_values=mp.zeros(1,1))
    # The extra inherited row holds on the packet, and its time derivative
    # requires a multiplier which also changes the physical displacement rate.
    inherited = identity[:1,:]
    stage = SimpleNamespace(inherited=inherited,offsets=mp.zeros(1,1),
                            new=identity[1:2,:],new_offsets=mp.zeros(1,1))
    previous = (mp.zeros(4,0),mp.zeros(0,4),mp.zeros(4,0))
    updated = (identity[:,0:1],inherited,mp.zeros(4,0))
    uncorrected = physical_rate_errors(frame,stage,previous,mp.zeros(4,1),state)
    corrected = physical_rate_errors(frame,stage,updated,mp.zeros(4,1),state)
    assert uncorrected['inherited_rows'] == corrected['inherited_rows'] == ['0.0']
    assert uncorrected['added_rows'] == corrected['added_rows'] == ['0.0']
    assert uncorrected['time_preservation'] == uncorrected['full_displacement_rate'] == ['1.0']
    assert corrected['time_preservation'] == corrected['full_displacement_rate'] == ['0.0']
