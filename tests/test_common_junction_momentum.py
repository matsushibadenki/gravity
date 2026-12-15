from types import SimpleNamespace

import mpmath as mp

from einstein_common_junction_momentum import (
    append_locked_rows, master_rate_probes, multiplier_velocity, preserve_in_order, rank_sweep,
)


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
