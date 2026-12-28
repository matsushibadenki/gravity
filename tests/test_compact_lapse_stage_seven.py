from types import SimpleNamespace

import mpmath as mp
import pytest

from einstein_compact_lapse_stage_eleven import check_stage
from einstein_compact_lapse_stage_seven import common_tangent_parts, seven_ancestry, signed_parts


def test_stage_seven_ancestry_includes_indirect_derivatives_and_projection():
    eye = mp.eye(10)
    drift = 5*eye
    for index in range(9):
        drift[index,index+1] = 1

    history = []
    projections = []
    for number in range(1,10):
        inherited = eye[:number,:]
        lift = mp.zeros(1,number)
        lift[0,number-1] = 1
        if number == 9:
            lift[0,0] = 2
            lift[0,8] = 3
        history.append(SimpleNamespace(inherited=inherited,new=eye[number:number+1,:],lift=lift))
        projections.append(lift*inherited*drift*inherited.T)

    v = mp.matrix(list(range(10)))
    before,through,orders = seven_ancestry(history,projections,lambda x:drift*x,v,1)
    assert before == mp.matrix([[0]])
    assert through == mp.matrix([[24]])
    assert orders == [mp.matrix([[-105]]),mp.matrix([[129]])]
    assert before+through == history[-1].lift*history[-1].inherited*v


def test_velocity_and_parent_differences_use_the_same_reference_parent():
    one_a = mp.matrix([[1,2]])
    two_a = mp.matrix([[-3,5]])
    one_v = mp.matrix([[8,4],[6,7]])
    two_v = mp.matrix([[7,2],[5,1]])
    terms,closure = signed_parts(one_a,one_v,two_a,two_v)
    assert terms['velocity_change'] == mp.matrix([[-3,-14]])
    assert terms['parent_change'] == mp.matrix([[-13,-5]])
    assert all(mp.mpf(x) == 0 for x in closure)



def test_stage_replay_accounts_for_the_archived_norm_rounding():
    with mp.workdps(52):
        stage = SimpleNamespace(new=mp.eye(1),new_offsets=mp.zeros(1),resolved=mp.eye(1))
        record = dict(gauges={'average':dict(stages={'11':dict(
            rank=1,multiplier_rank=1,residual=['1.234567890123456e-14'])})})
        rounded = mp.matrix(['1.2345678901234564e-14'])
        assert check_stage(stage,rounded,record,'average',11) == rounded
        with pytest.raises(ArithmeticError,match='at stage 11'):
            check_stage(stage,mp.matrix(['1.234567890123466e-14']),record,'average',11)



def test_shared_tangent_split_keeps_the_discarded_metric_and_momentum_terms():
    old_parent, new_parent = mp.zeros(1,8), mp.zeros(1,8)
    old_rates, new_rates = mp.zeros(8,1), mp.zeros(8,1)
    old_parent[0,0],old_parent[0,7],old_parent[0,1] = 3,4,1
    old_rates[0],old_rates[7],old_rates[1] = 2,5,4
    new_parent[0,1],new_rates[1] = 2,3
    terms = common_tangent_parts(old_parent,old_rates,new_parent,new_rates,mp.eye(1))
    assert terms['removed_direction_by_slot'] == [['6.0'],['20.0']]
    assert terms['shared_velocity_change'] == ['-1.0']
    assert terms['shared_parent_change'] == ['3.0']
    assert terms['shared_cross_term'] == ['-1.0']
    assert terms['full_closure'] == ['0.0']
