from fractions import Fraction
from types import SimpleNamespace

import mpmath as mp

from einstein_stage_fifteen_response import (
    angular_trace_band, project_off, simultaneous_pairing, split_response, state_pairs,
)


def test_simultaneous_pairing_respects_locked_rows_and_column_permutations():
    with mp.workdps(52):
        link = SimpleNamespace(master_momentum_rows=mp.eye(2),charge_start=10)
        seed = mp.zeros(16,4)
        seed[:2,:2],seed[8:10,2:] = mp.eye(2),mp.eye(2)
        target = state_pairs(link,seed)
        incident = seed.copy()
        incident[0,0] += mp.mpf('0.02')
        incident[8,1] -= mp.mpf('0.01')
        incident[1,3] += mp.mpf('0.03')
        incident[2,:] = mp.matrix([[1,2,3,4]])
        locked = mp.eye(16)[2:3,:]
        cutoff = mp.mpf('1e-18')

        result,history = simultaneous_pairing(link,incident,target,locked,cutoff)
        perm = mp.eye(4)[:,::-1]
        reverse,_ = simultaneous_pairing(link,incident*perm,perm.T*target*perm,locked,cutoff)

        assert history and all(item['rank'] == 6 for item in history)
        assert mp.norm(state_pairs(link,result)-target) < mp.mpf('1e-43')
        assert locked*result == locked*incident
        assert mp.norm(reverse-result*perm) < mp.mpf('1e-43')


def test_response_split_reconstructs_affine_gap_with_different_tangents():
    with mp.workdps(52):
        coarse = SimpleNamespace(direction=mp.matrix([1,2,3])/mp.sqrt(14),
                                 tangent=mp.matrix([[1,0,0]]),scale=mp.mpf(2))
        fine = SimpleNamespace(direction=mp.matrix([3,2,1])/mp.sqrt(14),
                               tangent=mp.matrix([[0,0,1]]),scale=mp.mpf(3))
        a,b = split_response(coarse,fine,fine.direction,coarse.direction)
        gap = fine.scale*project_off(fine.tangent,fine.direction)
        gap -= coarse.scale*project_off(coarse.tangent,coarse.direction)
        assert mp.norm((a+b)*mp.ones(3,1)-gap) < 10*mp.eps
        assert all(mp.norm((a+b)[:,j]) > mp.mpf('0.1') for j in range(3))


def test_angular_trace_band_selects_the_intersection_on_rational_panels():
    union = tuple(map(Fraction,('0','1/4','3/8','1/2','1')))
    values = mp.zeros(4,16)
    values[0,11],values[1,11],values[2,11],values[3,11] = 9,2,3,8
    values[1,7] = 12
    assert angular_trace_band((values,),union,1,2,1) == mp.matrix([2,3])
