from types import SimpleNamespace

import mpmath as mp
import numpy as np

from einstein_stage_fifteen_rotation import (
    lapse_split, native_group_space, original_norm_rotation, phase_lift, track_principal_pairs,
)
from einstein_stage_fifteen_rotation_control import constrained_response


def test_overlapping_original_rows_are_not_counted_twice():
    groups = {
        'endpoints': np.array([[1.,0.,0.,0.]]),
        'preservation': np.array([[1.,0.,0.,0.],[0.,1.,0.,0.]]),
    }
    incoming = np.array([2.,3.,4.,5.])
    locked = np.eye(4)[:3]

    forward = native_group_space(groups,locked,incoming)
    reverse = native_group_space(groups,locked,incoming,reverse=True)

    np.testing.assert_allclose(forward['endpoints'],[2,0,0,0])
    np.testing.assert_allclose(reverse['endpoints'],0,atol=1e-15)
    for parts in (forward,reverse):
        np.testing.assert_allclose(parts['other_prepared_locks'],[0,0,4,0],atol=1e-15)
        np.testing.assert_allclose(sum(parts.values()),[2,3,4,0],atol=1e-15)


def test_shared_norm_changes_the_direction_and_preserves_the_affine_drive():
    basis = np.eye(3)[:,:2]
    initial = np.array([1.,2.,0.])
    row = np.array([1.,2.,3.])

    updated = constrained_response(basis,initial,np.eye(2),np.array([4.,0.]))

    np.testing.assert_allclose(row @ updated,row @ initial)
    assert updated[2] == 0
    assert updated[0] < initial[0]
    np.testing.assert_allclose(constrained_response(basis,initial,np.eye(2),np.ones(2)),initial)


def test_lapse_trace_uses_the_original_spline_and_analytic_quotients():
    lift = mp.eye(4)[:,3:4]
    link = SimpleNamespace(
        comparison_geometry=(None,lift,mp.eye(4)[:1,:],mp.matrix([[1,1,0,0],[0,0,1,0],[1,0,1,0]]),None),
        master_momentum_rows=mp.eye(1),charge_start=8,identity=SimpleNamespace(rows=14),
    )
    embed = phase_lift(link)
    raw = np.zeros(20)
    raw[:4] = [2,3,5,7]

    terms = lapse_split(link,raw,embed.T @ raw,embed)

    np.testing.assert_allclose(terms['lapse'][:4],[2,0,0,0])
    np.testing.assert_allclose(terms['compact_spline_lapse'][:4],[0,3,0,0])
    np.testing.assert_allclose(terms['compact_analytic_lapse'][:4],[0,0,5,0])
    np.testing.assert_allclose(terms['unresolved_lapse'],0,atol=1e-14)


def test_original_principal_pairs_follow_permutation_and_common_sign():
    old = np.eye(3)[:,:2]
    new = np.array([[.5,0.],[0.,1.],[np.sqrt(.75),0.]])
    candidates = (old[:,[1,0]],new[:,[1,0]])
    candidates[0][:,1] *= -1
    candidates[1][:,1] *= -1
    matches = track_principal_pairs((old,new),candidates,[0,1],(None,None))

    assert [pair['candidate_index'] for pair in matches] == [1,0]
    np.testing.assert_allclose([pair['pair_overlap'] for pair in matches],1)
    np.testing.assert_allclose([pair['paired_projection'] for pair in matches],1)
    np.testing.assert_allclose([pair['side_projections'] for pair in matches],1)
    report = original_norm_rotation(candidates,np.array([1.,.5]),np.array([3.,-2.]),
                                    (np.eye(3),np.eye(3)),(np.zeros(3),np.ones(3)),matches)
    assert np.isclose(report['angular_trace_gap'],np.sqrt(3))
    assert np.isclose(report['angular_trace_rotation'],2)
    assert np.isclose(report['dominant_pairs'][0]['angle_deg'],60)
