from types import SimpleNamespace

import mpmath as mp

from einstein_junction_multiplier_modes import additional_directions, frame_drift, replay
from einstein_compact_link_precision import product


def test_sparse_frame_drift_matches_both_full_products():
    with mp.workdps(64):
        drift = mp.matrix([[mp.pi,2,-1,1],[3,-mp.e,2,0],[0,5,6,mp.sqrt(2)],[7,8,9,10]])
        shear = mp.zeros(4)
        shear[0,1],shear[3,2] = mp.mpf('0.2'),mp.mpf('0.3')
    with mp.workdps(42):
        eye = mp.eye(4)
        push,pull = eye-shear,eye+shear

        assert frame_drift(drift,push,pull,shear,'inner') == product(pull,product(drift,push))
        assert frame_drift(drift,eye,eye,shear,'average') == product(eye,product(drift,eye))


def test_rank_changes_when_a_tangent_multiplier_is_withheld():
    with mp.workdps(42):
        eye = mp.eye(4)
        frame = SimpleNamespace(
            rows=eye[:1,:], offsets=mp.matrix([0]),
            drift=mp.matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1],[0,0,0,0]]),
            flow=eye[:,2:3], phase=eye[:,3:4],
        )
        tol = mp.mpf('1e-12')
        full = replay(frame,tol,tol,steps=3)
        removed = replay(frame,tol,tol,mp.eye(1),steps=3)
        assert [s.resolved.rows for s in full] == [0,0,1]
        assert [s.new.rows for s in full] == [1,1,0]
        assert [s.new.rows for s in removed] == [1,1,1]
        assert mp.norm(removed[-1].raw_residual) == 1


def test_extra_stage_two_modes_exclude_primary_and_shared_directions():
    with mp.workdps(42):
        eye = mp.eye(8)
        coarse = SimpleNamespace(push=mp.eye(3),flow=mp.eye(3))
        fine = SimpleNamespace(push=eye,flow=eye)
        old = [
            SimpleNamespace(mapping=mp.eye(3)[:1,:]),
            SimpleNamespace(mapping=mp.eye(3),resolved=mp.eye(3)),
        ]
        new = [
            SimpleNamespace(mapping=eye[:1,:]),
            SimpleNamespace(mapping=eye[:7,:],resolved=mp.eye(7)),
        ]
        extra,audit = additional_directions(coarse,fine,old,new,eye[:,:3],mp.mpf('1e-12'))
        assert audit['base_increment'] == 2
        assert audit['refined_increment'] == 6
        assert audit['shared'] == 2
        assert (extra.rows,extra.cols) == (8,4)
        assert mp.norm(extra[:3,:]) < mp.mpf('1e-40')
        assert mp.norm(product(extra.T,extra)-mp.eye(4)) < mp.mpf('1e-40')
