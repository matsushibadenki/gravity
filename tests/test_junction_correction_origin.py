from types import SimpleNamespace

import mpmath as mp

from einstein_compact_link_precision import (
    action_drifts, diagonal, product, regional_action_drifts, stack, with_corner,
)
from einstein_junction_correction_origin import last_adm_action_contributions, preservation_primary_contributions


def test_primary_ancestry_reconstructs_affine_preservation_through_inherited_rows():
    with mp.workdps(48):
        identity = mp.eye(16)
        drift = mp.zeros(16)
        drift[:2,:3] = mp.matrix([[2,1,0],[4,3,1]])
        values = mp.matrix([1,-2,4]+[0]*13)
        frame = SimpleNamespace(
            rows=identity[:1,:],
            equations=mp.matrix([[2]+[0]*15,[1]+[0]*15]),
            groups=(('first',1),('second',1)),
            drift=drift,
            pull=identity,
            push=identity,
            link=SimpleNamespace(master_momentum_rows=mp.matrix([[1]]),charge_start=8,
                                 raw_primary=mp.matrix([[6]+[0]*15,[1]+[0]*15])),
        )
        first = SimpleNamespace(inherited=identity[:1,:],offsets=mp.matrix([1]),
                                new=identity[1:2,:],new_offsets=mp.matrix([-2]),lift=mp.matrix([[1]]))
        second = SimpleNamespace(inherited=identity[:2,:],offsets=mp.matrix([1,-2]),
                                 new=identity[2:3,:],new_offsets=mp.matrix([2]),lift=mp.matrix([[0,1]]))
        pieces, report = preservation_primary_contributions(frame,(first,second),values)
        assert report['direct_residual'] == [['2.0']]
        assert report['parent_residual'] == [['2.0']]
        assert mp.almosteq(pieces['first'][0],mp.mpf('1.6'))
        assert mp.almosteq(pieces['second'][0],mp.mpf('0.4'))
        assert report['original_primary_and_dressing']['first'] == {
            'original':[['4.8']], 'null_velocity_dressing':[['-3.2']],
        }
        assert mp.mpf(report['primary_reconstruction'][0]) < mp.mpf('1e-45')

        normalized,norm_report = preservation_primary_contributions(
            frame,(first,second),values,normalize_primary_rows=True)
        assert mp.almosteq(normalized['first'][0],mp.mpf('1'))
        assert mp.almosteq(normalized['second'][0],mp.mpf('1'))
        assert norm_report['parent_residual'] == report['parent_residual']


def test_regional_adm_action_rebuilds_the_original_drift_and_its_preservation_rate():
    with mp.workdps(48):
        face = SimpleNamespace(mass=mp.matrix([[4]]),shift=mp.matrix([[2]]),spatial=mp.matrix([[3]]),
                               collar_forms=(mp.matrix([[1]]),mp.matrix([[2]])))
        faces = (face,face)
        masses = [with_corner(old.mass,mp.matrix([[1]]),2) for old in faces]
        spatial = [with_corner(old.spatial,mp.matrix([[2]]),5) for old in faces]
        crosses = [mp.matrix([[-8],[index]]) for index in (1,-2)]
        tangent = mp.matrix([[1,0],[1,1],[0,1],[0,1]])
        restricted = product(tangent.T,product(diagonal(*masses),tangent))
        kin_inverse = restricted**-1
        velocity = product(tangent,kin_inverse)
        mixed = product(tangent.T,stack(*crosses))
        momentum,shift = slice(2,4),slice(4,5)
        parts = regional_action_drifts(faces,tangent,velocity,masses,spatial,crosses,kin_inverse,mixed,
                                       6,2,1,momentum,shift)
        legacy = action_drifts(faces,tangent,velocity,masses,spatial,crosses,kin_inverse,mixed,
                               mp.matrix([[32]]),6,2,1,momentum,shift)
        total = sum((term for _,term in legacy),mp.zeros(6))
        assert mp.norm(sum((term for _,term in parts),mp.zeros(6))-total) < mp.mpf('1e-45')
        assert dict(parts)['collar_spatial'][2,0] == -2
        frame = SimpleNamespace(link=SimpleNamespace(drift_parts=parts),push=mp.eye(6),pull=mp.eye(6))
        stage = SimpleNamespace(lift=mp.eye(1),inherited=mp.eye(6)[2:3,:],offsets=mp.matrix([3]))
        state = mp.matrix([2,3,1,4,3,3])
        on_surface = state.copy()
        on_surface[2] = 3
        signed = last_adm_action_contributions(frame,stage,state)
        assert signed['collar_spatial'] == mp.matrix([-4])
        assert abs(mp.fsum(value[0] for value in signed.values())-(total*on_surface)[2]) < mp.mpf('1e-45')
