from types import SimpleNamespace

import mpmath as mp

from einstein_junction_correction_origin import preservation_primary_contributions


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
