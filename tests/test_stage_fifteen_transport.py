import mpmath as mp

from einstein_stage_fifteen_transport import split_collar_correction


def test_collar_split_aligns_signs_and_reconstructs_the_three_changes():
    with mp.workdps(42):
        low = dict(direction=mp.eye(2), singular=[mp.mpf(1), mp.mpf(2)], drive=mp.matrix([[2], [3]]))
        high = dict(direction=mp.matrix([[-4, -3], [-3, 4]])/5,
                    singular=[mp.mpf(2), mp.mpf(3)], drive=mp.matrix([[-5], [7]]))
        report, change, pieces, _ = split_collar_correction(low, high)
        assert report['signs'] == ['-1.0', '1.0']
        expected = high['direction']*mp.diag([mp.mpf(1)/2,mp.mpf(1)/3])*high['drive']-mp.matrix([[2],[mp.mpf(3)/2]])
        assert mp.norm(change-expected) < mp.mpf('1e-40')
        assert all(mp.norm(value) for value in pieces.values())
        assert mp.norm(sum(pieces.values(),mp.zeros(2,1))-expected) < mp.mpf('1e-40')
