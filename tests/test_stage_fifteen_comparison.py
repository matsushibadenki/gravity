import json
from itertools import product

import mpmath as mp
import pytest

from einstein_stage_fifteen_comparison import ARCHIVE, audit, row_budget


def test_comparison_matches_vertex_search_and_survives_row_rescaling():
    with mp.workdps(42):
        rows = mp.matrix([[3, 1, 0], [-2, 4, 1]])
        drive = mp.matrix([2, -1])
        collar = mp.matrix([51, -27])
        right_inverse = rows.T * (rows*rows.T)**-1
        size = mp.norm(right_inverse*drive)
        worst = max(mp.norm(right_inverse*(mp.diag(signs[:2])*collar
                                            + mp.diag(signs[2:])*(drive-collar)))
                    for signs in product((-1, 1), repeat=4))
        correlated = max(mp.norm(right_inverse*mp.diag(signs)*drive)
                         for signs in product((-1, 1), repeat=2))
        for scale in (mp.eye(2), mp.diag([mp.mpf('-1e-7'), 123])):
            result = row_budget(scale*rows, scale*drive, scale*collar)
            assert mp.almosteq(result['affine_norm'], size)
            assert mp.almosteq(result['relative_gain'], worst/size)
            assert mp.almosteq(result['correlated_gain'], correlated/size)
        with pytest.raises(ValueError, match='margin'):
            row_budget(mp.matrix([[1, 2], [-3, -6]]), drive, collar)


def test_comparison_replays_both_gauges_and_orders():
    archive = json.loads(ARCHIVE.read_text(encoding='utf-8'))
    report = audit(archive)
    assert set(report) == {'average', 'inner'}
    for grids in (report['average']['24'], report['average']['32'], report['inner']['24']):
        for n in ('96', '128'):
            for packet in ('smooth_p', 'even_p'):
                case = grids[n][packet]
                assert 0.7085 < case['margin'] < 0.7086
                assert 6.6e-11 < case['one_percent_budget'] < 6.8e-11
                assert case['single_row_gains'][1] > 1e5*case['single_row_gains'][0]
                for key in ('affine_norm', 'matched_increment', 'relative_gain', 'correlated_gain', 'margin'):
                    assert mp.almosteq(case[key], report['average']['24'][n][packet][key], rel_eps=1e-12)
    archive['gauges']['average']['baseline']['24']['local_parent_drive']['native_low'][0][3] = '0'
    with pytest.raises(ArithmeticError):
        audit(archive)
