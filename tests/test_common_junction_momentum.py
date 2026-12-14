import mpmath as mp

from einstein_common_junction_momentum import preserve_in_order, rank_sweep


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
