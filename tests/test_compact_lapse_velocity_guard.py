import mpmath as mp

from einstein_compact_lapse_velocity_guard import guarded_row


def test_local_guard_preserves_rates_and_retains_the_anchor_in_the_tangent():
    with mp.workdps(52):
        tests = mp.matrix([[2,0,1,0,1],[0,1,0,0,0],[0,0,3,0,0],[0,0,0,2,0]])
        axes = mp.eye(5)
        tangent = axes[:,:4]
        rates = axes[:,:2]
        weights,row,report = guarded_row(tests,tangent,rates,0)
        normal = tangent*tangent.T*row.T
        assert report['rate_constraint_rank'] == 2
        assert mp.norm(weights.T*tests-row) < mp.mpf('1e-48')
        assert mp.norm(normal-axes[:,2]) < mp.mpf('1e-48')
        assert mp.norm(normal.T*rates) < mp.mpf('1e-48')
        assert abs(mp.mpf(report['anchor_overlap'])-1/mp.sqrt(5)) < mp.mpf('1e-15')
