import numpy as np
import sympy as sp

from einstein_compact_link_precision import compact_master_columns
from einstein_strong_wave_basis import strong_amplitudes, strong_master


def test_strong_profiles_solve_both_constraints_and_have_the_expected_master():
    r = sp.symbols('r', positive=True)
    a = sp.Function('a')(r)
    trace = sp.Function('tau')(r)
    first = a.diff(r)/(2*r)
    second = first.diff(r)/(2*r)
    trace_first = trace.diff(r)/(2*r)
    _,b,c,d = strong_amplitudes(r*r,a,first,second,trace,trace_first)
    assert sp.simplify(a.diff(r)+(2*a-2*c-6*b)/r) == 0
    assert sp.simplify(b.diff(r)+(3*b+c-2*d)/r) == 0
    master = (r**3*a).diff(r,2)-(r*r*(a+2*c)).diff(r)+r*(-3*a+6*c)
    assert sp.simplify(master-strong_master(r*r,r,first,second,trace,trace_first)) == 0


def test_compact_trace_free_mode_is_the_sum_of_the_production_spatial_and_lapse_columns():
    import mpmath as mp

    with mp.workdps(44):
        s = mp.mpf('0.39')
        profile = np.array([s**4,4*s**3,12*s**2,24*s,24],dtype=object)
        jets = tuple(np.asarray([jet],dtype=object) for jet in profile)
        momentum = jets[:2]
        _,spatial,lapse,_ = compact_master_columns(s,*jets,*momentum)
        expected = strong_amplitudes(s,*(3*jet/8 for jet in profile[:3]),0,0)
        error = max(abs(a-b) for a,b in zip((spatial+lapse)[:4,0],expected))
        assert error < mp.mpf('1e-40')


def test_independent_nodes_detect_a_divergence_defect_without_the_fit_probes():
    from fractions import Fraction

    import mpmath as mp

    import einstein_compact_link_precision as adm
    from einstein_junction_radial_norm import ANGULAR_WEIGHTS, gauss_nodes
    from einstein_strong_wave_basis import independent_pointwise_constraints

    cuts = tuple(map(Fraction,('1/4','1/2','3/4')))
    with mp.workdps(44):
        order = 20
        rule = adm.radial_rule(cuts,*gauss_nodes(order,mp.mp.prec))
        weighted = mp.zeros(len(rule)*len(ANGULAR_WEIGHTS),2)
        for i,(r,w) in enumerate(rule):
            s = r*r
            a,b,c,d = strong_amplitudes(s,s*s,2*s,2,s,1)
            off_shell = (a,b+s,c,d)
            for k,(full,perturbed,angular) in enumerate(zip((a,b,c,d),off_shell,ANGULAR_WEIGHTS)):
                weight = r*mp.sqrt(mp.mpf('.8')*angular*w)
                weighted[k*len(rule)+i,:] = mp.matrix([[weight*full,weight*perturbed]])
        for independent in (12,18):
            report = independent_pointwise_constraints(weighted,cuts,order,independent)
            assert max(mp.mpf(row[0]) for row in report['pointwise']) < mp.mpf('1e-39')
            assert min(mp.mpf(row[1]) for row in report['pointwise']) > 1
            assert max(mp.mpf(value) for row in report['normal_jumps'] for value in row) < mp.mpf('1e-39')


def test_shared_momentum_fit_locks_the_antisymmetric_pairing():
    import mpmath as mp

    from einstein_strong_wave_replay import conditioned_fit, pairing_system, unpack

    with mp.workdps(44):
        metric = mp.matrix([[1,0,2,1],[0,1,-1,3]])
        momentum = mp.matrix([[2,1,3,4],[0,-1,2,1]])
        rows,targets = pairing_system(metric,mp.eye(2),momentum)
        fitted,allowed,rank = conditioned_fit(rows,targets,mp.zeros(8,1),mp.eye(8),mp.mpf('1e-12'))
        assert rank == 5
        assert mp.norm(rows*allowed) < mp.mpf('1e-39')
        new_pairing = metric.T*unpack(fitted+allowed[:,0],2,4)
        original_pairing = metric.T*momentum
        diff = new_pairing-original_pairing
        assert mp.norm(diff-diff.T) < mp.mpf('1e-39')
