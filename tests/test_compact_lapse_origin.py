from fractions import Fraction
from types import SimpleNamespace

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_compact_lapse_origin import discarded_spline_jumps, jump_dual, omitted_quotient, trace_stage
from einstein_compact_lapse_refinement import frozen_face_samples
from einstein_compact_lapse_single_knot import KNOT, direct_knot_check, signed_change, single_jump_test
from einstein_compact_lapse_two_knots import ADDED_KNOT


def test_ball_products_round_exactly_after_cancellations_and_exponent_spread():
    with mp.workdps(52):
        tiny = mp.ldexp(mp.mpf(1),-1400)
        half_ulp = mp.ldexp(mp.mpf(1),-mp.mp.prec)
        a = mp.matrix([[1,1,half_ulp],[1,1,tiny],[mp.pi,-mp.pi,tiny]])
        b = mp.matrix([[1,1,mp.e],[-1,0,mp.e],[1,1,1]])
        exact = adm.product(a,b)
        with adm.certified_ball_products():
            assert adm.product(a,b) == exact


def test_frozen_face_samples_retain_metric_momentum_and_two_seam_slots():
    face = mp.matrix([[2],[3]])
    source = SimpleNamespace(master_momentum_rows=mp.zeros(0,4),charge_start=14,
                             comparison_geometry=((face,face),mp.eye(4)))
    frozen = mp.matrix(list(range(22)))
    fields,edges,auxiliary = frozen_face_samples(source,frozen)

    assert fields[0] == mp.matrix([[0,20],[0,30]])
    assert fields[1] == mp.matrix([[4,24],[6,36]])
    assert edges == (mp.matrix([[1,11]]),mp.matrix([[3,13]]))
    assert list(auxiliary) == list(range(4,10))+list(range(14,22))


def test_preservation_trace_recovers_the_removed_lapse_and_its_knot():
    with mp.workdps(42):
        test_rows = mp.matrix([[0,2],[0,-3]])
        omitted,basis,dual,scales,bounds = omitted_quotient(test_rows,mp.eye(2),mp.mpf('1e-12'))
        assert bounds['rank'] == 1
        jumps,knot_dual,_ = jump_dual(mp.matrix([[2,-3]]),scales)

        eye = mp.eye(16)
        inherited = eye[1:2,:]
        drift = mp.zeros(16)
        drift[1,8] = 2
        common = SimpleNamespace(push=eye,pull=eye,drift=drift,flow=mp.zeros(16,0),
                                 link=SimpleNamespace(master_momentum_rows=mp.zeros(0,2),charge_start=10))
        stage = SimpleNamespace(inherited=inherited,offsets=mp.zeros(1,4),new=eye[8:9,:],
                                new_offsets=mp.zeros(1,4),lift=mp.matrix([[mp.mpf('.5')]]),
                                mapping=mp.zeros(1,0),resolved=mp.zeros(0,1))
        frozen = mp.zeros(16,4)
        frozen[8,1] = 3

        source = SimpleNamespace(master_momentum_rows=mp.zeros(0,1),charge_start=8)
        native = SimpleNamespace(push=mp.eye(14),pull=mp.eye(14),drift=mp.zeros(14),flow=mp.zeros(14,0))
        native_stage = SimpleNamespace(inherited=mp.eye(14)[:1,:],offsets=mp.zeros(1,4),
                                       new=mp.zeros(0,14),new_offsets=mp.zeros(0,4),
                                       mapping=mp.zeros(1,0),resolved=mp.zeros(0,1))
        native_frozen = mp.zeros(14,4)
        native_frozen[7,1] = 3
        report = trace_stage(common,stage,frozen,native,native_stage,native_frozen,source,mp.eye(2)[:,:1],
                             omitted,basis,dual,[mp.mpf(i)/12 for i in range(7)],[Fraction(1,2)],
                             jumps,knot_dual,[0,3,0,0],mp.mpf('1e-15'))

        assert mp.mpf(report['omitted_normal'][1]) == 3
        assert mp.mpf(report['restored_velocity'][1]) == 0
        assert mp.mpf(report['dominant_removed_knots'][0]['contribution'][1]) == 3
        assert max(map(mp.mpf,report['closure'])) < mp.mpf('1e-38')

        oriented,_,_ = trace_stage(common,stage,frozen,native,native_stage,native_frozen,source,
                                   mp.eye(2)[:,:1],omitted,basis,dual,
                                   [mp.mpf(i)/12 for i in range(7)],[Fraction(1,2)],jumps,knot_dual,
                                   None,mp.mpf('1e-15'),orientation=-1,keep_vectors=True)
        assert mp.mpf(oriented['residual'][1]) == -3
        assert mp.mpf(oriented['omitted_normal'][1]) == -3


def test_single_jump_test_leaves_the_other_omitted_jump_zero():
    with mp.workdps(42):
        fine = mp.diag([2,3,5])
        raw = mp.matrix([[2,-3,0],[0,3,-5]])
        normalized,_,_ = jump_dual(raw,[2,3,5])
        row,report = single_jump_test(fine,raw,1)

        assert mp.norm(adm.product(row,normalized.T)-mp.matrix([[0,1]])) < mp.mpf('1e-40')
        assert mp.mpf(report['unit_jump_error']) < mp.mpf('1e-40')


def test_second_rational_knot_preserves_the_first_and_leaves_other_jumps_zero():
    with mp.workdps(52):
        removed,_,_ = discarded_spline_jumps()
        check = direct_knot_check(removed,ADDED_KNOT,(KNOT,))

    assert (check['coarse_splines'],check['refined_splines']) == (69,70)
    assert mp.mpf(check['selected_jump_row_norm']) > 0
    assert mp.mpf(check['retained_jump_row_norms'][str(KNOT)]) > 0
    assert mp.mpf(check['other_jump_row_maximum']) == 0


def test_parent_change_and_velocity_change_keep_their_signs():
    common_parent = mp.matrix([[1,2]])
    parent = mp.matrix([[3,-1]])
    common_velocity = mp.matrix([[3,1],[2,2]])
    velocity = mp.matrix([[2,2],[1,2]])
    terms = signed_change(common_parent,common_velocity,parent,velocity)

    assert list(map(mp.mpf,terms['velocity_change'])) == [-3,1]
    assert list(map(mp.mpf,terms['parent_change'])) == [1,-2]
    assert mp.mpf(terms['closure']) == 0
