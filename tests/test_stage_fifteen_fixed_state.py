from fractions import Fraction

import mpmath as mp

from einstein_junction_radial_norm import transfer_tensor_samples
from einstein_stage_fifteen_fixed_collar import collar_shift_embedding
from einstein_stage_fifteen_fixed_state import split_norm_change, transpose_face_transfer


def test_common_radial_transfer_and_its_transpose_on_nonnested_rules():
    with mp.workdps(42):
        native = [Fraction(1,4),Fraction(2,3),Fraction(7,8)]
        union = sorted(set(native)|{Fraction(1,2),Fraction(3,4)})
        native_order, common_order = 7, 10
        a = mp.matrix([[mp.mpf(i+1)/(i+2),mp.mpf(i-2)/(i+7)]
                       for i in range(4*native_order*(len(native)-1))])
        b = mp.matrix([[mp.mpf(i-j)/(i+j+5) for j in range(8)]
                       for i in range(common_order*(len(union)-1))])
        forward = transfer_tensor_samples(a,native,union,native_order,common_order)
        adjoint = transpose_face_transfer(b,native,union,native_order,common_order)
        assert mp.almosteq(mp.fdot(forward,b),mp.fdot(a,adjoint),rel_eps=mp.mpf('1e-39'))


def test_proper_collar_shift_tests_embed_without_using_a_prefix():
    with mp.workdps(52):
        mapping,error = collar_shift_embedding(8,4,8)
        assert mapping.rows > mapping.cols
        assert error < mp.mpf('1e-45')
        assert mp.norm(mapping[:mapping.cols,:]-mp.eye(mapping.cols)) > 1


def test_norm_change_tracks_row_normalization_separately():
    old = dict(before_joint_lock='4',after_joint_lock='2')
    new = dict(before_joint_lock='8',after_joint_lock='2')
    report = split_norm_change(old,new)
    assert mp.mpf(report['projected_change']) == -mp.mpf(1)/4
    assert mp.mpf(report['normalization_change']) == -mp.mpf(1)/4
    assert mp.mpf(report['derivative_change']) == 0
