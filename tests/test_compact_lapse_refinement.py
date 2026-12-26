from fractions import Fraction
from types import SimpleNamespace

import mpmath as mp
import numpy as np

from einstein_compact_lapse_refinement import (
    add_hessian_directions, covariant_embed, donor_screen, embedding_gate, hessian_samples, projected_face,
    ward_gate,
)
from einstein_compact_link_precision import Face


def test_frozen_embedding_preserves_tensor_columns_charges_and_pairing():
    with mp.workdps(40):
        coarse = SimpleNamespace(master_momentum_rows=mp.eye(1),charge_start=8,
                                 comparison_geometry=(None,mp.matrix([[1],[0]])),identity=mp.eye(14))
        fine = SimpleNamespace(master_momentum_rows=mp.eye(2),charge_start=10,
                               comparison_geometry=(None,mp.eye(2)),identity=mp.eye(16))
        phase = mp.zeros(14,2)
        phase[0,0],phase[7,1],phase[8,1] = 2,4,6

        mapped, report = covariant_embed(coarse,fine,mp.eye(2),phase)

        assert mapped[0,0] == 2
        assert mapped[8,1] == 4
        assert mapped[10,1] == 6
        assert embedding_gate(report,mp.mpf('1e-35'))
        _, bad = covariant_embed(coarse,coarse,mp.matrix([[0,1],[1,0]]),phase)
        assert not embedding_gate(bad,mp.mpf('1e-35'))


def test_enrichment_changes_trial_image_without_changing_the_test_family():
    with mp.workdps(40):
        coarse = mp.eye(3)[:,:1]
        original_test = mp.matrix([[1,0,0]])
        new_tests = mp.matrix([[0,3,0],[0,0,2]])
        enriched,spectrum = add_hessian_directions(coarse,new_tests,1)
        op = mp.diag([1,2,3])
        row = mp.matrix([[3,4,0]])
        face = Face(op,row,mp.matrix([1,2,0]),op,row,row,row,row,row,mp.matrix([5,6,7]),
                    mp.matrix([8,9,10]),master_probes=row,master_field=mp.eye(3),tensor_samples=mp.eye(3))

        result = projected_face(face,enriched,original_test)

        assert spectrum == [3.]
        assert mp.norm(enriched.T*enriched-mp.eye(2)) < mp.mpf('1e-35')
        assert result.compact_lapse == mp.matrix([[1,0]])
        assert result.mass == enriched.T*op*enriched
        assert result.shift == enriched.T*face.shift
        assert result.energy == row*enriched


def test_compact_hessians_vanish_outside_their_fixed_support():
    with mp.workdps(40):
        cuts = tuple(map(Fraction,('0','1/4','3/8','1/2','5/8','3/4','5/6','1')))
        samples = hessian_samples(4,cuts,2)

        assert samples.rows == 4*14
        assert samples.cols > 0
        assert mp.norm(samples) > 0
        for component in range(4):
            assert not mp.norm(samples[14*component+12:14*component+14,:])


def test_ward_gate_reports_the_failed_operator():
    limit = mp.mpf('1e-12')
    baseline = {'lapse':'1e-52','spatial':'1e-50'}
    altered = {'lapse':'1e-42','spatial':'2e-5'}

    assert ward_gate(altered,baseline,limit) == {'compatible':False,'failed':['spatial']}


def test_donor_screen_removes_the_two_largest_unresolved_hessians():
    overlap = np.eye(4)[:,:1]
    report = donor_screen(overlap,np.diag([6.,4.,3.,1.]))

    assert report['leading_singular_values'] == [4.,3.]
    assert report['enriched_dimension'] == 3
    assert np.isclose(report['relative_image_defect_after'],1/np.sqrt(62))
