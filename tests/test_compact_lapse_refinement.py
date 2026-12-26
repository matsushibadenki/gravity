from fractions import Fraction
from types import SimpleNamespace

import mpmath as mp
import numpy as np

import einstein_compact_lapse_refinement as controls
from einstein_compact_lapse_refinement import (
    add_hessian_directions, covariant_embed, donor_screen, embedding_gate, hessian_samples, projected_face,
    ward_gate,
)
from einstein_compact_link_precision import Face, assemble_face, matrix, product, sample_tensor_chart, smearing_lifts
from einstein_compact_lapse_response import stage_fourteen_passes
from einstein_junction_radial_norm import gauss_nodes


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
        assert covariant_embed(coarse,fine,None,phase) == (mapped,report)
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


def test_sample_batches_preserve_exact_working_precision_products():
    with mp.workdps(42):
        chart = mp.matrix([[mp.pi,mp.mpf('1e-30')],[-mp.e,2],[0,mp.sqrt(2)]])
        cells = [[mp.ldexp(mp.mpf(i),-i),mp.mpf(i+1)/3,(-1)**i] for i in range(258)]
        raw = np.array(cells,dtype=object).reshape(2,129,3)

        sampled = sample_tensor_chart(raw,chart)

        assert sampled.shape == (2,129,2)
        assert matrix(sampled.reshape(-1,2)) == product(mp.matrix(cells),chart)


def test_geometry_only_reproduces_the_action_chart_and_master_sampler():
    with mp.workdps(35):
        edges = (Fraction(1),Fraction(3,2),Fraction(2))
        tests = smearing_lifts(2,rational_mesh=True)
        nodes,weights = gauss_nodes(8,mp.mp.prec)
        arguments = (edges,edges,[],tests,tests.shift_count,nodes,weights,mp.mpf('1e-10'))
        options = dict(compare_boundary=True,boundary_panels=2,shared_junction_rule=True)

        samples,master,_ = assemble_face(*arguments,geometry_only=True,**options)
        action = assemble_face(*arguments,**options)

        assert samples == action.tensor_samples
        assert master == action.master_field


def test_failed_frozen_stage_still_records_both_preservation_chains(monkeypatch, tmp_path):
    with mp.workdps(40):
        eye = mp.eye(3)
        frame = SimpleNamespace(pull=eye,rows=eye[:1,:],offsets=mp.zeros(1,1),
                                endpoint_rows=eye[:1,:],drift=mp.matrix([[0,1,0],[0,0,1],[0,0,0]]),
                                flow=mp.zeros(3,0),phase=eye[:,1:2])
        monkeypatch.setattr(controls,'gauge_frame',lambda link,gauge,cutoff: frame)
        endpoints = {gauge:mp.zeros(1,1) for gauge in controls.GAUGES}
        cutoff = '1e-12'
        reference = {'cutoffs':dict(primary=cutoff,multiplier=cutoff,row=cutoff)}
        output = tmp_path/'progress.json'
        case = {}
        report = {'cases':{'frozen':case}}
        controls.record_preservation(64,None,frame.phase,endpoints,reference,mp.mpf(cutoff),case,report,output)

        assert '"blocked_at": 1' in output.read_text()
        assert not case['response_eligible']
        for result in case['gauges'].values():
            assert result['blocked_at'] == 1
            assert len(result['stages']) == 14
            assert not result['passes_stage_14']


def test_preservation_gate_checks_accumulated_row_residuals(monkeypatch, tmp_path):
    with mp.workdps(40):
        eye = mp.eye(3)
        initial = mp.matrix([0,mp.mpf('.8'),mp.mpf('.8')])
        frame = SimpleNamespace(pull=eye,rows=eye[:1,:],offsets=mp.zeros(1,1),
                                endpoint_rows=eye[:1,:],drift=mp.matrix([[0,1,0],[0,0,1],[0,0,0]]),
                                flow=mp.zeros(3,0),phase=initial)
        monkeypatch.setattr(controls,'gauge_frame',lambda link,gauge,cutoff: frame)
        endpoints = {gauge:mp.zeros(1,1) for gauge in controls.GAUGES}
        cutoff = '1e-12'
        reference = {'cutoffs':dict(primary=cutoff,multiplier=cutoff,row=cutoff)}
        case = {}
        controls.record_preservation(64,None,initial,endpoints,reference,mp.mpf(1),case,
                                     {'cases':{'frozen':case}},tmp_path/'progress.json')

        for result in case['gauges'].values():
            assert result['blocked_at'] == 2
            assert mp.mpf(result['stages'][2]['residual'][0]) < 1
            assert mp.mpf(result['stages'][2]['cumulative_residual'][0]) > 1


def test_original_norm_comparison_requires_both_complete_cumulative_bounds():
    gauges = {name:dict(passes_stage_14=True,endpoint=['0'],primary=['0'],
                       stages={i:{'residual':['.1']} for i in range(1,15)})
              for name in controls.GAUGES}
    case = {'gauges':gauges}
    assert stage_fourteen_passes(case,mp.mpf(1))

    gauges['inner']['stages'][14]['residual'] = ['.99']
    assert not stage_fourteen_passes(case,mp.mpf(1))
    del gauges['inner']
    assert not stage_fourteen_passes(case,mp.mpf(1))
