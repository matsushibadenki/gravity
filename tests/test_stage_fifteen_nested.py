from fractions import Fraction
import json
from types import SimpleNamespace

import mpmath as mp
import pytest

import einstein_compact_link_precision as adm
import einstein_stage_fifteen_nested as nested
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, gauss_nodes
from einstein_multiplier_precision import exact_matrix_product
from einstein_stage_fifteen_nested import (
    face_embedding, fit_block, fit_native_preservation_rows, frozen_mesh_checks,
    pullback_rows, save_frozen_state,
)
from einstein_stage_fifteen_action_replay import save_local_checkpoint


def test_nested_weighted_tensor_transfer():
    with mp.workdps(45):
        coarse = tuple(map(Fraction, ('1/4', '1/2', '3/4')))
        fine = tuple(map(Fraction, ('1/4', '3/8', '1/2', '3/4')))
        order = 5

        def trial(cuts, enrich):
            nodes, weights = gauss_nodes(order, mp.mp.prec)
            points = adm.radial_rule(cuts, nodes, weights)
            rows = []
            for k, angular in enumerate(ANGULAR_WEIGHTS):
                for r, w in points:
                    weight = r*mp.sqrt(w*angular*mp.mpf(4)/5)
                    fields = [mp.mpf(1), r] if k == 0 else [mp.mpf(0)]*2
                    if enrich:
                        fields.append(max(mp.mpf(0), r-mp.mpf(3)/8) if k == 0 else mp.mpf(0))
                    rows.append([weight*x for x in fields])
            values = mp.matrix(rows)
            return adm.product(values, adm.whitener(adm.product(values.T, values)))

        source = trial(coarse, False)
        target = trial(fine, True)
        mapping, residual = face_embedding(source, target, coarse, fine, order)

        assert residual < mp.mpf('1e-40')
        assert mp.norm(adm.product(mapping.T, mapping)-mp.eye(2)) < mp.mpf('1e-40')


def test_shared_affine_fit_resolves_weak_rows_and_preserves_fixed_charge():
    with mp.workdps(52):
        cutoff = mp.mpf('1e-20')
        weak = mp.mpf('1e-16')
        rows = mp.matrix([[0, 1, 0, 0], [0, 1, weak, 0], [0, 2, weak, 0]])
        expected = mp.matrix([2, -1, -3, 4])
        locked = mp.matrix([[1, 0, 0, 0]])
        seed = mp.matrix([2, 0, 0, 4])
        targets = adm.product(rows, expected)

        span, state, error = fit_block(locked, seed, rows, targets, cutoff)

        assert span.rows == 3
        assert mp.norm(state-expected) < mp.mpf('1e-33')
        assert max(map(mp.mpf, error)) < mp.mpf('1e-47')



def test_canonical_block_pullback_keeps_charge_and_shift_slots():
    metric = mp.matrix([[2], [3]])
    shifts = mp.matrix([[1], [0]])
    phase_map = adm.diagonal(metric, mp.eye(6), metric, mp.eye(6), shifts, shifts)
    covectors = mp.matrix([list(range(phase_map.rows)), [1]*phase_map.rows])

    assert pullback_rows(covectors, phase_map, 1, 2) == adm.product(covectors, phase_map)



def test_matched_native_increment_leaves_the_baseline_row_fixed():
    locked = mp.matrix([[1, 0, 0]])
    state = mp.matrix([[2], [0], [0]])
    rows = mp.matrix([[7, 2, 0], [4, -3, 1]])
    targets = mp.matrix([[12], [4]])

    span, baseline, final = fit_native_preservation_rows(locked, state, rows, targets, mp.mpf('1e-12'))

    assert span.rows == 3
    assert locked*final == locked*state
    assert rows[:1, :]*(final-baseline) == mp.zeros(1, 1)
    assert rows*final == targets


def test_identical_radial_panels_with_a_partial_final_batch():
    cuts = (Fraction(1,4),Fraction(3,4))
    old = mp.matrix([[1], [0], [0], [0]])
    overlap, defect = face_embedding(old,old*2-3*old,cuts,cuts,1)

    assert overlap == mp.matrix([[-1]])
    assert not defect


def test_check_frozen_mesh_reports_the_first_new_preservation_residual(tmp_path):
    state = mp.matrix([[1], [2]])
    rows = mp.eye(2)
    zero = mp.zeros(1,2)
    data = dict(rows=rows,offsets=mp.matrix([[1], [0]]),
                fourteenth=rows[1:,:],fourteenth_targets=mp.zeros(1,1),
                endpoint=zero,endpoint_values=mp.zeros(1,1),
                final=zero,final_targets=mp.zeros(1,1),raw=zero,normalization=mp.mpf(1))
    save_local_checkpoint(tmp_path/'problem-128-baseline.pkl',
                          (rows,zero,{}, {'average':data,'inner':data}))

    result = frozen_mesh_checks(tmp_path,[128],['baseline'],state,mp.mpf('1e-18'))
    chart = result['128/baseline']
    assert not chart['compatible']
    assert mp.mpf(chart['gauges']['inner']['through_stage_thirteen'][0]) == 0
    assert mp.mpf(chart['gauges']['inner']['stage_fourteen'][0]) == 2


def test_portable_frozen_phase_round_trips_at_working_precision(tmp_path):
    with mp.workdps(52):
        state = mp.matrix([[mp.sqrt(2),+mp.pi,mp.mpf('1e-57'),0]])
        save_frozen_state(tmp_path,state,mp.eye(1),mp.zeros(0,1),
                          {'panels':[16,32,64],'charts':['baseline']})
        payload = json.loads((tmp_path/'frozen-state.json').read_text())

        assert payload['working_digits'] == 52
        assert nested.read_frozen_phase(tmp_path/'frozen-state.json',[16,32,64],['baseline']) == state


def test_sparse_multiprecision_blocks_retain_small_cancellations():
    with mp.workdps(52):
        large = mp.mpf(2)**150
        small = mp.mpf(2)**-90
        left = mp.matrix([[large,small,-large], [0,0,0], [-small,0,0]])
        right = mp.matrix([[1,0], [1,small], [1,0]])

        assert adm.transpose(left) == left.T
        assert adm.product(left,right) == exact_matrix_product(left,right)
        assert adm.product(left,right)[0,0] == small
        exact = exact_matrix_product(left,right)
        measure = adm.product_residual_norm(right)
        assert measure(left,exact) == 0
        exact[1,0] = small
        assert measure(left,exact) == small


def test_relative_frame_shear_from_independent_trace_slots():
    relative = mp.matrix([[0, 2, 0, 0, 0], [1, 0, 0, 3, 0], [0, 0, 0, 0, 1]])
    translation = mp.matrix([[0, 1, 2], [1, 0, 0], [-1, 0, 0], [0, 0, 2], [0, 1, 0]])
    shear = adm.product(translation,relative)

    recovered = nested.relative_frame_translation(mp.eye(5)+shear,relative)
    assert mp.norm(adm.product(recovered,relative)-shear) < 10*mp.eps


def test_pairing_covector_measures_the_exact_change_of_one_packet():
    link = SimpleNamespace(master_momentum_rows=mp.eye(1),charge_start=8)
    state = mp.zeros(14,2)
    state[0,0],state[7,0],state[0,1],state[7,1] = 2,3,5,7
    delta = mp.zeros(14,1)
    delta[0],delta[7] = 11,13
    before = nested.state_pairs(link,state)
    change = adm.product(nested.pairing_rows(link,state[:,:1]),delta)[0]
    state[:,1:2] += delta

    assert nested.state_pairs(link,state)[0,1]-before[0,1] == change


def test_even_momentum_localization_separates_radial_and_tensor_fractions():
    inner = tuple(map(Fraction,('0','1/4','3/8','1/2','5/8','3/4','7/8','1')))
    outer = tuple(map(Fraction,('1','9/8','2')))
    h = mp.matrix(len(inner)-1,16)
    k = mp.matrix(len(outer)-1,16)
    h[2,11] = 3
    k[1,3] = 4

    report = nested.even_momentum_bands((h,k),(inner,outer),1,2)

    assert mp.mpf(report['squared_norm']) == 25
    assert mp.mpf(report['radial_fractions']['3/8 to 1/2']) == mp.mpf('0.36')
    assert mp.mpf(report['tensor_fractions']['c']) == mp.mpf('0.36')
    assert mp.mpf(report['tensor_fractions']['h']) == mp.mpf('0.64')


@pytest.mark.parametrize('new_value', [0, 2])
def test_extension_protects_old_data_and_locks_new_rows(tmp_path, monkeypatch, new_value):
    with mp.workdps(52):
        identity = mp.eye(16)
        frozen = mp.zeros(16,4)
        frozen[0,2], frozen[7,3], frozen[8,3] = 2,3,5
        probes = adm.stack(identity[:1,:],identity[7:8,:])
        locked = adm.stack(probes,identity[8:14,:])
        chart = SimpleNamespace(comparison_geometry=(),charge_start=8,
                                master_field=identity[:1,:],master_momentum_rows=mp.eye(1))
        monkeypatch.setattr(nested,'get_link',lambda *args:chart)
        source_dir = tmp_path/'original'
        source_dir.mkdir()
        report = dict(panels=[16],charts=['baseline'],cutoff='1.0e-18',rank=6,tolerance='1.0e-15')
        save_frozen_state(source_dir,frozen,locked,probes,report)
        for n,slot,value in ((16,8,5),(128,14,new_value)):
            row = identity[slot:slot+1,:]
            target = mp.matrix([[0,0,0,value]])
            data = dict(rows=row,offsets=target,fourteenth=row,fourteenth_targets=target,
                        endpoint=mp.zeros(1,16),endpoint_values=mp.zeros(1,4),
                        final=mp.zeros(1,16),final_targets=mp.zeros(1,4),raw=mp.zeros(1,16),
                        normalization=mp.mpf(1))
            save_local_checkpoint(tmp_path/f'problem-{n}-baseline.pkl',
                                  (identity,mp.zeros(0,16),{}, {'average':data,'inner':data}))

        nested.extend_common(tmp_path,tmp_path,(16,128),('baseline',),
                             source_dir/'shared-state.pkl',mp.mpf('1e-18'))
        extended,tangent,_,evidence = nested.load(tmp_path/'shared-state.pkl')
        assert evidence['extension']['frozen_compatible'] == (new_value == 0)
        assert evidence['extension']['extra_locked_rank'] == 1
        assert extended[14,3] == new_value
        assert adm.product(locked,extended) == adm.product(locked,frozen)
        assert tangent.rows == locked.rows+1
