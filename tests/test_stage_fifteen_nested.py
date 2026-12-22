from fractions import Fraction

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, gauss_nodes
from einstein_stage_fifteen_nested import face_embedding, fit_block, fit_native_preservation_rows, pullback_rows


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
