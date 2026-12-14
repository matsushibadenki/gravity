from fractions import Fraction
from types import SimpleNamespace

import mpmath as mp
import numpy as np

from einstein_compact_link_precision import (
    AnalyticMomentumReference,
    affine_offsets,
    audit_initial_momentum,
    boost_seam_audit,
    charge_rate_obstruction,
    collar_metric_edges,
    collar_multiplier_tests,
    common_charge_sums,
    common_charge_comparison,
    common_conserved_levels,
    common_tangent_trace,
    compact_canonical_momentum_columns,
    compact_master_columns,
    compact_panel_edges,
    compare_master_rates,
    extend_lapse_span,
    fit_null_seam,
    junction_flux_columns,
    lapse_tensor,
    master_momentum_probes,
    multiplier_modes,
    preservation_boost_audit,
    preservation_origin_lift,
    product,
    row_span,
    seam_charge_map,
    smooth_compact_jets,
    stage6_primary_trace,
    trace_initial_preparation,
    trace_preservation_row,
    trace_stage3_origin,
)
from einstein_compact_master_momentum import compact_master_reference, compact_phase_profiles
from einstein_multiplier_precision import smearing_lifts


def test_preparation_trace_separates_initial_charge_from_projection():
    with mp.workdps(45):
        parent = mp.matrix([[1,0,0]])
        raw = mp.matrix([[0,3,4]])
        drift = mp.matrix([[2,3,4],[0,0,0],[0,0,0]])
        trace = trace_initial_preparation(
            parent,raw,parent,mp.matrix([4]),drift,mp.matrix([5,3,2]),
            mp.matrix([1,2,1]),mp.matrix([1,2,0]),mp.matrix([7,0,0]),(1,))
        assert mp.mpf(trace['master']) == 7
        assert mp.mpf(trace['bare_derivative_gap']) == 1
        assert mp.mpf(trace['initial_charge_rate']) == 4
        assert mp.mpf(trace['initial_projection_rate']) == 15
        assert mp.mpf(trace['inherited_subtraction']) == -2
        assert mp.mpf(trace['bare_after_inherited']) == 14
        assert mp.mpf(trace['charge_after_inherited']) == 4
        assert mp.mpf(trace['projection_after_inherited']) == 7
        assert list(map(mp.mpf,trace['inherited_by_stage'][0].values())) == [6,0,-8]
        assert mp.mpf(trace['reconstruction']) == 0


def test_stage3_origin_recovers_affine_adm_terms_and_primary_equations():
    with mp.workdps(45):
        eye = mp.eye(4)
        bulk = mp.matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1],[0,0,0,0]])
        corner = mp.zeros(4)
        corner[2,0] = 4
        levels = []
        for stage in (1,2,3):
            rows, new = eye[:stage,:],eye[stage:stage+1,:]
            offsets = mp.zeros(stage,3)
            offsets[0,0] = 2
            remainder = mp.zeros(stage,4)
            remainder[stage-1,:] = new
            lift = preservation_origin_lift(remainder,new,mp.zeros(0,stage))
            levels.append((rows,offsets,new,lift))
        trace = trace_stage3_origin(
            eye[2:3,:],bulk+corner,levels[-1],levels[:2],
            eye[:,3:4]*mp.matrix([[1,2,3]]),mp.matrix([[1,0,0,0],[2,0,0,0]]),
            (('charge',1),('shift',1)),(('bulk',bulk),('corner',corner)))
        assert list(map(mp.mpf,trace['contribution'].values())) == [-9,-2,-3]
        assert list(map(mp.mpf,trace['terms']['bulk'].values())) == [-1,-2,-3]
        assert list(map(mp.mpf,trace['terms']['corner'].values())) == [-8,0,0]
        assert mp.almosteq(mp.mpf(trace['equations']['corner']['shift']['bare']),mp.mpf('-6.4'))
        assert mp.mpf(trace['reconstruction']) < mp.mpf('1e-42')
        assert mp.mpf(trace['equation_reconstruction']) < mp.mpf('1e-42')


def test_preservation_ancestry_reconstructs_the_signed_affine_and_master_contractions():
    with mp.workdps(45):
        eye = mp.eye(3)
        primary,new = eye[:1,:],eye[1:2,:]
        physical_equations = mp.matrix([[1,0,0],[2,0,0]])
        drift = mp.matrix([[2,1,0],[3,0,1],[0,0,0]])
        trace = stage6_primary_trace(
            mp.matrix([[0,1]]),[(primary,mp.matrix([4]),new,mp.matrix([[1]]))],
            physical_equations,(('charge',1),('shift',1)),primary,drift,
            mp.matrix([5,1,2]),mp.matrix([4,0]),mp.matrix([0,3,0]))
        assert mp.mpf(trace['signed_adm']) == 14
        assert mp.mpf(trace['signed_master']) == 3
        assert mp.mpf(trace['reconstruction']) < mp.mpf('1e-42')
        assert mp.mpf(trace['primary_span_defect']) < mp.mpf('1e-42')
        assert mp.mpf(trace['groups']['charge']['adm']) == mp.mpf('2.8')
        assert mp.mpf(trace['groups']['shift']['master']) == mp.mpf('2.4')


def test_collar_multiplier_refinement_preserves_original_columns_and_seam_jets():
    with mp.workdps(45):
        base = smearing_lifts(3,rational_mesh=True)
        for family,indices in (('lapse',(0,1,2)),('tangential',(3,4)),('radial',(5,6))):
            for count in (1,2):
                enriched = collar_multiplier_tests(base,family,count)
                for s in (mp.mpf(1),mp.mpf(7)**2/64,mp.mpf(9)**2/64,mp.mpf(4)):
                    for i,(old,new) in enumerate(zip(base(s),enriched(s))):
                        assert old == new[:,:old.cols]
                        if new.cols > old.cols:
                            assert mp.norm(new[:,old.cols:]) == 0
                point = mp.mpf('0.9')
                for i in indices:
                    assert mp.norm(enriched(point)[i][:,base(point)[i].cols:]) > 0


def test_junction_trial_refines_only_the_selected_trace_on_both_sides():
    for node,bulk in ((mp.mpf('0.875'),mp.mpf('0.75')),(mp.mpf('1.125'),mp.mpf('1.25'))):
        for component,family in enumerate(('radial','tangential')):
            expected = np.zeros((6,4))
            np.testing.assert_array_equal(junction_flux_columns(bulk,node,family),expected)
            np.testing.assert_array_equal(junction_flux_columns(node,node,family),expected)
            expected[component] = 1
            np.testing.assert_array_equal(junction_flux_columns(mp.mpf(1),node,family),expected)
            expected[component] = [0.5**i for i in range(1,5)]
            np.testing.assert_array_equal(junction_flux_columns((1+node)/2,node,family),expected)


def test_even_compact_packet_has_an_independent_master_velocity():
    with mp.workdps(40):
        original, even = compact_master_reference(),compact_master_reference('even')
        r = mp.mpf('0.5')
        assert original(r)[1] == 0
        assert even(r)[1] == r**3
        assert even(mp.mpf('0.25')) == even(mp.mpf('0.75')) == (0,0,0)
        assert even(r)[2] == mp.diff(lambda s: even(s)[0],r,2)-6*even(r)[0]/r**2


def test_preservation_trace_resolves_multipliers_and_inherited_rows():
    with mp.workdps(45):
        eye = mp.eye(4)
        rows = eye[:3,:]
        state = mp.matrix([1,0,0,1])
        flow = mp.matrix([1,1,0,0])
        resolved = mp.matrix([[1,1,0]])/mp.sqrt(2)
        bulk = mp.matrix([[3,0,0,4],[0,0,0,-2],[0,0,0,3],[0,0,0,0]])
        boundary = mp.matrix([[0,0,0,-3],[0,0,0,1],[0,0,0,-1],[0,0,0,0]])
        derivative = product(rows,bulk+boundary)
        remainder = derivative-product(resolved.T,product(resolved,derivative))
        remainder -= product(product(remainder,rows.T),rows)

        trace, common = trace_preservation_row(
            rows,[rows[:2,:],rows],resolved,remainder,-eye[3:,:],derivative,state,flow,
            (('bulk',bulk),('boundary',boundary)),eye,eye)

        root = mp.sqrt(6)
        assert mp.norm(common['raw']-root*eye[3:,:]) < mp.mpf('1e-42')
        assert mp.almosteq(mp.mpf(trace['raw_norm']),root,rel_eps=mp.mpf('1e-15'))
        assert mp.almosteq(mp.mpf(trace['terms']['bulk']['signed']),12/root,rel_eps=mp.mpf('1e-15'))
        assert mp.almosteq(mp.mpf(trace['terms']['boundary']['signed']),-6/root,rel_eps=mp.mpf('1e-15'))
        assert mp.almosteq(mp.mpf(trace['ancestors'][1]['signed']),4/root,rel_eps=mp.mpf('1e-15'))
        for key in ('flow_defect','reconstruction_defect','alignment_defect','ancestor_defect'):
            assert mp.mpf(trace[key]) < mp.mpf('1e-42')


def test_multiplier_modes_resolve_the_weak_observable_direction():
    with mp.workdps(45):
        mapping = mp.diag([7,mp.mpf('1e-7'),mp.mpf('1e-12')])
        cutoff = mp.mpf('1e-9')
        values,left,right = multiplier_modes(mapping,cutoff)
        assert len(values) == 2
        assert mp.norm(product(mapping,right)-product(left,mp.diag(values))) < mp.mpf('1e-41')
        assert mp.norm(product(right.T,right)-mp.eye(2)) < mp.mpf('1e-41')
        drive = mp.matrix([1,mp.mpf('3e-7'),7])
        spectral = product(product(right,mp.diag([1/s for s in values])),product(left.T,drive))
        direct,_ = fit_null_seam(mapping,drive,cutoff)
        assert mp.norm(spectral-direct) < mp.mpf('1e-41')
        assert mp.almosteq(spectral[1],3)


def test_shifted_compact_mesh_keeps_both_support_endpoints():
    regular = compact_panel_edges(4,Fraction(0))
    shifted = compact_panel_edges(4,Fraction(1,2))
    anchored = compact_panel_edges(4,Fraction(1,2),[Fraction(1,2)])
    assert len(regular) == len(shifted) == 5
    assert regular & shifted == {Fraction(1,4),Fraction(3,4)}
    assert regular & anchored == {Fraction(1,4),Fraction(1,2),Fraction(3,4)}


def test_collar_refinement_mirrors_knots_without_moving_the_boundary():
    inner = [Fraction(0),Fraction(5,6),Fraction(1)]
    outer = [2-r for r in reversed(inner)]
    refined = collar_metric_edges(inner,4)
    assert len(refined) == len(inner)+4
    assert refined[-5:] == [Fraction(7,8)+Fraction(i,32) for i in range(5)]
    assert collar_metric_edges(outer,4) == [2-r for r in reversed(refined)]
    assert collar_metric_edges(inner,0) == inner


def test_exact_smooth_columns_reproduce_the_independent_master_profiles():
    with mp.workdps(45):
        r = mp.mpf('0.61')
        s = r*r
        profiles = ('smooth','even')
        jets = tuple(np.concatenate(group) for group in zip(*(smooth_compact_jets(packet=name)(s) for name in profiles)))
        displacement,spatial,lapse,kinetic = compact_master_columns(s,*jets[:7])
        canonical = compact_canonical_momentum_columns(s,*jets[5:])
        assert all(columns.shape == (6,2) for columns in (displacement,spatial,lapse,kinetic,canonical))
        for index,name in enumerate(profiles):
            profile = compact_phase_profiles(name)
            metric,momentum,_,acceleration = profile(r)
            trace = momentum[0]+2*momentum[2]
            velocity = [32*(momentum[0]-trace/2),32*momentum[1],32*(momentum[2]-trace/2),32*momentum[3]]
            for column,target in ((displacement,metric),(spatial,acceleration),(kinetic,velocity)):
                assert mp.norm(mp.matrix(column[:4,index].tolist())-mp.matrix(target)) < mp.mpf('1e-39')
            derivatives = [r*mp.diff(lambda t: profile(t)[1][component],r) for component in (2,3)]
            assert mp.norm(mp.matrix(canonical[:,index].tolist())-mp.matrix([*momentum,*derivatives])) < mp.mpf('1e-39')


def test_initial_momentum_audit_uses_the_bulk_symplectic_pairing():
    link = SimpleNamespace(master_momentum_rows=mp.matrix([[1,2]]),charge_start=10)
    phase = mp.zeros(16,2)
    phase[:2,:] = mp.matrix([[2,0],[0,1]])
    phase[8:10,:] = mp.matrix([[0,5],[3,7]])
    phase[10,:] = mp.matrix([[20,30]])
    reference = AnalyticMomentumReference(7,8,mp.matrix([19]),{})
    assert audit_initial_momentum(link,phase,reference) == dict(pairing='7.0',pairing_error='0.0',moment_error='0.0')


def test_tangent_comparison_removes_inherited_components_and_a_common_row_scale():
    eye = mp.eye(3)
    average = {'raw':mp.matrix([[1,2,3]]),'boundary':mp.matrix([[0,1,1]])}
    inner = {'raw':mp.matrix([[2,6,6]]),'boundary':mp.matrix([[3,0,2]])}
    result = common_tangent_trace(average,inner,eye[:1,:],eye[1:2,:],eye,mp.mpf('1e-10'))
    assert result['tangent_dimension'] == 1
    assert list(map(float,result['scales'])) == [3.,6.]
    assert set(map(float,result['defects'].values())) == {0.}


def test_master_rate_comparison_keeps_inherited_and_multiplier_effects_separate():
    eye = mp.eye(3)
    inherited = eye[:1,:]
    drift = mp.matrix([[2,0,5],[0,0,2],[0,0,0]])
    state = mp.matrix([3,0,1])
    reference = mp.matrix([7,0,0])
    result = compare_master_rates(inherited,mp.matrix([[0,0,5]]),inherited,inherited,
                                  state,{'spline':reference},drift,eye[:,1:2])

    assert mp.mpf(result['raw']) == 5
    assert mp.mpf(result['inherited_subtraction']) == -6
    assert mp.mpf(result['spline']['continuum']) == 7
    assert mp.mpf(result['spline']['difference']) == 4
    assert mp.mpf(result['spline']['primary_defect']) == 7
    assert mp.mpf(result['spline']['reconstruction']) == 0
    assert mp.almosteq(mp.mpf(result['spline']['difference_mod_multipliers']),mp.mpf(4)/7)


def test_compact_lapse_extension_keeps_seam_test_and_counts_only_new_directions():
    with mp.workdps(45):
        baseline = mp.matrix([[1,0,0,0],[0,0,0,1]])
        compact = mp.matrix([[1,2,0,0],[0,4,0,0],[0,0,0,3]])
        tangent,audit = extend_lapse_span(baseline,compact,mp.mpf('1e-12'))
        assert audit['baseline_rank'] == 2
        assert audit['candidate_count'] == 3
        assert audit['added_rank'] == 1
        assert audit['compact_leak_before'] > mp.mpf('.5')
        assert audit['compact_leak_after'] < mp.mpf('1e-42')
        assert mp.norm(product(baseline,tangent)) < mp.mpf('1e-42')
        assert mp.almosteq(abs(tangent[2,0]),mp.mpf(1))


def test_weak_master_momentum_probes_annihilate_a_lapse_tensor():
    with mp.workdps(45):
        nodes, weights = mp.gauss_quadrature(24,'legendre')
        radius = [(r+1)/2 for r in nodes]
        probes = master_momentum_probes(radius)
        lapse = []
        for r in radius:
            s = r*r
            lapse.append(lapse_tensor(s,(1-s)**3,-3*(1-s)**2,6*(1-s)))
        covector = mp.matrix([[entry*weight*r*r*w/2
                              for w,r,entry in zip(weights,radius,lapse_component)]
                             for weight,lapse_component in zip((1,12,2,12),zip(*lapse))])
        load = mp.matrix([x for row in covector.tolist() for x in row])
        assert mp.norm(product(probes.T,load)) < mp.mpf('1e-40')


def test_large_seed_scale_cannot_raise_the_working_precision_rank_cutoff():
    with mp.workdps(45):
        scale = mp.mpf('1e16')
        value = mp.matrix([[scale,scale,0],[2*scale,2*scale,0],[0,0,mp.mpf('.01')]])
        span,discarded,retained = row_span(value,mp.mpf('1e-12'))
        assert span.rows == 2
        assert discarded < mp.mpf('1e-12') < retained
        assert mp.norm(value-product(product(value,span.T),span)) < mp.mpf('1e-26')


def test_null_seam_fit_resolves_only_the_reachable_charge_direction():
    with mp.workdps(45):
        response = mp.matrix([[0,0],[1,2],[-1,-2]])
        target = mp.matrix([[3],[5],[-5]])
        coefficient,rank = fit_null_seam(response,target,mp.mpf('1e-12'))
        assert rank == 1
        assert mp.norm(coefficient-mp.matrix([1,2])) < mp.mpf('1e-42')
        assert mp.norm(target-product(response,coefficient)-mp.matrix([3,0,0])) < mp.mpf('1e-42')


def test_affine_preservation_inherits_the_fixed_charge_level():
    charge = mp.matrix([[1,0]])
    offset, defect = affine_offsets(2*charge,charge,mp.matrix([6]))
    assert offset[0] == 3 and defect == 0
    drift = mp.matrix([[2,1],[0,0]])
    derivative = product(charge,drift)
    inherited = product(derivative,charge.T)
    new = derivative-product(inherited,charge)
    rhs, defect = affine_offsets(new,new,-product(inherited,offset))
    assert rhs[0] == -6 and defect == 0
    assert product(new,mp.matrix([3,-6]))[0] == rhs[0]
    _, incompatible = affine_offsets(mp.matrix([[0,0]]),mp.zeros(0,2),mp.matrix([2]))
    assert incompatible == 2


def test_common_charge_comparison_transports_covectors_and_affine_levels():
    with mp.workdps(45):
        eye = mp.eye(4)
        shear = mp.zeros(4)
        shear[2,0] = 2
        link = SimpleNamespace(identity=eye,shear=shear,fixed_phase=mp.matrix([3,0,1,0]))
        initial = eye[:1,:]
        physical = mp.matrix([[1,0,0,0],[0,0,1,0]])
        histories = [[initial]+[physical]*8,
                     [initial]+[product(physical,eye-shear)]*8]
        offsets = [[mp.matrix([3])]+[mp.matrix([3,5])]*8]*2
        data = common_charge_comparison(link,histories,offsets,mp.mpf('1e-12'))
        assert all(check['ranks']==[1,1] for check in data.values())
        assert all(mp.mpf(check['span_defect']) < mp.mpf('1e-42') for check in data.values())
        assert all(mp.mpf(check['offsets_difference']) < mp.mpf('1e-42') for check in data.values())
        truncated = common_charge_comparison(
            link, [history[:7] for history in histories], [offset[:7] for offset in offsets],
            mp.mpf('1e-12'))
        assert truncated == {stage: data[stage] for stage in (2, 6)}


def test_oriented_charge_rates_and_unavoidable_charge_change():
    with mp.workdps(45):
        flux = mp.matrix([2,2,1,3,1,3,4,-4])
        oriented = product(seam_charge_map(),flux)
        assert oriented[0]+oriented[3] == 0
        assert oriented[1]+oriented[4] == 0
        assert oriented[2]+oriented[5] == 0
        assert mp.norm(product(common_charge_sums(),oriented)) < mp.mpf('1e-42')
        freedom = mp.matrix([[1],[-1],[0]])
        rate = mp.matrix([2,-2,3])
        defect = charge_rate_obstruction(freedom,rate,mp.mpf('1e-12'))
        assert mp.norm(defect-mp.matrix([0,0,3])) < mp.mpf('1e-42')


def test_boost_audit_distinguishes_packet_and_free_ward_defects():
    with mp.workdps(45):
        area = mp.matrix([0,0,0,0,0,0,2,-2])
        directions = mp.zeros(8,2)
        directions[6,0],directions[6,1] = 3,4
        directions[7,0],directions[7,1] = -3,-4
        charges = product(seam_charge_map(),area)
        free = product(seam_charge_map(),directions)
        report = boost_seam_audit(charges,area,free,directions)
        assert mp.mpf(report['projected_difference']) == -2
        assert mp.mpf(report['free_response']) == 5
        assert mp.mpf(report['free_cancellation_norm']) == mp.mpf('0.4')
        assert mp.mpf(report['free_ward_defect']) == 0
        # Equal gains can hide opposite charge and area responses.
        flipped = boost_seam_audit(charges,area,free,-directions)
        assert mp.mpf(flipped['free_ward_defect']) == 10
        assert mp.mpf(flipped['packet_ward_defect']) == 0
        empty = boost_seam_audit(charges,area,mp.zeros(6,0),mp.zeros(8,0))
        assert mp.mpf(empty['free_cancellation_norm']) == mp.inf


def test_preservation_boost_tracks_a_direction_removed_by_a_later_row():
    with mp.workdps(45):
        seam = mp.zeros(8,2)
        seam[6,1],seam[7,1] = -3,3
        charges = product(seam_charge_map(),seam)
        drift_rate = mp.matrix([[1,2],[2,4]])
        first = mp.matrix([[2,0]])
        later = mp.matrix([[2,0],[0,1]])
        reports = []
        for mapping in (first,later):
            resolved = row_span(mapping.T,mp.mpf('1e-12'))[0]
            reports.append(preservation_boost_audit(
                mapping,resolved,product(mapping,drift_rate),drift_rate,mp.eye(2),charges,seam))
        assert [report['unresolved_dimension'] for report in reports] == [1,0]
        for report in reports:
            assert mp.mpf(report['unresolved_tangency']) < mp.mpf('1e-40')
        assert mp.mpf(reports[0]['packets'][1]['projected_difference']) == 12
        assert mp.mpf(reports[0]['packets'][1]['free_response']) == 3
        assert abs(mp.mpf(reports[1]['packets'][1]['projected_difference'])) < mp.mpf('1e-40')
        assert mp.mpf(reports[1]['packets'][1]['free_response']) == 0


def test_conserved_charge_selection_intersects_the_two_lapse_spaces():
    with mp.workdps(45):
        eye = mp.eye(3)
        levels = common_conserved_levels(eye[:2,:],eye[1:,:],mp.mpf('1e-12'))
        assert levels.rows == 1
        assert mp.norm(product(levels.T,levels)-product(eye[1:2,:].T,eye[1:2,:])) < mp.mpf('1e-42')


def test_trace_uses_the_affine_state_of_the_charge_sector():
    with mp.workdps(45):
        eye = mp.eye(3)
        rows = eye[:2,:]
        bulk = mp.matrix([[-2,0,4],[0,0,0],[0,0,0]])
        seam = mp.matrix([[0,0,-3],[0,0,0],[0,0,0]])
        derivative = product(rows,bulk+seam)
        remainder = mp.matrix([[0,0,1],[0,0,0]])
        trace, native = trace_preservation_row(
            rows,[rows],eye[1:2,:2],remainder,eye[2:,:],derivative,
            mp.matrix([4,9,1]),eye[:,1:2],(('bulk',bulk),('seam',seam)),eye,eye,
            offsets=mp.matrix([3,8]))

        assert native['raw'] == -eye[2:,:]
        assert mp.mpf(trace['raw_norm']) == mp.mpf(trace['raw_signed']) == 5
        assert mp.mpf(trace['terms']['bulk']['signed']) == 2
        assert mp.mpf(trace['terms']['seam']['signed']) == 3
        assert mp.mpf(trace['signed_reconstruction_defect']) == 0
        comparison = compare_master_rates(native['parent'],native['raw'],rows,rows,
                                          mp.matrix([4,9,1]),{'spline':mp.matrix([-6,0,0])},
                                          bulk+seam,eye[:,1:2],offsets=mp.matrix([3,8]))
        assert mp.mpf(comparison['raw']) == 5
        assert mp.mpf(comparison['inherited_subtraction']) == -2
        assert mp.mpf(comparison['spline']['continuum']) == 6
        assert mp.mpf(comparison['spline']['reconstruction']) == 0


def test_charge_reference_is_independent_of_link_quadrature(monkeypatch):
    import einstein_compact_link_precision as link

    calls = []
    targets = []

    def reference(edges, coefficients, order, digits, args):
        calls.append((order, digits, mp.mp.dps))
        return mp.matrix([[mp.sqrt(2), 0]])

    def record(*args):
        targets.append(args[-1])
        return {}

    monkeypatch.setattr(link, "reference_charge_data", reference)
    monkeypatch.setattr(link, "assemble_case", lambda *args: ())
    monkeypatch.setattr(link, "run_case", record)
    args = SimpleNamespace(charge_reference=[20, 52], smooth_initial=True,
                           smooth_profile="smooth", shared_smooth_lifts=False,
                           analytic_momentum_lifts=False, exact_smooth_lift=True,
                           radial_knot_shift=0, keep_coincident_knots=False, output=None)
    cache, reports = {}, []
    for order, digits in ((20, 52), (24, 52), (28, 62)):
        link.run_cutoff_cases([], [], (8, 16, order, digits), args,
                              ["1e-12"], {}, {}, cache, reports)
    assert calls == [(20, 52, 52)]
    assert all(target is targets[0] for target in targets)
    assert len(reports) == 3
    assert all(r["charge_reference"] == reports[0]["charge_reference"] for r in reports)
    assert len(reports[0]["charge_reference"]["levels"][0][0]) >= 52
