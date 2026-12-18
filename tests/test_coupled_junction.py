from fractions import Fraction
from types import SimpleNamespace

import mpmath as mp

from einstein_compact_link_precision import (
    junction_cell_edges, junction_smearings, lapse_tensor, product, scalar,
)
from einstein_coupled_junction import common_inherited, embed_junction, track_anchor, weak_anchor
from einstein_junction_multiplier_modes import horizontal


def test_junction_smearings_keep_endpoint_and_junction_jets_fixed():
    with mp.workdps(42):
        for subdivisions in (2,4):
            tests = junction_smearings(8,subdivisions)
            assert tests.lapse_count == 2*(2*subdivisions-3)
            assert tests.shift_count == 4*(3*subdivisions-2)
            for inner in (True,False):
                edges = junction_cell_edges(8,subdivisions,inner)
                assert edges[-1]-edges[0] == Fraction(1,64)
                for r in (edges[0],edges[-1]):
                    s = scalar(r*r)
                    lapse,shift = tests(s,left=(r==edges[-1]))
                    assert all(not value for jet in (*lapse,*shift) for value in jet)
                s = scalar(((edges[0]+edges[1])/2)**2)
                lapse,shift = tests(s)
                assert any(value for value in lapse[0])
                assert any(value for value in shift[0])
                assert any(value for value in shift[2])
                # The lapse Hessian uses r² derivatives of the same proper smearing.
                tensor = lapse_tensor(s,*lapse)
                assert tensor.shape == (4,tests.lapse_count)


def test_junction_lapse_and_shift_controls_keep_the_original_test_columns():
    with mp.workdps(42):
        coupled = junction_smearings(8,4)
        lapse_only = junction_smearings(8,4,families=('lapse',))
        shift_only = junction_smearings(8,4,families=('shift',))
        assert (lapse_only.lapse_count,lapse_only.shift_count) == (coupled.lapse_count,0)
        assert (shift_only.lapse_count,shift_only.shift_count) == (0,coupled.shift_count)
        for inner in (True,False):
            left,right,*_ = junction_cell_edges(8,4,inner)
            s = scalar(((left+right)/2)**2)
            full_lapse,full_shift = coupled(s)
            isolated_lapse,empty_shift = lapse_only(s)
            empty_lapse,isolated_shift = shift_only(s)
            assert all(not jet.size for jet in (*empty_lapse,*empty_shift))
            assert all(list(full)==list(isolated) for full,isolated in zip(full_lapse,isolated_lapse))
            assert all(list(full)==list(isolated) for full,isolated in zip(full_shift,isolated_shift))


def test_common_lapse_tangent_embeds_canonical_slots_and_old_shifts():
    with mp.workdps(42):
        faces = (mp.eye(1),mp.eye(1))
        old_tangent = mp.eye(4)
        new_tangent = old_tangent[:,1:]
        old = SimpleNamespace(
            master_momentum_rows=mp.zeros(2,4),charge_start=14,identity=mp.eye(22),
            comparison_geometry=(faces,old_tangent,mp.zeros(1,4),mp.zeros(1,4),mp.eye(4)),
        )
        new = SimpleNamespace(
            master_momentum_rows=mp.zeros(2,3),charge_start=12,identity=mp.eye(24),
            comparison_geometry=(faces,new_tangent,mp.matrix([[0,0,0,0],[1,0,0,0]]),
                                 mp.zeros(1,4),mp.eye(3)),
        )
        embed,normals,report = embed_junction(old,new,mp.mpf('1e-12'))
        assert report['excluded_lapse_rank'] == 1
        assert report['added_shift_count'] == 2
        assert (embed.rows,embed.cols) == (24,22)
        assert mp.norm(product(embed.T,embed)+product(normals.T,normals)-mp.eye(22)) < mp.mpf('1e-36')
        assert embed[18,20] == 1
        assert embed[21,21] == 1
        same_map,same_normals,same_report = embed_junction(old,old,mp.mpf('1e-12'))
        assert mp.norm(same_map-mp.eye(22)) < mp.mpf('1e-36')
        assert (same_normals.rows,same_normals.cols) == (0,22)
        assert same_report['excluded_lapse_rank'] == 0


def test_track_uses_one_anchor_without_renormalizing_lost_lapse_component():
    with mp.workdps(42):
        identity = mp.eye(4)
        radial = mp.matrix([[mp.mpf('0.06'),0],[0,1],[mp.sqrt(1-mp.mpf('0.06')**2),0],[0,0]])
        baseline = identity[:,:2]
        anchor,overlap = weak_anchor(baseline,radial,identity)
        assert list(map(mp.mpf,overlap)) == [mp.mpf('0.06'),1]
        mapping = mp.diag([mp.mpf('0.4'),1,1,1])
        mode,audit = track_anchor(baseline,anchor,mapping,baseline,mp.eye(2))
        assert mp.norm(mode) == mp.mpf('0.4')
        assert mp.mpf(audit['weak_anchored_overlap']) == mp.mpf('0.4')
        assert mp.mpf(audit['weak_conditional_overlap']) == 1


def test_common_inherited_comparison_fixes_all_master_amplitudes_and_endpoints():
    with mp.workdps(42):
        identity = mp.eye(16)
        link = SimpleNamespace(identity=identity,master_momentum_rows=mp.eye(2),charge_start=10,
                               master_field=identity[:2,:])
        endpoint_rows = horizontal(identity[:,2:8],identity[:,10:]).T
        phase = horizontal(*(identity[:,i] for i in (0,8,1,9)))
        frame = SimpleNamespace(
            link=link,phase=phase,push=identity,pull=identity,
            endpoint_rows=endpoint_rows,endpoint_values=mp.zeros(12,4),
        )
        old = SimpleNamespace(inherited=endpoint_rows[:1,:],offsets=mp.zeros(1,4),
                              new=identity[:1,:],new_offsets=mp.zeros(1,4))
        new = SimpleNamespace(inherited=endpoint_rows[:1,:],offsets=mp.zeros(1,4),
                              new=identity[1:2,:],new_offsets=mp.zeros(1,4))
        audit = common_inherited(frame,frame,old,new,identity,mp.zeros(0,16),mp.mpf('1e-12'))
        assert audit['accessible_master_rank'] == 4
        assert mp.mpf(audit['affine_defect']) < mp.mpf('1e-36')
        assert mp.norm(mp.matrix(audit['coarse'])-mp.matrix([1,0,0,0])) < mp.mpf('1e-36')
        assert mp.norm(mp.matrix(audit['refined'])-mp.matrix([0,0,1,0])) < mp.mpf('1e-36')
        assert audit['all_weak_momentum']['additional_rank'] == 0
        assert mp.mpf(audit['all_weak_momentum']['affine_defect']) < mp.mpf('1e-36')


def test_resolving_a_joint_weak_row_keeps_master_and_endpoint_data_fixed():
    with mp.workdps(52):
        identity = mp.eye(18)
        momentum = mp.eye(3)[:2,:]
        link = SimpleNamespace(identity=identity,master_momentum_rows=momentum,charge_start=12,
                               master_field=identity[:2,:])
        endpoint_rows = horizontal(identity[:,3:9],identity[:,12:]).T
        phase = horizontal(*(identity[:,i] for i in (0,9,1,10)))
        frame = SimpleNamespace(
            link=link,phase=phase,push=identity,pull=identity,
            endpoint_rows=endpoint_rows,endpoint_values=mp.zeros(12,4),
        )
        tiny = mp.mpf('4e-16')
        old = SimpleNamespace(inherited=identity[9:10,:],offsets=mp.matrix([[0,1,0,0]]),
                              new=identity[11:12,:],new_offsets=mp.zeros(1,4))
        new = SimpleNamespace(inherited=old.inherited+tiny*old.new,
                              offsets=old.offsets+mp.matrix([[0,2*tiny,0,0]]),
                              new=old.new,new_offsets=old.new_offsets)
        result = common_inherited(frame,frame,old,new,identity,mp.zeros(0,18),mp.mpf('1e-10'))
        matched = result['all_weak_momentum']
        assert matched['joint_rank']['resolved'] == matched['joint_rank']['initial']+1
        assert mp.mpf(matched['joint_rank']['initial_equation_error'][1]) > tiny
        assert max(map(mp.mpf,matched['equation_error'])) < mp.mpf('1e-42')
        assert max(map(mp.mpf,matched['moment_equation_error'])) < mp.mpf('1e-45')
        assert abs(mp.mpf(matched['coarse'][1])-2) < mp.mpf('1e-20')
