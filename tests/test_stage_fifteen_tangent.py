from fractions import Fraction

import mpmath as mp
import numpy as np

from einstein_junction_radial_norm import transfer_tensor_samples
from einstein_stage_fifteen_tangent import paired_responses, sampled_face_overlap


def test_paired_tangent_projection_resolves_inherited_new_and_lost_directions():
    coarse_lock = mp.matrix([[0,0,1]])
    fine_lock = mp.matrix([[0,0,1,0]])
    cross = np.array([[.8,0,0], [0,0,0], [0,.6,1], [0,0,0]])
    coarse_drive = mp.matrix([3,4,0])
    fine_drive = mp.matrix([2,5,0,1])

    preimage,inherited,aligned,report = paired_responses(
        cross,coarse_lock,fine_lock,coarse_drive,fine_drive)

    assert report['coarse_dimension'] == 2
    assert report['fine_dimension'] == 3
    assert set(report['ranks'].values()) == {1}
    assert mp.norm(preimage-mp.matrix([2.5,0,0])) < mp.mpf('1e-14')
    assert inherited == mp.matrix([3,0,0])
    assert aligned == mp.matrix([3,0,0,0])
    np.testing.assert_allclose(cross @ np.array(list(preimage),dtype=float),[2,0,0,0])


def test_batched_cross_gram_matches_independent_radial_transport():
    coarse_cuts = tuple(map(Fraction,('0','1/2','1')))
    fine_cuts = tuple(map(Fraction,('0','1/4','1/2','1')))
    order = 3
    coarse_points,fine_points = 6,9
    coarse = mp.matrix([[i+2,2-i] for i in range(4*coarse_points)])
    fine = mp.matrix([[i-5,2+i] for i in range(4*fine_points)])
    transferred = transfer_tensor_samples(coarse,coarse_cuts,fine_cuts,order,order)
    expected = mp.zeros(fine.cols,coarse.cols)
    for component in range(4):
        block = fine[component*fine_points:(component+1)*fine_points,:]
        expected += block.T*transferred[:,component*coarse.cols:(component+1)*coarse.cols]

    actual = sampled_face_overlap(coarse,fine,coarse_cuts,fine_cuts,order)

    np.testing.assert_allclose(actual,np.array(expected.tolist(),dtype=float),rtol=1e-14)
