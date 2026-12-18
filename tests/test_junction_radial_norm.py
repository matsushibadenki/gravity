from fractions import Fraction

import mpmath as mp

from einstein_compact_link_precision import radial_rule
from einstein_junction_radial_norm import (
    ANGULAR_WEIGHTS, gauss_nodes, regional_norms, transfer_tensor_samples,
)


def test_shared_radial_quadrature_preserves_tensor_weights_and_collar_split():
    with mp.workdps(45):
        source_cuts = tuple(map(Fraction,('0','7/8','1')))
        target_cuts = tuple(map(Fraction,('0','1/2','7/8','1')))
        source = radial_rule(source_cuts,*gauss_nodes(5,mp.mp.prec))
        source_weighted = mp.matrix([
            [coefficient*radius**3*mp.sqrt(mp.mpf(4)/5*angular*weight)]
            for coefficient,angular in enumerate(ANGULAR_WEIGHTS,start=1)
            for radius,weight in source
        ])
        samples = transfer_tensor_samples(source_weighted,source_cuts,target_cuts,5,6)
        norms = regional_norms(samples,['bulk']*12+['seam_cell']*6)
        angular = mp.mpf(4)/5*sum(coefficient**2*weight for coefficient,weight
                                  in enumerate(ANGULAR_WEIGHTS,start=1))
        bulk = (mp.mpf(7)/8)**7
        for name,weight in (('total',1),('bulk',bulk),('collar',1-bulk),('seam_cell',1-bulk)):
            assert abs(mp.mpf(norms[name][0])-mp.sqrt(angular*weight/7)) < mp.mpf('1e-14')
