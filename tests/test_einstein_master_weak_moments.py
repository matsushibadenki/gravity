import mpmath as mp
import sympy as sp

import einstein_compact_link_precision as adm
from einstein_compact_master_momentum import R, amplitudes, master_metric
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, gauss_nodes
from einstein_master_weak_moments import INTERVAL, weak_evolution, weak_readout


def test_weak_master_rates_reproduce_the_independent_compact_solution():
    lo,hi = map(sp.Rational,('1/4','3/4'))
    displacement = R**6*(R-lo)**5*(hi-R)**5
    velocity = displacement*(R-lo)
    acceleration = displacement.diff(R,2)-6*displacement/R**2
    fields = (master_metric(displacement),amplitudes(3*velocity/8,sp.S.Zero),
              master_metric(velocity),amplitudes(3*acceleration/8,sp.S.Zero))
    sample = sp.lambdify(R,fields,'mpmath',cse=True)
    with mp.workdps(44):
        order = 28
        rule = adm.radial_rule(INTERVAL,*gauss_nodes(order,mp.mp.prec))
        tensors = mp.matrix(4*len(rule),4)
        for i,(r,w) in enumerate(rule):
            values = sample(r)
            for k,angular in enumerate(ANGULAR_WEIGHTS):
                weight = r*mp.sqrt(mp.mpf('.8')*angular*w)
                for j in range(4):
                    tensors[k*len(rule)+i,j] = weight*values[j][k]
        axes = mp.eye(4)
        state = adm.stack(axes[:,0],axes[:,1])
        rates = adm.stack(axes[:,2],axes[:,3])
        for quadrature in (24,32):
            probes = weak_readout(tensors,INTERVAL,order,quadrature,count=4)
            result = weak_evolution(probes,state,rates,mp.zeros(8,0),4,4,mp.mpf('1e-12'))
            assert result['free_rate_rank'] == 0
            for name in ('psi','momentum'):
                assert mp.mpf(result[name]['relative_error'][0]) < mp.mpf('1e-22')

            free = adm.stack(axes[:,2],mp.zeros(4,1))
            shifted = weak_evolution(probes,state,rates+free,free,4,4,mp.mpf('1e-12'))
            assert shifted['free_rate_rank'] == 1
            assert mp.mpf(shifted['psi']['relative_error'][0]) > mp.mpf('.99')
            assert mp.mpf(shifted['remaining_defect'][0]) < mp.mpf('1e-22')
