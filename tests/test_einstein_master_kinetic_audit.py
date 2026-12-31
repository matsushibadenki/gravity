import mpmath as mp
import sympy as sp

import einstein_compact_link_precision as adm
from einstein_compact_master_momentum import R, amplitudes
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, gauss_nodes
from einstein_master_kinetic_audit import continuum_rates
from einstein_master_weak_moments import INTERVAL, probe_jets


def test_dewitt_rate_and_master_pullback_differ_by_the_two_momentum_constraints():
    # Use an off-shell field and an independent compact, divergence-free field.
    lower,upper = map(sp.Rational,INTERVAL)
    bump = (R-lower)**5*(upper-R)**5
    off_shell = (R**3,R**2,1-R,R*bump)
    on_shell = amplitudes(R**4*bump,sp.S.Zero)
    columns = (off_shell,on_shell)
    radial = [a.diff(R)+(2*a-2*c-6*b)/R for a,b,c,_ in columns]
    tangential = [sp.sympify(b).diff(R)+(3*b+c-2*d)/R for _,b,c,d in columns]
    sample = sp.lambdify(R,(columns,radial,tangential),'mpmath',cse=True)
    order,count = 24,4
    with mp.workdps(44):
        rule = adm.radial_rule(INTERVAL,*gauss_nodes(order,mp.mp.prec))
        tensors = mp.zeros(4*len(rule),len(columns))
        probes = mp.zeros(len(rule),count)
        explicit = [mp.zeros(count,len(columns)) for _ in range(2)]
        evaluate = probe_jets(count)
        for i,(r,w) in enumerate(rule):
            fields,cr,ct = sample(r)
            phi,dphi,*_ = (mp.matrix([jet]) for jet in evaluate(2*(r-mp.mpf('0.25'))))
            probes[i,:] = mp.sqrt(w)*phi
            f,g = -r**3*dphi-r*r*phi,6*r*r*phi
            for k,angular in enumerate(ANGULAR_WEIGHTS):
                weight = r*mp.sqrt(mp.mpf('.8')*angular*w)
                for j,field in enumerate(fields):
                    tensors[k*len(rule)+i,j] = weight*field[k]
            for j,(smearing,constraint) in enumerate(zip((f,g),(cr,ct))):
                explicit[j] += (-8*w/3)*smearing.T*mp.matrix([constraint])
        whitening = adm.whitener(probes.T*probes).T
        values = continuum_rates(tensors,INTERVAL,order,order,count)
        for name,expected in zip(('radial_constraint','tangential_constraint'),explicit):
            assert mp.norm(values[name]-whitening*expected) < mp.mpf('1e-30')
        residual = values['dewitt']-values['momentum_pullback']
        assert mp.norm(residual[:,0]) > mp.mpf('0.1')
        assert mp.norm(residual[:,1]) < mp.mpf('1e-30')
        assert mp.norm(residual-values['radial_constraint']-values['tangential_constraint']) < mp.mpf('1e-30')

        extended = continuum_rates(tensors,INTERVAL,order,order,count+4,prefix=count)
        for name,reference in values.items():
            assert mp.norm(reference-extended[name][:count,:]) < mp.mpf('1e-30')
