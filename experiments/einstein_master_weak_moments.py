"""Interior weak master evolution on the same metric and canonical momentum."""

from fractions import Fraction

import mpmath as mp
import sympy as sp

import einstein_compact_link_precision as adm
from einstein_junction_multiplier_modes import as_report, mul, norms
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, gauss_nodes
from einstein_stage_fifteen_fixed_state import transpose_face_transfer


INTERVAL = (Fraction(1,4), Fraction(3,4))


def probe_jets(count):
    """Return compact polynomial test functions with three vanishing endpoint jets."""
    x = sp.Symbol('x')
    bump = x**4*(1-x)**4
    functions = [bump*sp.legendre(k,2*x-1) for k in range(count)]
    return sp.lambdify(x,[[(2**j)*sp.diff(poly,x,j) for poly in functions] for j in range(4)],
                       'mpmath',cse=True)


def weighted_forms(cuts, order, count):
    """Construct duals for Psi, P, and the weak spatial operator L Psi."""
    if not set(INTERVAL).issubset(cuts):
        raise ValueError('The master probe support must use physical panel boundaries')
    rule = adm.radial_rule(cuts,*gauss_nodes(order,mp.mp.prec))
    shapes = [mp.zeros(len(rule),4*count) for _ in range(3)]
    samples = mp.zeros(len(rule),count)
    lo,hi = map(adm.scalar,INTERVAL)
    evaluate = probe_jets(count)
    for i,(r,w) in enumerate(rule):
        if not lo < r < hi:
            continue
        phi,dphi,ddphi,dddphi = map(lambda values:mp.matrix([values]),evaluate((r-lo)/(hi-lo)))
        samples[i,:] = mp.sqrt(w)*phi
        test = ddphi-6*phi/r**2
        dtest = dddphi-6*dphi/r**2+12*phi/r**3
        for c,angular in enumerate(ANGULAR_WEIGHTS):
            scale = w/mp.sqrt(mp.mpf('.8')*angular*r*r*w)
            col = slice(c*count,(c+1)*count)
            for target,psi,dpsi in ((shapes[0],phi,dphi),(shapes[2],test,dtest)):
                factors = (r*psi/6,-r*psi,2*r*psi/3+r*r*dpsi/6,r*psi)
                target[i,col] = scale*factors[c]
            if c == 0:
                shapes[1][i,col] = scale*(r**3*ddphi+r*r*dphi-3*r*phi)
            if c == 2:
                shapes[1][i,col] = scale*(2*r*r*dphi+6*r*phi)
    return shapes,mul(samples.T,samples)


def weak_readout(samples, cuts, native_order, order, count=8):
    """Apply shared scalar probes to an ADM tensor sampler in its original chart."""
    shapes,gram = weighted_forms(cuts,order,count)
    whitening = adm.whitener(gram)
    operators = []
    for shape in shapes:
        weights = transpose_face_transfer(shape,cuts,cuts,native_order,order)
        operators.append(mul(whitening.T,mul(weights.T,samples)))
    return operators


def pairings(metric, momentum):
    matrix = mul(metric.T,momentum)
    return matrix-matrix.T


def signed_moments(value):
    # Keep working precision so direct gauge comparisons can resolve round-off.
    return [[mp.nstr(entry,mp.mp.dps) for entry in row] for row in value.tolist()]


def weak_evolution(operators, state, velocity, free, q, p, cutoff):
    """Compare determined rates and identify the part outside the free multiplier image."""
    metric,momentum,spatial = operators
    q_slots,p_slots = slice(0,q),slice(p,p+q)
    field = mul(metric,state[q_slots,:])
    conjugate = mul(momentum,state[p_slots,:])
    expected = ((mp.mpf(8)/3)*conjugate,(mp.mpf(3)/8)*mul(spatial,state[q_slots,:]))
    measured = (mul(metric,velocity[q_slots,:]),mul(momentum,velocity[p_slots,:]))
    errors = [a-b for a,b in zip(measured,expected)]
    free_rates = adm.stack(mul(metric,free[q_slots,:]),mul(momentum,free[p_slots,:]))
    span,discard,retain = adm.row_span(free_rates.T,cutoff)
    defect = adm.stack(*errors)
    mismatch = defect-mul(span.T,mul(span,defect))
    results = {}
    for slot,u,a,b,e in zip(('psi','momentum'),(field,conjugate),measured,expected,errors):
        results[slot] = dict(field_moments=signed_moments(u),measured_moments=signed_moments(a),
                             expected_moments=signed_moments(b),
                             expected=norms(b),measured=norms(a),absolute_error=norms(e),
                             relative_error=[as_report(mp.norm(e[:,i])/mp.norm(b[:,i]))
                                             if mp.norm(b[:,i]) else None for i in range(b.cols)])
    return dict(**results,free_rate_rank=span.rows,free_rate_bounds=list(map(as_report,(discard,retain))),
                remaining_defect=norms(mismatch),
                projected_master_pairing=signed_moments(mp.mpf('.8')*pairings(field,conjugate)))
