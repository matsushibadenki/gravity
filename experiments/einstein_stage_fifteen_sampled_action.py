"""Reconstruct ADM action integrands from independently stored native tensor samples."""

from bisect import bisect_right

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_multiplier_modes import horizontal, mul
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, face_breakpoints, gauss_nodes
from einstein_stage_fifteen_action import integrate_face


def barycentric_weights(nodes, barycentric, x, tolerance):
    """Return the value and the derivative stencils on the reference panel."""
    gaps = [x-node for node in nodes]
    exact = next((j for j,gap in enumerate(gaps) if abs(gap)<tolerance),None)
    if exact is not None:
        values = [int(j==exact) for j in range(len(nodes))]
        derivatives = [barycentric[j]/(barycentric[exact]*gap) if j!=exact else 0
                       for j,gap in enumerate(gaps)]
        derivatives[exact] = -mp.fsum(derivatives)
    else:
        ratios = [coefficient/gap for coefficient,gap in zip(barycentric,gaps)]
        total = mp.fsum(ratios)
        values = [ratio/total for ratio in ratios]
        mean = mp.fsum(value/gap for value,gap in zip(values,gaps))
        derivatives = [value*(mean-1/gap) for value,gap in zip(values,gaps)]
    return values,derivatives


def evaluate_from_native_samples(inner, shift_at, cuts, *, inputs, comparison_panels,
                                 boundary_panels, orders, samplers, source_order):
    """Apply the same ADM integrand using pointwise reconstructed tensor jets."""
    face = 0 if inner else 1
    sampler = samplers[face]
    start = 0 if inner else samplers[0].cols+1
    stop = start+sampler.cols
    common = sorted({r for n in comparison_panels for r in face_breakpoints(n,boundary_panels,inner)})
    if not set(cuts).issubset(common):
        raise ValueError('A native break is absent from the common quadrature')
    nodes,weights = gauss_nodes(source_order,mp.mp.prec)
    barycentric = [1/mp.fprod(x-y for j,y in enumerate(nodes) if i!=j) for i,x in enumerate(nodes)]
    source = adm.radial_rule(cuts,nodes,weights)
    if sampler.rows != len(ANGULAR_WEIGHTS)*len(source):
        raise ValueError('The stored tensor samples and the native quadrature differ')
    shifts = horizontal(*(case['shifts'] for case in inputs.values()))
    # Form only the shift directions used in the bilinear action.
    shift_columns = list(zip(*shifts.tolist()))
    factors = [mp.sqrt(mp.mpf('.8')*weight) for weight in ANGULAR_WEIGHTS]
    weighted_shift = mp.zeros(sampler.rows,shifts.cols)
    weights = []
    for j,(r,w) in enumerate(source):
        root = r*mp.sqrt(w)
        weights.append(root)
        for k,row in enumerate(shift_at(r*r)):
            active = [(i,x) for i,x in enumerate(row) if x]
            weighted_shift[k*len(source)+j,:] = mp.matrix([[
                root*factors[k]*mp.fdot((x,column[i]) for i,x in active) for column in shift_columns]])
    projected_shift = mul(sampler.T,weighted_shift)
    packed = []
    first = 0
    for case in inputs.values():
        metric,velocity,response = case['fields']
        end = first+metric.cols
        packed.append(horizontal(metric[start:stop,:],velocity[start:stop,:],
                                 projected_shift[:,first:end],response[start:stop,:]))
        first = end
    weighted = mul(sampler,horizontal(*packed))
    width = weighted.cols
    samples = [[weighted[k*len(source)+j,i]/(root*factors[k])
                for k in range(len(factors)) for i in range(width)] for j,root in enumerate(weights)]
    panels = [mp.matrix(samples[i:i+source_order]) for i in range(0,len(samples),source_order)]
    transforms = [adm.multiply_right(panel) for panel in panels]
    bounds = list(map(adm.scalar,cuts))

    def sample(r, *, seam=False):
        p = min(len(panels)-1,bisect_right(bounds,r)-1)
        lo,hi = bounds[p:p+2]
        x = (2*r-lo-hi)/(hi-lo)
        values,derivatives = barycentric_weights(nodes,barycentric,x,64*mp.eps/(hi-lo))
        # The spatial ADM form uses r∂r of the angular trace and shear.
        value = transforms[p](mp.matrix([values,[4*r*d/(hi-lo) for d in derivatives]]))
        components = [value[0,k*width:(k+1)*width].tolist()[0] for k in range(4)]
        components += [value[1,k*width:(k+1)*width].tolist()[0] for k in (2,3)]
        return mp.matrix(components)

    return integrate_face(inner,common,orders,inputs,stop,sample),None
