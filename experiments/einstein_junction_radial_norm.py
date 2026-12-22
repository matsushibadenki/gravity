"""Compare ADM tensor corrections on one physical radial quadrature."""

from fractions import Fraction
from functools import lru_cache

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_multiplier_modes import FIXED_LINK_EDGES, as_report, edges_of_phase, horizontal, mul, norms


COMPARISON_PANELS = (16,32,64)
COMPARISON_ORDER = 24
ANGULAR_WEIGHTS = adm.TENSOR_ANGULAR_WEIGHTS


def face_breakpoints(panels,boundary_panels,inner):
    edges = FIXED_LINK_EDGES if inner else tuple(2-r for r in reversed(FIXED_LINK_EDGES))
    packets = set(edges) | (adm.compact_panel_edges(panels,Fraction(0)) if inner else set())
    junction = 1-(1 if inner else -1)*adm.HALF_WIDTH/(2*boundary_panels)
    return adm.face_radial_breakpoints(adm.collar_metric_edges(edges,boundary_panels),packets,
                                       junction_node=junction,shared_subdivisions=4,
                                       boundary_panels=boundary_panels,smooth_initial=inner)


@lru_cache(maxsize=12)
def gauss_nodes(order,precision):
    with mp.workprec(precision):
        nodes,weights = mp.gauss_quadrature(order,'legendre')
    return tuple(nodes),tuple(weights)


def weighted_panel_maps(source_cuts,target_cuts,source_order,target_order):
    """Yield value stencils in the radial quadrature measure for each panel."""
    if not set(source_cuts).issubset(target_cuts):
        raise ValueError('The common quadrature must contain all source panel edges')
    nodes,weights = gauss_nodes(source_order,mp.mp.prec)
    target_nodes,target_weights = gauss_nodes(target_order,mp.mp.prec)
    source = adm.radial_rule(source_cuts,nodes,weights)
    target = adm.radial_rule(target_cuts,target_nodes,target_weights)
    barycentric = [1/mp.fprod(x-y for j,y in enumerate(nodes) if i != j) for i,x in enumerate(nodes)]
    edge_index = {edge:i for i,edge in enumerate(target_cuts)}
    for panel,(left,right) in enumerate(zip(source_cuts,source_cuts[1:])):
        original = slice(panel*source_order,(panel+1)*source_order)
        start,stop = (target_order*edge_index[edge] for edge in (left,right))
        common = slice(start,stop)
        if source_order == target_order and stop-start == source_order:
            yield original,common,mp.eye(source_order)
            continue
        lo,hi = adm.scalar(left),adm.scalar(right)
        native_scales = [r*mp.sqrt(w) for r,w in source[original]]
        interpolation = []
        for radius,weight in target[common]:
            x = (2*radius-lo-hi)/(hi-lo)
            near = next((i for i,y in enumerate(nodes) if abs(x-y) < 32*mp.eps/(hi-lo)),None)
            if near is None:
                terms = [coefficient/(x-y) for coefficient,y in zip(barycentric,nodes)]
                total = mp.fsum(terms)
                row = [term/total for term in terms]
            else:
                row = [int(i == near) for i in range(source_order)]
            radial_scale = radius*mp.sqrt(weight)
            interpolation.append([value*radial_scale/scale for value,scale in zip(row,native_scales)])
        yield original,common,mp.matrix(interpolation)


def transfer_tensor_samples(weighted,source_cuts,target_cuts,source_order,target_order):
    """Apply the same radial stencil to all angular components and packet columns."""
    source_points = source_order*(len(source_cuts)-1)
    target_points = target_order*(len(target_cuts)-1)
    components = len(ANGULAR_WEIGHTS)
    if weighted.rows != components*source_points:
        raise ValueError('The radial rule does not match the stored tensor samples')
    result = mp.matrix(target_points,components*weighted.cols)
    for original,common,stencil in weighted_panel_maps(source_cuts,target_cuts,source_order,target_order):
        samples = horizontal(*(weighted[k*source_points+original.start:k*source_points+original.stop,:]
                               for k in range(components)))
        result[common,:] = mul(stencil,samples)
    return result


def affine_radial_samples(frame,delta,reference,comparison_order=COMPARISON_ORDER):
    """Pull the affine update to tensor amplitudes with the background spatial measure."""
    link = frame.link
    native = mul(frame.push,delta)
    q,p,tail = edges_of_phase(link)
    samplers,tangent,*_ = link.comparison_geometry
    slots = mul(tangent,horizontal(native[:q,:],native[p:p+q,:]))
    rows,regions,native_norms = [],[],[]
    boundary_panels = reference['boundary_panels']
    comparison_panels = reference.get('comparison_panels',COMPARISON_PANELS)
    if 'comparison_panels' in reference and reference['panels'] not in comparison_panels:
        raise ValueError('The common radial rule must include the native panel count')
    seam_width = adm.HALF_WIDTH/boundary_panels
    start = 0
    for inner,sampler in zip((True,False),samplers):
        stop = start+sampler.cols
        weighted = mul(sampler,slots[start:stop,:])
        source = face_breakpoints(reference['panels'],boundary_panels,inner)
        target = sorted(set(source).union(*(face_breakpoints(n,boundary_panels,inner) for n in comparison_panels)))
        rows.append(transfer_tensor_samples(weighted,source,target,reference['order'],comparison_order))
        regions.extend(['seam_cell' if abs((a+b)/2-1) < seam_width else
                        'collar_remainder' if abs((a+b)/2-1) < adm.HALF_WIDTH else 'bulk'
                        for a,b in zip(target,target[1:]) for _ in range(comparison_order)])
        native_norms.append([mp.fsum(value**2 for value in weighted[:,i]) for i in range(weighted.cols)])
        start = stop+1
    if start != slots.rows:
        raise ValueError('The radial tensor chart and corner slots do not match')
    native_norm = [mp.sqrt(a+b) for a,b in zip(*native_norms)]
    corners = (samplers[0].cols, slots.rows-1)
    other = dict(native_integral=list(map(as_report,native_norm)),
                 explicit_corner=[norms(slots[i:i+1,:]) for i in corners],
                 boundary_coordinates=norms(adm.stack(native[q:p,:],native[p+q:tail,:])),
                 auxiliary_coordinates=norms(native[tail:,:]),
                 master_displacement=norms(mul(link.master_field[:,:q],native[:q,:])))
    return adm.stack(*rows),regions,other


def momentum_update_profiles(frame,affine,pairing,reference,order=COMPARISON_ORDER):
    """Sample both parts of the canonical momentum correction on one radial rule."""
    samples,regions,_ = affine_radial_samples(frame,horizontal(affine,pairing),reference,order)
    columns = affine.cols
    stride = 4*columns
    components = len(ANGULAR_WEIGHTS)
    affine_samples = horizontal(*(samples[:,i*stride+2*columns:i*stride+3*columns] for i in range(components)))
    pairing_samples = horizontal(*(samples[:,i*stride+3*columns:(i+1)*stride] for i in range(components)))
    return regions,dict(affine=affine_samples,pairing=pairing_samples,total=affine_samples+pairing_samples)


def regional_norms(samples,regions):
    """Integrate tensor components in each phase slot on the common sample grid."""
    width = samples.cols//len(ANGULAR_WEIGHTS)
    squares = {key:[mp.mpf(0)]*width for key in ('bulk','collar_remainder','seam_cell')}
    for i,region in enumerate(regions):
        sums = squares[region]
        for j in range(width):
            sums[j] += mp.fsum(samples[i,j+k*width]**2 for k in range(len(ANGULAR_WEIGHTS)))
    bulk,collar_remainder,seam = (squares[key] for key in ('bulk','collar_remainder','seam_cell'))
    collar = [a+b for a,b in zip(collar_remainder,seam)]
    total = [a+b for a,b in zip(bulk,collar)]
    return {key:[as_report(mp.sqrt(value)) for value in values] for key,values in (
        ('total',total),('bulk',bulk),('collar',collar),('seam_cell',seam))}


def radial_profile_difference(left,right,regions):
    """Subtract all tensor components before integrating with the common weights."""
    if (left.rows,right.rows) != (len(regions),len(regions)) or left.cols != right.cols:
        raise ValueError('Both profiles must be sampled on the same physical radial rule')
    if left.cols == 0 or left.cols%len(ANGULAR_WEIGHTS):
        raise ValueError('The profiles must include every angular tensor component')
    difference = regional_norms(left-right,regions)
    scales = [max(mp.mpf(a),mp.mpf(b)) for a,b in zip(regional_norms(left,regions)['total'],
                                                    regional_norms(right,regions)['total'])]
    return dict(absolute=difference,relative_to_full_norm={name:[as_report(mp.mpf(value)/scale) if scale else '0.0'
                                                                 for value,scale in zip(values,scales)]
                                                           for name,values in difference.items()})


def affine_radial_report(a,b,mapping,delta,reference):
    report = {}
    for label,frame,change in (('baseline',a,delta),('refined',b,mul(mapping,delta))):
        samples,regions,other = affine_radial_samples(frame,change,reference)
        report[label] = dict(**regional_norms(samples,regions),**other)
    return dict(common_order=COMPARISON_ORDER,common_panels=reference.get('comparison_panels',COMPARISON_PANELS),
                slots=('metric','momentum'),**report)
