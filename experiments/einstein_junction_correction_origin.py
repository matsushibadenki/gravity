"""Trace a preservation correction from the ADM rows to the locked tangent."""

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_multiplier_modes import as_report, edges_of_phase, horizontal, mul, norms, project_off


def matrix_report(value):
    return [list(map(as_report,row)) for row in value.tolist()]


def preservation_surface(stage, values):
    return values-mul(stage.inherited.T,mul(stage.inherited,values)-stage.offsets)


def named_primary_groups(groups):
    detail = {
        'face_charges':('inner_energy','inner_tangential_charge','inner_corner_area',
                        'outer_energy','outer_tangential_charge','outer_corner_area'),
        'flux_matching':('radial_flux_matching','tangential_flux_matching'),
    }
    start = 0
    for name,width in groups:
        stop = start+width
        if name in detail:
            if len(detail[name]) != width:
                raise ValueError(f'Unexpected width for the ADM primary group {name}')
            for index,label in enumerate(detail[name],start=start):
                yield label,slice(index,index+1)
        else:
            yield name,slice(start,stop)
        start = stop


def primary_derivative_weights(history,projections):
    """Pull the final row back to primary covectors for each drift derivative."""
    weights = [history[-1].lift]
    for stage,projection in reversed(tuple(zip(history[:-1],projections))):
        count = stage.inherited.rows
        outer = [mp.zeros(weights[0].rows,count) for _ in range(len(weights)+1)]
        for order,weight in enumerate(weights):
            increment = weight[:,count:]
            outer[order] += weight[:,:count]-mul(increment,projection)
            outer[order+1] += mul(increment,stage.lift)
        weights = outer
    return weights


def preservation_primary_contributions(frame, history, values, *, normalize_primary_rows=False):
    """Contract the final parent row by primary group using shared drift iterates."""
    final = history[-1]
    inherited = final.inherited
    on_surface = preservation_surface(final,values)
    apply_drift = adm.multiply_right(frame.drift.T)
    jets = [apply_drift(on_surface.T).T]
    for _ in history[:-1]:
        jets.append(apply_drift(jets[-1].T).T)
    del apply_drift
    write_drift = adm.multiply_right(frame.drift)
    # For a previous increment N_j, its row recurrence is
    # N_j = L_j C_j D - (L_j C_j D C_j^T) C_j.
    projections = [
        mul(write_drift(mul(stage.lift,stage.inherited)),stage.inherited.T)
        for stage in history[:-1]
    ]
    del write_drift
    design = mul(frame.equations,frame.rows.T)
    if normalize_primary_rows:
        scaling = mp.diag([1/(mp.norm(design[i,:]) or 1) for i in range(design.rows)])
        scaled = mul(scaling,design)
        primary_pullback = mul(adm.inverse(mul(scaled.T,scaled)),mul(scaled.T,scaling))
    else:
        primary_pullback = mul(adm.inverse(mul(design.T,design)),design.T)
    all_jets = horizontal(*jets)
    sampled_equations = mul(frame.equations,all_jets)
    width = values.cols
    weights = [mul(weight,primary_pullback) for weight in primary_derivative_weights(history,projections)]

    def contract(section,samples):
        return sum((mul(weight[:,section],samples[section,i*width:(i+1)*width])
                    for i,weight in enumerate(weights)),mp.zeros(final.new.rows,width))

    sections = dict(named_primary_groups(frame.groups))
    contributions = {name:contract(section,sampled_equations) for name,section in sections.items()}
    paired_names = ('inner_corner_area','outer_corner_area')
    joined_corners = None
    if all(name in sections for name in paired_names):
        term = adm.stack(*(sampled_equations[sections[name],:] for name in paired_names))
        pair_weights = [horizontal(*(weight[:,sections[name]] for name in paired_names)) for weight in weights]
        joined_corners = sum((mul(weight,term[:,i*width:(i+1)*width]) for i,weight in enumerate(pair_weights)),
                             mp.zeros(final.new.rows,width))
    exact_parent = mul(mul(final.lift,inherited),jets[0])
    restored = sum(contributions.values(),mp.zeros(exact_parent.rows,exact_parent.cols))
    actual_residual = mul(final.new,values)-final.new_offsets
    raw_weights = mul(mul(final.lift,inherited),frame.drift)
    native_weights = mul(raw_weights,frame.pull)
    native_state = mul(frame.push,on_surface)
    q,p,tail = edges_of_phase(frame.link)
    slots = (
        ('metric',slice(0,q)),('embedding',slice(q,p)),
        ('momentum',slice(p,p+q)),('boundary_charges',slice(p+q,tail)),
        ('explicit_shift_sector',slice(tail,native_state.rows)),
    )
    last_drift = {key:mul(native_weights[:,section],native_state[section,:]) for key,section in slots}
    report = dict(
        primary_groups={name:matrix_report(block) for name,block in contributions.items()},
        last_drift_inputs={name:matrix_report(block) for name,block in last_drift.items()},
        direct_residual=matrix_report(actual_residual),parent_residual=matrix_report(exact_parent),
        primary_reconstruction=norms(restored-exact_parent),
        affine_projection_error=norms(exact_parent-actual_residual),
        state_before_projection=norms(on_surface-values),
        primary_span_error=as_report(mp.norm(mul(primary_pullback,frame.equations)-frame.rows)),
        last_drift_reconstruction=norms(sum(last_drift.values(),mp.zeros(exact_parent.rows,width))-exact_parent),
    )
    if joined_corners is not None:
        split_sum = sum((contributions[name] for name in paired_names),mp.zeros(joined_corners.rows,width))
        report['combined_oriented_corner_area'] = matrix_report(joined_corners)
        report['corner_combination_error'] = norms(joined_corners-split_sum)
    raw_primary = getattr(frame.link,'raw_primary',None)
    if raw_primary is not None:
        raw_samples = mul(raw_primary,mul(frame.push,all_jets))
        raw_groups = {}
        for name,section in sections.items():
            if section.stop <= raw_primary.rows:
                raw = contract(section,raw_samples)
                raw_groups[name] = dict(original=matrix_report(raw),
                                        null_velocity_dressing=matrix_report(contributions[name]-raw))
        report['original_primary_and_dressing'] = raw_groups
    return contributions,report


def last_adm_action_contributions(frame, stage, state):
    """Insert each original action term at the final derivative of the inherited row."""
    parent = mul(mul(stage.lift,stage.inherited),frame.pull)
    native = mul(frame.push,preservation_surface(stage,state))
    return {name:mul(parent,mul(drift,native)) for name,drift in getattr(frame.link,'drift_parts',())}


def momentum_kinetic_balance(frame,stage,state,reference,*,return_terms=False):
    """Contract the native momentum block with the original regional kinetic forms."""
    from einstein_junction_radial_norm import ANGULAR_WEIGHTS, face_breakpoints, gauss_nodes

    link = frame.link
    q,p,tail = edges_of_phase(link)
    momentum = slice(p,p+q)
    parent = mul(mul(stage.lift,stage.inherited),frame.pull)
    native = mul(frame.push,preservation_surface(stage,state))
    null = link.null_velocity[:q,:]
    inputs = horizontal(parent[:,:q].T,native[momentum,:])
    inverse_inputs = project_off(null.T,mul(link.hamiltonian_drift[:q,momentum],inputs))
    samplers,tangent,*_ = link.comparison_geometry
    velocities = mul(tangent,inverse_inputs)
    drift = mul(link.hamiltonian_drift[:,momentum],native[momentum,:])
    kinetic_total = mul(parent[:,:q],inverse_inputs[:,parent.rows:])
    explicit_shift_momentum = tail+(link.identity.rows-tail)//2
    expected = mul(parent,mul(link.hamiltonian_drift,native))

    order = reference['order']
    nodes,weights = gauss_nodes(order,mp.mp.prec)
    barycentric = [1/mp.fprod(x-y for j,y in enumerate(nodes) if i != j) for i,x in enumerate(nodes)]
    angular_factor = mp.mpf(4)/5
    collar_total = mp.zeros(parent.rows,state.cols)
    exterior_total,corners_total = collar_total.copy(),collar_total.copy()
    by_face = {}
    start = 0
    for name,sampler in zip(('inner','outer'),samplers):
        inner = name == 'inner'
        stop = start+sampler.cols
        samples = mul(sampler,velocities[start:stop,:])
        cuts = face_breakpoints(reference['panels'],reference['boundary_panels'],inner)
        rule = adm.radial_rule(cuts,nodes,weights)
        points = len(rule)
        collar,exterior = mp.zeros(parent.rows,state.cols),mp.zeros(parent.rows,state.cols)
        for panel,(left,right) in enumerate(zip(cuts,cuts[1:])):
            first = panel*order
            tensors = [samples[first+k*points:first+k*points+order,:] for k in range(len(ANGULAR_WEIGHTS))]
            # The tensor samples already contain the radial and angular square-root weights.
            trace = tensors[0]+mp.sqrt(2)*tensors[2]
            contraction = sum((mul(tensor[:,:parent.rows].T,tensor[:,parent.rows:]) for tensor in tensors),
                              mp.zeros(parent.rows,state.cols))
            contraction = (contraction-mul(trace[:,:parent.rows].T,trace[:,parent.rows:]))/32
            if abs((left+right)/2-1) < adm.HALF_WIDTH:
                collar += contraction
            else:
                exterior += contraction

        endpoint,first,orientation = (1,points-order,1) if inner else (-1,0,-1)
        stencil = [value/(endpoint-node) for node,value in zip(nodes,barycentric)]
        normalization = mp.fsum(stencil)
        edge = mp.zeros(1,velocities.cols)
        for i,weight in enumerate(stencil,start=first):
            radius,radial_weight = rule[i]
            edge += (weight/(normalization*radius*mp.sqrt(2*angular_factor*radial_weight)))*samples[2*points+i,:]
        embedding = velocities[stop:stop+1,:]
        corner = -mp.mpf('.1')*orientation*(mul(edge[:,:parent.rows].T,embedding[:,parent.rows:])
                    +mul(embedding[:,:parent.rows].T,edge[:,parent.rows:]+4*embedding[:,parent.rows:]))
        by_face[name] = dict(collar=matrix_report(collar),exterior=matrix_report(exterior),corner=matrix_report(corner))
        collar_total += collar
        exterior_total += exterior
        corners_total += corner
        start = stop+1

    terms = dict(collar_kinetic=collar_total,corner_kinetic=corners_total,
                 exterior_kinetic=exterior_total,
                 shift_from_momentum=mul(parent[:,explicit_shift_momentum:],drift[explicit_shift_momentum:,:]),
                 null_velocity_from_momentum=mul(parent[:,:q],drift[:q,:])-kinetic_total,
                 other_phase_inputs=expected-mul(parent,drift))
    rebuilt = sum(terms.values(),mp.zeros(expected.rows,expected.cols))
    report = dict(faces=by_face,terms={name:matrix_report(value) for name,value in terms.items()},
                  kinetic_reconstruction=norms(collar_total+exterior_total+corners_total-kinetic_total),
                  parent=matrix_report(expected),reconstruction=norms(rebuilt-expected))
    return (report,terms) if return_terms else report


def normalized_contractions(left,right):
    results = []
    for i in range(left.cols):
        scale = mp.fdot(left[:,i],left[:,i])
        results.append(as_report(mp.fdot(left[:,i],right[:,i])/scale if scale else mp.mpf(0)))
    return results


def lapse_flux_overlap(frame, stage, normals, cutoff):
    """Compare the excluded lapse directions with the radial flux and its time derivative."""
    from einstein_common_junction_momentum import multiplier_model

    start = 0
    for name,width in frame.link.primary_groups:
        if name == 'flux_matching':
            break
        start += width
    else:
        raise ValueError('The ADM chart has no radial flux row')
    basis = adm.row_span(normals,cutoff)[0]
    flux = mul(frame.link.raw_primary[start:start+1,:],frame.push)
    correction,drive,_ = multiplier_model(frame,stage)
    rate = mul(flux-mul(mul(flux,correction),drive),frame.drift)
    result = dict(excluded_rank=basis.rows)
    for key,values in (('radial_flux',flux),('radial_flux_rate',rate),('preservation_row',stage.new)):
        total = mp.norm(values)
        removed = mp.norm(mul(values,basis.T))
        result[key] = dict(norm=as_report(total),excluded_projection=as_report(removed),
                           fraction=as_report(removed/total if total else 0))
    return result


def audit_correction_origin(base,fine,histories,mapping,anchor,locked,correction,cutoff,
                            *,normalize_primary_rows=False):
    """Compare the projected response and drive of one shared affine fit."""
    charts = base,fine
    final = tuple(history[-1] for history in histories)
    rows = adm.stack(final[0].new,mul(final[1].new,mapping))
    rhs = adm.stack(*(stage.new_offsets for stage in final))
    response = project_off(locked,rows.T).T
    driving = rhs-mul(rows,anchor)
    squares,left = mp.eigsy(mul(response,response.T))
    active = [(mp.sqrt(value),left[:,i:i+1]) for i,value in enumerate(squares) if value > cutoff**2]
    inverse_response = mp.zeros(response.cols,response.rows)
    singular_directions = []
    for singular,dual in active:
        direction = mul(response.T,dual)/singular
        drive = mul(dual.T,driving)
        inverse_response += mul(direction,dual.T)/singular
        singular_directions.append(dict(
            singular_value=as_report(singular),row_weights=matrix_report(dual.T)[0],driving=matrix_report(drive)[0],
            coordinate_correction=matrix_report(drive/singular)[0],
        ))
    if len(active) != rows.rows:
        raise ArithmeticError('Origin analysis requires independent projected preservation rows')
    per_chart,groups = {},[]
    start = 0
    for name,frame,history,state,local_correction in zip(
            ('baseline','refined'),charts,histories,(anchor,mul(mapping,anchor)),
            (correction,mul(mapping,correction))):
        contributions,source = preservation_primary_contributions(
            frame,history,state,normalize_primary_rows=normalize_primary_rows)
        stop = start+history[-1].new.rows
        action = last_adm_action_contributions(frame,history[-1],state)
        for (_,dual),direction in zip(active,singular_directions):
            weights = -dual[start:stop,:].T
            direction.setdefault('drive_by_primary',{})[name] = {
                key:matrix_report(mul(weights,value))[0] for key,value in contributions.items()
            }
            if action:
                direction.setdefault('drive_by_last_action',{})[name] = {
                    key:matrix_report(mul(weights,value))[0] for key,value in action.items()
                }
        if action:
            # Use the native parent and unrounded drift in this check.
            parent = mul(history[-1].lift,history[-1].inherited)
            expected = mul(parent,mul(frame.drift,preservation_surface(history[-1],state)))
            source['last_adm_action_terms'] = {key:matrix_report(value) for key,value in action.items()}
            source['last_adm_action_reconstruction'] = norms(sum(action.values(),mp.zeros(expected.rows,expected.cols))-expected)
        response_to_source = inverse_response[:,start:stop]
        groups.append({key:mul(response_to_source,-value) for key,value in contributions.items()})
        native = mul(frame.push,local_correction)
        q,p,_ = edges_of_phase(frame.link)
        _,tangent,lapse,compact,_ = frame.link.comparison_geometry
        metric_and_momentum = mul(tangent,horizontal(native[:q,:],native[p:p+q,:]))
        per_chart[name] = dict(
            **source,
            lapse_residual=norms(mul(lapse,metric_and_momentum)),
            compact_lapse_residual=norms(mul(compact,metric_and_momentum)),
            projected_row_norms=norms(response[start:stop,:].T),
            isolated_row_contraction=normalized_contractions(
                correction,mul(response_to_source,driving[start:stop,:])),
        )
        start = stop
    rebuild = sum((value for table in groups for value in table.values()),mp.zeros(correction.rows,correction.cols))
    for report,group in zip(per_chart.values(),groups):
        report['primary_correction_contractions'] = {
            name:normalized_contractions(correction,increment) for name,increment in group.items()
        }
    return dict(singular_directions=singular_directions,charts=per_chart,normalize_primary_rows=normalize_primary_rows,
                norm=norms(correction),inverse_response_error=norms(mul(inverse_response,driving)-correction),
                primary_correction_error=norms(rebuild-correction))
