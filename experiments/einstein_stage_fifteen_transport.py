"""Compare the stage-fifteen drive and response in common physical collar coordinates."""

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_correction_origin import matrix_report, normalized_contractions, preservation_surface
from einstein_junction_multiplier_modes import as_report, edges_of_phase, horizontal, mul, norms, project_off
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, face_breakpoints, transfer_tensor_samples


def collar_tensor_rules(link, reference):
    """Extract the native tensor maps on the two fixed-width collar faces."""
    samplers, tangent, *_ = link.comparison_geometry
    order = reference['order']
    rules = []
    start = 0
    for inner, sampler in zip((True, False), samplers):
        cuts = face_breakpoints(reference['panels'], reference['boundary_panels'], inner)
        collar = [r for r in cuts if abs(r-1) <= adm.HALF_WIDTH]
        points = (len(cuts)-1)*order
        lo, hi = (cuts.index(r)*order for r in (collar[0], collar[-1]))
        local = adm.stack(*(sampler[k*points+lo:k*points+hi, :] for k in range(len(ANGULAR_WEIGHTS))))
        stop = start+sampler.cols
        rules.append((collar, local, tangent[start:stop, :]))
        start = stop+1
    if start != tangent.rows:
        raise ValueError('The collar tensor maps and corner slots do not match')
    return rules


def collar_phase_samples(rules, slots, native, reference, order):
    """Use the same weighted radial and angular coordinates for tensors and covectors."""
    q, p, _ = slots
    width = native.cols
    data = horizontal(native[:q, :], native[p:p+q, :])
    coordinates = [[], []]
    for cuts, sampler, tangent in rules:
        weighted = mul(sampler, mul(tangent, data))
        samples = transfer_tensor_samples(weighted, cuts, cuts, reference['order'], order)
        for slot in range(2):
            coordinates[slot].extend(samples[:, (2*k+slot)*width:(2*k+slot+1)*width]
                                     for k in range(len(ANGULAR_WEIGHTS)))
    return tuple(adm.stack(*values) for values in coordinates)


def collar_profile_from_samples(samples, regions, reference, order):
    """Extract the common-collar layout from the existing full radial profile."""
    width = samples.cols//len(ANGULAR_WEIGHTS)
    boundary = order*(len({r for n in reference['comparison_panels']
                           for r in face_breakpoints(n, reference['boundary_panels'], True)})-1)
    return adm.stack(*(mp.matrix([[samples[i,j] for j in range(k*width,(k+1)*width)]
                                  for i in range(lo,hi) if regions[i] != 'bulk'])
                       for lo,hi in ((0,boundary),(boundary,len(regions))) for k in range(len(ANGULAR_WEIGHTS))))


def stage_fifteen_modes(charts, prepared, cutoff):
    """Resolve the joint affine solve into singular modes of the locked response."""
    (base, old), (fine, new) = charts
    native_map, native, locked, _ = prepared
    mapping = mul(fine.pull, mul(native_map, base.push))
    state = mul(base.pull, native)
    stages = old[14], new[14]
    rows = adm.stack(stages[0].new, mul(stages[1].new, mapping))
    offsets = adm.stack(*(stage.new_offsets for stage in stages))
    projected = project_off(locked, rows.T).T
    values, left = mp.eigsy(mul(projected, projected.T))
    if min(values) <= cutoff**2:
        raise ArithmeticError('The projected stage-fifteen rows are dependent')
    singular = [mp.sqrt(value) for value in values]
    gains = mp.diag([1/value for value in singular])
    directions = mul(mul(projected.T, left), gains)
    drive = mul(left.T, offsets-mul(rows, state))
    return mapping, state, stages, singular, left, directions, drive


def sample_collar_modes(charts, prepared, reference, cutoff, profiles):
    """Transport the stage-fourteen state, preservation rows and affine response together."""
    mapping, state, stages, singular, left, directions, drive = stage_fifteen_modes(charts, prepared, cutoff)
    affine = mul(directions, mul(mp.diag([1/value for value in singular]), drive))
    tolerance = 100*mp.eps**mp.mpf('.6')
    report = dict(drive=drive, singular=singular, charts={})
    start = 0
    for label, (frame, _), stage in zip(('baseline','refined'), charts, stages):
        stop = start+stage.new.rows
        dual = left[start:stop,:]
        local = horizontal(state, directions, affine)
        if label == 'refined':
            local = mul(mapping, local)
        native = mul(frame.push, local)
        anchor = local[:,:state.cols]
        parent = mul(mul(mul(stage.lift, stage.inherited), frame.drift), frame.pull)
        residual = mul(stage.new, anchor)-stage.new_offsets
        parent_error = mul(parent, mul(frame.push, preservation_surface(stage, anchor)))-residual
        if mp.norm(parent_error) > tolerance:
            raise ArithmeticError('The transported parent does not recover the original affine drive')
        packed = horizontal(native, mul(mul(stage.new, frame.pull).T, dual), mul(parent.T, dual))
        rules = collar_tensor_rules(frame.link, reference)
        slots = edges_of_phase(frame.link)
        width, count = state.cols, len(singular)
        chart = dict(native_drive=-mul(dual.T,residual), orders={}, audit=dict(parent_reconstruction=norms(parent_error)))
        for (name, order), (regions, saved) in profiles.items():
            if name != label:
                continue
            metric, momentum = collar_phase_samples(rules, slots, packed, reference, order)
            expected = collar_profile_from_samples(saved['affine'],regions,reference,order)
            correction = momentum[:,width+count:2*width+count]
            error = correction-expected
            if mp.norm(error) > tolerance:
                raise ArithmeticError('The collar modes do not reproduce the independently sampled affine correction')
            phase = adm.stack(metric, momentum)
            chart['orders'][order] = dict(
                state=phase[:,:width], direction=momentum[:,width:width+count], correction=correction,
                row=phase[:,2*width+count:2*width+2*count], parent=phase[:,2*width+2*count:],
                native_collar_cuts=[[str(r) for r in cuts] for cuts,_,_ in rules], replay=norms(error),
                pairing=collar_profile_from_samples(saved['pairing'],regions,reference,order))
        report['charts'][label] = chart
        start = stop
    rebuilt = sum((c['native_drive'] for c in report['charts'].values()), mp.zeros(drive.rows, drive.cols))
    if mp.norm(rebuilt-drive) > tolerance:
        raise ArithmeticError('The two ADM preservation rows do not reconstruct the joint drive')
    return report


def split_collar_correction(low, high):
    """Align singular modes and expand the change in the reconstructed affine profile."""
    a, b = low['direction'], high['direction']
    overlap = mul(a.T, b)
    scale_a, scale_b = ([mp.norm(matrix[:,i]) for i in range(matrix.cols)] for matrix in (a,b))
    if not all(scale_a+scale_b):
        raise ArithmeticError('A retained response has vanishing collar momentum')
    cosine = mp.matrix([[overlap[i,j]/(scale_a[i]*scale_b[j])
                         for j in range(b.cols)] for i in range(a.cols)])
    signs = mp.diag([mp.sign(cosine[i,i]) for i in range(a.cols)])
    if any(abs(cosine[i,i]) <= max((abs(cosine[i,j]) for j in range(b.cols) if j != i), default=0)
           for i in range(a.cols)):
        raise ArithmeticError('The collar mode overlaps do not identify the singular directions')
    b = mul(b, signs)
    d, e = low['drive'], mul(signs, high['drive'])
    g, h = (mp.diag([1/value for value in item['singular']]) for item in (low, high))
    mean_direction, mean_gain, mean_drive = (a+b)/2, (g+h)/2, (d+e)/2
    pieces = {
        'drive': mul((mul(a,g)+mul(b,h))/2, e-d),
        'inverse_singular_value': mul(mean_direction, mul(h-g, mean_drive)),
        'direction': mul(b-a, mul(mean_gain, mean_drive)),
    }
    change = mul(b,mul(h,e))-mul(a,mul(g,d))
    error = change-sum(pieces.values(), mp.zeros(change.rows, change.cols))
    shares = {name: normalized_contractions(change,value) for name,value in pieces.items()}
    result = dict(mode_overlap=matrix_report(mul(cosine, signs)),
                  signs=[as_report(signs[i,i]) for i in range(signs.rows)],
                  aligned_high_drive=matrix_report(e), change=norms(change), reconstruction=norms(error),
                  contributions={name: norms(value) for name, value in pieces.items()}, signed_shares=shares)
    return result, change, pieces, signs


def compare_collar_transport(low, high):
    """Split the correction and local parent drive for one chart on two grids."""
    if low['native_collar_cuts'] != high['native_collar_cuts']:
        raise ValueError('The comparison requires identical physical collar panels')
    result, change, pieces, signs = split_collar_correction(low, high)
    state_a, state_b = low['state'], high['state']
    row_a, row_b = low['row'], mul(high['row'], signs)
    parent_a, parent_b = low['parent'], mul(high['parent'], signs)
    local_a, local_b = -mul(parent_a.T, state_a), -mul(parent_b.T, state_b)
    native_a, native_b = low['native_drive'], mul(signs, high['native_drive'])
    state_part = -mul(((parent_a+parent_b)/2).T, state_b-state_a)
    row_part = -mul((parent_b-parent_a).T, (state_a+state_b)/2)
    pairing = high['pairing']-low['pairing']
    total = change+pairing
    full_pieces = dict(pieces,pairing=pairing)
    result.update(
        state_change=norms(state_b-state_a),
        row_change=norms(row_b-row_a),
        parent_change=norms(parent_b-parent_a),
        sampled_reconstruction=norms(change-(high['correction']-low['correction'])),
        pairing_change=norms(pairing), full_change=norms(total),
        full_signed_shares={name:normalized_contractions(total,value) for name,value in full_pieces.items()},
        local_parent_drive=dict(
            low=matrix_report(local_a), high=matrix_report(local_b),
            native_low=matrix_report(native_a), native_high=matrix_report(native_b),
            outside_corner_and_auxiliary_change=matrix_report(native_b-native_a-(local_b-local_a)),
            state_part=matrix_report(state_part), row_part=matrix_report(row_part),
            reconstruction=norms(local_b-local_a-state_part-row_part),
        ),
    )
    return result, full_pieces


def original_row_drive(first, second, order, modal_signs, mean_response):
    """Separate changes of the original row residuals from changes of the left modes."""
    bases, residuals, collars = [], [], []
    for model in (first, second):
        directions, drive, rows = [], [], []
        for chart in model['charts'].values():
            # Each of the two ADM charts contributes one normalized preservation row.
            modal = chart['native_drive']
            column = max(range(modal.cols), key=lambda i: mp.norm(modal[:,i]))
            direction = modal[:,column]
            if not mp.norm(direction):
                sampled = chart['orders'][order]['row']
                pivot = max(range(sampled.rows), key=lambda i: mp.norm(sampled[i,:]))
                direction = sampled[pivot,:].T
            if not mp.norm(direction):
                raise ArithmeticError('A preservation row is invisible in the collar')
            direction /= mp.norm(direction)
            directions.append(direction)
            drive.append(mul(direction.T, modal))
            rows.append(mul(chart['orders'][order]['row'], direction))
        bases.append(horizontal(*directions))
        residuals.append(adm.stack(*drive))
        collars.append(horizontal(*rows))
    first_basis, second_basis = bases
    first_drive, second_drive = residuals
    row_overlap = [mp.fdot(collars[0][:,i],collars[1][:,i]) for i in range(first_basis.cols)]
    if not all(row_overlap):
        raise ArithmeticError('The original preservation rows have no common collar orientation')
    row_signs = mp.diag(list(map(mp.sign,row_overlap)))
    second_basis = mul(mul(modal_signs, second_basis), row_signs)
    second_drive = mul(row_signs,second_drive)
    original = mul((first_basis+second_basis)/2, second_drive-first_drive)
    rotation = mul(second_basis-first_basis, (first_drive+second_drive)/2)
    delta = mul(modal_signs,second['drive'])-first['drive']
    return dict(low=matrix_report(first_drive), high=matrix_report(second_drive),
                reconstruction=norms(delta-original-rotation),
                original_residual_part=norms(mul(mean_response,original)),
                left_mode_part=norms(mul(mean_response,rotation)))


def compare_collar_grids(low, high):
    """Compare common-collar terms independently in each gauge and quadrature rule."""
    report, sampled_pieces = {}, {}
    for gauge in sorted(low.keys() & high.keys()):
        first, second = low[gauge], high[gauge]
        result = {}
        for name, chart in first['charts'].items():
            new = second['charts'][name]
            result[name] = {}
            for order, samples in chart['orders'].items():
                old_data = dict(samples, drive=first['drive'], singular=first['singular'],
                                native_drive=chart['native_drive'])
                new_data = dict(new['orders'][order], drive=second['drive'], singular=second['singular'],
                                native_drive=new['native_drive'])
                comparison, pieces = compare_collar_transport(old_data, new_data)
                comparison.update(low_drive=matrix_report(first['drive']),
                                  low_singular=list(map(as_report,first['singular'])),
                                  high_singular=list(map(as_report,second['singular'])),
                                  native_profile_replay=[samples['replay'],new_data['replay']])
                signs = mp.diag(list(map(mp.mpf,comparison['signs'])))
                mean_response = (mul(samples['direction'],mp.diag([1/s for s in first['singular']]))
                                 +mul(mul(new_data['direction'],signs),mp.diag([1/s for s in second['singular']])))/2
                comparison['original_row_drive'] = original_row_drive(first,second,order,signs,mean_response)
                result[name][str(order)] = comparison
                sampled_pieces[gauge,name,order] = pieces
        report[gauge] = result
    gauge_difference = {}
    for (gauge,name,order), terms in sampled_pieces.items():
        if gauge=='average' and ('inner',name,order) in sampled_pieces:
            other = sampled_pieces['inner',name,order]
            gauge_difference.setdefault(name,{})[str(order)] = {
                key: norms(value-other[key]) for key,value in terms.items()}
    return dict(gauges=report,gauge_differences=gauge_difference)
