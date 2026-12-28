"""Apply the separate ADM Hessian terms to a few links without saving dense drifts."""

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_junction_multiplier_modes import edges_of_phase, mul


def corner_action(cross, square, values):
    """Apply an oriented metric-embedding cross term and embedding square."""
    edge = values[values.rows-1:,:]
    return adm.stack(mul(cross.T,edge),mul(cross,values[:values.rows-1,:])+square*edge)


def adm_action_vectors(link, faces, state, cutoff):
    """Apply the bulk, corner, shift and seam terms of the original ADM action."""
    q,p,tail = edges_of_phase(link)
    start_shift_momentum = (link.identity.rows+tail)//2
    q_slice, p_slice = slice(0,q),slice(p,p+q)
    shift_slice = slice(tail,start_shift_momentum)
    momenta,shifts = state[p_slice,:],state[shift_slice,:]
    tangent = link.comparison_geometry[1]
    kappa = mp.mpf('.1')
    solve,seam_rank = adm.fit_null_seam(link.null_primary_response,-link.raw_primary,cutoff)
    inverse = link.hamiltonian_drift[q_slice,p_slice]
    null = link.null_velocity[q_slice,:]

    def kinetic_inverse(values):
        return mul(inverse,values)-mul(null,mul(solve[:,p_slice],values))

    def phase(slot, values):
        result = mp.zeros(state.rows,state.cols)
        result[slot,:] = values
        return result

    def pull(raw):
        return mul(tangent.T,raw)

    coordinates = mul(tangent,state[q_slice,:])
    velocities = mul(tangent,kinetic_inverse(momenta))
    bulk_cross,boundary_cross,shift_seeds = [],[],[]
    face_slots = []
    output = {}
    start = 0
    for name,sign,face in zip(('inner','outer'),(1,-1),faces):
        size = face.mass.rows
        stop = start+size
        slots = slice(start,stop+1)
        face_slots.append(slots)
        metric = coordinates[slots,:]
        motion = velocities[slots,:]
        for label,values,block,cross,square,slot in (
            ('spatial',metric,face.spatial,face.embedding,-12*kappa*sign,p_slice),
            ('kinetic',motion,face.mass,-kappa*sign*face.trace/2,-4*kappa*sign,q_slice),
        ):
            bulk = adm.stack(mul(block,values[:size,:]),mp.zeros(1,state.cols))
            boundary = corner_action(cross,square,values)
            for kind,term in (('bulk',bulk),('corner',boundary)):
                force = mul(tangent[slots,:].T,term)
                rate = kinetic_inverse(force) if label == 'kinetic' else -force
                output[f'{name}_{kind}_{label}'] = phase(slot,rate)
        shift_motion = mul(face.mass,mul(face.shift,shifts))
        shift_seeds.append(mul(face.shift.T,shift_motion))
        bulk_cross.append(adm.stack(-shift_motion,mp.zeros(1,state.cols)))
        boundary_cross.append(-2*kappa*sign*(shifts[:1,:]+3*shifts[1:2,:]))
        start = stop+1

    def cross_transpose(raw):
        bulk,boundary = mp.zeros(shifts.rows,state.cols),mp.zeros(shifts.rows,state.cols)
        for face,slots,sign in zip(faces,face_slots,(1,-1)):
            values = raw[slots,:]
            bulk -= mul(face.shift.T,mul(face.mass,values[:face.mass.rows,:]))
            edge = -2*kappa*sign*values[face.mass.rows:,:]
            boundary[:1,:] += edge
            boundary[1:2,:] += 3*edge
        return bulk,boundary

    shift_bulk_response = kinetic_inverse(pull(adm.stack(*bulk_cross)))
    boundary_force = sum((mul(tangent[slots.stop-1:slots.stop,:].T,edge)
                          for slots,edge in zip(face_slots,boundary_cross)),mp.zeros(q,state.cols))
    shift_boundary_response = kinetic_inverse(boundary_force)
    bulk_momentum,boundary_momentum = cross_transpose(velocities)
    bulk_square,boundary_times_bulk = cross_transpose(mul(tangent,shift_bulk_response))
    bulk_times_boundary,boundary_square = cross_transpose(mul(tangent,shift_boundary_response))
    shift_momentum = slice(start_shift_momentum,state.rows)
    output['bulk_shift'] = phase(q_slice,-shift_bulk_response) + phase(
        shift_momentum,bulk_momentum-bulk_square+sum(shift_seeds,mp.zeros(shifts.rows,state.cols)))
    output['corner_shift'] = phase(q_slice,-shift_boundary_response) + phase(
        shift_momentum,boundary_momentum-boundary_times_bulk-bulk_times_boundary-boundary_square)
    output['seam_null_velocity'] = mul(link.null_velocity,mul(solve,state))
    return output,seam_rank
