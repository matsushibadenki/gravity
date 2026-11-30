"""Numerical ADM boundary jets with a common orientation and normalization."""

import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import block_diag, null_space

from einstein_matched_mesh_sewing import assemble, tests


def check(cells, *, compensated=False, chain_digits=0, gram_digits=0):
    edges = np.linspace(0,2,2*cells+1)
    lapse = tests(edges,2,2,clamp_seam=False)
    shifts = tests(edges,1,1,clamp_seam=False)

    # N=r^2 f Y, W=f_s Qx+g_s Y_cart x. Angular shifts are
    # parametrized by the coefficient of the angular gradient of Y.
    lapse_jets = np.vstack((lapse(1.),2*(lapse(1.)+lapse(1.,nu=1))))
    value = shifts(1.)
    shift_jets = np.vstack((np.r_[value,value],np.r_[value/2,np.zeros_like(value)]))
    jets = block_diag(lapse_jets,shift_jets)
    assert np.linalg.matrix_rank(jets) == 4
    lift = np.linalg.pinv(jets)
    np.testing.assert_allclose(jets@lift,np.eye(4),atol=1e-12)
    lapse_count, shift_count = lapse.c.shape[1], shifts.c.shape[1]
    # Compare the kernel with the directly clamped smearing space.
    assert null_space(jets).shape[1] == (
        tests(edges,2,2).c.shape[1]+2*tests(edges,1,1).c.shape[1])
    unit_lapse = BSpline(lapse.t,lapse.c@lift[:lapse_count,:2],4)

    charges, bulk, traces, inertias, faces, assembled_faces = [],[],[],[],[],[]
    for sign, side in ((1,edges[:cells+1]),(-1,edges[cells:])):
        face = assemble(side,shifts,lapse,tensor_continuity=0,compensated=compensated,gram_digits=gram_digits)
        assembled_faces.append(face)
        fields, derivative = np.split(face[-1],2)
        a,b,c,d = fields
        da,db,_,_ = derivative
        radial = a+b+2*c+d
        mixed = (b+c)/2
        angular = a-b/2
        radial_angular = 2*(a+da-db/2)
        # Angular norm of the project's quadrupole relative to pi.
        # In the project's G=1 normalization, I_Y/(8*pi)=0.1.
        # Shift the bare bulk momentum by sigma*kappa*l*udot/2,
        # where l is the angular metric trace covector. The remaining
        # embedding coefficient follows by the partial Legendre transform.
        angular_trace = 2*angular
        kappa = .1
        kinetic = face[0]
        trace_compliance = angular_trace@kinetic@angular_trace
        inertias.append(-4*sign*kappa-kappa**2*trace_compliance/4)
        scalar = .8*sign*np.vstack((2*(radial-angular)-2*radial_angular-12*mixed,
                                     2*angular))
        vector = .8*sign*np.vstack((2*radial,12*mixed))
        surface = block_diag(scalar,vector)
        scalar_pairing = lift[:lapse_count,:2].T@face[3][:lapse_count]
        vector_pairing = lift[lapse_count:,2:].T@face[3][lapse_count:]
        # N*C = <h,Hess N - g Lap N> + Q_N.
        # -2 W*div p = <p,L_W g> - Q_W.
        bulk.append(block_diag(scalar_pairing,vector_pairing)
                    +block_diag(scalar,-vector))
        charges.append(surface)
        faces.append((sign,kinetic,angular_trace,vector_pairing,scalar_pairing))
        # Only c's derivative enters the lapse-value charge. C^0 tensors
        # have independent one-sided derivatives until this row is matched.
        traces.append(block_diag(np.vstack((radial,mixed,angular,radial_angular)),
                                 np.vstack((radial,mixed))))
        actual = assemble(side,shifts,unit_lapse,tensor_continuity=0,compensated=compensated,gram_digits=gram_digits)[3][:2]
        np.testing.assert_allclose(actual,scalar_pairing,atol=1e-8,rtol=1e-8)
    common = null_space(np.column_stack((traces[0],-traces[1])))
    total_charge = np.column_stack(charges)
    cancellation = np.linalg.norm(total_charge@common)/np.linalg.norm(total_charge)
    assert cancellation < 1e-10
    print(f"cells={cells}, jet rank=4, clamped dimension={null_space(jets).shape[1]}, "
          f"relative smooth charge defect={cancellation:.5g}, "
          f"two-face volume row rank={np.linalg.matrix_rank(np.column_stack(bulk))}, "
          f"bare embedding velocity coefficients={np.round(inertias,8)}")
    check_shared_shift(faces,inertias)
    check_lapse_restricted_shift(faces, traces, assembled_faces,chain_digits)


def check_shared_shift(faces, inertias):
    # H equals the bulk Hamiltonian plus (P + sigma*kappa*l D p/2
    # - sigma*kappa*E beta)^2/(2 I). E=(-4,0) at the unit sphere.
    kappa = .1
    orientations = np.array([face[0] for face in faces])
    shift_velocity = -4*kappa*orientations
    shift_hessian = np.zeros((2,2))
    shift_hessian[0,0] = np.sum(shift_velocity**2/np.asarray(inertias))
    assert np.linalg.matrix_rank(shift_hessian,tol=1e-12) == 1

    # Check the first-order link using deterministic independent face data.
    rng = np.random.default_rng(4)
    beta = np.array([.13,-.21])
    shared_derivative = np.zeros(2)
    embedding_terms = []
    for (sign,d,trace,shift_rows,_), inertia in zip(faces,inertias):
        p = rng.normal(size=len(trace))
        embedding_p = .17
        g = shift_rows.T
        velocity = (embedding_p+sign*kappa*trace@d@p/2
                    +4*sign*kappa*beta[0])/inertia
        metric_velocity = d@(p+sign*kappa*trace*velocity/2)+g@beta
        restored_p = np.linalg.solve(d,metric_velocity-g@beta)-sign*kappa*trace*velocity/2
        restored_embedding = sign*kappa*(-4*velocity-trace@metric_velocity/2
                                          +np.array([-2.,-6.])@beta)
        np.testing.assert_allclose(restored_p,p,atol=1e-8)
        np.testing.assert_allclose(restored_embedding,embedding_p,atol=1e-8)
        embedding_terms.append((embedding_p+sign*kappa*trace@d@p/2,
                                4*sign*kappa,inertia,g[:,0]@p))
        shared_derivative += g.T@p+np.array([4*sign*kappa,0])*velocity
    coefficient = shift_hessian[0,0]
    linear = sum(offset*slope/inertia+bulk
                 for offset,slope,inertia,bulk in embedding_terms)
    np.testing.assert_allclose(shared_derivative[0],linear+coefficient*beta[0],atol=1e-10)
    stationary = -linear/coefficient
    energy = sum((offset+slope*stationary)**2/(2*inertia)+bulk*stationary
                 for offset,slope,inertia,bulk in embedding_terms)
    zero_shift = sum(offset**2/(2*inertia) for offset,_,inertia,_ in embedding_terms)
    np.testing.assert_allclose(energy,zero_shift-linear**2/(2*coefficient),atol=1e-8)
    print(f"shared radial shift Hessian={coefficient:.9g}, "
          f"inverse magnitude={1/abs(coefficient):.7g}")


def check_lapse_restricted_shift(faces,traces,assembled_faces,chain_digits=0):
    """Restrict configuration velocities before the partial Legendre transform."""
    kappa = .1
    masses, couplings, explicit, lapse_rows = [], [], [], []
    for sign, inverse_mass, trace, shift_rows, scalar in faces:
        mass = np.linalg.inv(inverse_mass)
        gradient = shift_rows.T
        cross = -sign*kappa*trace[:,None]/2
        masses.append(np.block([[mass,cross],[cross.T,np.array([[-4*sign*kappa]])]]))
        couplings.append(np.vstack((-mass@gradient,sign*kappa*np.array([[-2.,-6.]]))))
        explicit.append(gradient.T@mass@gradient)
        # Differentiable scalar generator in the Green-form convention.
        # The boundary action contributes the displacement-dependent row.
        lapse_rows.append(np.column_stack((scalar,sign*kappa*np.array([8.,2.]))))

    kinetic = block_diag(*masses)
    shift = np.vstack(couplings)
    shift_squared = sum(explicit)
    lapse = np.column_stack(lapse_rows)

    def reduced_shift(basis):
        mixed = basis.T@shift
        return mixed.T@(np.linalg.pinv(basis.T@kinetic@basis,rcond=1e-12)@mixed)-shift_squared

    bare = reduced_shift(np.eye(len(kinetic)))
    allowed = null_space(lapse)
    constrained = reduced_shift(allowed)
    linear = np.linalg.pinv(allowed.T@kinetic@allowed,rcond=1e-12)@(allowed.T@shift)
    np.testing.assert_allclose(constrained,0,atol=1e-9,rtol=0)
    assert np.linalg.matrix_rank(linear) == 2
    print(f"Lapse-restricted shift Hessian norm={np.linalg.norm(constrained):.8g}, "
          f"linear shift rank={np.linalg.matrix_rank(linear)}")
    np.testing.assert_allclose(bare[0,0],sum(
        .16/(-4*sign*kappa-kappa**2*(row@d@row)/4)
        for sign,d,row,_,_ in faces),atol=1e-8)

    # Corner area–boost terms are first order in velocities. Match the
    # induced metric trace and embedding trajectory to test the smooth block.
    n_left = len(masses[0])
    common_motion = np.zeros(len(kinetic))
    common_motion[[n_left-1,-1]] = 1
    angular_jump = np.r_[faces[0][2],0,-faces[1][2],0]
    pullback = null_space(np.vstack((lapse,angular_jump,
                                     np.eye(len(kinetic))[n_left-1]-np.eye(len(kinetic))[-1])))
    np.testing.assert_allclose(pullback.T@kinetic@common_motion,0,atol=1e-9)
    np.testing.assert_allclose(common_motion@shift,0,atol=1e-9)
    print("Matched common displacement is a kinematic null direction.")

    # Add the two independent boost coordinates through the face corner
    # potentials sigma*kappa*(trace(h)/2+2*u) d eta.
    area = block_diag(*(sign*kappa*np.r_[trace/2,2]
                        for sign,_,trace,_,_ in faces))@allowed
    count = allowed.shape[1]
    coordinates = count+2
    canonical = np.eye(2*coordinates)
    momenta = canonical[coordinates:]
    boost_charges = momenta[count:]-np.column_stack(
        (area,np.zeros((2,2+coordinates))))
    shift_rows = linear.T@momenta[:count]
    rows = np.vstack((boost_charges,shift_rows))
    poisson = np.block([[np.zeros((coordinates,coordinates)),np.eye(coordinates)],
                        [-np.eye(coordinates),np.zeros((coordinates,coordinates))]])
    bracket = rows@poisson@rows.T
    singular = np.linalg.svd(bracket,compute_uv=False)
    print("Corner–shift bracket singular values:",np.round(singular,10))
    # Common radial displacement preserves the two lapse rows. Its
    # corner charge variation cancels only for a common boost.
    np.testing.assert_allclose(lapse@common_motion,0,atol=1e-10)
    variation = area@allowed.T@common_motion
    np.testing.assert_allclose(variation,[2*kappa,-2*kappa],atol=1e-10)
    print("Common radial displacement pairs with relative boost:",variation)


    # Bare fluxes evaluated in the zero-shift representative. The
    # velocity reconstruction includes each face's mixed metric momentum.
    from einstein_matched_mesh_sewing import collar_anchor_coefficient
    flux = np.column_stack(tuple(
        sign*np.column_stack((trace[-2:,len(face[2]):]@mass[:-1,:-1],np.zeros(2)))
        for sign,trace,face,mass in zip((1,-1),traces,faces,masses)))
    restricted_kinetic = allowed.T@kinetic@allowed
    kinetic_singular = np.linalg.svd(restricted_kinetic,compute_uv=False)
    near_kinetic = null_space(restricted_kinetic,rcond=1e-12)
    print(f"Restricted kinetic singular range={kinetic_singular[-1]:.8g}/"
          f"{kinetic_singular[0]:.8g}, nullity={near_kinetic.shape[1]}, "
          f"null shift projection={np.linalg.norm(near_kinetic.T@allowed.T@shift):.8g}")
    velocity_map = allowed@np.linalg.pinv(restricted_kinetic,rcond=1e-12)
    flux_rows = flux@velocity_map@momenta[:count]
    with_flux = np.vstack((rows,flux_rows))
    mixed_bracket = with_flux@poisson@with_flux.T
    primary_nulls = null_space(mixed_bracket,rcond=1e-10)
    source = np.concatenate((
        assembled_faces[0][2],[collar_anchor_coefficient(.875,1)],
        assembled_faces[1][2],[collar_anchor_coefficient(1,1.125)]))
    drive = np.r_[allowed.T@source,np.zeros(2+coordinates)]
    null_drive = primary_nulls.T@with_flux@poisson@drive
    print(f"With bare flux match: row rank={np.linalg.matrix_rank(with_flux)}, "
          f"bracket rank={len(with_flux)-primary_nulls.shape[1]}, "
          f"primary null-source norm={np.linalg.norm(null_drive):.8g}")


    # Import the previously normalized T, X and eta frame charges into
    # the lapse chart. The velocity reconstruction is at beta=0.
    check_dressed_primary(assembled_faces, allowed, velocity_map, masses,
                          linear, area, source, faces, shift, common_motion, near_kinetic, chain_digits)


def check_dressed_primary(faces, allowed, velocity_map, masses, linear, area, source,
                          kinetic_faces, velocity_shift, common_motion, near_kinetic, chain_digits):
    count = allowed.shape[1]
    nq = count+6
    identity = np.eye(2*nq)
    p = identity[nq:nq+count]
    position = identity[:count]
    frames = identity[count:nq]
    charges = identity[nq+count:]
    poisson = np.block([[np.zeros((nq,nq)),np.eye(nq)],
                        [-np.eye(nq),np.zeros((nq,nq))]])
    source_row = (source@allowed)@position
    sizes = [len(mass) for mass in masses]
    frame_rows, fluxes, energies = [], [], []
    frame_shifts, flux_shifts = [], []
    velocity_beta = -velocity_map@(allowed.T@velocity_shift)
    for i,(face,mass,sign) in enumerate(zip(faces,masses,(1,-1))):
        offset = sum(sizes[:i])
        a,b,c,d,da,db,_,_ = face[-1]
        h = a+b+2*c+d
        mixed = (b+c)/2
        trace = a+b
        derivative = 2*a+2*da-db
        psi = (trace-3*mixed+(h-derivative)/2)/3
        energy = (.4*trace-.6*psi)@allowed[offset:offset+sizes[i]-1]@position
        velocity = velocity_map[offset:offset+sizes[i]-1]@p
        bulk_momentum = mass[:-1,:-1]@velocity
        face_beta = velocity_beta[offset:offset+sizes[i]-1]
        gradient = kinetic_faces[i][3].T
        momentum_beta = mass[:-1,:-1]@(face_beta-gradient)
        radial_beta, tangent_beta = h@momentum_beta,mixed@momentum_beta
        flux_shifts.append(np.vstack((radial_beta,tangent_beta)))
        frame_shifts.extend((np.zeros(2),-sign*9.6*tangent_beta,np.zeros(2)))
        t,x,eta = frames[3*i:3*i+3]
        radial = h@bulk_momentum+(6*t-2*eta)/16
        tangent = mixed@bulk_momentum+(-t+eta)/16
        energies.append(energy)
        fluxes.append(np.vstack((radial,tangent)))
        frame_rows.extend(charges[3*i:3*i+3]-np.vstack(
            (-sign*energy,sign*9.6*tangent,area[i]@position)))

    relative = frames[:3]-frames[3:]
    base = np.vstack((frame_rows,linear.T@p,near_kinetic.T@p,np.subtract(*fluxes),
                      np.subtract(*energies),relative[1:]))
    beta_rows = np.vstack((frame_shifts,np.zeros((2+near_kinetic.shape[1],2)),
                           np.subtract(*flux_shifts),np.zeros((6,2))))
    common = (frames[:3]+frames[3:])/2
    potential_blocks = []
    for sign,face in zip((1,-1),faces):
        a,b,c,_,da,db,_,_ = face[-1]
        angular, shear, mixed = a-b/2,b/2,(b+c)/2
        derivative = 2*a+2*da-db
        mixed_potential = 4*angular+derivative+6*shear+6*mixed
        potential_blocks.append(np.block([
            [face[1],-.1*sign*mixed_potential[:,None]],
            [-.1*sign*mixed_potential[None,:],np.array([[-1.2*sign]])]]))
    hamiltonian = np.zeros((2*nq+4,2*nq+4))
    hamiltonian[:count,:count] = allowed.T@block_diag(*potential_blocks)@allowed
    inverse_kinetic = allowed.T@velocity_map
    hamiltonian[nq:nq+count,nq:nq+count] = inverse_kinetic
    hamiltonian[nq:nq+count,-4:-2] = -linear
    hamiltonian[-4:-2,nq:nq+count] = -linear.T
    shift_poisson = np.block([[np.zeros((2,2)),np.eye(2)],
                              [-np.eye(2),np.zeros((2,2))]])
    extended_poisson = block_diag(poisson,shift_poisson)
    drive = np.r_[source_row,np.zeros(4)]
    histories = []
    for label,section in (("average",common),("inner",frames[:3])):
        primary = np.vstack((base,section))
        scales = np.linalg.norm(primary,axis=1)
        primary /= scales[:,None]
        beta = beta_rows/scales[:,None]
        bracket = primary@poisson@primary.T
        nulls = null_space(bracket,rcond=1e-10)
        # The affine term of a preservation equation is fixed by the
        # source even before the Hamiltonian row is assembled.
        source_projection = nulls.T@primary@poisson@source_row
        print(f"Dressed primary ({label} section): rank={np.linalg.matrix_rank(primary)}, "
              f"bracket rank={len(primary)-nulls.shape[1]}, "
              f"sourced null rank={np.linalg.matrix_rank(source_projection[:,None],tol=1e-8)}")

        # Pair beta with its two primary zero momenta. Their bracket
        # with the existing constraints is precisely dC/d beta.
        extended = np.block([[bracket,beta],[-beta.T,np.zeros((2,2))]])
        extended_nulls = null_space(extended,rcond=1e-10)
        coupling = nulls.T@beta
        coupling_rank = np.linalg.matrix_rank(coupling,tol=1e-9)
        extended_drive = extended_nulls.T@np.r_[primary@poisson@source_row,0,0]
        independent = np.linalg.matrix_rank(np.column_stack((primary,beta)))+2
        print(f"Extended row count={len(extended)}, independent rows={independent}")
        print(f"Shared-shift ({label}): null-to-shift rank={coupling_rank}, "
              f"extended bracket rank={len(extended)-extended_nulls.shape[1]}, "
              f"remaining nulls={extended_nulls.shape[1]}, "
              f"source projection={np.linalg.norm(extended_drive):.8g}")

        full_rows = np.vstack((np.column_stack((primary,beta,np.zeros_like(beta))),
                               np.eye(2*nq+4)[-2:]))
        _, spectrum, vectors = np.linalg.svd(full_rows,full_matrices=False)
        independent_rows = vectors[spectrum>1e-10]
        primary_kernel = null_space(independent_rows@extended_poisson@independent_rows.T,
                                    rcond=1e-10)
        generators = primary_kernel.T@independent_rows@extended_poisson
        secondary = generators@hamiltonian
        secondary_source = generators@drive
        tangent = null_space(independent_rows)
        preservation_rank = np.linalg.matrix_rank(secondary@tangent,tol=1e-8)
        completed = np.vstack((independent_rows,secondary))
        _, sv, basis = np.linalg.svd(completed,full_matrices=False)
        final = basis[sv>1e-8]
        final_bracket = final@extended_poisson@final.T
        rank = np.linalg.matrix_rank(final_bracket,tol=1e-8)
        print(f"Potential preservation ({label}): new rows={preservation_rank}, "
              f"source norm={np.linalg.norm(secondary_source):.8g}, "
              f"combined rows={len(final)}, bracket rank={rank}")

        next_nulls = null_space(final_bracket,rcond=1e-8)
        next_directions = next_nulls.T@final@extended_poisson
        next_rank = np.linalg.matrix_rank(
            next_directions@hamiltonian@null_space(final),tol=1e-8)
        motion = np.r_[allowed.T@common_motion,np.zeros(len(drive)-count)]
        dressed_motion = motion.copy()
        dressed_motion[np.array([nq+count+2,nq+count+5])] = area@motion[:count]
        print(f"Area-lifted common displacement ({label}): "
              f"primary defect={np.linalg.norm(independent_rows@dressed_motion):.8g}, "
              f"secondary defect={np.linalg.norm(secondary@dressed_motion):.8g}")
        print(f"Next null consistency ({label}): rank={next_rank}, "
              f"common displacement primary/secondary defect="
              f"{np.linalg.norm(independent_rows@motion):.8g}/"
              f"{np.linalg.norm(secondary@motion):.8g}")


        histories.append(check_multiplier_consistency(
            independent_rows,extended_poisson,hamiltonian,drive,dressed_motion,label))

    frame_translation = (frames[:3]+frames[3:]).T.copy()
    frame_translation[:,0] -= .6*(charges[1]-charges[4])
    frame_translation[:,2] += .6*(charges[1]-charges[4])
    transport = np.eye(len(drive))
    transport[:2*nq,:2*nq] -= frame_translation@frames[:3]
    check_frame_transport(histories,transport,extended_poisson,hamiltonian,drive)
    for tolerance in (1e-7,1e-6):
        trial = [check_multiplier_consistency(
            history[0][0],extended_poisson,hamiltonian,drive,dressed_motion,label,
            tolerance=tolerance,max_stage=11 if tolerance == 1e-6 else 3)
            for history,label in zip(histories,("average","inner"))]
        if min(map(len,trial)) < 4:
            print(f"Rank tolerance={tolerance:g}: stage three unavailable")
            continue
        left,right = trial[0][3][0],trial[1][3][0]
        print(f"Rank tolerance={tolerance:g}, stage-three counts={len(left)}/{len(right)}, "
              f"transport defect={np.linalg.norm(right@transport@null_space(left),ord=2):.8g}")
        if tolerance == 1e-6:
            check_frame_transport(trial,transport,extended_poisson,hamiltonian,drive)
            check_fourth_stage(trial,transport,extended_poisson,hamiltonian,drive)
    unfixed = np.vstack((np.column_stack((base,beta_rows[:-3],np.zeros_like(beta_rows[:-3]))),
                         np.eye(len(drive))[-2:]))
    uf = np.linalg.svd(unfixed,full_matrices=False)
    unfixed_primary = uf[2][uf[1]>1e-10]
    unfixed_history = check_multiplier_consistency(
        unfixed_primary,extended_poisson,hamiltonian,drive,dressed_motion,
        "unfixed",tolerance=1e-6,max_stage=4)
    print("Unfixed constraint counts:",[len(rows) for rows,_ in unfixed_history])
    for label,section,history in zip(("average","inner"),(common,frames[:3]),trial):
        gauge = np.pad(section,((0,0),(0,4)))
        rows = np.vstack((unfixed_history[-1][0],gauge))
        fixed_rows = history[-1][0] if len(history) < 5 else history[4][0]
        print(f"Unfixed then gauge ({label}): rank={np.linalg.matrix_rank(rows,tol=1e-6)}, "
              f"forward/reverse leak={np.linalg.norm(fixed_rows@null_space(rows,rcond=1e-6),ord=2):.8g}/"
              f"{np.linalg.norm(rows@null_space(fixed_rows),ord=2):.8g}")




    physical_flow = extended_poisson@unfixed_primary.T
    free_primary = null_space(unfixed_primary@physical_flow,rcond=1e-10)
    weak_directions = []
    weak_chains = []
    precision_chains = []
    for label,section in (("average",common),("inner",frames[:3])):
        gauge = np.pad(section,((0,0),(0,4)))
        fixing = gauge@physical_flow@free_primary
        singular = np.linalg.svd(fixing,compute_uv=False)
        print(f"Gauge preservation ({label}): singular values={singular}")
        assert np.linalg.matrix_rank(fixing,tol=1e-9) == 3
        gauge_drift = gauge@extended_poisson@np.column_stack((hamiltonian,-drive))
        correction = -np.linalg.pinv(fixing)@gauge_drift
        np.testing.assert_allclose(fixing@correction+gauge_drift,0,atol=1e-10)
        np.testing.assert_allclose(unfixed_primary@physical_flow@free_primary@correction,
                                   0,atol=1e-10)
        # Stack the gauge equations with the constraints, but do not
        # grant the gauge rows independent Hamiltonian multipliers.
        joint = np.vstack((unfixed_primary,gauge))
        _,s,basis = np.linalg.svd(joint,full_matrices=False)
        initial = basis[s>1e-10]
        result = check_multiplier_consistency(
            initial,extended_poisson,hamiltonian,drive,dressed_motion,
            f"preserved {label}",tolerance=1e-6,max_stage=8,
            multiplier_flow=physical_flow)
        if chain_digits:
            from einstein_multiplier_precision import propagate
            precision_chains.append(propagate(
                initial,extended_poisson@hamiltonian,extended_poisson@drive,
                physical_flow,chain_digits))
        if len(result)>3:
            weak_directions.append(audit_weak_direction(
                result[3],physical_flow,gauge,extended_poisson,hamiltonian,drive,label))
            if weak_directions[-1] is not None:
                weak_chains.append(check_multiplier_consistency(
                    initial,extended_poisson,hamiltonian,drive,dressed_motion,
                    f"weak pivot {label}",tolerance=1e-6,max_stage=8,
                    multiplier_flow=physical_flow,fourth_multiplier_tolerance=1e-8))
    if precision_chains:
        print(f"Multiprecision transport audit ({chain_digits} digits)")
        check_frame_transport(precision_chains,transport,extended_poisson,hamiltonian,drive,
                              stop_on_defect=False)
    if len(weak_directions) == 2 and all(item is not None for item in weak_directions):
        left,right = weak_directions
        moved = transport@left
        difference = min(np.linalg.norm(moved-right),np.linalg.norm(moved+right))
        print(f"Weak direction common-chart mismatch={difference:.8g}")
        check_frame_transport(weak_chains,transport,extended_poisson,hamiltonian,drive,
                              stop_on_defect=False)


def audit_weak_direction(stage, flow, gauge, poisson, hamiltonian, source, label):
    """Use multiprecision in the small multiplier problem, with fixed input rows."""
    import mpmath as mp

    rows,rhs = stage
    with mp.workdps(65):
        matrix = mp.matrix(rows.tolist())@mp.matrix(flow.tolist())
        left,values,right = mp.svd(matrix)
        candidates = [i for i,value in enumerate(values) if 1e-12 < value < 1e-6]
        if not candidates:
            return None
        index = candidates[0]
        singular = float(values[index])
        multiplier = np.array(right[index,:].tolist()[0],dtype=float)
        left_vector = np.array(left[:,index].tolist(),dtype=float).ravel()
    direction = flow@multiplier
    derivative = np.array([[0.,np.pi],[-np.pi,0.]])
    drift = rows@poisson@hamiltonian
    # Test whether the weak pivot really has a consistency obligation on
    # the stage-three surface, including its source-dependent offset.
    tangent = null_space(rows)
    drive = np.column_stack((rows@poisson@source,np.zeros(len(rows))))
    residual = left_vector@drift@tangent
    affine = left_vector@(drive+rhs@derivative-drift@rows.T@rhs)
    print(f"Weak fourth-stage ({label}, 65 digits): singular={singular:.9g}, "
          f"gauge variation={np.linalg.norm(gauge@direction):.8g}, "
          f"tangent forcing={np.linalg.norm(residual):.8g}, "
          f"affine forcing={np.linalg.norm(affine):.8g}")
    return direction


def check_fourth_stage(histories, transport, poisson, hamiltonian, source):
    """Compare multiplier elimination on the same third-stage tangent."""
    left = null_space(histories[0][3][0])
    lifts = (left,transport@left)
    dominant_rows = []
    for (history,lift,label) in zip(histories,lifts,("average","inner")):
        p, rows = history[0][0],history[3][0]
        flow = poisson@p.T
        # Orthogonalize the row and multiplier spaces before taking ranks.
        # Arbitrary row rescaling cannot change these subspaces.
        spectra = []
        for scaling in (np.ones(len(rows)),np.geomspace(.01,100,len(rows))):
            row_basis = np.linalg.qr((scaling[:,None]*rows).T,mode="reduced")[0].T
            matrix = row_basis@flow
            left_svd,values,_ = np.linalg.svd(matrix,full_matrices=True)
            rank = np.count_nonzero(values>1e-6)
            residual = left_svd[:,rank:].T@row_basis@poisson@hamiltonian@lift
            new_values = np.linalg.svd(residual,compute_uv=False)
            spectra.append((values,new_values))
        for first,second in zip(*spectra):
            np.testing.assert_allclose(first,second,atol=1e-8,rtol=1e-8)
        values,new_values = spectra[0]
        _,_,right_vectors = np.linalg.svd(residual,full_matrices=False)
        dominant_rows.append(right_vectors[0])
        print(f"Common-chart fourth stage ({label}): multiplier tail={values[-5:]}, "
              f"new-row head={new_values[:5]}")
    first,second = dominant_rows
    print(f"Common-chart fourth row mismatch={min(np.linalg.norm(first-second),np.linalg.norm(first+second)):.8g}")

def check_frame_transport(histories, transport, poisson, hamiltonian, source, *, stop_on_defect=True):
    print(f"Frame transport Hamiltonian/source defects="
          f"{np.linalg.norm(transport.T@hamiltonian@transport-hamiltonian):.8g}/"
          f"{np.linalg.norm(transport.T@source-source):.8g}")
    primary_left, primary_right = (history[0][0] for history in histories)
    def tangent_multiplier_flow(primary):
        flow = poisson@primary.T
        return flow@null_space(primary@flow,rcond=1e-9)
    moved_flow = transport@tangent_multiplier_flow(primary_left)
    inner_flow = tangent_multiplier_flow(primary_right)
    missed_flow = null_space(inner_flow.T).T@moved_flow
    print(f"Transported tangent primary flows={moved_flow.shape[1]}, "
          f"relative span defect={np.linalg.norm(missed_flow)/np.linalg.norm(moved_flow):.8g}")
    for stage,((rows,rhs),(other,other_rhs)) in enumerate(zip(*histories)):
        tangent = null_space(rows)
        moved = transport@tangent
        symplectic = np.linalg.norm(moved.T@poisson@moved-tangent.T@poisson@tangent)
        defects = np.linalg.norm(other@moved,axis=1)
        affine = np.linalg.norm(other@transport@rows.T@rhs-other_rhs)
        print(f"Frame transport stage={stage}, row defect={max(defects):.8g}, "
              f"affine defect={affine:.8g}, symplectic defect={symplectic:.8g}")
        if stage == 0:
            intersection = null_space(other)
            chart_map = intersection.T@moved
            print(f"Transport tangent map min singular="
                  f"{np.linalg.svd(chart_map,compute_uv=False)[-1]:.8g}, "
                  f"H norm={np.linalg.norm(hamiltonian):.8g}")
            for name,lift in (("average",tangent),("transported",moved),
                              ("inner",null_space(other))):
                intrinsic = null_space(lift.T@poisson@lift,rcond=1e-9)
                values = np.linalg.svd(intrinsic.T@lift.T@hamiltonian@lift,
                                       compute_uv=False)
                print(f"Intrinsic first preservation ({name}): {values}")
        if max(defects)>1e-7 and stop_on_defect:
            index = np.argmax(defects)
            print(f"First mismatched stage={stage}, strongest normalized row={index+1}")
            break


def check_multiplier_consistency(primary, poisson, hamiltonian, source, motion, label, *, tolerance=1e-8, max_stage=11, multiplier_flow=None, fourth_multiplier_tolerance=None):
    """Preserve the constraints with only primary multipliers in the flow."""
    constraints = primary.copy()
    rhs = np.zeros((len(primary),2))
    # Columns refer to sin(pi t) and cos(pi t), for unit elapsed time.
    derivative = np.array([[0.,np.pi],[-np.pi,0.]])
    flow = poisson@hamiltonian
    source_flow = poisson@source
    primary_flow = poisson@primary.T if multiplier_flow is None else multiplier_flow
    history = [(constraints,rhs)]
    for stage in range(1,max_stage+1):
        multiplier_matrix = constraints@primary_flow
        u,singular,_ = np.linalg.svd(multiplier_matrix,full_matrices=True)
        pivot_tolerance = (fourth_multiplier_tolerance
                           if stage == 4 and fourth_multiplier_tolerance is not None
                           else tolerance)
        multiplier_rank = np.count_nonzero(singular>pivot_tolerance)
        compatibility = u[:,multiplier_rank:].T
        rows = compatibility@constraints@flow
        forcing = compatibility@(np.column_stack((constraints@source_flow,
                                                   np.zeros(len(constraints))))
                                  +rhs@derivative)
        # Remove equations already implied by the accumulated affine rows.
        components = rows@constraints.T
        residual = rows-components@constraints
        forcing -= components@rhs
        u,singular,vh = np.linalg.svd(residual,full_matrices=True)
        added = np.count_nonzero(singular>tolerance)
        if stage == 3:
            print(f"Stage-three residual singular values ({label}, tol={tolerance:g}):",
                  np.array2string(singular[:6],precision=4))
        mismatch = np.linalg.norm(u[:,added:].T@forcing)
        print(f"Primary multipliers ({label}, stage {stage}): "
              f"fixed={multiplier_rank}, new={added}, "
              f"source compatibility defect={mismatch:.8g}")
        if mismatch > 1e-6 or added == 0:
            break
        constraints = np.vstack((constraints,vh[:added]))
        rhs = np.vstack((rhs,(u[:,:added].T@forcing)/singular[:added,None]))
        history.append((constraints,rhs))
        if stage <= 3:
            nq = (len(motion)-4)//2
            # Fix the metric and frame configuration at the temporal end.
            # The shared shift and the momenta remain integration variables.
            endpoint_map = constraints[:,nq:]
            endpoint_residual = null_space(endpoint_map.T).T@rhs[:,1]
            print(f"Stage {stage} common displacement defect="
                  f"{np.linalg.norm(constraints@motion):.8g}, "
                  f"flat endpoint affine defect={np.linalg.norm(endpoint_residual):.8g}")
    bracket = constraints@poisson@constraints.T
    bracket_rank = np.linalg.matrix_rank(bracket,tol=1e-8)
    free = null_space(constraints@primary_flow,rcond=1e-8)
    free_flow = primary_flow@free
    print(f"Accumulated ({label}): rows={len(constraints)}, bracket rank={bracket_rank}, "
          f"free primary flow rank={np.linalg.matrix_rank(free_flow,tol=1e-8)}, "
          f"common displacement defect={np.linalg.norm(constraints@motion):.8g}, "
          f"endpoint affine norm={np.linalg.norm(rhs[:,1]):.8g}")

    return history


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, nargs="+", default=[2,4,8])
    parser.add_argument("--compensated", action="store_true")
    parser.add_argument("--chain-digits", type=int, default=0)
    parser.add_argument("--gram-digits", type=int, default=0)
    args = parser.parse_args()
    for cells in args.cells:
        check(cells,compensated=args.compensated,chain_digits=args.chain_digits,
              gram_digits=args.gram_digits)
