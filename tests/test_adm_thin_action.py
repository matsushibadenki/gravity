from types import SimpleNamespace

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_adm_thin_action import adm_action_vectors
from einstein_compact_lapse_stage_eleven import affine_breakdown


def test_thin_action_reconstructs_dense_bulk_shift_corner_and_seam_terms():
    with mp.workdps(42):
        faces = [SimpleNamespace(mass=mp.matrix([[3,1],[1,2]]),spatial=mp.matrix([[1,2],[2,3]]),
                                 trace=mp.matrix([[1,2]]),embedding=mp.matrix([[3,1]]),
                                 shift=mp.matrix([[1,2],[2,3]])),
                 SimpleNamespace(mass=mp.matrix([[4,1],[1,5]]),spatial=mp.matrix([[2,1],[1,4]]),
                                 trace=mp.matrix([[2,1]]),embedding=mp.matrix([[1,5]]),
                                 shift=mp.matrix([[0,1],[2,1]]))]
        k = mp.mpf('.1')
        mass,spatial,crosses = [],[],[]
        shift_seed = mp.zeros(2)
        for face,sign in zip(faces,(1,-1)):
            mass.append(adm.with_corner(face.mass,-k*sign*face.trace/2,-4*k*sign))
            spatial.append(adm.with_corner(face.spatial,face.embedding,-12*k*sign))
            crosses.append(adm.stack(-face.mass*face.shift,k*sign*mp.matrix([[-2,-6]])))
            shift_seed += face.shift.T*face.mass*face.shift
        rotation = mp.eye(6)
        rotation[2,2] = rotation[5,5] = mp.mpf(3)/5
        rotation[2,5] = -mp.mpf(4)/5
        rotation[5,2] = mp.mpf(4)/5
        tangent = rotation[:,:5]
        mixed = tangent.T*adm.stack(*crosses)
        inverse = (tangent.T*adm.diagonal(*mass)*tangent)**-1
        q,nq,shifts = 5,11,2
        n = 2*(nq+shifts)
        p_slots = slice(nq,nq+q)
        shift_slots = slice(2*nq,2*nq+shifts)
        dense = dict(adm.action_drifts(faces,tangent,tangent*inverse,mass,spatial,crosses,inverse,
                                     mixed,shift_seed,n,nq,shifts,p_slots,shift_slots))
        raw = mp.matrix([[mp.mpf(i+1)/7 for i in range(n)]])
        null = mp.matrix([mp.mpf(i+2)/13 if i<q else 0 for i in range(n)])
        seam = -null*raw/2
        link = SimpleNamespace(identity=mp.eye(n),master_momentum_rows=mp.zeros(0,q),charge_start=nq+q,
                               comparison_geometry=(None,tangent),null_velocity=null,raw_primary=raw,
                               null_primary_response=mp.matrix([[2]]),
                               hamiltonian_drift=sum(dense.values(),seam.copy()))
        state = mp.matrix([[mp.mpf(i-j)/17 for j in range(3)] for i in range(n)])
        result,rank = adm_action_vectors(link,faces,state,mp.mpf('1e-12'))

        assert rank == 1
        assert mp.norm(result['seam_null_velocity']-seam*state) < mp.mpf('1e-36')
        for sector in ('bulk','corner'):
            for term in ('spatial','kinetic'):
                block = result[f'inner_{sector}_{term}']+result[f'outer_{sector}_{term}']
                original = 'boundary' if sector == 'corner' else sector
                assert mp.norm(block-dense[f'{original}_{term}']*state) < mp.mpf('1e-36')
        assert mp.norm(result['bulk_shift']-dense['bulk_shift']*state) < mp.mpf('1e-36')
        assert mp.norm(result['corner_shift']-dense['boundary_shift']*state) < mp.mpf('1e-36')


def test_affine_budget_retains_each_prior_rows_signed_offset():
    primary = mp.eye(3)[:1,:]
    first = SimpleNamespace(inherited=primary,new=mp.eye(3)[1:2,:])
    final = SimpleNamespace(inherited=mp.eye(3)[:2,:],offsets=mp.matrix([2,1]))
    frame = SimpleNamespace(drift=mp.matrix([[1,2,3],[0,0,0],[0,0,0]]))

    report = affine_breakdown(frame,[first,final],primary,mp.matrix([4,5,6]),mp.matrix([[22]]))

    assert list(map(mp.mpf,report['unprojected_drive'])) == [32]
    assert list(map(mp.mpf,report['inherited_subtractions']['primary'])) == [-2]
    assert list(map(mp.mpf,report['inherited_subtractions']['stage_1'])) == [-8]
    assert list(map(mp.mpf,report['reconstruction'])) == [0]
