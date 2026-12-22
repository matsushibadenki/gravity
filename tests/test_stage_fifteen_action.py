import mpmath as mp

from einstein_stage_fifteen_action import terms_at_node
from einstein_stage_fifteen_action_compare import budget
from einstein_stage_fifteen_action_replay import load_local_checkpoint, save_local_checkpoint
from einstein_stage_fifteen_sampled_action import barycentric_weights


def test_shift_terms_match_the_regional_legendre_hessian():
    with mp.workdps(42):
        mass = mp.matrix([[1, 2], [2, -1]])
        inv = mp.matrix([[3, 1], [1, 2]])/4
        shift = mp.matrix([1, -2])
        cross = -mass*shift
        # Keep a separate global shift response, as in the constrained ADM link.
        global_cross = mp.matrix([3, 1])
        response = inv*global_cross
        test = mp.matrix([2, -1, 3])
        state = mp.matrix([4, 3, -1])
        pslots = slice(0,2)
        velocities = inv*mp.matrix([[test[0],state[0]],[test[1],state[1]]])
        sigma = mp.matrix([[test[2],state[2]]])
        # The general regional block is linear in the region's mass and cross forms.
        hessian = mp.zeros(3)
        hessian[pslots,pslots] = inv*mass*inv
        hessian[pslots,2:3] = -inv*cross
        hessian[2:3,pslots] = (-inv*cross).T
        hessian[2,2] = (cross.T*response-shift.T*mass*shift)[0]
        expected = (test.T*hessian*state)[0]
        v,u,w = (mp.zeros(6,2) for _ in range(3))
        # At r=1, the (b,d) components carry a Euclidean angular weight 3/10.
        bscale = mp.sqrt(mp.mpf(10)/3)
        # The local off-diagonal embedding of a symmetric form can have indefinite sign.
        # Test the kinetic and shift expressions on each eigendirection with its sign.
        values, basis = mp.eigsy(mass)
        measured = mp.mpf(0)
        for i, eigenvalue in enumerate(values):
            row = bscale*mp.sqrt(abs(eigenvalue))*basis[:,i:i+1].T
            v[1,:],u[1,:],w[1,:] = row*velocities,row*shift*sigma,row*response*sigma
            spatial,kinetic,shift_term = terms_at_node(mp.zeros(6,2),v,u,w,mp.mpf(1))
            assert not spatial[0]
            measured += mp.sign(eigenvalue)*(kinetic+shift_term)[0]
        assert mp.almosteq(measured,expected)


def test_deterministic_cancellation_budget_keeps_sign():
    net = budget((mp.matrix([3,4]),mp.matrix([-6,-8])))
    assert net['cosine']=='-1.0'
    assert mp.almosteq(mp.mpf(net['surviving_fraction']),mp.mpf(1)/3)


def test_local_replay_preserves_matrix_precision(tmp_path):
    path = tmp_path/'regional-action.pkl'
    with mp.workdps(52):
        original = mp.matrix([[+mp.pi,1],[0,mp.sqrt(2)]])
        save_local_checkpoint(path,{'matrix':original})
    restored = load_local_checkpoint(path)['matrix']
    assert restored[0,0]._mpf_ == original[0,0]._mpf_
    assert restored[1,1]._mpf_ == original[1,1]._mpf_


def test_reconstructed_jet_matches_a_polynomial_at_nodes_and_seam():
    with mp.workdps(42):
        nodes = list(map(mp.mpf,('-0.8','-0.1','0.5','0.9')))
        barycentric = [1/mp.fprod(x-y for j,y in enumerate(nodes) if i!=j)
                       for i,x in enumerate(nodes)]
        for x in (*nodes,mp.mpf('1')):
            values,derivatives = barycentric_weights(nodes,barycentric,x,mp.eps)
            assert mp.almosteq(mp.fdot(values,[y**3 for y in nodes]),x**3)
            assert mp.almosteq(mp.fdot(derivatives,[y**3 for y in nodes]),3*x*x)
