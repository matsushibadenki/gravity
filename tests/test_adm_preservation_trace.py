import mpmath as mp

from einstein_compact_link_precision import common_tangent_trace, product, trace_preservation_row


def test_preservation_trace_resolves_multipliers_and_inherited_rows():
    with mp.workdps(45):
        eye = mp.eye(4)
        rows = eye[:3,:]
        state = mp.matrix([1,0,0,1])
        flow = mp.matrix([1,1,0,0])
        resolved = mp.matrix([[1,1,0]])/mp.sqrt(2)
        bulk = mp.matrix([[3,0,0,4],[0,0,0,-2],[0,0,0,3],[0,0,0,0]])
        boundary = mp.matrix([[0,0,0,-3],[0,0,0,1],[0,0,0,-1],[0,0,0,0]])
        derivative = product(rows,bulk+boundary)
        remainder = derivative-product(resolved.T,product(resolved,derivative))
        remainder -= product(product(remainder,rows.T),rows)

        trace, common = trace_preservation_row(
            rows,[rows[:2,:],rows],resolved,remainder,-eye[3:,:],derivative,state,flow,
            (('bulk',bulk),('boundary',boundary)),eye,eye)

        root = mp.sqrt(6)
        assert mp.norm(common['raw']-root*eye[3:,:]) < mp.mpf('1e-42')
        assert mp.almosteq(mp.mpf(trace['raw_norm']),root,rel_eps=mp.mpf('1e-15'))
        assert mp.almosteq(mp.mpf(trace['terms']['bulk']['signed']),12/root,rel_eps=mp.mpf('1e-15'))
        assert mp.almosteq(mp.mpf(trace['terms']['boundary']['signed']),-6/root,rel_eps=mp.mpf('1e-15'))
        assert mp.almosteq(mp.mpf(trace['ancestors'][1]['signed']),4/root,rel_eps=mp.mpf('1e-15'))
        for key in ('flow_defect','reconstruction_defect','alignment_defect','ancestor_defect'):
            assert mp.mpf(trace[key]) < mp.mpf('1e-42')


def test_tangent_comparison_removes_inherited_components_and_a_common_row_scale():
    eye = mp.eye(3)
    average = {'raw':mp.matrix([[1,2,3]]),'boundary':mp.matrix([[0,1,1]])}
    inner = {'raw':mp.matrix([[2,6,6]]),'boundary':mp.matrix([[3,0,2]])}
    result = common_tangent_trace(average,inner,eye[:1,:],eye[1:2,:],eye,mp.mpf('1e-10'))
    assert result['tangent_dimension'] == 1
    assert list(map(float,result['scales'])) == [3.,6.]
    assert set(map(float,result['defects'].values())) == {0.}
