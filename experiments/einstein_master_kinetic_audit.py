"""Separate weak momentum-constraint defects from the ADM kinetic-rate defect."""

import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_admitted_master_replay import ADMISSION_STAGE, NATIVE_ORDER, QUADRATURES, settings
from einstein_compact_lapse_refinement import FROZEN_REFERENCE, write_report
from einstein_junction_multiplier_modes import GAUGES, PHASE_COLUMNS, as_report, horizontal, mul, norms
from einstein_junction_radial_norm import ANGULAR_WEIGHTS, gauss_nodes
from einstein_master_weak_moments import INTERVAL, probe_jets, signed_moments, weighted_forms
from einstein_stage_fifteen_fixed_state import weighted_face_fields, transpose_face_transfer
from einstein_stage_fifteen_nested import AVAILABLE_PANELS, CHARTS, load, radial_cuts, read_frozen_phase


REPLAY = FROZEN_REFERENCE.with_name('adm-admitted-master-replay.json')
PORTABLE_PANELS = 16
PROBE_COUNT = 8


def dewitt_velocity(weighted_momentum):
    """Apply the pointwise inverse of the production DeWitt form."""
    count, unpaired = divmod(weighted_momentum.rows, len(ANGULAR_WEIGHTS))
    if unpaired:
        raise ValueError('Expected four weighted tensor components')
    a,b,c,d = (weighted_momentum[i*count:(i+1)*count,:] for i in range(4))
    root = mp.sqrt(ANGULAR_WEIGHTS[2])
    return adm.stack(16*a-(32/root)*c,32*b,-16*root*a,32*d)


def momentum_constraint_duals(cuts, order, count):
    """Integrate the two momentum constraints against the master-probe smearings."""
    rule = adm.radial_rule(cuts,*gauss_nodes(order,mp.mp.prec))
    radial,tangential = (mp.zeros(len(rule),4*count) for _ in range(2))
    lo,hi = map(adm.scalar,INTERVAL)
    evaluate = probe_jets(count)
    for i,(r,w) in enumerate(rule):
        if not lo < r < hi:
            continue
        phi,dphi,ddphi,_ = (mp.matrix([jet]) for jet in evaluate((r-lo)/(hi-lo)))
        # Integrate f a' and g b' by parts. The compact smearings vanish at both ends.
        f = -r**3*dphi-r*r*phi
        df = -r**3*ddphi-4*r*r*dphi-2*r*phi
        g = 6*r*r*phi
        dg = 6*r*r*dphi+12*r*phi
        radial_factors = (-df+2*f/r,-6*f/r,-2*f/r,mp.zeros(1,count))
        tangential_factors = (mp.zeros(1,count),-dg+3*g/r,g/r,-2*g/r)
        for k,angular in enumerate(ANGULAR_WEIGHTS):
            scale = w/(r*mp.sqrt(mp.mpf('.8')*angular*w))
            columns = slice(k*count,(k+1)*count)
            radial[i,columns] = scale*radial_factors[k]
            tangential[i,columns] = scale*tangential_factors[k]
    return radial,tangential


def probe_whitener(gram, prefix):
    """Keep the original probes fixed while orthogonalizing the held-out probes."""
    if prefix is None:
        return adm.whitener(gram)
    active = adm.whitener(gram[:prefix,:prefix])
    tail = gram.cols-prefix
    cross = mul(active,mul(active.T,gram[:prefix,prefix:]))
    complement = adm.stack(-cross,mp.eye(tail))
    later = mul(complement,adm.whitener(mul(complement.T,mul(gram,complement))))
    return horizontal(adm.stack(active,mp.zeros(tail,prefix)),later)


def continuum_rates(weighted_momentum, cuts, native_order, order, count=PROBE_COUNT, *, prefix=None):
    """Read the continuum velocity and the independently integrated constraints."""
    master_forms,gram = weighted_forms(cuts,order,count)
    radial,tangential = momentum_constraint_duals(cuts,order,count)
    whitening = probe_whitener(gram,prefix).T

    def integrate(form, fields):
        dual = transpose_face_transfer(form,cuts,cuts,native_order,order)
        return mul(whitening,mul(dual.T,fields))

    factor = mp.mpf(8)/3
    return dict(momentum_pullback=factor*integrate(master_forms[1],weighted_momentum),
                dewitt=integrate(master_forms[0],dewitt_velocity(weighted_momentum)),
                radial_constraint=-factor*integrate(radial,weighted_momentum),
                tangential_constraint=-factor*integrate(tangential,weighted_momentum))


def adjoint_representation(samplers, lift, cuts):
    """Measure the representation of the compact kinetic adjoint in the portable chart."""
    forms,gram = weighted_forms(cuts,NATIVE_ORDER,PROBE_COUNT)
    probe_dual = transpose_face_transfer(forms[0],cuts,cuts,NATIVE_ORDER,NATIVE_ORDER)
    dual = mul(probe_dual,adm.whitener(gram))
    target = dewitt_velocity(dual)
    inner,outer = samplers
    face_coefficients = mul(inner.T,target)
    face_remainder = target-mul(inner,face_coefficients)
    raw = adm.stack(face_coefficients,mp.zeros(outer.cols+2,target.cols))
    restricted = mul(lift.T,raw)
    lapse_remainder = raw-mul(lift,restricted)
    def relative(remainder):
        return [as_report(mp.norm(remainder[:,i])/mp.norm(target[:,i])) for i in range(target.cols)]

    return dict(adjoint_norm=norms(target),outside_face_tensor_space=relative(face_remainder),
                removed_by_lapse_pullback=relative(lapse_remainder))


def native_duals(cuts, count):
    forms,gram = weighted_forms(cuts,NATIVE_ORDER,count)
    radial,tangential = momentum_constraint_duals(cuts,NATIVE_ORDER,count)
    whitening = adm.whitener(gram)

    def dual(form):
        return mul(transpose_face_transfer(form,cuts,cuts,NATIVE_ORDER,NATIVE_ORDER),whitening)

    radial,tangential,momentum = (dual(form) for form in (radial,tangential,forms[1]))
    return -mp.mpf(8)/3*horizontal(radial,tangential),momentum


def combined_constraint_norm(values, first, last):
    radial = values['radial_constraint'][first:last,:]
    tangential = values['tangential_constraint'][first:last,:]
    return dict(radial=norms(radial),tangential=norms(tangential),
                joint=norms(adm.stack(radial,tangential)),sum=norms(radial+tangential))


def compact_pairing_trials(metric, cuts):
    """Allow the canonical pairing to be controlled by independent compact tensor directions."""
    lo,hi = map(adm.scalar,INTERVAL)
    rule = adm.radial_rule(cuts,*gauss_nodes(NATIVE_ORDER,mp.mp.prec))
    bump = []
    for r,_ in rule:
        x = (r-lo)/(hi-lo)
        bump.append((4*x*(1-x))**4 if 0 < x < 1 else mp.mpf(0))
    result = mp.zeros(metric.rows,metric.cols)
    for i,value in enumerate(bump*len(ANGULAR_WEIGHTS)):
        if value:
            result[i,:] = value*metric[i,:]
    return result


def compact_momentum_control(metric, momentum, samplers, lift, cuts, tolerance, *, add_pairings):
    """Find a compact correction, preserving the master moments and bulk pairing."""
    # Use the original moment locks even when the fitted constraint family grows.
    count = PROBE_COUNT
    constraints,pullback = native_duals(cuts,count)
    cutoff = mp.mpf('1e-12')
    trial = horizontal(constraints,pullback)
    if add_pairings:
        trial = horizontal(trial,compact_pairing_trials(metric,cuts))
    basis = adm.row_span(trial.T,cutoff)[0].T
    locks = mul(adm.stack(pullback.T,metric.T),basis)
    locked = adm.row_span(locks,cutoff)[0]
    allowed = mul(basis,adm.complement(locked))
    response = mul(constraints.T,allowed)
    correction,rnk = adm.fit_null_seam(response,-mul(constraints.T,momentum),cutoff)
    delta = mul(allowed,correction)
    lock_error = norms(mul(adm.stack(pullback.T,metric.T),delta))
    if max(map(mp.mpf,lock_error)) > tolerance:
        raise ArithmeticError('The compact momentum trial changed the original physical locks')

    inner,outer = samplers
    coefficients = mul(inner.T,delta)
    phase_delta = adm.stack(coefficients,mp.zeros(outer.cols+2,delta.cols))
    outside_face = norms(delta-mul(inner,coefficients))
    outside_lapse = norms(phase_delta-mul(lift,mul(lift.T,phase_delta)))
    comparisons = {}
    for order in (32,40):
        before = continuum_rates(momentum,cuts,NATIVE_ORDER,order,count=count+4,prefix=count)
        after = continuum_rates(momentum+delta,cuts,NATIVE_ORDER,order,count=count+4,prefix=count)
        comparisons[order] = {
            'fitted': {label:combined_constraint_norm(values,0,count)
                       for label,values in (('before',before),('after',after))},
            'held_out': {label:combined_constraint_norm(values,count,count+4)
                         for label,values in (('before',before),('after',after))}}
    return dict(columns=('smooth_p','even_p'),basis_rank=basis.cols,lock_rank=locked.rows,rank=rnk,
                initial_momentum=norms(momentum),correction_norm=norms(delta),locks=lock_error,
                outside_face_tensor_space=outside_face,removed_by_lapse_pullback=outside_lapse,
                validation=comparisons)


def signed_budget(defect, components):
    """Measure the signed projection of each component onto the total defect."""
    squared = [mp.fdot(defect[:,i],defect[:,i]) for i in range(defect.cols)]
    return {name:dict(moments=signed_moments(value),norm=norms(value),
                      signed_fraction=[as_report(mp.fdot(value[:,i],defect[:,i])/length)
                                       if length else None for i,length in enumerate(squared)])
            for name,value in components.items()}


def archived_comparison(record, order, common):
    """Use the preserved gauge replay as the discrete side of the comparison."""
    if not record['passes_stage_14']:
        raise ValueError('The archived velocity does not pass the fixed-state gate')
    weak = record['weak_master'][str(order)]['psi']
    actual = mp.matrix(weak['measured_moments'])
    expected = mp.matrix(weak['expected_moments'])
    defect = actual-expected
    components = dict(discrete_minus_dewitt=actual-common['dewitt'],
                      radial_constraint=common['radial_constraint'],
                      tangential_constraint=common['tangential_constraint'],
                      common_minus_archived_pullback=common['momentum_pullback']-expected)
    reconstruction = sum(components.values(),mp.zeros(defect.rows,defect.cols))
    # The original archive stores norms of the small non-kinetic velocity terms.
    budget = record['metric_rate_budget'][str(order)]['terms']
    other = [as_report(mp.fsum(mp.mpf(term['norm'][i]) for name,term in budget.items()
                              if name != 'kinetic_momentum')) for i in range(defect.cols)]
    return dict(defect=norms(defect),components=signed_budget(defect,components),
                reconstruction=norms(reconstruction-defect),nonkinetic_upper_bound=other,
                stage_15=record['stages']['15']['residual'],stage_16=record['stages']['16']['residual'])


def audit(geometry, archive):
    samplers,lift,size,_ = load(geometry)
    q = lift.cols
    source = SimpleNamespace(comparison_geometry=(samplers,lift),charge_start=2*q+6,
                             master_momentum_rows=SimpleNamespace(cols=q),identity=SimpleNamespace(rows=size))
    phase = read_frozen_phase(FROZEN_REFERENCE,AVAILABLE_PANELS,CHARTS)
    inner = next(weighted_face_fields(source,phase))
    momentum = inner[:,phase.cols:]
    reference,_,tolerance = settings(128)
    keys = dict(half_width=str(adm.HALF_WIDTH),working_digits=mp.mp.dps,
                action_quadrature=NATIVE_ORDER,initial_charges=reference['charge_reference'],
                admission_stage=ADMISSION_STAGE,phase_columns=list(PHASE_COLUMNS),
                probe_interval=list(map(str,INTERVAL)))
    if not archive['same_physical_data_within_tolerance']:
        raise ValueError('The archived charts did not pass their common-state test')
    if any(archive[key] != value for key,value in keys.items()):
        raise ValueError('The replay uses different physical data or master probes')
    cuts = radial_cuts(PORTABLE_PANELS,reference['boundary_panels'],True)
    orders = (*QUADRATURES,40)
    common = {order:continuum_rates(momentum,cuts,NATIVE_ORDER,order) for order in orders}
    errors = {}
    for order,values in common.items():
        identity = values['dewitt']-values['momentum_pullback']-values['radial_constraint']-values['tangential_constraint']
        if mp.norm(identity) > mp.mpf('1e-38'):
            raise ArithmeticError('The independently integrated continuum identity failed')
        errors[order] = dict(identity=norms(identity),refined_order={
            name:norms(value-common[40][name]) for name,value in values.items()})
    controls = {name:compact_momentum_control(inner[:,:phase.cols],horizontal(momentum[:,1],momentum[:,3]),
                                              samplers,lift,cuts,tolerance,add_pairings=additional)
                for name,additional in (('constraint_and_master',False),('compact_pairing',True))}
    return dict(**keys,tolerance=as_report(tolerance),portable_panels=PORTABLE_PANELS,
                probe_count=PROBE_COUNT,adjoint=adjoint_representation(samplers,lift,cuts),
                compact_controls=controls,
                continuum={order:{name:signed_moments(value) for name,value in rates.items()}
                                                  for order,rates in common.items()},
                quadrature_checks=errors,replay={
                    mesh:{gauge:{order:archived_comparison(gauges[gauge],order,common[order])
                                 for order in QUADRATURES} for gauge in GAUGES}
                    for mesh,gauges in archive['meshes'].items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--geometry',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with mp.workdps(52),adm.certified_ball_products():
        write_report(args.output,audit(args.geometry,json.loads(REPLAY.read_text())))


if __name__ == '__main__':
    main()
