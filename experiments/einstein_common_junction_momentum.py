"""Trace affine momentum compatibility on the common ADM junction chart."""

import argparse
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import mpmath as mp

import einstein_compact_link_precision as adm
from einstein_coupled_junction import (
    VARIANTS, embed_junction, extend_joint_span, fit_affine_rows, momentum_covectors, prepare_gauge,
)
from einstein_junction_multiplier_modes import (
    GAUGES, PHASE_COLUMNS, REFERENCE, as_report, assemble_fixed_link, horizontal, master_components,
    mul, norms, orthogonal_columns, packet_tangency, project_off, replay_report,
)


def common_blocks(base, fine, old, new, embed, normals):
    """Pull both chains back to the same native phase coordinates."""
    coarse = base.pull
    refined = mul(fine.pull,embed)
    seed = mul(base.push,base.phase)
    q,p = master_components(base.link,seed)
    q_basis = orthogonal_columns(horizontal(q[:,0],q[:,2]))
    positions = mul(q_basis.T,base.link.master_field)
    coarse_moments = momentum_covectors(base.link)
    fine_moments = mul(momentum_covectors(fine.link),embed)
    fixed = [
        ('common_lapse',normals,mp.zeros(normals.rows,seed.cols)),
        ('coarse_endpoints',mul(base.endpoint_rows,coarse),base.endpoint_values),
        ('refined_endpoints',mul(fine.endpoint_rows,refined),fine.endpoint_values),
        ('master_displacement',positions,mul(positions,seed)),
        ('coarse_momentum',coarse_moments,p),
        ('refined_momentum',fine_moments,p),
    ]
    stages = [('primary',[
        ('coarse_primary',mul(old[0].inherited,coarse),old[0].offsets),
        ('refined_primary',mul(new[0].inherited,refined),new[0].offsets),
    ])]
    for i,(a,b) in enumerate(zip(old[:-1],new[:-1]),1):
        name = f'stage_{i}'
        stages.append((name,[
            (f'coarse_{name}',mul(a.new,coarse),a.new_offsets),
            (f'refined_{name}',mul(b.new,refined),b.new_offsets),
        ]))
    sixth = [(mul(old[-1].new,coarse),old[-1].new_offsets),
             (mul(new[-1].new,refined),new[-1].new_offsets)]
    return seed,fixed,stages,sixth


def stack_blocks(blocks):
    active = [(m,rhs) for _,m,rhs in blocks if m.rows]
    if active:
        return adm.stack(*(m for m,_ in active)),adm.stack(*(rhs for _,rhs in active))
    return mp.zeros(0,blocks[0][1].cols),mp.zeros(0,blocks[0][2].cols)


def block_residuals(blocks, residual):
    start = 0
    result = {}
    for name,rows,_ in blocks:
        end = start+rows.rows
        result[name] = norms(residual[start:end,:])
        start = end
    return result


def compatibility_witness(rows, shifted_targets, residual, blocks):
    """Measure the source contraction of each group in the same left witness."""
    witness = mp.matrix(residual.rows,residual.cols)
    for i in range(residual.cols):
        magnitude = mp.norm(residual[:,i])
        if magnitude:
            witness[:,i] = residual[:,i]/magnitude
    groups = {}
    start = 0
    for name,matrix,_ in blocks:
        stop = start+matrix.rows
        groups[name] = [as_report(-mp.fdot(witness[start:stop,i],shifted_targets[start:stop,i]))
                        for i in range(residual.cols)]
        start = stop
    return dict(full_left_check=norms(mul(rows.T,witness)),source_by_group=groups)


def rank_sweep(blocks, seed, cutoffs, stage6):
    """Hold the original equations fixed while resolving additional directions."""
    rows,rhs = stack_blocks(blocks)
    span,discarded,retained = adm.row_span(rows,cutoffs[0])
    results = {}
    last = None
    for i,cutoff in enumerate(cutoffs):
        if i and discarded < cutoff:
            results[as_report(cutoff)] = last
            continue
        if i:
            span,(discarded,retained) = extend_joint_span(span,rows,cutoff)
        state,residual = fit_affine_rows(rows,rhs,span,seed)
        left_check = mul(mul(rows,span.T).T,residual)
        last = dict(
            rank=span.rows, rank_bounds=[as_report(discarded),as_report(retained)],
            correction=norms(state-seed), residual=norms(residual),
            left_check=norms(left_check), groups=block_residuals(blocks,residual),
            witness=compatibility_witness(rows,rhs-mul(rows,seed),residual,blocks),
            stage6=[norms(mul(matrix,state)-targets) for matrix,targets in stage6],
        )
        results[as_report(cutoff)] = last
        print(f'  cutoff {as_report(cutoff)}, rank {span.rows}, residual {norms(residual)}',flush=True)
    return results


def preserve_in_order(seed, fixed, stages, cutoff):
    """Keep the master data and earlier resolved rows while testing each new block."""
    lock,rhs = stack_blocks(fixed)
    locked,discarded,retained = adm.row_span(lock,cutoff)
    state,residual = fit_affine_rows(lock,rhs,locked,seed)
    results = {'fixed':dict(rank=locked.rows, residual=norms(residual),
                            rank_bounds=[as_report(discarded),as_report(retained)])}
    for stage,blocks in stages:
        rows,targets = stack_blocks(blocks)
        projected = project_off(locked,rows.T).T
        new,discarded,retained = adm.row_span(projected,cutoff)
        if new.rows:
            new = orthogonal_columns(project_off(locked,new.T)).T
        state,defect = fit_affine_rows(rows,targets,new,state)
        results[stage] = dict(
            added=new.rows, rank_bounds=[as_report(discarded),as_report(retained)],
            residual=norms(defect), groups=block_residuals(blocks,defect),
        )
        if new.rows:
            locked = adm.stack(locked,new)
    return results


def diagnose(base, fine, embedding, cutoffs):
    base_frame,old = base
    fine_frame,new = fine
    seed,fixed,stages,stage6 = common_blocks(base_frame,fine_frame,old,new,*embedding)
    all_blocks = [*fixed,*(block for _,blocks in stages for block in blocks)]
    sweep = rank_sweep(all_blocks,seed,cutoffs,stage6)
    ordered = {as_report(cutoff):preserve_in_order(seed,fixed,stages,cutoff)
               for cutoff in (cutoffs[0],cutoffs[-1])}
    return dict(sweep=sweep,ordered=ordered)


def primary_source_trace(base, fine, embedding, cutoff):
    """Lift the joint momentum residual to the original dressed ADM equations."""
    base_frame,old = base
    fine_frame,new = fine
    seed,fixed,stages,_ = common_blocks(base_frame,fine_frame,old[:6],new[:6],*embedding)
    blocks = [*fixed,*(block for _,rows in stages for block in rows)]
    equations,targets = stack_blocks(blocks)
    span = adm.row_span(equations,cutoff)[0]
    state,residual = fit_affine_rows(equations,targets,span,seed)
    maps = {'coarse_primary':(base_frame,base_frame.pull),
            'refined_primary':(fine_frame,mul(fine_frame.pull,embedding[0]))}
    columns = (1,3)
    scales = [mp.norm(residual[:,column]) for column in columns]
    result = {}
    start = 0
    for name,matrix,_ in blocks:
        stop = start+matrix.rows
        if name in maps:
            frame,pull = maps[name]
            coefficients = horizontal(*(residual[start:stop,column]/(scale or 1)
                                        for column,scale in zip(columns,scales))).T
            design = mul(frame.equations,frame.rows.T)
            lift = mul(adm.inverse(mul(design.T,design)),design.T)
            raw_weights = mul(coefficients,lift)
            native_equations = mul(frame.equations,pull)
            native_defect = mul(native_equations,state)-mul(design,frame.offsets)
            grouped = {}
            first = 0
            for group,width in frame.groups:
                end = first+width
                weights = raw_weights[:,first:end]
                block = mul(weights,native_equations[first:end,:])
                contracts = mul(weights,native_defect[first:end,:])
                grouped[group] = dict(covector_norm=norms(block.T), momentum_contractions=[
                    as_report(contracts[i,column]) for i,column in enumerate(columns)
                ])
                first = end
            result[name] = dict(groups=grouped,
                                reconstruction=as_report(mp.norm(mul(raw_weights,native_equations)
                                                                 -mul(coefficients,matrix))))
        start = stop
    return result


def crossed_grid_report(base, fine, embedding, cutoffs):
    """Audit fixed-width interior refinement and retain both master tangent tests."""
    base_frame,old = base
    fine_frame,new = fine
    report = diagnose((base_frame,old[:6]),(fine_frame,new[:6]),embedding,cutoffs)
    report.update(
        baseline=replay_report(base_frame,old),
        refined=replay_report(fine_frame,new),
        baseline_stage6_master=packet_tangency(base_frame,old[:6],cutoffs[0])[-1],
        refined_stage6_master=packet_tangency(fine_frame,new[:6],cutoffs[0])[-1],
    )
    return report


def prepared_momentum_origin(frame, stages, number):
    """Pull a prepared momentum residual back through the original ADM rows."""
    stage = stages[number-1]
    history = [(s.inherited,s.offsets,s.new,s.lift) for s in stages[:number-1]]
    result = {}
    for label,column in zip(('smooth','even'),(1,3)):
        traces = []
        for i in range(stage.new.rows):
            trace = adm.stage6_primary_trace(stage.lift[i:i+1,:],history,frame.equations,
                                             frame.groups,frame.rows,frame.drift,
                                             frame.phase[:,column],stage.offsets[:,column],
                                             frame.reference[:,column-1])
            traces.append(trace)
        result[label] = traces
    if stage.new.rows == 1:
        result['raw_row_scale'] = as_report(1/mp.norm(stage.lift))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--variant',choices=('paired2','tensor4','paired4'),default='paired4')
    parser.add_argument('--panels',type=int)
    parser.add_argument('--order',type=int)
    parser.add_argument('--digits',type=int,default=52)
    parser.add_argument('--gauge',choices=GAUGES,nargs='+',default=GAUGES)
    parser.add_argument('--preservation-stages',type=int,choices=(6,8),default=6)
    parser.add_argument('--trace-stage',type=int)
    parser.add_argument('--trace-primary',action='store_true')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    reference = json.loads(REFERENCE.read_text())
    for key in ('panels','order'):
        if getattr(args,key) is not None:
            reference[key] = getattr(args,key)
    if min(args.digits,reference['panels'],reference['order']) < 1:
        parser.error('Interior panels, working precision and Gauss order must be positive')
    if args.trace_stage is not None and not 1 <= args.trace_stage <= args.preservation_stages:
        parser.error('The traced stage must be in the preservation replay')
    with mp.workdps(args.digits):
        base,_ = assemble_fixed_link(reference,None,args.digits,shared_subdivisions=4)
        variant,subdivisions,matched = VARIANTS[args.variant]
        fine,_ = assemble_fixed_link(reference,variant,args.digits,subdivisions=subdivisions,
                                     shared_subdivisions=4,matched_tests=matched)
        cutoff = reference['cutoffs']
        embed,normals,geometry = embed_junction(base,fine,mp.mpf(cutoff['primary']))
        cutoffs = tuple(mp.mpf(value) for value in (cutoff['primary'],'1e-12','1e-14','1e-16','1e-18'))
        data = {key:reference[key] for key in ('panels','boundary_panels','order','collar_half_width',
                                               'charge_reference','cutoffs')}
        data.update(digits=args.digits,variant=args.variant,phase_columns=PHASE_COLUMNS,
                    geometry=geometry,gauges={})
        for gauge in args.gauge:
            old,new = (prepare_gauge(link,gauge,cutoff,steps=args.preservation_stages) for link in (base,fine))
            report = crossed_grid_report(old,new,(embed,normals),cutoffs)
            if args.trace_primary:
                report['primary_source_trace'] = primary_source_trace(old,new,(embed,normals),cutoff=cutoffs[0])
            if args.trace_stage is not None:
                report['prepared_momentum_origin'] = {
                    name:prepared_momentum_origin(*model,args.trace_stage)
                    for name,model in (('coarse',old),('refined',new))
                }
            data['gauges'][gauge] = report
            with NamedTemporaryFile(mode='w',dir=args.output.parent,delete=False,encoding='utf-8') as checkpoint:
                json.dump(data,checkpoint,indent=2)
                checkpoint.write('\n')
            Path(checkpoint.name).replace(args.output)


if __name__ == '__main__':
    main()
