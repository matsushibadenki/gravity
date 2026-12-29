"""Reassemble the refined homogeneous ADM link in working precision."""

import argparse
from contextlib import contextmanager
from copy import copy
import json
from bisect import bisect_left, bisect_right
from dataclasses import dataclass, replace
from fractions import Fraction
from pathlib import Path
from tempfile import NamedTemporaryFile

import mpmath as mp
import numpy as np
from mpmath.libmp import from_man_exp, round_nearest
from scipy.linalg import cholesky, solve_triangular

from einstein_compact_local_refinement import fixed_momenta
from einstein_compact_master_momentum import (
    compact_master_reference, compact_phase_profiles, compact_spline_amplitudes, smooth_compact_jets,
)
from einstein_compact_time_link import lapse_tensor, quadrupole_master, shift_columns
from einstein_multiplier_precision import canonical_rows, exact_matrix_product, smearing_lifts

try:
    from flint import arb, arb_mat, ctx, fmpz_mat
except ImportError:
    fmpz_mat = None


HALF_WIDTH = Fraction(1, 8)
TENSOR_ANGULAR_WEIGHTS = (1,12,2,12)
_CERTIFY_BALL_PRODUCTS = False


def scalar(value):
    return mp.mpf(value.numerator)/value.denominator


def matrix(value):
    return mp.matrix(value.tolist() if isinstance(value, np.ndarray) else value)


def as_double(value):
    """Supply factorization seeds. Decisions are checked at working precision."""
    return np.asarray(value.tolist(), dtype=float).reshape(value.rows, value.cols)


def transpose(value):
    """Transpose a native MP block without reinterpreting its stored scalars."""
    result = mp.matrix(value.cols,value.rows)
    result._matrix__data.update({(j,i):item for (i,j),item in value._matrix__data.items()})
    return result


def integer_matrix(value):
    # The native MP matrix stores its nonzero entries as a dictionary.
    # Iterate them directly when scaling a sparse canonical block.
    entries = value._matrix__data
    exponent = min((item._mpf_[2] for item in entries.values()), default=0)
    coefficients = [0]*(value.rows*value.cols)
    for (i,j),item in entries.items():
        sign,man,exp,_ = item._mpf_
        if man:
            coefficients[i*value.cols+j] = (-int(man) if sign else int(man)) << (exp-exponent)
    return fmpz_mat(value.rows, value.cols, coefficients), exponent


def integer_right(right):
    """Prepare the common-exponent integer representation of the right factor."""
    if fmpz_mat is None:
        return lambda left: exact_matrix_product(left, right)
    b, b_exp = integer_matrix(right)

    def multiply(left):
        if not left.rows or not right.cols or not left.cols:
            return mp.zeros(left.rows, right.cols)
        a, a_exp = integer_matrix(left)
        result = mp.matrix(left.rows,right.cols)
        precision = mp.mp.prec
        for index,value in enumerate((a*b).entries()):
            if value:
                result._matrix__data[divmod(index,right.cols)] = mp.make_mpf(
                    from_man_exp(int(value),a_exp+b_exp,precision,round_nearest))
        return result
    return multiply


@contextmanager
def certified_ball_products():
    """Use a ball product only when it certifies the same dyadic rounding."""
    global _CERTIFY_BALL_PRODUCTS
    previous = _CERTIFY_BALL_PRODUCTS
    _CERTIFY_BALL_PRODUCTS = fmpz_mat is not None
    try:
        yield
    finally:
        _CERTIFY_BALL_PRODUCTS = previous


def ball_matrix(value):
    entries = [0]*(value.rows*value.cols)
    for (i,j),item in value._matrix__data.items():
        sign,man,exp,_ = item._mpf_
        entries[i*value.cols+j] = arb(((-1 if sign else 1)*int(man),exp))
    return arb_mat(value.rows,value.cols,entries)


def ball_right(right):
    """Bound the rounded product with a per-entry exponent representation."""
    b = ball_matrix(right)
    exact = None

    def multiply(left):
        nonlocal exact
        if not left.rows or not right.cols or not left.cols:
            return mp.zeros(left.rows,right.cols)
        precision = mp.mp.prec

        def rounded(point):
            man,exp = point.man_exp()
            return from_man_exp(int(man),int(exp),precision,round_nearest)

        before = ctx.prec
        try:
            ctx.prec = precision+40
            enclosure = (ball_matrix(left)*b).entries()
            result = mp.zeros(left.rows,right.cols)
            uncertain = []
            for index,value in enumerate(enclosure):
                if value.is_exact():
                    item = rounded(value)
                else:
                    item = rounded(value.lower())
                    if item != rounded(value.upper()):
                        uncertain.append(divmod(index,right.cols))
                        continue
                if item[1]:
                    result._matrix__data[divmod(index,right.cols)] = mp.make_mpf(item)
        finally:
            ctx.prec = before
        if len(uncertain) > 64:
            if exact is None:
                exact = integer_right(right)
            return exact(left)
        for i,j in uncertain:
            result[i,j] = exact_matrix_product(left[i:i+1,:],right[:,j:j+1])[0]
        return result

    return multiply


def multiply_right(right):
    """Prepare an invariant right factor for exact rounded products."""
    return ball_right(right) if _CERTIFY_BALL_PRODUCTS else integer_right(right)


def product(left, right):
    """Multiply dyadic MP matrices exactly and round each dot product once."""
    if not left.rows or not right.cols or not left.cols:
        return mp.zeros(left.rows, right.cols)
    return multiply_right(right)(left)


def product_residual_norm(right):
    """Prepare a right factor for repeated exact dyadic Frobenius residuals."""
    if fmpz_mat is None:
        return lambda left,expected: mp.norm(expected-product(left,right))
    right_integer,right_exp = integer_matrix(right)

    def measure(left,expected):
        left_integer,left_exp = integer_matrix(left)
        expected_integer,expected_exp = integer_matrix(expected)
        product_exp = left_exp+right_exp
        exponent = min(product_exp,expected_exp)
        difference = ((left_integer*right_integer)*(1 << (product_exp-exponent))
                      -expected_integer*(1 << (expected_exp-exponent)))
        square = sum(int(value)**2 for value in difference.entries())
        exact_square = mp.make_mpf(from_man_exp(square,2*exponent,mp.mp.prec,round_nearest))
        return mp.sqrt(exact_square)

    return measure


def inverse(value):
    if fmpz_mat is None:
        return value**-1
    before = ctx.prec
    ctx.prec = mp.mp.prec+32
    try:
        def dyadic(x):
            sign, man, exp, _ = x._mpf_
            return arb(((-1 if sign else 1)*int(man), exp))

        entries = arb_mat(value.rows, value.cols, [dyadic(x) for x in value]).inv().entries()
        rows = [[mp.make_mpf(from_man_exp(*(int(x) for x in v.mid().man_exp()), mp.mp.prec, round_nearest))
                 for v in entries[i:i+value.cols]] for i in range(0, len(entries), value.cols)]
        return mp.matrix(rows)
    finally:
        ctx.prec = before


def whitener(gram):
    """Certify Cᵀ G C = I after refining a binary64 starting factor."""
    if not gram.rows:
        return gram.copy()
    eye = mp.eye(gram.rows)
    try:
        root = cholesky(as_double(gram), lower=True)
        change = matrix(solve_triangular(root, np.eye(len(root)), lower=True).T)
        for _ in range(8):
            defect = eye-product(change.T, product(gram, change))
            if mp.norm(defect) < mp.eps**mp.mpf('0.70'):
                return change
            if mp.norm(defect) > mp.mpf('.5'):
                break
            change = product(change, eye+defect/2)
    except np.linalg.LinAlgError:
        pass
    change = inverse(mp.cholesky((gram+gram.T)/2)).T
    if mp.norm(product(change.T, product(gram, change))-eye) >= mp.eps**mp.mpf('0.70'):
        raise ArithmeticError('The Gram normalizer did not converge at working precision')
    return change


def spectral_norm_bound(value):
    """Bound the spectral norm using a rotated Gram matrix at working precision."""
    if value.rows > value.cols:
        value = value.T
    seed, _, _ = np.linalg.svd(as_double(value), full_matrices=False)
    rotation = matrix(seed)
    defect = mp.norm(product(rotation.T, rotation)-mp.eye(rotation.cols))
    rotated = product(rotation.T, value)
    gram = product(rotated, rotated.T)
    row_sum = max(mp.fsum(abs(gram[i,j]) for j in range(gram.cols)) for i in range(gram.rows))
    return mp.sqrt(row_sum/(1-defect))


def row_span(value, cutoff, *, tight_bounds=False):
    """Return an MP-orthonormal row span and working-precision rank bounds."""
    u, singular, _ = np.linalg.svd(as_double(value), full_matrices=False)
    # A large block can lift exact zeros above the physical cutoff in the
    # binary64 seed. The checks below still use the original cutoff.
    seed_floor = 8*np.finfo(float).eps*max(value.rows,value.cols)*max(singular,default=0.)
    rank = np.count_nonzero(singular > max(float(cutoff),seed_floor))
    if rank == 0 and mp.norm(value) < cutoff:
        return mp.zeros(0, value.cols), mp.norm(value), mp.mpf(0)
    if rank:
        combination = matrix(u[:, :rank].T/singular[:rank, None])
        trial = product(combination, value)
        try:
            normalizer = whitener(product(trial, trial.T)).T
        except (ValueError, ArithmeticError):
            # The seeded columns did not certify an independent subspace.
            pass
        else:
            span = product(normalizer, trial)
            remainder = value-product(product(value, span.T), span)
            discarded = mp.norm(remainder)
            orthogonality = mp.norm(product(span,span.T)-mp.eye(span.rows))
            normal_map = product(normalizer, combination)
            retained = mp.sqrt(1-orthogonality)/mp.norm(normal_map)
            if tight_bounds:
                if discarded >= cutoff:
                    discarded = spectral_norm_bound(remainder)
                if retained <= cutoff:
                    retained = mp.sqrt(1-orthogonality)/spectral_norm_bound(normal_map)
            if discarded < cutoff < retained:
                return span, discarded, retained
    if value.rows < value.cols:
        # mpmath allocates a square right factor even for a thin SVD of a wide matrix.
        left, s, _ = mp.svd(value.T)
        right = left.T
    else:
        _, s, right = mp.svd(value)
    rank = sum(v > cutoff for v in s)
    return right[:rank, :], (s[rank] if rank < len(s) else mp.mpf(0)), (s[rank-1] if rank else mp.mpf(0))


def complement(span):
    _, _, right = np.linalg.svd(as_double(span), full_matrices=True)
    seeds = matrix(right[span.rows:].T)
    tangent = seeds-product(span.T, product(span, seeds))
    return product(tangent, whitener(product(tangent.T, tangent)))


def kinetic_inverse(value):
    upper = mp.mpf('1e-12')*mp.norm(value)
    lower = upper/mp.sqrt(value.rows)
    orientation, discarded, retained = row_span(value, upper)
    restricted = product(orientation, product(value, orientation.T))
    outside = value-product(orientation.T, product(restricted, orientation))
    if discarded >= lower or retained <= upper or mp.norm(outside) >= lower or (
        mp.norm(product(orientation, outside)) > mp.eps**mp.mpf('0.65')
    ):
        eigenvalues, vectors = mp.eigsy(value)
        cutoff = mp.mpf('1e-12')*max(map(abs,eigenvalues))
        keep = [i for i, v in enumerate(eigenvalues) if abs(v) > cutoff]
        orientation = mp.matrix([vectors[:, i].T.tolist()[0] for i in keep])
        restricted = product(orientation, product(value, orientation.T))
    inv = inverse(restricted)
    if mp.norm(product(restricted, inv)-mp.eye(inv.rows)) > mp.eps**mp.mpf('0.65'):
        raise ArithmeticError('The kinetic inverse failed its range check')
    return product(orientation.T, product(inv, orientation)), complement(orientation)


def spline_knots(edges, degree, continuity):
    squares = [scalar(r*r) for r in edges]
    return ([squares[0]]*(degree+1)+[s for s in squares[1:-1] for _ in range(degree-continuity)]
            +[squares[-1]]*(degree+1))


def spline_jet(knots, s, degree, order, *, left=False, drop=0):
    """Evaluate local B-spline polynomials and ordinary derivatives in s."""
    count = len(knots)-degree-1-drop
    zero = mp.mpf(0)
    if s < knots[0] or s > knots[-1] or (s == knots[-1] and not left):
        return tuple(np.full(count, zero, dtype=object) for _ in range(order+1))
    index = (bisect_left if left else bisect_right)(knots, s)-1
    jets = {index: [mp.mpf(1)]+[zero]*order}
    zeros = [zero]*(order+1)
    for power in range(1, degree+1):
        new = {}
        for i in range(max(index-power, 0), min(index+1, len(knots)-power-1)):
            dl, dr = knots[i+power]-knots[i], knots[i+power+1]-knots[i+1]
            a, b = jets.get(i, zeros), jets.get(i+1, zeros)
            l0, r0 = (a[0]/dl if dl else zero), (b[0]/dr if dr else zero)
            new[i] = [l0*(s-knots[i])+r0*(knots[i+power+1]-s)]
            new[i].extend(power*((a[j]/dl if dl else zero)-(b[j]/dr if dr else zero)) for j in range(order))
        jets = new
    return tuple(np.array([jets.get(i, zeros)[j] for i in range(count)], dtype=object) for j in range(order+1))


def radial_rule(edges, nodes, weights):
    edges = [scalar(x) for x in sorted(set(edges))]
    return [(lo+(hi-lo)*(1+x)/2, (hi-lo)*w/2)
            for lo, hi in zip(edges[:-1], edges[1:]) for x, w in zip(nodes, weights)]


def tensor_chart(samples, gram, original_count, cutoff):
    base = whitener(gram[:original_count, :original_count])
    if gram.rows == original_count:
        return base, 0, mp.mpf(0), mp.mpf(0)
    extra_gram = gram[original_count:, original_count:]
    scales = mp.diag([1/mp.sqrt(extra_gram[i,i]) for i in range(extra_gram.rows)])
    cross = product(base.T, product(gram[:original_count, original_count:], scales))
    reduced = product(samples[:,original_count:],scales)-product(samples[:,:original_count],product(base,cross))
    _, singular, right = np.linalg.svd(as_double(reduced), full_matrices=False)
    rank = np.count_nonzero(singular > float(cutoff))
    if not rank and mp.norm(reduced) < cutoff:
        return stack(base,mp.zeros(gram.rows-original_count,original_count)),0,mp.norm(reduced),mp.mpf(0)
    hint = matrix(right[:rank].T/singular[:rank])
    # Project the samples first. Subtracting their Gram matrices instead
    # squares the conditioning loss of the finest compact tensor directions.
    trial = product(reduced,hint)
    normalize = whitener(product(trial.T,trial))
    transform, basis = product(hint,normalize), product(trial,normalize)
    defect = mp.norm(product(basis.T,basis)-mp.eye(rank))
    discarded = mp.norm(reduced-product(basis,product(basis.T,reduced)))
    retained = mp.sqrt(1-defect)/mp.norm(transform)
    if not discarded < cutoff < retained:
        raise ArithmeticError(f'Tensor rank is unresolved at cutoff {cutoff}: {discarded}, {retained}')
    top = product(-base, product(cross, transform))
    bottom = product(scales, transform)
    result = mp.zeros(gram.rows, base.cols+rank)
    result[:base.rows, :base.cols] = base
    result[:base.rows, base.cols:] = top
    result[base.rows:, base.cols:] = bottom
    return result, rank, discarded, retained


def sample_tensor_chart(samples, chart):
    """Apply the same exact dot products without a dense MP matrix of all samples."""
    flat = samples.reshape(-1,chart.rows)
    result = np.empty((flat.shape[0],chart.cols),dtype=object)
    apply_chart = multiply_right(chart)
    for start in range(0,len(flat),256):
        block = slice(start,start+256)
        result[block,:] = apply_chart(matrix(flat[block,:])).tolist()
    return result.reshape(*samples.shape[:-1],chart.cols)


@dataclass
class AnalyticMomentumReference:
    pairing: object
    pairing_scale: object
    moments: object
    chart_errors: dict


@dataclass
class Face:
    mass: object
    lapse: object
    shift: object
    spatial: object
    trace: object
    radial: object
    tangential: object
    energy: object
    embedding: object
    displacement: object
    momentum: object
    master_rates: dict | None = None
    master_projection_error: dict | None = None
    compact_lapse: object = None
    master_probes: object = None
    master_field: object = None
    boundary_tests: dict | None = None
    alternate_packet: tuple | None = None
    momentum_reference: AnalyticMomentumReference | None = None
    tensor_samples: object = None
    collar_forms: tuple | None = None


def compact_master_columns(s,g,g1,g2,g3,g4,f,df):
    h,_,c,_ = compact_spline_amplitudes(s,g,g1,g2)
    zero = np.full_like(g,mp.mpf(0))
    displacement = np.stack((h,zero,c,zero,h+2*c-6*s*g,zero))
    force = mp.mpf(3)/8*(14*g1+4*s*g2)
    first = mp.mpf(3)/8*(18*g2+4*s*g3)
    second = mp.mpf(3)/8*(22*g3+4*s*g4)
    spatial = np.vstack((compact_spline_amplitudes(s,force,first),
                         s*(7*force+11*s*first+2*s*s*second)/6,s*(force+s*first)/6))
    lapse = compact_lapse_columns(s,g,g1,g2,g3,g4)
    a,b,c,d = compact_spline_amplitudes(s,f,df)
    trace = a+2*c
    rc = -mp.mpf(16)/3*s*(f+s*df)
    kinetic = np.stack((32*(a-trace/2),32*b,32*(c-trace/2),32*d,rc,-rc))
    return displacement,spatial,lapse,kinetic


def compact_lapse_columns(s,g,g1,g2,g3,g4):
    """Sample the compact lapse Hessians and their radial ADM derivatives."""
    n1,n2,n3 = (4*g1+s*g2)/16,(5*g2+s*g3)/16,(6*g3+s*g4)/16
    return np.vstack((lapse_tensor(s,(3*g+s*g1)/16,n1,n2),
                      2*s*(-13*n1-20*s*n2-4*s*s*n3),2*s*n1))


def compact_shift_jets(s, tangential_knots, radial_knots, smooth=None):
    """Generate the compact spline and optional analytic shift smearings."""
    f, df = spline_jet(tangential_knots,s,5,1,drop=2)
    g, dg = spline_jet(radial_knots,s,4,1,drop=1)
    zero = mp.mpf(0)
    zf, zg = np.full_like(f,zero), np.full_like(g,zero)
    jets = (np.r_[f,zg],np.r_[df,zg],np.r_[zf,g],np.r_[zf,dg])
    if smooth is None:
        return jets
    f,df,ddf = smooth[5:]
    extra = (s*f,f+s*df,-(3*f+s*df),-(4*df+s*ddf))
    return tuple(np.r_[coarse,mp.mpf(8)/3*analytic] for coarse,analytic in zip(jets,extra))


def compact_canonical_momentum_columns(s,f,df,ddf):
    """Append r∂r of the angular trace and shear to the ADM momenta."""
    a,b,c,d = compact_spline_amplitudes(s,f,df)
    return np.stack((a,b,c,d,s*(7*f+11*s*df+2*s*s*ddf)/6,s*(f+s*df)/6))


def junction_flux_columns(s, node, family):
    """Quartic hinge columns between a squared-radius knot and the seam."""
    distance = max(mp.mpf(0),(s-node)/(1-node))
    columns = np.full((6,4),mp.mpf(0),dtype=object)
    columns[0 if family == 'radial' else 1] = [distance**order for order in range(1,5)]
    return columns


def junction_cell_edges(collar_panels, subdivisions, inner):
    """Knots in the collar cell adjacent to the sphere, including its two ends."""
    step = (1 if inner else -1)*HALF_WIDTH/(collar_panels*subdivisions)
    return sorted(1-i*step for i in range(subdivisions+1))


def face_radial_breakpoints(metric_edges, packet_edges, *, junction_node=None, shared_subdivisions=0,
                            boundary_panels=0, smooth_initial=False):
    """Keep all spline and compact-profile breaks in the face quadrature."""
    inner = metric_edges[0] == 0
    cuts = {*metric_edges,*packet_edges,
            *(Fraction(i,3) for i in range(7) if metric_edges[0] < Fraction(i,3) < metric_edges[-1])}
    if junction_node is not None:
        cuts.add(junction_node)
    if shared_subdivisions:
        cuts.update(junction_cell_edges(boundary_panels,shared_subdivisions,inner))
    if inner and smooth_initial:
        lower,upper = Fraction(1,4),Fraction(3,4)
        distances = [Fraction(1,2**power) for power in range(6,13)]
        cuts.update(Fraction(i,32) for i in range(8,25))
        cuts.update(lower+d for d in distances)
        cuts.update(upper-d for d in distances)
    return sorted(cuts)


def junction_smearings(collar_panels, subdivisions, *, families=('lapse','shift')):
    """Proper quartic lapse and vector tests on both halves of the same local mesh."""
    edges = [junction_cell_edges(collar_panels,subdivisions,inner) for inner in (True,False)]
    lapse_knots = [spline_knots(side,4,2) for side in edges]
    shift_knots = [spline_knots(side,4,1) for side in edges]
    lapse_count = 2*(len(lapse_knots[0])-11) if 'lapse' in families else 0
    vector_count = 2*(len(shift_knots[0])-9) if 'shift' in families else 0

    def evaluate(s, *, left=False):
        blank = np.zeros(0,dtype=object)
        lapse = (blank,)*3
        if lapse_count:
            jets = [spline_jet(knots,s,4,2,left=left) for knots in lapse_knots]
            lapse = tuple(np.concatenate([side[3:-3] for side in pair]) for pair in zip(*jets))
        values,derivatives = blank,blank
        if vector_count:
            jets = [spline_jet(knots,s,4,1,left=left) for knots in shift_knots]
            values,derivatives = (np.concatenate([side[2:-2] for side in pair]) for pair in zip(*jets))
        zero = np.zeros(vector_count,dtype=object)
        shift = tuple(np.concatenate(pair) for pair in
                      ((values,zero),(derivatives,zero),(zero,values),(zero,derivatives)))
        return lapse,shift

    evaluate.lapse_count = lapse_count
    evaluate.shift_count = 2*vector_count
    return evaluate


def spatial_bilinear_factors(h,b,c,d,rc,rd):
    """Factors in the original ADM spatial form before radial weighting."""
    difference = rc-h
    return ((difference,rd,h,b,d),
            (difference/2+6*b,-3*rd+12*(b-d),2*(c+3*d),6*b,-6*d))


def assemble_face(edges, packet_edges, fixed_momentum, tests, shift_count, nodes, weights, chart_cutoff,
                  compare_master=False, compact_lapse=False, compare_boundary=False,
                  boundary_panels=0, smooth_initial=False, exact_smooth_lift=False, smooth_profile='smooth',
                  shared_smooth_lifts=False, analytic_momentum_lifts=False, junction_flux_trial=None,
                  shared_junction_rule=False, junction_subdivisions=0, shared_junction_subdivisions=0,
                  local_tests=None, trace_collar=False, action_probe=None, sampled_action=False,
                  compact_hessian_refinement=(), keep_master_field=True, geometry_only=False):
    inner = edges[0] == 0
    if compact_hessian_refinement and (not inner or not compact_lapse or
            any(not packet_edges[0] < edge < packet_edges[-2] or edge in packet_edges
                for edge in compact_hessian_refinement)):
        raise ValueError('Compact Hessian refinement requires new interior knots on the inner lapse support')
    zero = mp.mpf(0)
    metric_edges = collar_metric_edges(edges,boundary_panels)
    if junction_subdivisions:
        metric_edges = sorted(set(metric_edges)|set(junction_cell_edges(boundary_panels,junction_subdivisions,inner)))
    metric_knots = spline_knots(metric_edges, 4, 0)
    base_count = 4*(len(metric_knots)-5)
    packet_start = base_count+4*bool(junction_flux_trial)
    junction_node = None
    if junction_flux_trial or shared_junction_rule:
        orientation = 1 if inner else -1
        junction_node = 1-orientation*HALF_WIDTH/(2*boundary_panels)
        junction_squared = scalar(junction_node**2)
    master_rates, master_error = None, None
    sample_floor = mp.eps**2 if smooth_initial else 0
    profiles = ('smooth','even') if shared_smooth_lifts else (smooth_profile,)
    smooth_jets = tuple(smooth_compact_jets(sample_floor,name) for name in profiles) if exact_smooth_lift and inner else ()

    def analytic_jets(s):
        return tuple(np.concatenate(group) for group in zip(*(evaluate(s) for evaluate in smooth_jets)))

    if inner:
        displacement_knots = spline_knots(packet_edges[:-1], 4, 3)
        if compact_hessian_refinement:
            trial_edges = sorted(set(packet_edges[:-1])|set(compact_hessian_refinement))
            trial_knots = spline_knots(trial_edges,4,3)
            trial_indices = [trial_knots.index(scalar(edge**2)) for edge in compact_hessian_refinement]
        momentum_knots = spline_knots(edges[:-1], 4, 1)
        tangential_knots = spline_knots(edges[:-1], 5, 1)
        radial_knots = spline_knots(edges[:-1], 4, 0)
        if not edges[-2] < 1-HALF_WIDTH:
            raise ValueError('The compact lifts must end before the curvature collar')

    def raw(s, *, left=False):
        z, dz = spline_jet(metric_knots, s, 4, 1, left=left)
        empty = np.full_like(z, zero)
        base = np.array([np.stack(row, axis=1).ravel() for row in (
            (s*z, z, 2*s*z, s*s*z), (empty, z/2, s*z/2, empty), (s*z, -z/2, empty, empty),
            (empty, z/2, empty, empty), (2*s*(z+s*dz), -s*dz, empty, empty), (empty, s*dz, empty, empty))])
        if junction_flux_trial:
            base = np.concatenate((base,junction_flux_columns(s,junction_squared,junction_flux_trial)),axis=1)
        if not inner:
            return base
        q = spline_jet(displacement_knots,s,4,4,drop=4)
        p = spline_jet(momentum_knots,s,4,1,drop=2)
        displacement,spatial,lapse,kinetic = compact_master_columns(s,*q,*p)
        smooth = analytic_jets(s) if smooth_jets else None
        extra = compact_master_columns(s,*smooth[:7]) if smooth is not None else ()
        momenta = (compact_canonical_momentum_columns(s,*smooth[5:]),) if analytic_momentum_lifts else ()
        trial_hessians = ()
        if compact_hessian_refinement:
            jets = spline_jet(trial_knots,s,4,4)
            trial_hessians = (compact_lapse_columns(s,*(values[trial_indices] for values in jets)),)
        shifts = shift_columns(s,*compact_shift_jets(s,tangential_knots,radial_knots,smooth))
        return np.concatenate((base,displacement,spatial,lapse,shifts,
                               kinetic,*momenta,*trial_hessians,*extra),axis=1)

    cuts = face_radial_breakpoints(metric_edges,sorted(set(packet_edges)|set(compact_hessian_refinement)),
                                   junction_node=junction_node,
                                   shared_subdivisions=shared_junction_subdivisions,
                                   boundary_panels=boundary_panels,smooth_initial=smooth_initial)

    def smearing_tensors(s, include_lapse):
        f, df, ddf, u, du, v, dv = (np.array(list(row), dtype=object) for row in tests(s))
        lapse = lapse_tensor(s, f, df, ddf) if include_lapse else None
        shift = shift_columns(s, u, du, v, dv)[:4]
        if inner:
            smooth = analytic_jets(s) if smooth_jets else None
            shift = np.c_[shift,shift_columns(s,*compact_shift_jets(s,tangential_knots,radial_knots,smooth))[:4]]
        if local_tests is not None:
            local_lapse,local_shift = local_tests(s)
            if include_lapse:
                lapse = np.c_[lapse,lapse_tensor(s,*local_lapse)]
            missing = shift_count-local_tests.shift_count-shift.shape[1]
            shift = np.c_[shift,np.zeros((4,missing),dtype=object),shift_columns(s,*local_shift)[:4]]
        return lapse,shift

    if sampled_action:
        return action_probe(inner,lambda s:smearing_tensors(s,False)[1],cuts)

    quadrature = radial_rule(cuts, nodes, weights)
    radius = np.array([r for r, _ in quadrature], dtype=object)
    radial_weight = np.array([w for _, w in quadrature], dtype=object)
    angular = np.array(TENSOR_ANGULAR_WEIGHTS, dtype=object)
    weight = mp.mpf('.8')*angular[:, None]*(radius**2*radial_weight)
    raw_sample = np.stack([raw(r*r) for r in radius], axis=1)
    size = raw_sample.shape[-1]
    roots = np.array([mp.sqrt(w) for w in weight.ravel()], dtype=object)
    weighted = matrix(raw_sample[:4].reshape(-1,size)*roots[:,None])
    gram = product(weighted.T, weighted)
    chart, enriched, discard, retain = tensor_chart(weighted, gram, base_count, chart_cutoff)
    del weighted,gram
    sampled_components = 4 if action_probe is not None else 6
    sample = sample_tensor_chart(raw_sample[:sampled_components],chart)
    if geometry_only:
        normalized = matrix(sample[:4].reshape(-1,chart.cols)*roots[:,None])
        field = matrix(quadrupole_master(radius,sample)*np.array([mp.sqrt(w) for w in radial_weight])[:,None])
        return normalized,field,cuts
    if inner and action_probe is None:
        # The packet projection still needs the original spline test columns.
        count = len(displacement_knots)-9
        q_columns = matrix(raw_sample[:4,:,packet_start:packet_start+count].reshape(-1,count))
        if compact_lapse:
            hessian_start = packet_start+2*count
            hessian = matrix(raw_sample[:4,:,hessian_start:hessian_start+count].reshape(-1,count))
            if smooth_jets:
                analytic_count = len(smooth_jets)
                smooth_hessian = matrix(raw_sample[:4,:,size-2*analytic_count:size-analytic_count].reshape(-1,analytic_count))
    del raw_sample
    normalized = matrix(sample[:4].reshape(-1,chart.cols)*roots[:,None])
    if action_probe is None:
        normalized_gram = product(normalized.T,normalized)
        print(f"{'inner' if inner else 'outer'} tensor enrichment={enriched}, "
              f"discarded bound={mp.nstr(discard,8)}, retained bound={mp.nstr(retain,8)}, "
              f"Gram defect={mp.nstr(mp.norm(normalized_gram-mp.eye(chart.cols)),8)}", flush=True)

    lapse_samples, shift_samples = [], []
    for r in radius:
        lapse,shift = smearing_tensors(r*r,action_probe is None)
        if action_probe is None:
            lapse_samples.append(lapse)
        shift_samples.append(shift)
    load = matrix((sample[:4]*weight[:,:,None]).reshape(-1,chart.cols).T)
    shift_tensor_samples = matrix(np.stack(shift_samples,axis=1).reshape(4*len(radius),-1))
    shift = mp.zeros(chart.cols, shift_count)
    shift[:, :shift_samples[0].shape[1]] = product(load,shift_tensor_samples)
    if action_probe is not None:
        del sample,load,shift_tensor_samples,shift_samples
        return action_probe(inner, raw, chart, cuts, shift, normalized)

    lapse_tensor_samples = matrix(np.stack(lapse_samples,axis=1).reshape(4*len(radius),-1))
    lapse = product(load,lapse_tensor_samples).T
    h,b,c,d,rc,rd = sample
    trace = h+2*c
    trace_gram = product(matrix(trace.T), matrix(weight[0,:,None]*trace))
    velocity_form = (normalized_gram-trace_gram)/32
    mu = mp.mpf('.8')/16*radial_weight[:, None]
    spatial_left,spatial_factors = spatial_bilinear_factors(h,b,c,d,rc,rd)
    # Preserve the original parenthesization in the native preservation chart.
    spatial_right = (mu*spatial_factors[0],mu*spatial_factors[1],2*mu*(c+3*d),6*mu*b,-6*mu*d)
    form = product(matrix(np.concatenate(spatial_left,axis=0).T),matrix(np.concatenate(spatial_right,axis=0)))
    spatial = -form-form.T
    collar_forms = None
    if trace_collar:
        inside = abs(radius-1) < scalar(HALF_WIDTH)
        collar_form = product(matrix(np.concatenate([term[inside,:] for term in spatial_left]).T),
                              matrix(np.concatenate([term[inside,:] for term in spatial_right])))
        collar_tensor = matrix(sample[:4,inside,:].reshape(-1,chart.cols))
        collar_load = matrix((sample[:4,inside,:]*weight[:,inside,None]).reshape(-1,chart.cols))
        collar_trace = trace[inside,:]
        collar_mass = (product(collar_tensor.T,collar_load)
                       -product(matrix(collar_trace.T),matrix(weight[0,inside,None]*collar_trace)))/32
        collar_forms = collar_mass,-collar_form-collar_form.T
    if inner:
        proper = shift[:, tests.shift_count:]
        print(f"proper shift Ward lapse/spatial={mp.nstr(mp.norm(product(lapse,proper)),8)}/"
              f"{mp.nstr(mp.norm(product(spatial,proper)),8)}", flush=True)

    hs,bs,cs,ds,rcs,_ = (product(matrix([list(v)]),chart) for v in raw(mp.mpf(1),left=inner))
    surface = cs+3*ds
    energy = (surface+3*bs-(hs-rcs)/2)/5
    trace_seam = 2*cs
    embedding = -mp.mpf('.1')*(1 if inner else -1)*(trace_seam+2*surface+rcs+6*bs)
    boundary_tests = None
    if boundary_panels:
        seam_tests = stack(energy,trace_seam)
        independent, gap, bound = row_span(seam_tests,chart_cutoff)
        boundary_tests = dict(rank=independent.rows, energy_norm=mp.nstr(mp.norm(energy),16),
                              area_trace_norm=mp.nstr(mp.norm(trace_seam),16),
                              rank_bounds=[mp.nstr(gap,16),mp.nstr(bound,16)])
        if local_tests is not None:
            for name,count,targets,coefficients in (
                ('lapse',local_tests.lapse_count,lapse_tensor_samples,lapse.T),
                ('shift',local_tests.shift_count,shift_tensor_samples,shift),
            ):
                if count == 0:
                    continue
                local = targets[:,targets.cols-count:]
                weighted_targets = matrix(np.asarray(local.tolist(),dtype=object)*roots[:,None])
                represented = coefficients[:,coefficients.cols-count:]
                error = mp.norm(weighted_targets-product(normalized,represented))/mp.norm(weighted_targets)
                boundary_tests['junction_'+name+'_image_leak'] = mp.nstr(error,16)
                if name == 'shift':
                    boundary_tests['junction_shift_lapse_ward'] = mp.nstr(mp.norm(product(lapse,represented)),16)
                    boundary_tests['junction_shift_spatial_ward'] = mp.nstr(mp.norm(product(spatial,represented)),16)
        family = getattr(tests,'collar_family',None)
        if family:
            added = tests.collar_columns
            targets,coefficients = ((lapse_tensor_samples[:,added],lapse.T[:,added]) if family == 'lapse'
                                    else (shift_tensor_samples[:,added],shift[:,added]))
            weighted_targets = matrix(np.asarray(targets.tolist(),dtype=object)*roots[:,None])
            leakage = mp.norm(weighted_targets-product(normalized,coefficients))/mp.norm(weighted_targets)
            boundary_tests['added_tensor_image_leak'] = mp.nstr(leakage,16)
            if family != 'lapse':
                boundary_tests['added_shift_lapse_ward'] = mp.nstr(mp.norm(product(lapse,coefficients)),16)
                boundary_tests['added_shift_spatial_ward'] = mp.nstr(mp.norm(product(spatial,coefficients)),16)
        print(f"{'inner' if inner else 'outer'} collar energy/area tests={boundary_tests}",flush=True)

    displacement, momentum = mp.zeros(chart.cols,1), mp.zeros(chart.cols,1)
    compact_rows, master_probes, alternate_packet = None, None, None
    momentum_reference = None
    if inner:
        smooth_rule = radial_rule([*cuts, *(Fraction(i,32) for i in range(8,25))], nodes, weights)
        examples = []
        for r,w in smooth_rule:
            g, = spline_jet(displacement_knots,r*r,4,0,drop=4)
            examples.append((mp.sqrt(w)*r**3*g).tolist())
        scalar_basis = mp.matrix(examples)
        scalar_inverse = inverse(product(scalar_basis.T,scalar_basis))

        def fit_spline(profile):
            reference = compact_master_reference(profile)
            targets = []
            for r,w in smooth_rule:
                value = reference(r)[0]
                targets.append(mp.sqrt(w)*(value if abs(value) >= sample_floor else zero))
            return product(scalar_inverse,product(scalar_basis.T,mp.matrix(targets)))

        coefficient = fit_spline(smooth_profile)
        displacement = product(load,product(q_columns,coefficient))
        if compact_lapse:
            # The next two tensor groups are the master acceleration and the
            # Hessian of (Psi' + 3 Psi/r)/32. Integrate the latter as a lapse test.
            compact_rows = product(load,hessian).T
            if smooth_jets:
                compact_rows = stack(compact_rows,product(load,smooth_hessian).T)
        if compare_boundary:
            probe_samples = master_momentum_probes(radius)
            master_probes = product(load,probe_samples).T
        if analytic_momentum_lifts:
            weighted_probes = matrix(np.asarray(probe_samples.tolist(),dtype=object)*roots[:,None])
        p_samples = []
        for r in radius:
            s = r*r
            f,df = spline_jet(momentum_knots,s,4,1,drop=2)
            p_samples.append(compact_spline_amplitudes(s, mp.fdot(f,fixed_momentum), mp.fdot(df,fixed_momentum)))
        momentum = product(load,matrix(np.asarray(p_samples,dtype=object).T.ravel()))
        def project_initial(profile):
            analytic = compact_phase_profiles(profile)
            initial = np.asarray([trim_profiles(analytic(r)[:2],sample_floor) for r in radius],dtype=object)
            targets = matrix(initial.transpose(2,0,1).reshape(-1,2)*roots[:,None])
            projected = product(gram_inverse,product(normalized.T,targets))
            defect = product(normalized,projected)-targets
            errors = [mp.norm(defect[:,i])/mp.norm(targets[:,i]) for i in (0,1)]
            q,p = projected[:,0:1],projected[:,1:2]
            reference = None
            if analytic_momentum_lifts:
                pairing = product(targets[:,0:1].T,targets[:,1:2])[0]
                scale = mp.norm(targets[:,0])*mp.norm(targets[:,1])
                moments = product(weighted_probes.T,targets[:,1:2])
                reference = AnalyticMomentumReference(pairing,scale,moments,initial_momentum_errors(
                    product(q.T,product(normalized_gram,p))[0],product(master_probes,p),pairing,scale,moments))
            return q,p,errors,reference

        initial_errors = None
        if smooth_initial:
            gram_inverse = inverse(normalized_gram)
            displacement,momentum,initial_errors,momentum_reference = project_initial(smooth_profile)
        if compare_master:
            master_rates, master_error = project_master_rates(
                radius, roots, normalized, normalized_gram, displacement_knots, coefficient,
                momentum_knots,fixed_momentum,sample_floor,smooth_profile)
            if initial_errors is not None:
                master_error['smooth_initial'] = initial_errors
        if shared_smooth_lifts:
            alternate_q,alternate_p,alternate_initial_errors,alternate_reference = project_initial('even')
            alternate_rates, alternate_errors = project_master_rates(
                radius,roots,normalized,normalized_gram,displacement_knots,fit_spline('even'),
                momentum_knots,fixed_momentum,sample_floor,'even')
            alternate_errors['smooth_initial'] = alternate_initial_errors
            alternate_packet = alternate_q,alternate_p,alternate_rates,alternate_errors,alternate_reference
    field = (matrix(quadrupole_master(radius,sample)*np.array([mp.sqrt(w) for w in radial_weight])[:,None])
             if compare_boundary and keep_master_field else None)
    return Face(velocity_form,lapse,shift,spatial,trace_seam,hs,bs,energy,embedding,displacement,momentum,
                master_rates,master_error,compact_rows,master_probes,field,boundary_tests,
                alternate_packet,momentum_reference,normalized if shared_junction_rule else None,collar_forms)


def initial_momentum_errors(pairing,moments,reference_pairing,scale,reference_moments):
    return dict(pairing=mp.nstr(pairing,16),
                pairing_error=mp.nstr(abs(pairing-reference_pairing)/scale,16),
                moment_error=mp.nstr(mp.norm(moments-reference_moments)/mp.norm(reference_moments),16))


def master_momentum_probes(radius):
    """Use regular analytic metric variations to measure weak master momentum."""
    samples = []
    for r in radius:
        s, edge = r*r, 1-r*r
        values = []
        for degree in range(8):
            power = s**degree
            first = degree*s**max(0,degree-1)
            second = degree*(degree-1)*s**max(0,degree-2)
            g = power*edge**3
            dg = first*edge**3-3*power*edge**2
            ddg = second*edge**3-6*first*edge**2+6*power*edge
            values.append(compact_spline_amplitudes(s,g,dg,ddg))
        samples.append(values)
    return matrix(np.asarray(samples,dtype=object).transpose(2,0,1).reshape(-1,8))


def trim_profiles(profiles, sample_floor):
    return [tuple(value if abs(value) >= sample_floor else mp.mpf(0) for value in profile)
            for profile in profiles]


def project_master_rates(radius, roots, normalized, gram, displacement_knots, displacement,
                         momentum_knots, momentum, sample_floor=0, smooth_profile='smooth'):
    """Evaluate continuum equations on both the fixed spline data and the smooth target."""
    analytic = compact_phase_profiles(smooth_profile)
    samples = {'spline': [], 'spline_adm': [], 'smooth': []}
    for r in radius:
        s = r*r
        f, df, ddf = (mp.fdot(jet,momentum)
                      for jet in spline_jet(momentum_knots,s,4,2,drop=2))
        g, dg, ddg, dddg = (mp.fdot(jet,displacement)
                            for jet in spline_jet(displacement_knots,s,4,3,drop=4))
        qdot = compact_spline_amplitudes(s,8*f/3,8*df/3,8*ddf/3)
        pdot = compact_spline_amplitudes(s,3*(14*dg+4*s*ddg)/8,3*(18*ddg+4*s*dddg)/8)
        # Restore the analytic shift in the DeWitt velocity and the lapse in
        # the Euler derivative of the unreduced spatial action.
        shift = mp.mpf(8)/3*shift_columns(s,s*f,f+s*df,-(3*f+s*df),-(4*df+s*ddf))[:4]
        lapse = lapse_tensor(s,(3*g+s*dg)/16,(4*dg+s*ddg)/16,(5*ddg+s*dddg)/16)
        samples['spline'].append((qdot,pdot))
        samples['spline_adm'].append((np.asarray(qdot)+shift,np.asarray(pdot)+lapse))
        samples['smooth'].append(trim_profiles(analytic(r)[2:],sample_floor))
    gram_inverse = inverse(gram)
    rates, errors = {}, {}
    for name, values in samples.items():
        targets = matrix(np.asarray(values,dtype=object).transpose(2,0,1).reshape(-1,2)*roots[:,None])
        rates[name] = product(gram_inverse,product(normalized.T,targets))
        residual = product(normalized,rates[name])-targets
        errors[name] = [mp.norm(residual[:,i])/mp.norm(targets[:,i]) for i in (0,1)]
    return rates, errors


def stack(*blocks):
    """Stack MP blocks while preserving empty row spaces and stored precision."""
    width = next((block.cols for block in blocks if block.rows),blocks[0].cols if blocks else 0)
    result = mp.matrix(sum(block.rows for block in blocks),width)
    offset = 0
    for block in blocks:
        if block.rows and block.cols != width:
            raise ValueError('Stacked matrix blocks must have the same column count')
        result._matrix__data.update(((i+offset,j),value) for (i,j),value in block._matrix__data.items())
        offset += block.rows
    return result


def diagonal(*blocks):
    result = mp.matrix(sum(a.rows for a in blocks), sum(a.cols for a in blocks))
    row = col = 0
    for a in blocks:
        result._matrix__data.update(((i+row,j+col),value) for (i,j),value in a._matrix__data.items())
        row, col = row+a.rows, col+a.cols
    return result


def with_corner(block, cross, last):
    result = mp.zeros(block.rows+1)
    n = block.rows
    result[:n,:n], result[n:n+1,:n] = block, cross
    result[:n,n:n+1], result[n,n] = cross.T,last
    return result


@dataclass
class Link:
    identity: object
    hamiltonian_drift: object
    multiplier_flow: object
    primary: object
    frames: object
    charge_start: int
    phase: object
    shear: object
    drift_parts: tuple = ()
    master_rates: dict | None = None
    lapse_audit: dict | None = None
    seam_observables: object = None
    null_seam_response: object = None
    raw_primary: object = None
    null_primary_response: object = None
    null_velocity: object = None
    fixed_phase: object = None
    active_velocity: object = None
    master_field: object = None
    charge_levels: object = None
    primary_groups: tuple = ()
    dressed_primary: object = None
    initial_seed: object = None
    alternate_packet: tuple | None = None
    master_momentum_rows: object = None
    comparison_geometry: tuple | None = None
    junction_test_audits: tuple | None = None


def lapse_normal_span(baseline, compact, cutoff, *, tight_bounds=False):
    """Find the ordinary and independent compact lapse normals."""
    existing = row_span(baseline,cutoff,tight_bounds=tight_bounds)[0]
    residual = compact-product(product(compact,existing.T),existing)
    added, discarded, retained = row_span(residual,cutoff,tight_bounds=tight_bounds)
    if added.rows:
        added -= product(product(added,existing.T),existing)
        added = product(whitener(product(added,added.T)).T,added)
    scale = mp.norm(compact)
    audit = dict(baseline_rank=existing.rows, added_rank=added.rows, candidate_count=compact.rows,
                 added_rank_gap=[discarded,retained],
                 compact_leak_before=mp.norm(residual)/scale)
    return stack(existing,added),audit


def extend_lapse_span(baseline, compact, cutoff):
    """Retain the shared lapse tests and resolve only the independent compact quotient."""
    complete,audit = lapse_normal_span(baseline,compact,cutoff)
    tangent = complement(complete)
    audit['compact_leak_after'] = mp.norm(product(compact,tangent))/mp.norm(compact)
    return tangent,audit


def projected_face_terms(full_basis, faces, blocks):
    """Pull back the face metric blocks and embedding terms separately."""
    bulk = mp.zeros(full_basis.cols)
    boundary = bulk.copy()
    start = 0
    for face, block in zip(faces, blocks):
        size = face.mass.rows
        end = start+size
        basis = full_basis[start:end,:]
        edge = full_basis[end:end+1,:]
        bulk += product(basis.T,product(block[:size,:size],basis))
        boundary += projected_corner(block,basis,edge)
        start = end+1
    return bulk,boundary


def projected_corner(block, interior, edge):
    size = interior.rows
    mixed = product(edge.T,product(block[size:,:size],interior))
    return mixed+mixed.T+block[size,size]*product(edge.T,edge)


def action_drifts(faces, tangent, momentum_to_velocity, masses, spatial, crosses,
                  kinetic_inverse, mixed, shift_seed, n, nq, shift_count, p_slots, shift_slots):
    """Partition the assembled Hessian while holding the lapse and kinetic maps fixed."""
    boundary_cross = []
    for cross in crosses:
        face_cross = mp.zeros(cross.rows,shift_count)
        embedding = cross.rows-1
        face_cross[embedding:,:] = cross[embedding:,:]
        boundary_cross.append(face_cross)
    boundary_mixed = product(tangent.T,stack(*boundary_cross))
    bulk_mixed = mixed-boundary_mixed
    bulk_response = product(kinetic_inverse,bulk_mixed)
    boundary_response = product(kinetic_inverse,boundary_mixed)
    bulk_shift = product(bulk_mixed.T,bulk_response)-shift_seed
    # Keep the mixed products with the boundary cross term that generates them.
    boundary_shift = (product(boundary_mixed.T,bulk_response)
                      +product(bulk_mixed.T,boundary_response)
                      +product(boundary_mixed.T,boundary_response))
    potentials = projected_face_terms(tangent,faces,spatial)
    kinetics = projected_face_terms(momentum_to_velocity,faces,masses)
    parts = []
    for index, sector in enumerate(('bulk','boundary')):
        for term, slots, block in (('spatial',slice(0,tangent.cols),potentials[index]),
                                   ('kinetic',p_slots,kinetics[index])):
            hessian = mp.zeros(n)
            hessian[slots,slots] = block
            parts.append((f'{sector}_{term}',canonical_rows(hessian,nq,shift_count)))
        response = (bulk_response,boundary_response)[index]
        square = (bulk_shift,boundary_shift)[index]
        hessian = mp.zeros(n)
        hessian[p_slots,shift_slots], hessian[shift_slots,p_slots] = -response,-response.T
        hessian[shift_slots,shift_slots] = (square+square.T)/2
        parts.append((f'{sector}_shift',canonical_rows(hessian,nq,shift_count)))
    return tuple(parts)


def regional_action_drifts(faces, tangent, momentum_to_velocity, masses, spatial, crosses,
                           kinetic_inverse, mixed, n, nq, shift_count, p_slots, shift_slots):
    """Split the original radial quadratic forms at fixed lapse and Legendre maps."""
    count = tangent.cols
    collar_mass,collar_spatial = zip(*(face.collar_forms for face in faces))
    face_masses = {
        'interior': [face.mass-piece for face,piece in zip(faces,collar_mass)],
        'collar': collar_mass,
    }
    face_spatial = {
        'interior': [face.spatial-piece for face,piece in zip(faces,collar_spatial)],
        'collar': collar_spatial,
    }
    parts = []
    start = 0
    metrics,velocities = [],[]
    corner_spatial,corner_kinetic = mp.zeros(count),mp.zeros(count)
    corner_cross = mp.zeros(count,shift_count)
    for face,mass,form,cross in zip(faces,masses,spatial,crosses):
        end = start+face.mass.rows
        metrics.append(tangent[start:end,:])
        velocities.append(momentum_to_velocity[start:end,:])
        edge = tangent[end:end+1,:]
        corner_spatial += projected_corner(form,metrics[-1],edge)
        corner_kinetic += projected_corner(mass,velocities[-1],momentum_to_velocity[end:end+1,:])
        corner_cross += product(edge.T,cross[face.mass.rows:,:])
        start = end+1
    projected = {}
    for name in face_masses:
        potential,kinetic = mp.zeros(count),mp.zeros(count)
        cross,shift_seed = mp.zeros(count,shift_count),mp.zeros(shift_count)
        for face,mass,form,metric,velocity in zip(faces,face_masses[name],face_spatial[name],metrics,velocities):
            potential += product(metric.T,product(form,metric))
            kinetic += product(velocity.T,product(mass,velocity))
            mass_shift = product(mass,face.shift)
            cross -= product(metric.T,mass_shift)
            shift_seed += product(face.shift.T,mass_shift)
        projected[name] = potential,kinetic,cross,shift_seed
    projected['corners'] = corner_spatial,corner_kinetic,corner_cross,mp.zeros(shift_count)
    total_response = product(kinetic_inverse,mixed)
    for name,(potential,kinetic,cross,shift_seed) in projected.items():
        for term,slots,block in (('spatial',slice(0,count),potential),('kinetic',p_slots,kinetic)):
            hessian = mp.zeros(n)
            hessian[slots,slots] = block
            parts.append((f'{name}_{term}',canonical_rows(hessian,nq,shift_count)))
        hessian = mp.zeros(n)
        response = product(kinetic_inverse,cross)
        shift = product(cross.T,total_response)
        hessian[p_slots,shift_slots],hessian[shift_slots,p_slots] = -response,-response.T
        hessian[shift_slots,shift_slots] = (shift+shift.T)/2-shift_seed
        parts.append((f'{name}_shift',canonical_rows(hessian,nq,shift_count)))
    return tuple(parts)


def ordinary_lapse_rows(faces):
    """Assemble the signed face lapse equations, including the radial embeddings."""
    kappa = mp.mpf('.1')
    blocks = []
    for sign,face in zip((1,-1),faces):
        ends = mp.matrix([8*kappa*sign,2*kappa*sign]+[0]*(face.lapse.rows-2))
        blocks.append(stack(face.lapse.T,ends.T).T)
    return stack(*(block.T for block in blocks)).T


def link_lapse_geometry(faces):
    """Construct the native tensor tangent before assembling the Hamiltonian."""
    lapse = ordinary_lapse_rows(faces)
    lapse_cutoff = mp.mpf('1e-12')
    lapse_audit,compact = None,None
    if faces[0].compact_lapse is None:
        tangent = complement(row_span(lapse,lapse_cutoff)[0])
    else:
        compact = mp.zeros(faces[0].compact_lapse.rows,lapse.cols)
        compact[:,:faces[0].mass.rows] = faces[0].compact_lapse
        tangent,lapse_audit = extend_lapse_span(lapse,compact,lapse_cutoff)
        lapse_audit['coarse_leak_after'] = mp.norm(product(lapse,tangent))/mp.norm(lapse)
        inner = faces[0]
        seam = stack(inner.trace,inner.radial,inner.tangential,inner.energy,inner.embedding)
        lapse_audit['compact_seam_defect'] = mp.norm(product(inner.compact_lapse,seam.T))/mp.norm(compact)
    return tangent,lapse,compact,lapse_audit


def assemble_link(faces, primary_cutoff, trace_rows=False, attach_seam=False, *,
                  keep_lapse_geometry=False, keep_master_field=True):
    kappa = mp.mpf('.1')
    masses, crosses, spatial = [], [], []
    shift_count = faces[0].shift.cols
    for sign,face in zip((1,-1),faces):
        masses.append(with_corner(face.mass,-kappa*sign*face.trace/2,-4*kappa*sign))
        crosses.append(stack(product(-face.mass,face.shift),
                             mp.matrix([[-2*kappa*sign,-6*kappa*sign]+[0]*(shift_count-2)])))
        spatial.append(with_corner(face.spatial,face.embedding,-12*kappa*sign))
    mass, cross = diagonal(*masses), stack(*crosses)
    tangent,lapse,compact,lapse_audit = link_lapse_geometry(faces)
    restricted = product(tangent.T,product(mass,tangent))
    kin_inverse, kernel = kinetic_inverse(restricted)
    mixed = product(tangent.T,cross)
    kmixed = product(kin_inverse,mixed)
    shift_seed = mp.zeros(shift_count)
    for face in faces:
        shift_seed += product(face.shift.T,product(face.mass,face.shift))
    shift_square = product(mixed.T,kmixed)-shift_seed
    shift_square = (shift_square+shift_square.T)/2
    print(f"kinetic nullity={kernel.cols}, shift square={mp.nstr(mp.norm(shift_square),8)}", flush=True)

    count = tangent.cols
    nq = count+6
    n = 2*(nq+shift_count)
    identity = mp.eye(n)
    frames,charges = identity[count:nq,:],identity[nq+count:2*nq,:]
    p_slots = slice(nq,nq+count)
    shift_slots = slice(2*nq,2*nq+shift_count)
    sigma_p = identity[2*nq+shift_count:,:]
    configuration, velocity = mp.zeros(tangent.rows,n), mp.zeros(tangent.rows,n)
    configuration[:,:count] = tangent
    velocity[:,p_slots] = product(tangent,kin_inverse)
    velocity[:,shift_slots] = product(-tangent,kmixed)
    shift_rows, hessian = mp.zeros(shift_count,n), mp.zeros(n)
    shift_rows[:,p_slots], shift_rows[:,shift_slots] = -kmixed.T, shift_square
    hessian[:count,:count] = product(tangent.T,product(diagonal(*spatial),tangent))
    hessian[p_slots,p_slots], hessian[shift_slots,shift_slots] = kin_inverse, shift_square
    hessian[p_slots,shift_slots], hessian[shift_slots,p_slots] = -kmixed,-kmixed.T
    boundary,energies,fluxes,areas,null_fluxes = [],[],[],[],[]
    null_velocity = None
    if attach_seam:
        shift_on_kernel = product(mixed.T,kernel)
        shift_constraints = row_span(shift_on_kernel,primary_cutoff)[0]
        allowed_kernel = product(kernel,complement(shift_constraints))
        null_velocity = product(tangent,allowed_kernel)
        if lapse_audit is not None:
            lapse_audit['kinetic_null_defect'] = mp.norm(product(restricted,allowed_kernel))/mp.norm(restricted)
            lapse_audit['kinetic_null_shift_rank'] = shift_constraints.rows
    displacement,momentum = [],[]
    start = 0
    for side,face in enumerate(faces):
        sign = 1-2*side
        end = start+face.mass.rows
        metric,radial_embedding = configuration[start:end,:],configuration[end:end+1,:]
        face_velocity = velocity[start:end,:]
        face_velocity[:,shift_slots] -= face.shift
        face_p = product(face.mass,face_velocity)
        time,eta = frames[3*side:3*side+1,:],frames[3*side+2:3*side+3,:]
        radial = product(face.radial,face_p)+(6*time-2*eta)/16
        tangential = product(face.tangential,face_p)+(-time+eta)/16
        energy = product(face.energy,metric)
        area = kappa*sign*(product(face.trace,metric)/2+2*radial_embedding)
        boundary.append(charges[3*side:3*side+3,:]-stack(-sign*energy,96*kappa*sign*tangential,area))
        energies.append(energy)
        fluxes.append(stack(radial,tangential))
        areas.append(area)
        if attach_seam:
            null_face_p = product(face.mass,null_velocity[start:end,:])
            null_fluxes.append(product(stack(face.radial,face.tangential),null_face_p))
        displacement.append(stack(face.displacement,mp.zeros(1,1)))
        momentum.append(stack(face.momentum,mp.zeros(1,1)))
        start = end+1
    relative = frames[:3,:]-frames[3:,:]
    null_momenta = mp.zeros(kernel.cols,n)
    null_momenta[:,p_slots] = kernel.T
    raw_groups = (('face_charges',stack(*boundary)), ('shift',shift_rows), ('kinetic_null',null_momenta),
                  ('flux_matching',fluxes[0]-fluxes[1]), ('energy_matching',energies[0]-energies[1]),
                  ('relative_frame',relative[1:,:]), ('shift_momentum',sigma_p))
    constraints = stack(*(block for _,block in raw_groups))
    null_primary_response = None
    if attach_seam:
        null_primary_response = mp.zeros(constraints.rows,null_velocity.cols)
        for side,response in enumerate(null_fluxes):
            null_primary_response[3*side+1:3*side+2,:] = -96*kappa*(1-2*side)*response[1:2,:]
        flux_start = 6+shift_count+null_momenta.rows
        null_primary_response[6:6+shift_count,:] = -product(mixed.T,allowed_kernel)
        null_primary_response[flux_start:flux_start+2,:] = null_fluxes[0]-null_fluxes[1]
    primary, discard, retain = row_span(constraints,primary_cutoff)
    print(f"physical primary rank={primary.rows}, gap={mp.nstr(discard,8)}/{mp.nstr(retain,8)}",flush=True)
    translation = (frames[:3,:]+frames[3:,:]).T
    move = 6*kappa*(charges[1:2,:]-charges[4:5,:]).T
    translation[:,0:1] -= move
    translation[:,2:3] += move
    shear = product(translation,relative)/2
    def project_packet(inner_q, inner_p, master_rates):
        phase = mp.zeros(n,2)
        body_phase = stack(inner_q,mp.zeros(1,1),displacement[1])
        body_momentum = stack(inner_p,mp.zeros(1,1),momentum[1])
        phase[:count,0:1] = product(tangent.T,body_phase)
        phase[p_slots,1:2] = product(tangent.T,body_momentum)
        audit = None if lapse_audit is None else lapse_audit.copy()
        if audit is not None:
            for label, target, reduced in (('displacement',body_phase,phase[:count,0:1]),
                                           ('momentum',body_momentum,phase[p_slots,1:2])):
                loss = target-product(tangent,reduced)
                audit[label+'_loss'] = mp.norm(loss)/mp.norm(target)
            audit['pairing_before'] = product(body_phase.T,body_momentum)[0]
            audit['pairing_after'] = product(phase[:count,0:1].T,phase[p_slots,1:2])[0]
            if faces[0].master_probes is not None:
                probes = faces[0].master_probes
                inner_projection = product(tangent[:probes.cols,:],phase[p_slots,1:2])
                probe_base = product(probes,inner_p)
                probe_revised = product(probes,inner_projection)
                audit['master_momentum_probe_error'] = mp.norm(probe_revised-probe_base)/mp.norm(probe_base)
                audit['master_momentum_probe_shift'] = mp.norm(probe_revised-probe_base)
        rates = None
        if master_rates:
            rates = {}
            for name, derivatives in master_rates.items():
                body = product(tangent[:faces[0].mass.rows,:].T,derivatives)
                target = mp.zeros(n,2)
                target[:count,0:1], target[p_slots,1:2] = body[:,0:1],body[:,1:2]
                rates[name] = target
            if audit is not None:
                reference_lapse = master_rates['spline_adm'][:,1]-master_rates['spline'][:,1]
                reduced_lapse = rates['spline_adm'][p_slots,1]-rates['spline'][p_slots,1]
                audit['reference_lapse_leak_after'] = mp.norm(reduced_lapse)/mp.norm(reference_lapse)
                explicit = stack(master_rates['smooth'],mp.zeros(tangent.rows-faces[0].mass.rows,2))
                native_velocity = explicit[:,0:1]
                native_force = explicit[:,1:2]
                lifted_force = product(tangent,rates['smooth'][p_slots,1:2])
                projected_out = native_force-lifted_force
                audit['master_coarse_lapse_velocity'] = mp.norm(product(lapse,native_velocity))
                audit['master_compact_lapse_velocity'] = mp.norm(product(compact,native_velocity))
                audit['master_normal_force'] = mp.norm(projected_out)
                audit['master_normal_force_pullback'] = mp.norm(product(tangent.T,projected_out))
        return phase,rates,audit

    inner = faces[0]
    phase,rates,packet_audit = project_packet(inner.displacement,inner.momentum,inner.master_rates)
    alternate = None
    if inner.alternate_packet is not None:
        alternate_q,alternate_p,alternate_rates,_,_ = inner.alternate_packet
        alternate = project_packet(alternate_q,alternate_p,alternate_rates if inner.master_rates else None)
    drift = canonical_rows(hessian,nq,shift_count)
    parts = ()
    if all(face.collar_forms is not None for face in faces):
        parts = regional_action_drifts(faces,tangent,velocity[:,p_slots],masses,spatial,crosses,
                                       kin_inverse,mixed,n,nq,shift_count,p_slots,shift_slots)
    elif trace_rows:
        parts = action_drifts(faces,tangent,velocity[:,p_slots],masses,spatial,crosses,
                             kin_inverse,mixed,shift_seed,n,nq,shift_count,p_slots,shift_slots)
    master_field = None
    if keep_master_field and attach_seam and all(face.master_field is not None for face in faces):
        fields = [stack(face.master_field.T,mp.zeros(1,face.master_field.rows)).T for face in faces]
        master_field = mp.zeros(sum(m.rows for m in fields),n)
        master_field[:,:count] = product(diagonal(*fields),tangent)
    probes = inner.master_probes
    momentum_rows = product(probes,tangent[:probes.cols,:]) if inner.momentum_reference is not None else None
    comparison_geometry = None
    if inner.compact_lapse is not None and (keep_lapse_geometry or (
            inner.tensor_samples is not None and faces[1].tensor_samples is not None)):
        comparison_geometry = (tuple(face.tensor_samples for face in faces),tangent,lapse,compact,restricted)
    return Link(identity,drift,canonical_rows(primary.T,nq,shift_count),
                primary,frames,nq+count,phase,shear,parts,rates,packet_audit,
                stack(*energies,*fluxes,*areas) if lapse_audit is not None or attach_seam else None,
                stack(mp.zeros(2,null_velocity.cols),*null_fluxes,mp.zeros(2,null_velocity.cols))
                if attach_seam else None,
                constraints if attach_seam else None,null_primary_response,
                stack(allowed_kernel,mp.zeros(n-count,allowed_kernel.cols)) if attach_seam else None,
                master_field=master_field,
                primary_groups=tuple((name,block.rows) for name,block in raw_groups),
                alternate_packet=alternate,master_momentum_rows=momentum_rows,
                comparison_geometry=comparison_geometry,
                junction_test_audits=tuple(face.boundary_tests for face in faces) if comparison_geometry else None)


def audit_initial_momentum(link,phase,reference):
    """Compare the chart's bulk pairing and weak momentum probes to the analytic packet."""
    count = link.master_momentum_rows.cols
    q = phase[:count,:]
    p = phase[link.charge_start-count:link.charge_start,:]
    mixed = product(q.T,p)
    pairing = mixed[0,1]-mixed[1,0]
    moments = product(link.master_momentum_rows,p[:,1:2])
    return initial_momentum_errors(pairing,moments,reference.pairing,reference.pairing_scale,reference.moments)


def preservation_parent(rows, resolved, remainder, new, state):
    """Recover the multiplier-annihilating parent of an oriented raw row."""
    if product(new,state)[0] < 0:
        new = -new
    left = product(remainder,new.T)
    left /= mp.norm(left)
    parent_coeff = left.T-product(product(left.T,resolved.T),resolved)
    parent = product(parent_coeff,rows)
    raw = product(left.T,remainder)
    return parent_coeff,parent,raw,new


def trace_preservation_row(rows, histories, resolved, remainder, new, derivative,
                           state, flow, drift_parts, push, pull, offsets=None):
    """Trace the packet along the retained unnormalized preservation residual."""
    inherited_error = product(rows,state)
    raw_residual = product(remainder,state)
    if offsets is not None:
        inherited_error -= offsets
        affine_rate = product(derivative,product(rows.T,offsets))
        raw_residual += affine_rate-product(resolved.T,product(resolved,affine_rate))
    projected_state = state-product(rows.T,inherited_error)
    rate = product(derivative,projected_state)
    left = product(remainder,new.T)
    left = product(left,whitener(product(left.T,left)))
    retained_residual = product(left.T,raw_residual)
    retained_norm = mp.norm(retained_residual)
    direction = product(left,retained_residual/retained_norm) if retained_norm else left[:,0]
    parent_coeff = direction.T-product(product(direction.T,resolved.T),resolved)
    parent = product(parent_coeff,rows)
    raw = product(direction.T,remainder)
    raw_signed = product(parent_coeff,rate)[0]
    raw_row_norm = mp.norm(raw)
    parent_native = product(parent,pull)
    pieces, signed = {}, {}
    for name, drift in drift_parts:
        contribution = product(product(parent_native,drift),push)
        signed[name] = product(contribution,projected_state)[0]
        pieces[name] = contribution-product(product(contribution,rows.T),rows)
    reconstructed = sum(pieces.values(),mp.zeros(1,rows.cols))
    start = 0
    ancestors = {}
    for level, history in enumerate(histories):
        stop = history.rows
        ancestors[level] = (mp.norm(parent_coeff[:,start:stop]),
                            product(parent_coeff[:,start:stop],rate[start:stop,:])[0])
        start = stop
    report = dict(raw_norm=mp.norm(raw_residual), raw_signed=raw_signed,
                  discarded_residual=mp.norm(raw_residual-product(left,retained_residual)),
                  row_norm=raw_row_norm, flow_defect=mp.norm(product(parent,flow)),
                  reconstruction_defect=mp.norm(reconstructed-raw),
                  signed_reconstruction_defect=abs(mp.fsum(signed.values())-raw_signed),
                  alignment_defect=mp.norm(raw-product(product(raw,new.T),new))/raw_row_norm,
                  ancestor_defect=abs(sum(value for _,value in ancestors.values())-raw_signed))
    stringify = lambda x: mp.nstr(x,16)
    result = {key:stringify(value) for key,value in report.items()}
    result['terms'] = {key:dict(signed=stringify(signed[key]),
                                norm=stringify(mp.norm(row))) for key,row in pieces.items()}
    result['ancestors'] = {key:dict(weight=stringify(weight),signed=stringify(value))
                           for key,(weight,value) in ancestors.items()}
    return result, dict(parent=parent_native,raw=product(raw,pull),
                        state=product(push,state),
                        **{key:product(row,pull) for key,row in pieces.items()})


def compare_master_rates(parent, raw, rows, initial, state, rates, drift, flow, offsets=None):
    """Contract independent derivatives before imposing the inherited equations."""
    derivative = product(drift,state)
    inherited_error = product(rows,state)
    affine = 0
    if offsets is not None:
        inherited_error -= offsets
        affine = product(parent,product(drift,product(rows.T,offsets)))[0]
    inherited = product(drift,product(rows.T,inherited_error))
    stringify = lambda x: mp.nstr(x,16)
    raw_signed = product(raw,state)[0]+affine
    correction = -product(parent,inherited)[0]
    data = dict(raw=stringify(raw_signed), inherited_subtraction=stringify(correction))
    for name, reference in rates.items():
        difference = derivative-reference
        physical_difference = difference-product(flow,product(flow.T,difference))
        continuum = product(parent,reference)[0]
        mismatch = product(parent,difference)[0]
        data[name] = dict(continuum=stringify(continuum), difference=stringify(mismatch),
                          reconstruction=stringify(abs(raw_signed-continuum-mismatch-correction)),
                          primary_defect=stringify(mp.norm(product(initial,reference))),
                          difference_mod_multipliers=stringify(mp.norm(physical_difference)/mp.norm(reference)))
    return data


def trace_initial_preparation(parent, raw, rows, offsets, drift, state, seed, bare, reference,
                              history_sizes=()):
    """Split the prepared state's preservation residual at fixed inherited rows."""
    rate_row = product(parent,drift)
    anchor = seed-bare
    projection = state-seed
    master = product(parent,reference)[0]
    bare_gap = product(rate_row,bare)[0]-master
    anchor_rate = product(rate_row,anchor)[0]
    projection_rate = product(rate_row,projection)[0]
    inherited = -product(rate_row,product(rows.T,product(rows,state)-offsets))[0]
    affine = product(rate_row,product(rows.T,offsets))[0]
    raw_residual = product(raw,state)[0]+affine
    bare_residual = product(raw,bare)[0]+affine
    anchor_residual = product(raw,anchor)[0]
    projection_residual = product(raw,projection)[0]
    stringify = lambda x: mp.nstr(x,16)
    # The retained raw row already includes the homogeneous inherited projection.
    data = dict(master=stringify(master), bare_derivative_gap=stringify(bare_gap),
                initial_charge_rate=stringify(anchor_rate), initial_projection_rate=stringify(projection_rate),
                initial_projection_velocity_norm=stringify(mp.norm(product(drift,projection))),
                inherited_subtraction=stringify(inherited),
                bare_after_inherited=stringify(bare_residual),
                charge_after_inherited=stringify(anchor_residual),
                projection_after_inherited=stringify(projection_residual),
                split_defect=stringify(abs(raw_residual-mp.fsum((bare_residual,anchor_residual,
                                                               projection_residual)))),
                reconstruction=stringify(abs(raw_residual
                                                -mp.fsum((master,bare_gap,anchor_rate,projection_rate,inherited)))))
    if history_sizes:
        weights = product(rate_row,rows.T)
        defects = dict(bare=offsets-product(rows,bare), charge=-product(rows,anchor),
                       projection=-product(rows,projection))
        start = 0
        stages = []
        for stop in history_sizes:
            stages.append({name:stringify(product(weights[:,start:stop],value[start:stop,:])[0])
                           for name,value in defects.items()})
            start = stop
        data['inherited_by_stage'] = stages
    return data


def common_tangent_trace(average, inner, inherited_average, inherited_inner, inner_pull, cutoff):
    """Compare representatives only on directions tangent to both inherited systems."""
    shared_rows = row_span(stack(inherited_average,product(inherited_inner,inner_pull)),cutoff)[0]

    def restrict(values):
        return {key:value-product(product(value,shared_rows.T),shared_rows)
                for key,value in values.items() if key not in ('state','parent')}

    average_rows, inner_rows = restrict(average), restrict(inner)
    average_scale, inner_scale = mp.norm(average_rows['raw']), mp.norm(inner_rows['raw'])
    resolved = (average_scale > cutoff*mp.norm(average['raw'])
                and inner_scale > cutoff*mp.norm(inner['raw']))
    return dict(tangent_dimension=shared_rows.cols-shared_rows.rows,
                scales=[mp.nstr(scale,16) for scale in (average_scale,inner_scale)],
                defects={key:mp.nstr(mp.norm(row/average_scale-inner_rows[key]/inner_scale),16)
                         for key,row in average_rows.items()} if resolved else None)


def prepare_phase(link, name, primary_cutoff):
    if name == 'average':
        push = pull = link.identity
        frame = (link.frames[:3,:]+link.frames[3:,:])/2
    else:
        push,pull = link.identity-link.shear,link.identity+link.shear
        frame = link.frames[:3,:]
    rows = row_span(product(stack(link.primary,frame),push),primary_cutoff)[0]
    phase = product(pull,link.phase)
    slots = slice(link.charge_start,link.charge_start+6)
    charge_map = rows[:,slots]
    orthogonal = row_span(charge_map.T,primary_cutoff)[0].T
    restricted = product(orthogonal.T,charge_map)
    charge_completion = product(restricted.T,product(inverse(product(restricted,restricted.T)),orthogonal.T))
    phase[slots,1:2] -= product(charge_completion,product(rows,phase[:,1:2]))
    return push,pull,rows,phase,slots,charge_completion


def fit_null_seam(response, target, cutoff):
    """Fit seam data in the allowed kinetic kernel without changing canonical data."""
    rows = row_span(response.T,cutoff)[0]
    if not rows.rows:
        return mp.zeros(response.cols,target.cols),0
    restricted = product(rows,response)
    normal = product(restricted,restricted.T)
    coefficients = product(restricted.T,product(inverse(normal),product(rows,target)))
    return coefficients,rows.rows


def fixed_charge_link(link, baseline, cutoff, initial_charges=None, project_initial=False):
    """Eliminate the seam equation for the active Legendre-null velocity."""
    response = link.null_primary_response
    solve, rank = fit_null_seam(response,-link.raw_primary,cutoff)
    active = row_span(response,cutoff)[0]
    if not rank or active.rows != rank:
        raise ArithmeticError('Could not resolve the seam-active kinetic kernel')
    active_velocity = product(link.null_velocity,active.T)
    remaining = link.raw_primary+product(response,solve)
    primary = row_span(remaining,cutoff)[0]
    nq = (link.charge_start+6)//2
    generators = canonical_rows(primary.T,nq,link.identity.rows//2-nq)
    free = generators-product(active_velocity,product(active_velocity.T,generators))
    flow = row_span(free.T,cutoff)[0].T
    seam_drift = product(link.null_velocity,solve)
    drift = link.hamiltonian_drift+seam_drift
    parts = (*link.drift_parts, ('seam_null_velocity', seam_drift)) if link.drift_parts else ()

    old_push,_,_,old_phase,old_slots,_ = prepare_phase(baseline,'average',cutoff)
    old_phase = product(old_push,old_phase)
    phase = link.phase.copy()
    slots = slice(link.charge_start,link.charge_start+6)
    target = old_phase[old_slots,:] if initial_charges is None else initial_charges
    phase[slots,:] = target
    initial_seed = phase.copy()
    if project_initial:
        # The two preservation gauges start from the same flat frame data.
        constraints = stack(primary,link.frames,link.identity[slots,:])
        values = stack(mp.zeros(primary.rows+link.frames.rows,phase.cols),target)
        rows = row_span(constraints,cutoff)[0]
        offsets, inconsistency = affine_offsets(constraints,rows,values)
        if inconsistency > cutoff*mp.norm(target):
            raise ArithmeticError('The prescribed initial charges are incompatible with the primary constraints')
        phase -= product(rows.T,product(rows,phase)-offsets)
    velocity = product(solve,phase)
    seam = link.seam_observables+product(link.null_seam_response,solve)
    residual = product(link.raw_primary,phase)+product(response,velocity)
    defect = product(seam,phase)-product(baseline.seam_observables,old_phase)
    audit = dict(seam_rank=rank, physical_primary_rank=primary.rows, free_multiplier_rank=flow.cols,
                 seam_error=[mp.nstr(mp.norm(defect[:,i]),16) for i in (0,1)],
                 raw_primary=[mp.nstr(mp.norm(residual[:,i]),16) for i in (0,1)],
                 initial_charge_error=mp.nstr(mp.norm(phase[slots,:]-target),16),
                 initial_frame_norm=mp.nstr(mp.norm(product(link.frames,phase)),16),
                 initial_projection=[mp.nstr(mp.norm((phase-initial_seed)[:,i])/mp.norm(initial_seed[:,i]),16)
                                     if mp.norm(initial_seed[:,i]) else '0.0' for i in (0,1)],
                 active_free_overlap=mp.nstr(mp.norm(product(active_velocity.T,flow)),16),
                 active_flow_defect=mp.nstr(mp.norm(product(active_velocity.T,drift)
                                                  -product(active,solve)),16))
    if link.master_field is not None:
        audit['active_master_velocity_norm'] = mp.nstr(mp.norm(product(link.master_field,active_velocity)),16)
    return replace(link,primary=primary,multiplier_flow=flow,hamiltonian_drift=drift,drift_parts=parts,
                   fixed_phase=phase,active_velocity=active_velocity,seam_observables=seam,
                   dressed_primary=remaining,initial_seed=initial_seed if project_initial else None),audit


def affine_offsets(equations, rows, values):
    """Associate declared right sides with an orthonormal basis of the rows."""
    if not rows.rows:
        return mp.zeros(0,values.cols),mp.norm(values)
    transform = product(equations,rows.T)
    offsets = product(inverse(product(transform.T,transform)),product(transform.T,values))
    return offsets,mp.norm(product(transform,offsets)-values)


def preservation_origin_lift(remainder, new, resolved):
    """Recover the parent equation of each orthonormal new row."""
    transform = product(remainder,new.T)
    lift = product(inverse(product(transform.T,transform)),transform.T)
    return lift-product(product(lift,resolved.T),resolved)


def stage6_primary_trace(parent_coeff, stages, equations, groups, primary, drift, state,
                         offsets, master):
    """Expand the signed stage-six parent through all earlier preservation steps."""
    detail = {
        'face_charges':('inner_energy','inner_tangential_charge','inner_corner_area',
                        'outer_energy','outer_tangential_charge','outer_corner_area'),
        'flux_matching':('radial_flux_matching','tangential_flux_matching'),
    }
    primary_groups = []
    for name,size in groups:
        if name in detail:
            if len(detail[name]) != size:
                raise ValueError(f"Unexpected dimension for the ADM primary group {name}")
            primary_groups.extend((entry,1) for entry in detail[name])
        else:
            primary_groups.append((name,size))
    groups = primary_groups
    transform = product(equations,primary.T)
    pullback = product(inverse(product(transform.T,transform)),transform.T)
    span_defect = mp.norm(product(pullback,equations)-primary)
    stringify = lambda x: mp.nstr(x,16)
    by_origin = mp.zeros(len(groups),2)
    apply_drift = multiply_right(drift.T)
    apply_equations = multiply_right(equations.T)

    def descend(coeff, values, levels):
        if levels:
            previous,lift = levels[-1]
            stop = previous.rows
            descend(coeff[:,:stop],values,levels[:-1])
            tangent = values-product(previous.T,product(previous,values))
            descend(product(coeff[:,stop:],lift),apply_drift(tangent.T).T,levels[:-1])
            return
        raw_coeff = product(coeff,pullback)
        values = apply_equations(values.T).T
        start = 0
        for i,(_,size) in enumerate(groups):
            end = start+size
            by_origin[i:i+1,:] += product(raw_coeff[:,start:end],values[start:end,:])
            start = end

    rows = stack(stages[-1][0],stages[-1][2]) if stages else primary
    projected = state-product(rows.T,product(rows,state)-offsets)
    inputs = stack(product(drift,projected).T,master.T).T
    descend(parent_coeff,inputs,[(rows,lift) for rows,_,_,lift in stages])
    expected = product(product(parent_coeff,rows),inputs)
    rebuilt = mp.matrix([[mp.fsum(by_origin[:,i]) for i in range(2)]])
    return dict(groups={name:{'adm':stringify(by_origin[i,0]),'master':stringify(by_origin[i,1])}
                        for i,(name,_) in enumerate(groups)},
                signed_adm=stringify(expected[0]), signed_master=stringify(expected[1]),
                reconstruction=stringify(mp.norm(rebuilt-expected)),
                primary_span_defect=stringify(span_defect))


def trace_stage3_origin(parent, drift, stage3, history, state_parts, equations, groups, drift_parts):
    """Trace the stage-3 subtraction through the first three ADM derivatives."""
    rows, offsets, new, lift = stage3
    primary = history[0][0]
    transform = product(equations,primary.T)
    primary_lift = product(inverse(product(transform.T,transform)),transform.T)

    def primary_blocks(state, stages):
        values = product(equations,state)
        blocks = []
        start = 0
        for _, size in groups:
            end = start+size
            blocks.append(product(primary_lift[:,start:end],values[start:end,:]))
            start = end
        if not stages:
            return blocks
        previous, _, _, parents = stages[-1]
        tangent = state-product(previous.T,product(previous,state))
        inherited = primary_blocks(product(drift,tangent),stages[:-1])
        earlier = blocks if len(stages) == 1 else primary_blocks(state,stages[:-1])
        return [stack(top,product(parents,tail)) for top,tail in zip(earlier,inherited)]

    weight = -product(product(parent,drift),new.T)
    projected = state_parts-product(rows.T,product(rows,state_parts)-offsets)
    before = product(weight,product(new,state_parts))
    # The normalized stage-3 affine right side is the lift of its raw right side.
    before += product(weight,product(lift,product(rows,product(drift,product(rows.T,offsets)))))
    ancestor = product(weight,lift)
    by_action, by_equation = {}, {}
    for name, term in drift_parts:
        rate = product(term,projected)
        by_action[name] = product(ancestor,product(rows,rate))
        by_equation[name] = {group:product(ancestor,part)
                             for (group,_),part in zip(groups,primary_blocks(rate,history))}
    rebuilt = sum(by_action.values(),mp.zeros(1,state_parts.cols))
    error = max(mp.norm(sum(values.values(),mp.zeros(1,state_parts.cols))-by_action[name])
                for name,values in by_equation.items())

    def output(row):
        return dict(zip(('bare','charge','projection'),(mp.nstr(x,16) for x in row)))

    return dict(contribution=output(before), terms={key:output(value) for key,value in by_action.items()},
                equations={key:{group:output(value) for group,value in terms.items()}
                           for key,terms in by_equation.items()},
                reconstruction=mp.nstr(mp.norm(rebuilt-before),16), equation_reconstruction=mp.nstr(error,16),
                primary_span_defect=mp.nstr(mp.norm(product(primary_lift,equations)-primary),16))


def seam_charge_map():
    """Map oriented energies, fluxes and corner areas to the six ADM charges."""
    ward = mp.zeros(6,8)
    ward[0,0],ward[3,1] = -1,1
    ward[1,3],ward[4,5] = mp.mpf('9.6'),-mp.mpf('9.6')
    ward[2,6],ward[5,7] = 1,1
    return ward


def common_charge_sums():
    """Orthonormal common time, tangential and boost charge rows."""
    return mp.matrix([[int(j % 3 == i) for j in range(6)] for i in range(3)])/mp.sqrt(2)


def charge_rate_obstruction(free_rates, rates, cutoff):
    """Part of the required charge rate which residual multipliers cannot cancel."""
    image = row_span(free_rates.T,cutoff)[0]
    return rates-product(image.T,product(image,rates))


def multiplier_modes(mapping, cutoff):
    """Diagonalize the retained tangency map in working precision."""
    image = row_span(mapping.T,cutoff)[0]
    if not image.rows:
        return [],mp.zeros(mapping.rows,0),mp.zeros(mapping.cols,0)
    reduced = product(image,mapping)
    values, rotation = mp.eigsy(product(reduced,reduced.T))
    sigma = [mp.sqrt(value) for value in values]
    left = product(image.T,rotation)
    right = product(mapping.T,left)
    for j,value in enumerate(sigma):
        right[:,j] /= value
    return sigma,left,right


def boost_multiplier_spectrum(link, rows, initial_rows, drift, flow, push, pull, phase, cutoff):
    """Trace each resolved contribution to the oriented boost-rate difference."""
    mapping = product(rows,flow)
    sigma,left,right = multiplier_modes(mapping,cutoff)
    native = product(push,product(flow,right))
    seam = product(link.seam_observables,native)
    charges = native[link.charge_start:link.charge_start+6,:]
    boost = (charges[5:6,:]-charges[2:3,:])/2
    drive = -product(left.T,product(rows,product(drift,phase[:,1])))
    drive_parts = {}
    if link.initial_seed is not None:
        # Apply the native ADM drift to the seed and preparation in the same gauge.
        bare = link.phase[:,1]
        anchor = link.initial_seed[:,1]-bare
        correction = link.fixed_phase[:,1]-link.initial_seed[:,1]
        source_rows = product(left.T,product(rows,pull))
        for name,state in (('bare_packet',bare),('initial_charge',anchor),('initial_projection',correction)):
            drive_parts[name] = -product(source_rows,product(link.hamiltonian_drift,state))
    primary = product(link.dressed_primary,native)
    group_end = initial_rows.rows
    modes = []
    stringify = lambda x: mp.nstr(x,16)
    for j,value in enumerate(sigma):
        sign = 1 if boost[0,j] >= 0 else -1
        amplitude = sign*drive[j]/value
        sensitivity = abs(boost[0,j])/value
        groups = {}
        start = 0
        for name,size in link.primary_groups:
            groups[name] = mp.norm(primary[start:start+size,j])
            start += size
        modes.append(dict(sigma=stringify(value),boost_overlap=stringify(abs(boost[0,j])),
                          drive=stringify(sign*drive[j]),sensitivity=stringify(sensitivity),
                          drive_over_sigma=stringify(amplitude),
                          contribution=stringify(sensitivity*sign*drive[j]),
                          initial_weight=stringify(mp.norm(left[:group_end,j])),
                          stage_1_weight=stringify(mp.norm(left[group_end:,j])),
                          initial_tangency=stringify(value*mp.norm(left[:group_end,j])),
                          stage_1_tangency=stringify(value*mp.norm(left[group_end:,j])),
                          primary_norms={name:stringify(norm) for name,norm in groups.items()},
                          seam_per_unit=[stringify(sign*x) for x in seam[:,j]],
                          seam_contribution=[stringify(amplitude*x*sign) for x in seam[:,j]]))
        if drive_parts:
            modes[-1]['drive_parts'] = {name:stringify(sign*part[j]) for name,part in drive_parts.items()}
            modes[-1]['drive_split_defect'] = stringify(abs(mp.fsum(part[j] for part in drive_parts.values())-drive[j]))
    return dict(modes=modes,orthogonality=stringify(mp.norm(product(right.T,right)-mp.eye(len(sigma)))),
                spectral_defect=stringify(mp.norm(product(mapping,right)-product(left,mp.diag(sigma)))),
                drive_norm=stringify(mp.norm(drive)),
                multiplier_rate=stringify(mp.fsum(boost[0,j]*drive[j]/v for j,v in enumerate(sigma))))


def boost_cancellation_norm(rate, gain):
    """Minimum unresolved coefficient norm to cancel one projected rate."""
    if not rate:
        return mp.mpf(0)
    return abs(rate)/gain if gain else mp.inf


def boost_seam_audit(charge_rate, seam_rate, charge_free, seam_free):
    """Check the boost difference on the packet and the entire unresolved span."""
    def difference(values):
        return (values[5:6,:]-values[2:3,:])/2

    ward = seam_charge_map()
    rate = difference(charge_rate)[0]
    area_rate = difference(product(ward,seam_rate))[0]
    response = difference(charge_free)
    area_response = difference(product(ward,seam_free))
    gain = mp.norm(response)
    return {name:mp.nstr(value,16) for name,value in dict(
        projected_difference=rate, area_difference=area_rate,
        packet_ward_defect=abs(rate-area_rate),
        free_response=gain, free_area_response=mp.norm(area_response),
        free_ward_defect=mp.norm(response-area_response),
        free_cancellation_norm=boost_cancellation_norm(rate,gain),
    ).items()}


def preservation_boost_audit(mapping, resolved, drift_defect, drift_rate, flow,
                             charges, seam):
    """Compare boost rates after imposing the tangency rows available at a stage."""
    if resolved.rows:
        restricted = product(resolved,mapping)
        normalizer = whitener(product(restricted,restricted.T))
        active = product(normalizer.T,restricted)
        correction = -product(active.T,product(normalizer.T,product(resolved,drift_defect)))
    else:
        active = mp.zeros(0,flow.cols)
        correction = mp.zeros(flow.cols,drift_rate.cols)
    kernel = complement(active) if active.rows < flow.cols else mp.zeros(flow.cols,0)
    free = product(flow,kernel)
    rate = drift_rate+product(flow,correction)
    defect = drift_defect+product(mapping,correction)
    charge_rate, seam_rate = product(charges,rate), product(seam,rate)
    charge_free, seam_free = product(charges,free), product(seam,free)
    return dict(
        unresolved_dimension=kernel.cols,
        unresolved_tangency=mp.nstr(mp.norm(product(mapping,kernel)),16),
        packets=[
            dict(tangency=mp.nstr(mp.norm(defect[:,i]),16),
                 correction=mp.nstr(mp.norm(correction[:,i]),16),
                 **boost_seam_audit(charge_rate[:,i],seam_rate[:,i],charge_free,seam_free))
            for i in range(rate.cols)
        ],
    )


def charge_transport_audit(link, rows, next_rows, drift, flow, push, phase, cutoff):
    """Resolve primary tangency and differentiate the oriented seam equations."""
    slots = slice(link.charge_start,link.charge_start+6)
    charges = push[slots,:]
    seam = product(link.seam_observables,push)
    ward = seam_charge_map()
    mapping = product(rows,flow)
    solve,_ = fit_null_seam(mapping,-product(rows,drift),cutoff)
    derivative = drift+product(flow,solve)
    free = product(flow,complement(row_span(mapping,cutoff)[0]))
    charge_drift = product(charges,derivative)
    charge_free = product(charges,free)
    permitted = charge_drift-product(product(charge_drift,next_rows.T),next_rows)
    charge_image,discarded,retained = row_span(stack(permitted.T,charge_free.T),mp.mpf('1e-8'))
    native_rates = product(derivative,phase)
    particular = product(charges,native_rates)
    obstruction = charge_rate_obstruction(charge_free,particular,cutoff)
    ward_residual = charges-product(ward,seam)
    ward_drift = product(ward_residual,derivative)
    ward_drift -= product(product(ward_drift,next_rows.T),next_rows)
    boost = (charges[5:6,:]-charges[2:3,:])/2
    boost_flow = product(boost,flow)
    boost_dual,_ = fit_null_seam(mapping.T,boost_flow.T,cutoff)
    seam_rate = product(seam,native_rates[:,1])
    boost_check = boost_seam_audit(particular[:,1],seam_rate,charge_free,product(seam,free))
    boost_seed = product(boost,product(drift,phase[:,1]))[0]
    boost_multiplier = -product(boost_dual.T,product(rows,product(drift,phase[:,1])))[0]
    groups = {'time':(0,3),'tangential':(1,4),'boost':(2,5)}
    stringify = lambda x: mp.nstr(x,16)
    audit = dict(
        rate_rank=charge_image.rows,
        rate_rank_gap=[stringify(discarded),stringify(retained)],
        unresolved_rate_rank=row_span(charge_free.T,cutoff)[0].rows,
        packet_tangency=stringify(mp.norm(product(rows,native_rates[:,1]))),
        ward_defect=stringify(mp.norm(ward_drift)+mp.norm(product(ward_residual,free))),
        boost_rate_balance=dict(drift=stringify(boost_seed),multiplier=stringify(boost_multiplier),
                                sensitivity=stringify(mp.norm(boost_dual)),
                                **boost_check),
        charge_rate=[stringify(particular[i,1]) for i in range(6)],
        seam_rate=[stringify(x) for x in seam_rate],
        obstruction=[stringify(obstruction[i,1]) for i in range(6)],
        frozen_group_residual={
            name:stringify(mp.norm(charge_rate_obstruction(
                mp.matrix([charge_free[i,:].tolist()[0] for i in pair]),
                mp.matrix([particular[i,1] for i in pair]),cutoff)))
            for name,pair in groups.items()},
        common_rate_weight={name:stringify(mp.norm(charge_image[:,i]+charge_image[:,j])/mp.sqrt(2))
                            for name,(i,j) in groups.items()},
        difference_rate_weight={name:stringify(mp.norm(charge_image[:,i]-charge_image[:,j])/mp.sqrt(2))
                                for name,(i,j) in groups.items()})
    return audit,charge_image,charges


def compare_boundary_states(baseline, revised, gauge, cutoff):
    """Prepare both links and check the revised constraints at the earlier charges."""
    old_push,_,_,old_phase,old_slots,_ = prepare_phase(baseline,gauge,cutoff)
    push,pull,rows,phase,slots,_ = prepare_phase(revised,gauge,cutoff)
    earlier, current = product(old_push,old_phase), product(push,phase)
    old_charges = earlier[old_slots,:]
    charges = current[slots,:]
    old_seam = product(baseline.seam_observables,earlier)
    seam = product(revised.seam_observables,current)
    current[slots,:] = old_charges
    old_charge_residual = product(rows,product(pull,current))
    target = old_seam-seam
    coefficients, rank = fit_null_seam(revised.null_seam_response,target,cutoff)
    null_residual = target-product(revised.null_seam_response,coefficients)
    raw_fixed = product(revised.raw_primary,current)
    restored_primary = raw_fixed+product(revised.null_primary_response,coefficients)

    def norms(values):
        return [mp.nstr(mp.norm(values[:,i]),16) for i in (0,1)]

    return dict(seam_before=norms(old_seam), seam_after=norms(seam),
                seam_difference=norms(seam-old_seam),
                charge_before=norms(old_charges), charge_after=norms(charges),
                charge_difference=norms(charges-old_charges),
                primary_with_original_charges=norms(old_charge_residual), null_seam_rank=rank,
                seam_mismatch_outside_kinetic_kernel=norms(null_residual),
                raw_primary_with_original_charges=norms(raw_fixed),
                raw_primary_after_null_correction=norms(restored_primary))


def weak_multiplier_audit(mapping, flow, push, link):
    lower, upper = mp.mpf('1e-9'), mp.mpf('1e-8')
    strong = row_span(mapping,upper)[0]
    retained = row_span(mapping,lower)[0]
    weak = row_span(retained-product(product(retained,strong.T),strong),mp.mpf('1e-8'))[0]
    native = product(push,product(flow,weak.T))
    count = (link.charge_start-6)//2
    nq = count+6
    groups = dict(metric=slice(0,count), frame=slice(count,nq), momentum=slice(nq,link.charge_start),
                  charge=slice(link.charge_start,2*nq), shift_phase=slice(2*nq,link.identity.rows))
    stringify = lambda x: mp.nstr(x,16)
    active = row_span(link.null_primary_response,mp.mpf('1e-10'))[0]
    seam_velocity = product(link.null_velocity,active.T)
    return dict(rank=weak.rows, scale=stringify(mp.norm(product(mapping,weak.T))),
                components={name:stringify(mp.norm(native[slots,:])) for name,slots in groups.items()},
                seam_velocity_overlap=stringify(mp.norm(product(seam_velocity.T,native))),
                seam_response=stringify(mp.norm(product(link.seam_observables,native))))


def common_charge_comparison(link, histories, affine_histories, cutoff):
    """Compare the affine equations on the intersection of both initial frames."""
    pull = link.identity+link.shear
    common = row_span(stack(histories[0][0],product(histories[1][0],pull)),cutoff)[0]
    results = {}
    for stage in (2,6,8):
        if any(len(history) <= stage for history in histories):
            continue
        bases, displacements, inconsistencies = [], [], []
        for gauge in (0,1):
            equations = histories[gauge][stage]
            if gauge:
                equations = product(equations,pull)
            relative = affine_histories[gauge][stage]-product(equations,link.fixed_phase)
            projected = equations-product(product(equations,common.T),common)
            basis = row_span(projected,cutoff)[0]
            offsets, defect = affine_offsets(projected,basis,relative)
            bases.append(basis)
            displacements.append(product(basis.T,offsets))
            inconsistencies.append(mp.nstr(defect,16))
        left,right = bases
        span_defect = max(mp.norm(left-product(product(left,right.T),right)),
                          mp.norm(right-product(product(right,left.T),left)))
        results[stage] = dict(ranks=[left.rows,right.rows],span_defect=mp.nstr(span_defect,16),
                              offsets_difference=mp.nstr(mp.norm(displacements[0]-displacements[1]),16),
                              inconsistency=inconsistencies)
    return results


def preservation(link, name, primary_cutoff, multiplier_cutoff, row_cutoff, diagnose_weak=False,
                 affine_history=None, max_stage=8, charge_probe=None, trace_boost=False,
                 momentum_reference=None, track_boost=False, stage6_origin=False):
    push,pull,rows,phase,slots,charge_completion = prepare_phase(link,name,primary_cutoff)
    fixed = link.fixed_phase is not None
    if fixed:
        phase = product(pull,link.fixed_phase)
        levels = mp.eye(6) if link.charge_levels is None else link.charge_levels
        charge_rows = product(levels,push[slots,:])
        equations = stack(rows,charge_rows)
        values = stack(mp.zeros(rows.rows,2),product(levels,link.fixed_phase[slots,:]))
        rows = row_span(equations,primary_cutoff)[0]
        offsets, initial_inconsistency = affine_offsets(equations,rows,values)
    else:
        offsets = mp.zeros(rows.rows,2)
    drift = product(pull,product(link.hamiltonian_drift,push))
    flow_seed = product(pull,link.multiplier_flow)
    flow = product(flow_seed,whitener(product(flow_seed.T,flow_seed)))
    references = {}
    if link.master_rates:
        for reference_name, target in link.master_rates.items():
            reference = product(pull,target)
            if not fixed:
                reference[slots,:] -= product(charge_completion,product(rows,reference))
            references[reference_name] = reference
    histories = [rows]
    if affine_history is not None:
        affine_history.append(offsets)
    diagnostics, traces = [], {}
    origin_history = []
    trace_origin = link.initial_seed is not None and bool(link.drift_parts)
    if trace_origin or stage6_origin:
        frame = (link.frames[:3,:]+link.frames[3:,:])/2 if name == 'average' else link.frames[:3,:]
        primary_equations = stack(product(stack(link.dressed_primary,frame),push),charge_rows)
        primary_groups = (*link.primary_groups,('frame_gauge',frame.rows),('charge_sums',charge_rows.rows))
    stringify = lambda x: mp.nstr(x,16)
    link_audit = None
    if link.lapse_audit is not None or fixed:
        native = product(push,phase)
        seam = product(link.seam_observables,native)
        phase_defect = product(rows,phase)-offsets
        link_audit = dict(primary=[stringify(mp.norm(phase_defect[:,i])) for i in (0,1)],
                          seam=[stringify(mp.norm(seam[:,i])) for i in (0,1)],
                          charge=[stringify(mp.norm(native[slots,i])) for i in (0,1)])
        if fixed:
            link_audit['initial_affine_inconsistency'] = stringify(initial_inconsistency)
            link_audit['initial_charge_levels'] = [[stringify(v) for v in row] for row in native[slots,:].tolist()]
        if momentum_reference is not None:
            link_audit['analytic_momentum'] = audit_initial_momentum(link,native,momentum_reference)
        if references:
            rates = product(drift,phase)
            residue = mp.matrix([[dp,dq] for dq,dp in rates.tolist()])-references['spline']
            quotient = residue-product(flow,product(flow.T,residue))
            link_audit['master_difference_mod_multipliers'] = [
                stringify(mp.norm(quotient[:,i])/mp.norm(references['spline'][:,i])) for i in (0,1)]
            link_audit['reference_primary'] = [
                stringify(mp.norm(product(rows,references['spline'][:,i]))) for i in (0,1)]
        print(f"{name} compact phase audit={link_audit}",flush=True)
    print(f"{name} primary residual={[stringify(mp.norm((product(rows,phase)-offsets)[:,k])) for k in range(2)]}",
          flush=True)
    apply_drift, apply_flow = multiply_right(drift), multiply_right(flow)
    derivative, mapping = apply_drift(rows), apply_flow(rows)
    if track_boost:
        drift_rate = product(drift,phase)
        charges = push[slots,:]
        seam = product(link.seam_observables,push)
    if fixed:
        rate = product(drift,phase)
        correction, _ = fit_null_seam(mapping,-product(rows,rate),multiplier_cutoff)
        rate += product(flow,correction)
        native_rate = product(push,rate)
        link_audit['initial_charge_rate'] = [stringify(mp.norm(native_rate[slots,i])) for i in (0,1)]
        link_audit['initial_tangency'] = [stringify(mp.norm(product(rows,rate[:,i]))) for i in (0,1)]
        if references and link.master_field is not None:
            target = product(link.master_field,product(push,references['spline'][:,0]))
            error = product(link.master_field,native_rate[:,1])-target
            link_audit['initial_master_velocity_error'] = stringify(mp.norm(error)/mp.norm(target))
        print(f"{name} charge sector tangency={link_audit['initial_tangency']} "
              f"charge rate={link_audit['initial_charge_rate']}",flush=True)
    for stage in range(1,max_stage+1):
        resolved, m_drop, m_keep = row_span(mapping.T,multiplier_cutoff)
        if track_boost:
            stage_boost = preservation_boost_audit(
                mapping,resolved,product(derivative,phase),drift_rate,flow,charges,seam)
        remainder = derivative-product(resolved.T,product(resolved,derivative))
        inherited = product(remainder,rows.T)
        rhs = product(-inherited,offsets)
        remainder -= product(inherited,rows)
        new, r_drop, r_keep = row_span(remainder,row_cutoff)
        trace, comparison = None, None
        weak = weak_multiplier_audit(mapping,flow,push,link) if diagnose_weak and stage == 2 else None
        previous_rows = rows
        if new.rows:
            new -= product(product(new,rows.T),rows)
            new = product(whitener(product(new,new.T)).T,new)
            if (trace_origin and stage <= 3) or (stage6_origin and stage < 6):
                origin_history.append((rows,offsets,new,preservation_origin_lift(remainder,new,resolved)))
            if stage in (5,6):
                component, rate_component = (1,0) if stage == 5 else (0,1)
                state = phase[:,component:component+1]
                if link.drift_parts or (stage6_origin and stage == 6 and new.rows > 1):
                    drift_parts = link.drift_parts or (('adm_total',link.hamiltonian_drift),)
                    trace, traces[stage] = trace_preservation_row(
                        rows,histories,resolved,remainder,new,derivative,state,
                        flow,drift_parts,push,pull,offsets[:,component:component+1] if fixed else None)
                if references and (trace is not None or new.rows == 1):
                    if trace is not None:
                        parent = product(traces[stage]['parent'],push)
                        raw = product(traces[stage]['raw'],push)
                    else:
                        _,parent,raw,_ = preservation_parent(rows,resolved,remainder,new,state)
                    rates = {name:target[:,rate_component:rate_component+1] for name,target in references.items()}
                    comparison = compare_master_rates(parent,raw,rows,histories[0],state,rates,drift,flow,
                                                      offsets[:,component:component+1] if fixed else None)
                    if stage6_origin and stage == 6:
                        parent_coeff = product(parent,rows.T)
                        comparison['primary_origin'] = stage6_primary_trace(
                            parent_coeff,origin_history,primary_equations,primary_groups,histories[0],
                            drift,state,offsets[:,component:component+1],rates['smooth'])
                    if link.initial_seed is not None:
                        seed = product(pull,link.initial_seed[:,component])
                        bare = product(pull,link.phase[:,component])
                        comparison['preparation'] = trace_initial_preparation(
                            parent,raw,rows,offsets[:,component:component+1],
                            drift,state,seed,bare,rates['smooth'],tuple(history.rows for history in histories))
                        if stage == 5 and len(origin_history) == 3:
                            parts = stack(bare.T,(seed-bare).T,(state-seed).T).T
                            first, second, third = origin_history
                            inherited_rows, inherited_offsets, third_rows, lift = third
                            origin_offsets = mp.zeros(inherited_offsets.rows,3)
                            origin_offsets[:,0] = inherited_offsets[:,component]
                            comparison['stage3_origin'] = trace_stage3_origin(
                                parent,drift,(inherited_rows,origin_offsets,third_rows,lift),
                                (first,second),parts,primary_equations,primary_groups,
                                tuple((term,product(pull,product(value,push))) for term,value in link.drift_parts))
            rows = stack(rows,new)
            derivative = stack(derivative,apply_drift(new))
            mapping = stack(mapping,apply_flow(new))
        new_offsets, inconsistency = affine_offsets(remainder,new,rhs) if fixed else (mp.zeros(new.rows,2),0)
        offsets = stack(offsets,new_offsets) if new.rows else offsets
        histories.append(rows)
        if affine_history is not None:
            affine_history.append(offsets)
        added = [stringify(mp.norm((product(new,phase)-new_offsets)[:,k])) for k in range(2)]
        total = [stringify(mp.norm((product(rows,phase)-offsets)[:,k])) for k in range(2)]
        entry = dict(stage=stage, rows=rows.rows, added=new.rows, multipliers=resolved.rows,
                     added_qp=added, total_qp=total,
                     rows_gap=[stringify(r_drop),stringify(r_keep)],
                     multiplier_gap=[stringify(m_drop),stringify(m_keep)])
        if link_audit is not None:
            entry['raw_qp'] = [stringify(mp.norm((product(remainder,phase)-rhs)[:,i])) for i in (0,1)]
        if fixed:
            entry['affine_inconsistency'] = stringify(inconsistency)
        if weak is not None:
            entry['weak_multiplier'] = weak
        if track_boost:
            entry['boost_tangency'] = stage_boost
        if charge_probe is not None and stage == 2:
            audit,image,charges = charge_transport_audit(link,previous_rows,rows,drift,flow,push,phase,
                                                         multiplier_cutoff)
            if trace_boost:
                audit['spectrum'] = boost_multiplier_spectrum(
                    link,previous_rows,histories[0],drift,flow,push,pull,phase,multiplier_cutoff)
            charge_probe.update(audit=audit,image=image,rows=previous_rows,charges=charges)
            print(f"{name} seam charge transport={audit}",flush=True)
        if link.drift_parts and stage in (5,6):
            entry['trace'] = trace
        if references and stage in (5,6):
            entry['master_comparison'] = comparison
        diagnostics.append(entry)
        print(f"{name} {json.dumps(entry)}",flush=True)
    return histories,diagnostics,traces,link_audit


def transport_charge_levels(link, primary_cutoff, multiplier_cutoff, row_cutoff):
    """Determine invariant charge levels before replaying the preservation chain."""
    unlocked = replace(link,charge_levels=mp.zeros(0,6))
    audits,probes = {},{}
    for gauge in ('average','inner'):
        probe = {}
        preservation(unlocked,gauge,primary_cutoff,multiplier_cutoff,row_cutoff,max_stage=2,charge_probe=probe)
        audits[gauge] = probe['audit']
        probes[gauge] = probe
    images = [probe['image'] for probe in probes.values()]
    image = row_span(stack(*images),mp.mpf('1e-8'))[0] if any(x.rows for x in images) else mp.zeros(0,6)
    sums = common_charge_sums()
    sum_leak = mp.norm(product(image,sums.T))
    levels = sums if image.rows == 3 and sum_leak < primary_cutoff else complement(image).T
    slots = slice(link.charge_start,link.charge_start+6)
    combined = product(sums[0:1,:]+sums[2:3,:],link.identity[slots,:])
    common_ward = (mp.norm(product(combined,link.hamiltonian_drift))
                   +mp.norm(product(combined,link.multiplier_flow)))
    for gauge,probe in probes.items():
        locked,stages,_,_ = preservation(link,gauge,primary_cutoff,multiplier_cutoff,row_cutoff,max_stage=2)
        assembled = row_span(stack(probe['rows'],probe['charges']),primary_cutoff)[0]
        comparison = locked[1]
        compare = max(mp.norm(comparison-product(product(comparison,assembled.T),assembled)),
                      mp.norm(assembled-product(product(assembled,comparison.T),comparison)))
        invariant = product(levels,probe['charges'])
        inherited = probe['rows']
        independent = invariant-product(product(invariant,inherited.T),inherited)
        audits[gauge]['fixed_stage_2_residual'] = stages[1]['raw_qp'][1]
        audits[gauge]['stage_1_span_defect_after_freezing'] = mp.nstr(compare,16)
        audits[gauge]['independent_conserved_levels'] = row_span(independent,primary_cutoff)[0].rows
    return replace(link,charge_levels=levels),dict(
        gauges=audits, rate_rank=image.rows, common_sum_rate_defect=mp.nstr(sum_leak,16),
        time_plus_boost_ward=mp.nstr(common_ward,16),
        fixed_combinations=[[mp.nstr(cell,16) for cell in row] for row in levels.tolist()],
        conserved_projector=[[mp.nstr(cell,16) for cell in row] for row in product(levels.T,levels).tolist()])


def common_conserved_levels(left, right, cutoff):
    """Keep the charge levels that are invariant in both lapse formulations."""
    if left.rows == right.rows and mp.norm(left-product(product(left,right.T),right)) < cutoff:
        return left
    moving = [rows for rows in (complement(left).T,complement(right).T) if rows.rows]
    return complement(row_span(stack(*moving),cutoff)[0]).T if moving else mp.eye(left.cols)


def compact_panel_edges(panels, shift, anchors=()):
    """Move interior packet knots while retaining both support endpoints."""
    if not panels:
        return set()
    knots = {Fraction(1,4)+Fraction(j,2*panels) for j in range(1,panels)}
    offset = shift/(2*panels)
    return {Fraction(1,4),Fraction(3,4),*(r if r in anchors else r+offset for r in knots)}


def collar_metric_edges(edges, panels):
    """Refine both one-sided trace spaces over the same proper half-width."""
    orientation = -1 if edges[0] == 0 else 1
    collar = {1+orientation*HALF_WIDTH*j/panels for j in range(1,panels+1)}
    return sorted({*edges,*collar})


def collar_multiplier_tests(base, family, count, basis='spline'):
    """Append proper lapse or shift tests on each collar half with zero seam jets."""
    family_indices = {'lapse':(0,1,2), 'tangential':(3,4), 'radial':(5,6)}
    vanish = len(family_indices[family])
    intervals = ((1-HALF_WIDTH,Fraction(1)), (Fraction(1),1+HALF_WIDTH))
    if basis == 'spline':
        panels = 2*count if family == 'lapse' else count
        knots = [spline_knots([lo+(hi-lo)*i/panels for i in range(panels+1)],4,vanish-1)
                 for lo,hi in intervals]
        per_side = len(knots[0])-5-2*vanish
    else:
        per_side = count
        spans = [(scalar(lo)**2,scalar(hi)**2) for lo,hi in intervals]

    def side_jets(s, side):
        if basis == 'spline':
            # The first and last columns carry the endpoint jets; retain only the clamped span.
            return [list(values[vanish:-vanish]) for values in spline_jet(knots[side],s,4,vanish-1)]
        lo,hi = spans[side]
        x = (s-lo)/(hi-lo)
        jets = mp.zeros(vanish,per_side)
        if 0 < x < 1:
            for mode in range(per_side):
                a,b = vanish+mode,vanish
                f = x**a*(1-x)**b
                slope = a/x-b/(1-x)
                jets[0,mode] = f
                jets[1,mode] = f*slope/(hi-lo)
                if vanish == 3:
                    jets[2,mode] = f*(slope*slope-a/x**2-b/(1-x)**2)/(hi-lo)**2
        return jets.tolist()

    def evaluate(s):
        values = list(base(s))
        extras = [a+b for a,b in zip(side_jets(s,0),side_jets(s,1))]
        family_rows = family_indices[family]
        indices = range(3) if family == 'lapse' else range(3,7)
        for i in indices:
            columns = extras[family_rows.index(i)] if i in family_rows else [mp.mpf(0)]*(2*per_side)
            values[i] = mp.matrix([values[i].tolist()[0]+columns])
        return tuple(values)

    evaluate.lapse_count = base.lapse_count + (2*per_side if family == 'lapse' else 0)
    evaluate.shift_count = base.shift_count + (2*per_side if family != 'lapse' else 0)
    start = base.lapse_count if family == 'lapse' else base.shift_count
    evaluate.collar_family = family
    evaluate.collar_columns = slice(start,start+2*per_side)
    return evaluate


def assemble_case(edges, coefficients, panels, order, digits, args, shell_cache, *, faces_only=False, geometry_only=False):
    boundary_panels = getattr(args,'boundary_panels',0)
    exact_smooth_lift = getattr(args,'exact_smooth_lift',False)
    shared_smooth_lifts = getattr(args,'shared_smooth_lifts',False)
    analytic_momentum_lifts = getattr(args,'analytic_momentum_lifts',False)
    analytic_shift_count = 2 if shared_smooth_lifts else int(exact_smooth_lift)
    print(f"cells={len(edges)-1}, panels={panels}, collar panels={boundary_panels}, "
          f"order={order}, digits={digits}",flush=True)
    test_family, test_count = getattr(args,'collar_multiplier',None) or (None,0)
    test_count = int(test_count)
    basis = getattr(args,'collar_test_basis','spline')
    junction_flux_trial = getattr(args,'junction_flux_trial',None)
    shared_rule = getattr(args,'shared_junction_rule',False)
    subdivisions = getattr(args,'junction_subdivisions',0)
    shared_subdivisions = getattr(args,'shared_junction_subdivisions',0)
    coupled = getattr(args,'match_junction_multipliers',False)
    trace_collar = getattr(args,'trace_collar',False)
    action_probe = getattr(args,'action_probe',None)
    sampled_action = getattr(args,'sampled_action',False)
    key = (order,digits,boundary_panels,analytic_shift_count,test_family,test_count,basis,
           junction_flux_trial,shared_rule,subdivisions,shared_subdivisions,coupled,trace_collar,action_probe,sampled_action,geometry_only)
    if key not in shell_cache:
        nodes,weights = mp.gauss_quadrature(order,'legendre')
        tests = smearing_lifts(3,rational_mesh=True)
        if test_family is not None:
            tests = collar_multiplier_tests(tests,test_family,test_count,basis)
        shift_count = tests.shift_count+sum(len(spline_knots(edges[:-1], degree, continuity))-degree-1-drop
                                           for degree,continuity,drop in ((5,1,2),(4,0,1)))
        shift_count += analytic_shift_count
        families = ('lapse','shift') if coupled is True else coupled
        local_tests = junction_smearings(boundary_panels,subdivisions,families=families) if families else None
        if local_tests is not None:
            shift_count += local_tests.shift_count
        shell_edges = [2-r for r in reversed(edges)]
        shell = assemble_face(shell_edges,shell_edges,[],tests,shift_count,nodes,weights,
                              mp.mpf(args.chart_cutoff),compare_boundary=args.compare_boundary,
                              boundary_panels=boundary_panels,junction_flux_trial=junction_flux_trial,
                              shared_junction_rule=shared_rule,junction_subdivisions=subdivisions,
                              shared_junction_subdivisions=shared_subdivisions,local_tests=local_tests,
                              trace_collar=trace_collar,action_probe=action_probe,sampled_action=sampled_action,geometry_only=geometry_only)
        shell_cache[key] = nodes, weights, tests, shift_count, local_tests, shell
    nodes,weights,tests,shift_count,local_tests,outer = shell_cache[key]
    anchors = edges if getattr(args,'keep_coincident_knots',False) else ()
    packet = compact_panel_edges(panels,getattr(args,'radial_knot_shift',Fraction(0)),anchors)
    packet_edges = sorted({*edges,*packet})
    inner = assemble_face(edges,packet_edges,coefficients,tests,shift_count,nodes,weights,
                          mp.mpf(args.chart_cutoff),args.compare_master,args.compact_lapse,
                          args.compare_boundary,boundary_panels,getattr(args,'smooth_initial',False),
                          exact_smooth_lift,getattr(args,'smooth_profile','smooth'),shared_smooth_lifts,
                          analytic_momentum_lifts,junction_flux_trial,shared_rule,subdivisions,
                          shared_subdivisions,local_tests,trace_collar=trace_collar,
                          action_probe=action_probe,sampled_action=sampled_action,geometry_only=geometry_only)
    if faces_only or geometry_only or action_probe is not None:
        return inner,outer
    link = assemble_link((inner,outer),mp.mpf(args.primary_cutoff),args.trace_rows,args.compare_boundary)
    baseline = None
    if args.compare_boundary and not getattr(args,'skip_boundary_baseline',False):
        baseline = assemble_link((replace(inner,compact_lapse=None,master_rates=None),outer),
                                 mp.mpf(args.primary_cutoff),attach_seam=True)
    return inner,link,baseline


def reference_charge_data(edges, coefficients, order, digits, args):
    reference = copy(args)
    reference.boundary_panels = 0
    reference.smooth_initial = reference.compact_lapse = reference.compare_master = reference.trace_rows = False
    reference.exact_smooth_lift = False
    reference.smooth_profile = 'smooth'
    reference.shared_smooth_lifts = False
    reference.analytic_momentum_lifts = False
    reference.compare_boundary = False
    reference.collar_multiplier = None
    reference.junction_flux_trial = None
    reference.shared_junction_rule = False
    _,link,_ = assemble_case(edges,coefficients,0,order,digits,reference,{})
    _,_,_,phase,slots,_ = prepare_phase(link,'average',mp.mpf(args.primary_cutoff))
    return phase[slots,:]


def run_case(edges, coefficients, panels, order, digits, args, shell_cache, assembled=None, initial_charges=None):
    with mp.workdps(digits):
        if assembled is None:
            assembled = assemble_case(edges,coefficients,panels,order,digits,args,shell_cache)
        inner,link,baseline = assembled
        data,histories,traces,affine_histories = {},[],[],[]
        if inner.boundary_tests is not None:
            data['inner_boundary_tests'] = inner.boundary_tests
        reference = inner.momentum_reference
        if reference is not None:
            data['analytic_momentum'] = dict(continuum_pairing=mp.nstr(reference.pairing,16),
                continuum_moments=[mp.nstr(x,16) for x in reference.moments],
                chart=reference.chart_errors,lapse=audit_initial_momentum(link,link.phase,reference))
            print(f"analytic momentum={data['analytic_momentum']}",flush=True)
        print(f"multiplier cutoff={args.multiplier_cutoff}",flush=True)
        if link.lapse_audit is not None:
            data['lapse_extension'] = {
                key:([mp.nstr(item,16) for item in value] if isinstance(value,list) else mp.nstr(value,16))
                for key,value in link.lapse_audit.items()}
            print(f"lapse extension={data['lapse_extension']}",flush=True)
        if args.compare_boundary:
            data['paired_boundary'] = {
                gauge:compare_boundary_states(baseline,link,gauge,mp.mpf(args.primary_cutoff))
                for gauge in ('average','inner')}
            print(f"paired boundary={data['paired_boundary']}",flush=True)
        if args.fixed_charge:
            link,data['fixed_charge'] = fixed_charge_link(link,baseline,mp.mpf(args.primary_cutoff),
                                                         initial_charges,getattr(args,'smooth_initial',False))
            print(f"fixed charge link={data['fixed_charge']}",flush=True)
        transport = getattr(args,'charge_transport',False)
        spectrum = getattr(args,'boost_spectrum',False)
        if spectrum:
            link = replace(link,charge_levels=common_charge_sums())
        elif transport:
            link,data['charge_transport'] = transport_charge_levels(
                link,mp.mpf(args.primary_cutoff),mp.mpf(args.multiplier_cutoff),mp.mpf(args.row_cutoff))
            if getattr(args,'compare_fixed_baseline',False):
                cutoff = mp.mpf(args.primary_cutoff)
                if row_span(baseline.null_primary_response,cutoff)[0].rows:
                    original,_ = fixed_charge_link(baseline,baseline,cutoff)
                else:
                    push,_,_,phase,_,_ = prepare_phase(baseline,'average',cutoff)
                    original = replace(baseline,fixed_phase=product(push,phase))
                original,data['baseline_transport'] = transport_charge_levels(
                    original,cutoff,mp.mpf(args.multiplier_cutoff),mp.mpf(args.row_cutoff))
                levels = common_conserved_levels(link.charge_levels,original.charge_levels,cutoff)
                data['joint_charge_levels'] = [[mp.nstr(x,16) for x in row] for row in levels.tolist()]
                original = replace(original,charge_levels=levels)
                link = replace(link,charge_levels=levels)
        max_stage = getattr(args, 'max_stage', None)
        if max_stage is None:
            max_stage = 2 if spectrum and not args.trace_rows else 8
        for gauge in ('average','inner'):
            affine_history = []
            charge_probe = {} if transport else None
            history, data[gauge], trace, link_audit = preservation(
                link,gauge,mp.mpf(args.primary_cutoff),mp.mpf(args.multiplier_cutoff),mp.mpf(args.row_cutoff),
                diagnose_weak=args.compare_boundary and panels >= 64,affine_history=affine_history,
                charge_probe=charge_probe,max_stage=max_stage,
                trace_boost=spectrum,momentum_reference=reference,
                track_boost=getattr(args,'track_boost',False),
                stage6_origin=getattr(args,'stage6_origin',False))
            histories.append(history)
            traces.append(trace)
            affine_histories.append(affine_history)
            if link_audit is not None:
                data[gauge+'_phase_audit'] = link_audit
            if charge_probe is not None:
                data[gauge+'_transported_rates'] = charge_probe['audit']
        data['gauge_span'] = [mp.nstr(mp.norm(a-product(product(a,b.T),b)),12)
                              for a,b in zip(*histories)]
        chart = 'local-coordinate' if args.fixed_charge else 'common-frame'
        print(f"{chart} gauge span defects={data['gauge_span']}",flush=True)
        if args.fixed_charge and (not spectrum or args.trace_rows or getattr(args,'track_boost',False)
                                  or getattr(args,'stage6_origin',False)):
            data['common_charge_comparison'] = common_charge_comparison(
                link,histories,affine_histories,mp.mpf(args.primary_cutoff))
            print(f"common charge comparison={data['common_charge_comparison']}",flush=True)
        if getattr(args,'compare_fixed_baseline',False):
            if not transport:
                push,_,_,phase,_,_ = prepare_phase(baseline,'average',mp.mpf(args.primary_cutoff))
                original = replace(baseline,fixed_phase=product(push,phase))
            data['fixed_baseline'] = {}
            for gauge in ('average','inner'):
                charge_probe = {} if transport else None
                _,chain,_,audit = preservation(original,gauge,mp.mpf(args.primary_cutoff),
                                                mp.mpf(args.multiplier_cutoff),mp.mpf(args.row_cutoff),
                                                charge_probe=charge_probe,max_stage=max_stage)
                data['fixed_baseline'][gauge] = dict(stages=chain,phase=audit)
                if charge_probe is not None:
                    data['fixed_baseline'][gauge]['transported_rates'] = charge_probe['audit']
        if args.compare_master:
            data['master_projection_error'] = {
                name:[mp.nstr(value,16) for value in errors]
                for name,errors in inner.master_projection_error.items()}
        if args.trace_rows:
            difference = link.hamiltonian_drift-sum(
                (part for _,part in link.drift_parts),mp.zeros(link.identity.rows))
            data['action_reconstruction_relative'] = mp.nstr(
                mp.norm(difference)/mp.norm(link.hamiltonian_drift),16)
            average, inner = traces
            data['common_trace_defects'] = {
                stage:{key:mp.nstr(mp.norm(value-inner[stage][key]),16)
                       for key,value in average[stage].items()}
                for stage in average.keys() & inner.keys()}
            data['common_tangent_trace'] = {
                stage:common_tangent_trace(average[stage],inner[stage],histories[0][stage-1],
                                           histories[1][stage-1],link.identity+link.shear,
                                           mp.mpf(args.primary_cutoff))
                for stage in average.keys() & inner.keys()}
            print(f"transported trace defects={data['common_trace_defects']}",flush=True)
            print(f"common tangent trace={data['common_tangent_trace']}",flush=True)
        return dict(cells=len(edges)-1,panels=panels,order=order,digits=digits,
                    physical_primary_rank=link.primary.rows,**data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path,nargs='?')
    parser.add_argument('--momentum-hex',
                        help='Replay comma-separated binary64 momentum coefficients from a previous report.')
    parser.add_argument('--cells',type=int,required=True,choices=(4,5))
    parser.add_argument('--panels',type=int,nargs='+',default=[8,16,32])
    parser.add_argument('--orders',type=int,nargs='+',default=[20,28])
    parser.add_argument('--digits',type=int,nargs='+',default=[35,50])
    parser.add_argument('--charge-reference', type=int, nargs=2, metavar=('ORDER','DIGITS'),
                        help='Freeze the original six charge targets across order and precision sweeps')
    parser.add_argument('--chart-cutoff',default='1e-10')
    parser.add_argument('--primary-cutoff',default='1e-10')
    parser.add_argument('--multiplier-cutoff',action='append',
                        help='Multiplier threshold, default 1e-8. Repeat to reuse one assembly.')
    parser.add_argument('--row-cutoff',default='1e-6')
    parser.add_argument('--trace-rows',action='store_true',
                        help='Trace the stage-5 momentum and stage-6 displacement preservation rows')
    parser.add_argument('--stage6-origin',action='store_true',
                        help='Trace the stage-six parent back through the primary ADM equations')
    parser.add_argument('--max-stage', type=int,
                        help='Set the preservation depth independently of the ADM term trace')
    parser.add_argument('--compare-master',action='store_true',
                        help='Contract independent continuum time derivatives with the preservation parents')
    parser.add_argument('--compact-lapse',action='store_true',
                        help='Add the lapse smearing generated by each compact displacement spline')
    parser.add_argument('--compare-boundary',action='store_true',
                        help='Check master momentum moments and compare both lapse spaces at the seam')
    parser.add_argument('--fixed-charge',action='store_true',
                        help='Eliminate the active null velocity at the original charge levels')
    parser.add_argument('--compare-fixed-baseline',action='store_true',
                        help='Repeat the original lapse link at the same prescribed charge levels')
    parser.add_argument('--charge-transport',action='store_true',
                        help='Hold only invariant charge combinations and evolve the other seam charges')
    parser.add_argument('--boost-spectrum',action='store_true',
                        help='Resolve the stage-2 boost rate. Continue through stage 8 with --trace-rows.')
    parser.add_argument('--track-boost',action='store_true',
                        help='Report projected boost and unresolved tangency at each preservation stage')
    parser.add_argument('--radial-knot-shift',type=Fraction,default=Fraction(0),
                        help='Move interior packet knots by this fraction of one panel.')
    parser.add_argument('--keep-coincident-knots',action='store_true',
                        help='Keep coincident reference and packet knots fixed during the shift.')
    parser.add_argument('--boundary-panels',type=int,nargs='+',
                        help='Refine the metric trace spaces on both sides with this many collar panels.')
    parser.add_argument('--collar-multiplier',nargs=2,metavar=('FAMILY','COUNT'),
                        help='Refine the proper lapse, radial or tangential tests by a collar submesh COUNT')
    parser.add_argument('--collar-test-basis',choices=('spline','polynomial'),default='spline',
                        help='Use clamped quartic splines or COUNT polynomial bubbles per collar half')
    parser.add_argument('--junction-flux-trial',choices=('radial','tangential'),
                        help='Bisect the last collar cell in the metric tensor component read by this flux')
    parser.add_argument('--smooth-initial',action='store_true',
                        help='Project the analytic packet into the ADM chart at the original initial charges.')
    parser.add_argument('--exact-smooth-lift',action='store_true',
                        help='Include the analytic packet, lapse and proper shift in their trial spaces.')
    parser.add_argument('--smooth-profile',choices=('smooth','even'),default='smooth',
                        help='Select an analytic compact packet with odd or even velocity relative to the bump.')
    parser.add_argument('--shared-smooth-lifts',action='store_true',
                        help='Assemble both analytic lifts and evaluate both packets on one ADM link.')
    parser.add_argument('--analytic-momentum-lifts',action='store_true',
                        help='Include both canonical momenta as tensor columns before imposing the lapse.')
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    if (args.archive is None) == (args.momentum_hex is None):
        parser.error('Supply either the phase archive or --momentum-hex')
    if args.compare_boundary and not args.compact_lapse:
        parser.error('--compare-boundary requires --compact-lapse')
    if args.fixed_charge and not args.compare_boundary:
        parser.error('--fixed-charge requires --compare-boundary')
    if args.compare_fixed_baseline and not args.fixed_charge:
        parser.error('--compare-fixed-baseline requires --fixed-charge')
    if args.charge_transport and not args.fixed_charge:
        parser.error('--charge-transport requires --fixed-charge')
    if args.boost_spectrum and (not args.charge_transport or args.compare_fixed_baseline):
        parser.error('--boost-spectrum requires --charge-transport and uses the enlarged lapse link')
    if args.track_boost and not args.charge_transport:
        parser.error('--track-boost requires --charge-transport')
    if args.stage6_origin and not (args.fixed_charge and args.compare_master and
                                   args.smooth_initial and (args.max_stage or 0) >= 6):
        parser.error('--stage6-origin requires fixed smooth initial charges, a master comparison and at least six stages')
    if args.max_stage is not None:
        minimum_stage = 2 if args.charge_transport else 1
        if args.max_stage < minimum_stage:
            parser.error(f'--max-stage requires at least {minimum_stage} stages with these options')
    if abs(args.radial_knot_shift) >= 1:
        parser.error('--radial-knot-shift must be strictly between -1 and 1')
    boundary_options = args.boundary_panels or [0]
    if args.collar_multiplier:
        family,count = args.collar_multiplier
        if family not in ('lapse','radial','tangential') or not count.isdecimal() or int(count) < 1:
            parser.error('--collar-multiplier requires lapse, radial or tangential and a positive count')
        if not (args.charge_reference and args.fixed_charge and all(boundary_options)):
            parser.error('--collar-multiplier requires a frozen charge reference and positive collar panels')
        subpanels = int(count)*(2 if family == 'lapse' else 1)
        if args.collar_test_basis == 'spline' and any(n % subpanels for n in boundary_options):
            parser.error('Each test submesh must divide the fixed collar metric mesh')
    if args.junction_flux_trial and not (args.charge_reference and args.fixed_charge and all(boundary_options)):
        parser.error('--junction-flux-trial requires a frozen charge reference and positive collar panels')
    if args.charge_reference:
        if args.charge_reference[0] < 16 or args.charge_reference[1] < 30:
            parser.error('--charge-reference requires order at least 16 and at least 30 digits')
        if not args.smooth_initial and not all(boundary_options):
            parser.error('--charge-reference requires --smooth-initial or positive collar counts')
    if min(boundary_options) < 0:
        parser.error('--boundary-panels requires nonnegative counts')
    if (any(boundary_options) or args.smooth_initial) and (not args.fixed_charge or args.compare_fixed_baseline):
        parser.error('Collar refinement and smooth initial data use the original charges on the enlarged lapse link')
    if args.smooth_initial and not args.compare_master:
        parser.error('--smooth-initial requires --compare-master')
    if args.exact_smooth_lift and not args.smooth_initial:
        parser.error('--exact-smooth-lift requires --smooth-initial')
    if args.smooth_profile != 'smooth' and not args.smooth_initial:
        parser.error('--smooth-profile requires --smooth-initial')
    if args.shared_smooth_lifts and (not args.exact_smooth_lift or args.smooth_profile != 'smooth'):
        parser.error('--shared-smooth-lifts requires --exact-smooth-lift and evaluates both profiles')
    if args.analytic_momentum_lifts and not args.shared_smooth_lifts:
        parser.error('--analytic-momentum-lifts requires --shared-smooth-lifts')
    if min(args.panels) < 0 or min(args.orders) < 16 or min(args.digits) < 30:
        parser.error('Use nonnegative panel counts, Gauss order at least 16 and at least 30 digits')
    cutoffs = {name: getattr(args, name+'_cutoff') for name in ('chart','primary','multiplier','row')}
    multiplier_cutoffs = cutoffs.pop('multiplier') or ['1e-8']
    if not all(mp.isfinite(mp.mpf(value)) and mp.mpf(value) > 0
               for value in (*cutoffs.values(),*multiplier_cutoffs)):
        parser.error('Rank cutoffs must be finite and positive')
    edges = sorted({Fraction(0),Fraction(1,3),Fraction(2,3),Fraction(5,6),Fraction(1),
                    *([Fraction(1,2)] if args.cells == 5 else [])})
    if args.archive is not None:
        with np.load(args.archive,allow_pickle=False) as archive:
            _, profile, _ = next(fixed_momenta(archive,list(map(float,edges))))
        coefficients = list(map(float,profile.c[:-2]))
    else:
        try:
            coefficients = list(map(float.fromhex,args.momentum_hex.split(',')))
        except (ValueError,OverflowError):
            parser.error('--momentum-hex requires finite hexadecimal coefficients')
        size = len(spline_knots(edges[:-1],4,1))-7
        if len(coefficients) != size or not all(np.isfinite(coefficients)):
            parser.error(f'--momentum-hex requires {size} finite coefficients for this mesh')
    print('frozen binary64 physical momentum coefficients:',[v.hex() for v in coefficients],flush=True)
    data = []
    shell_cache, reference_charges = {}, {}
    for boundary in boundary_options:
        args.boundary_panels = boundary
        for panels in args.panels:
            for order in args.orders:
                for digits in args.digits:
                    cases = (boundary,panels,order,digits)
                    run_cutoff_cases(edges,coefficients,cases,args,multiplier_cutoffs,cutoffs,
                                     shell_cache,reference_charges,data)


def run_cutoff_cases(edges, coefficients, case_sizes, args, multiplier_cutoffs, cutoffs,
                     shell_cache, reference_charges, data):
    boundary,panels,order,digits = case_sizes
    initial_charges = None
    with mp.workdps(digits):
        if boundary or args.smooth_initial:
            key = tuple(args.charge_reference or (order,digits))
            if key not in reference_charges:
                with mp.workdps(key[1]):
                    reference_charges[key] = reference_charge_data(edges,coefficients,*key,args)
            initial_charges = reference_charges[key]
        assembled = assemble_case(edges,coefficients,panels,order,digits,args,shell_cache)
    packets = {args.smooth_profile: assembled}
    if args.shared_smooth_lifts:
        inner,link,baseline = assembled
        q,p,rates,errors,reference = inner.alternate_packet
        phase,master,audit = link.alternate_packet
        packets['even'] = (replace(inner,displacement=q,momentum=p,master_rates=rates,
                                   master_projection_error=errors,momentum_reference=reference),
                           replace(link,phase=phase,master_rates=master,lapse_audit=audit),
                           replace(baseline,phase=baseline.alternate_packet[0]))
    for cutoff in multiplier_cutoffs:
        args.multiplier_cutoff = cutoff
        for profile,packet in packets.items():
            if args.shared_smooth_lifts:
                print(f'shared ADM packet={profile}',flush=True)
            case = run_case(edges,coefficients,panels,order,digits,args,shell_cache,packet,initial_charges)
            if initial_charges is not None:
                case['charge_reference'] = dict(order=key[0],digits=key[1],
                    levels=[[mp.nstr(x,key[1]) for x in row] for row in initial_charges.tolist()])
            case['momentum_hex'] = [v.hex() for v in coefficients]
            case['cutoffs'] = dict(cutoffs,multiplier=cutoff)
            case['collar_half_width'] = str(HALF_WIDTH)
            case['radial_knot_shift'] = str(args.radial_knot_shift)
            case['keep_coincident_knots'] = args.keep_coincident_knots
            case['boundary_panels'] = boundary
            if getattr(args,'collar_multiplier',None):
                case['collar_multiplier'] = [args.collar_multiplier[0],int(args.collar_multiplier[1])]
                case['collar_test_basis'] = args.collar_test_basis
            if getattr(args,'junction_flux_trial',None):
                case['junction_flux_trial'] = args.junction_flux_trial
            case['smooth_initial'] = args.smooth_initial
            case['exact_smooth_lift'] = args.exact_smooth_lift
            case['smooth_profile'] = profile
            case['shared_smooth_lifts'] = args.shared_smooth_lifts
            case['analytic_momentum_lifts'] = args.analytic_momentum_lifts
            data.append(case)
            if args.output:
                with NamedTemporaryFile(mode='w',dir=args.output.parent,delete=False,encoding='utf-8') as report:
                    json.dump(data,report,indent=2)
                    report.write('\n')
                Path(report.name).replace(args.output)


if __name__ == '__main__':
    main()
