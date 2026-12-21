"""Two-row comparison bound for the locked ADM affine solve, using archived data."""

import argparse
import json
from pathlib import Path

import mpmath as mp


ARCHIVE = Path(__file__).parent / 'checkpoints' / 'adm-stage-fifteen-collar-transport.json'


def row_budget(rows, drive, collar):
    """Bound independent fractional errors in collar and complementary drives at fixed rows."""
    if rows.rows != 2 or drive.rows != 2 or drive.cols != 1 or collar.rows != 2 or collar.cols != 1:
        raise ValueError('Expected two projected rows and a single packet')
    scales = [mp.norm(rows[i, :]) for i in range(2)]
    if not all(scales):
        raise ValueError('A preservation row vanishes on the locked tangent')
    normalize = mp.diag([1/s for s in scales])
    unit = normalize * rows
    rho = mp.fdot(unit[0, :], unit[1, :])
    margin = 1 - abs(rho)
    if margin <= 100*mp.eps:
        raise ValueError('No resolved two-row comparison margin')
    comparison = mp.matrix([[1, -abs(rho)], [-abs(rho), 1]])
    t = normalize * drive
    # First fit the baseline, then fit the matched row in the baseline kernel.
    extra = (t[1] - rho*t[0])/mp.sqrt(1-rho**2)
    size = mp.hypot(t[0], extra)
    if not size:
        raise ValueError('A zero correction has no relative error budget')
    j = normalize * (collar.apply(abs) + (drive-collar).apply(abs))
    # For two rows the comparison bound is attained at a box vertex.
    def relative_gain(bounds):
        return mp.sqrt(mp.fdot(bounds, mp.lu_solve(comparison, bounds)))/size

    independent = relative_gain(j)
    correlated = relative_gain(t.apply(abs))
    single = [x/(size*mp.sqrt(1-rho**2)) for x in j]
    return dict(projected_norms=scales, absolute_overlap=abs(rho), margin=margin,
                affine_norm=size, matched_increment=abs(extra),
                drive_cancellation=[j[i]/abs(t[i]) if t[i] else None for i in range(2)],
                single_row_gains=single, relative_gain=independent, correlated_gain=correlated,
                one_percent_budget=mp.mpf('0.01')/independent)


def recover_rows(charts, side):
    """Undo the saved left-mode projections using a nonzero column per chart."""
    data = charts[0]
    drive = mp.matrix(data['original_row_drive'][side])
    singular = mp.diag(list(map(mp.mpf, data[side+'_singular'])))
    modal = mp.matrix(data['low_drive' if side == 'low' else 'aligned_high_drive'])
    rotation = mp.zeros(2)
    collar = mp.zeros(2, drive.cols)
    tolerance = mp.mpf('1e-13')  # Input rounded to 16 significant digits.
    for i, chart in enumerate(charts):
        parent = chart['local_parent_drive']
        native = mp.matrix(parent['native_'+side])
        local = mp.matrix(parent[side])
        pivot = max(range(drive.cols), key=lambda k: abs(drive[i, k]))
        if not drive[i, pivot]:
            raise ValueError('Cannot recover a left mode from zero chart drives')
        axis = native[:, pivot]/drive[i, pivot]
        rotation[:, i] = axis/mp.norm(axis)
        collar[i, :] = rotation[:, i].T * local
        for sample, coeff in ((native, drive), (local, collar)):
            for k in range(sample.cols):
                if mp.norm(sample[:, k]-rotation[:, i]*coeff[i, k]) > tolerance*mp.norm(sample[:, k]):
                    raise ArithmeticError('Inconsistent chart projection')
    if mp.norm(rotation.T*rotation-mp.eye(2)) > tolerance:
        raise ArithmeticError('Left modes do not form an orthogonal matrix')
    for k in range(drive.cols):
        # Check the signed modal update after inverse singular-value weighting.
        expected = mp.lu_solve(singular, modal[:, k])
        recovered = mp.lu_solve(rotation.T*singular, drive[:, k])
        if mp.norm(expected-recovered) > tolerance*mp.norm(expected):
            raise ArithmeticError('Recovered rows do not reproduce the modal correction')
    return rotation.T*singular, drive, collar


def audit(archive):
    """Replay the two momentum columns on each recorded grid, gauge and order."""
    transport = archive.get('collar_transport', archive)
    panels = list(map(int, archive['panels']))
    if len(panels) != 2 or panels[0] >= panels[1] or archive['collar_half_width'] != '1/8':
        raise ValueError('Expected two increasing grids and fixed half-width 1/8')
    report = {}
    with mp.workdps(40):
        for gauge, data in transport['gauges'].items():
            report[gauge] = {}
            for order in data['baseline']:
                charts = [data[label][order] for label in ('baseline', 'refined')]
                cases = {}
                for side, count in zip(('low', 'high'), panels):
                    rows, drive, collar = recover_rows(charts, side)
                    cases[str(count)] = {
                        key: row_budget(rows, drive[:, i], collar[:, i])
                        for i, key in enumerate(archive['phase_columns']) if key.endswith('_p')}
                report[gauge][order] = cases
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', nargs='?', type=Path, default=ARCHIVE)
    result = audit(json.loads(parser.parse_args().archive.read_text(encoding='utf-8')))
    print(json.dumps(result, indent=2, default=lambda x: mp.nstr(x, 12)))
