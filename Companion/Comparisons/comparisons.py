import argparse
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np
import pandas as pd

forces = [0.1, 0.05, 0.03, 0.025, 0.02, 0.015, 0.01, 0.005, 0.003, 0.002, 0.001]
rules = ['Q_Direct', 'P_Direct', 'P_Balance', 'P_KinNode', 'Q_KinCumulative', 'P_KinCumulative']


def write(folder, name, rows):
    pd.DataFrame(rows).to_csv(folder / (name + '.csv'), index=False, float_format='%.15g')


def strip_intervals(cp, model, geom, values, state):
    pair = np.asarray(cp.radii(model, state)[0])
    enclosures = cp.enclosures(model, geom, state[0], pair)
    limits = np.stack([cp.bounds(enclosures, value)[:, 1] for value in values])
    result = {method: limits[:, i] for i, method in enumerate(rules)}
    shift = state[0][:, :, 0] @ geom[1]
    cost = (model[1] / cp.M) * np.sum(shift**2, axis=1)
    quadratic = (model[1] / cp.M) * pair[0, :, 0]**2
    remaining = quadratic - cost
    if np.min(remaining) < -1e-18:
        raise ArithmeticError('Negative squared radius')
    radius = np.sqrt(np.maximum(remaining, 0))[:, None] * geom[2][3]
    centre = enclosures[0][2]
    error = np.abs(values - centre)
    if enclosures[2]:
        if np.max(error[:, :, 3]) > 1e-8:
            raise ArithmeticError('Nonzero difference mode in uniform extension')
        error[:, :, 3] = 0
    result['Q_KinNode'] = np.stack((np.maximum((error - radius).max(axis=1), 0),
                                    (error + radius).max(axis=1)), axis=-1)
    return result


def strips(companion, folder):
    sys.path.insert(0, str(companion / 'Outputs'))
    import compare as cp
    tau = cp.cfg['threshold_MPa']
    strides = cp.cfg['strides']
    tight = cp.cfg['tight_force_N']
    records = []
    ratios = []
    for key, model, x in cp.problems():
        case = key[0]
        geom = cp.geometry(model, x)
        base = cp.history(model, 1, tight)
        predictions = [cp.history(model, stride, tight) for stride in strides]
        pred = sum(step[5] for step in predictions)
        values = np.stack([cp.means(step[0], geom[0]) for step in predictions])
        for stride, step in zip(strides, predictions):
            ratios.append(dict(case=case, stride=stride, updates=step[5], solves=step[4],
                               tight_updates=base[5], tight_solves=base[4],
                               update_ratio=step[5] / base[5], solve_ratio=step[4] / base[4]))
        reference = strip_intervals(cp, model, geom, values, base)['Q_Direct']
        passed = reference[:, :, 1] <= tau
        if not np.all(passed | (reference[:, :, 0] > tau)):
            raise ArithmeticError('Unresolved tight comparison')
        for force in forces:
            state = cp.history(model, 1, force)
            bounds = strip_intervals(cp, model, geom, values, state)
            for method, interval in bounds.items():
                lo, hi = interval[:, :, 0], interval[:, :, 1]
                if (not np.isfinite(interval).all() or np.any(lo > hi)
                        or np.any(hi < reference[:, :, 0] - 1e-8)
                        or np.any(lo > reference[:, :, 1] + 1e-8)):
                    raise ArithmeticError('Incompatible stress intervals')
                yes, no = hi <= tau, lo > tau
                if np.any((yes & ~passed) | (no & passed)):
                    raise ArithmeticError('Contradictory decisions')
                pending = ~(yes | no)
                margin = np.maximum(tau - hi, lo - tau)
                i, j = np.unravel_index(margin.argmin(), margin.shape)
                records.append(dict(case=case, force_N=force, method=method,
                                    accepted=yes.sum(), rejected=no.sum(),
                                    unresolved=pending.sum(), open_schedules=pending.any(axis=1).sum(),
                                    first=state[5], fallback=base[5] if pending.any() else 0,
                                    tight=base[5], predictions=pred,
                                    margin_MPa=margin[i, j], stride=strides[i], output=cp.outputs[j],
                                    lower_MPa=lo[i, j], upper_MPa=hi[i, j]))
    detail = pd.DataFrame(records)
    write(folder, 'strip_by_case', detail)
    grouped = detail.groupby(['force_N', 'method'])
    totals = grouped[['accepted', 'rejected', 'unresolved', 'open_schedules', 'first',
                      'fallback', 'tight', 'predictions']].sum()
    totals['cases_fallback'] = grouped.fallback.apply(lambda g: (g > 0).sum())
    totals['margin_MPa'] = grouped.margin_MPa.min()
    totals['comparison'] = totals['first'] + totals.fallback
    totals['saving_comparison_pct'] = 100 * (1 - totals.comparison / totals.tight)
    totals['saving_all_pct'] = 100 * (1 - (totals.comparison + totals.predictions) /
                                      (totals.tight + totals.predictions))
    write(folder, 'strip_totals', totals.reset_index())
    write(folder, 'prediction_ratios', ratios)



def plates(companion, folder):
    path = companion / 'Enclosure' / 'Complement' / 'Results' / 'PlateDurations.csv'
    data = pd.read_csv(path)
    shared = ['Setup_s', 'SetupCPU_s', 'Forecast_s', 'ForecastCPU_s', 'ForecastUpdates', 'Nodes']
    by_repeat = data.groupby(['Target', 'Repeat'])
    if not (by_repeat[shared].nunique() == 1).all().all() or not (by_repeat.size() == 6).all():
        raise ValueError('Inconsistent pairing')
    rows = []
    for name, group in data.groupby('Target', sort=False):
        after = group[group.Method == 'After'].set_index('Repeat').sort_index()
        for method in ['Direct', 'Reset', 'Interface', 'Projection', 'Residual']:
            other = group[group.Method == method].set_index('Repeat').sort_index()
            if not after.index.equals(other.index) or len(after) != 6:
                raise ValueError('Incomplete pairing')
            for row in (after, other):
                if row.Method.iloc[0] == 'Direct':
                    continue
                if not ((row.Upper.le(17.5) | row.Lower.gt(17.5)) & row.MaxLower.gt(17.5)).all():
                    raise ValueError('Check release and peak classifications')
            if not (after.Upper.le(17.5) == other.Terminal.le(17.5)).all():
                raise ValueError('Check paired release classifications')
            wall = after.Total_s / other.Total_s
            evaluation = after.Evaluation_s / other.Evaluation_s
            cpu = after.TotalCPU_s / other.TotalCPU_s
            rows.append(dict(grid=name, nodes=int(after.Nodes.iloc[0]), comparator=method,
                             pairs=len(wall), faster_wall=(wall < 1).sum(),
                             median_ratio_wall=wall.median(), min_ratio_wall=wall.min(),
                             max_ratio_wall=wall.max(), faster_cpu=(cpu < 1).sum(),
                             median_ratio_cpu=cpu.median(), median_ratio_eval=evaluation.median(), after_radius_MPa=after.Radius.median(),
                             comparator_radius_MPa=other.Radius.median() if method != 'Direct' else None))
    write(folder, 'plate_pairs', rows)


def profiles(f, obs):
    data = pd.read_csv(f)
    data = data[data.state == 'released']
    out = []
    for row in obs.itertuples():
        column = {'Sxx': 'S11', 'Syy': 'S22'}.get(row.component, row.component) + '_MPa'
        surface = {'bot': 'bottom', 'bottom': 'bottom', 'top': 'top'}[row.surface.lower()]
        line = data[data.surface == surface].sort_values('x_mm')
        x = line.x_mm.to_numpy() - row.x_mm
        if np.any(np.diff(x) <= 0) or x[0] > -5 or x[-1] < 5:
            raise ValueError('Check interpolation domain')
        out.append((x, line[column].to_numpy()))
    return out


def extrema(profiles_a, profiles_b, low, high, limit):
    def values(s):
        return np.array([[np.interp(s, x, y) for x, y in profiles]
                         for profiles in (profiles_a, profiles_b)])

    def contrast(v):
        a, b = v
        d = b - a
        return np.array([np.mean(d * (b + a) - 2 * fun(d * low, d * high))
                         for fun in (np.maximum, np.minimum)])

    offsets = [-limit, limit]
    for x, _ in profiles_a + profiles_b:
        offsets.extend(x[(x > -limit) & (x < limit)])
    points = np.unique(offsets)
    shifts = list(points)
    for left, right in zip(points[:-1], points[1:]):
        a0, b0 = values(left)
        a1, b1 = values(right)
        d0, d1 = b0 - a0, b1 - a1
        switch = d0 * d1 < 0
        shifts.extend(left + (right - left) * d0[switch] / (d0[switch] - d1[switch]))
    points = np.unique(shifts)
    for left, right in zip(points[:-1], points[1:]):
        y0, y1 = contrast(values(left)), contrast(values(right))
        ym = contrast(values((left + right) / 2))
        q = 2 * (y0 + y1 - 2 * ym)
        r = y1 - y0 - q
        for a, b in zip(q, r):
            if a and 0 < -b / (2 * a) < 1:
                shifts.append(left - (right - left) * b / (2 * a))
    scores = np.stack([contrast(values(s)) for s in shifts])
    i, j = scores[:, 0].argmin(), scores[:, 1].argmax()
    return dict(lower_MPa2=scores[i, 0], upper_MPa2=scores[j, 1],
                argmin_mm=shifts[i], argmax_mm=shifts[j])


def rank(companion, folder):
    physical = companion / 'Enclosure' / 'Complement' / 'Physical'
    jobs = [
        (20, 'D01_20mm', 'Bilateral', 'Contact', 'Bilateral2/increment_surface.csv',
         'contact/table_C3D8_surface_stress.csv'),
        (10, 'D03_10mm', 'Wide', 'Narrow', 'SOURCE_B08_C04/surface_stress.csv',
         'SOURCE_B04_C02/surface_stress.csv')
    ]
    out = []
    summary = []
    for thickness, obs, model_a, model_b, file_a, file_b in jobs:
        data = pd.read_csv(companion / 'weld_data' / (obs + '_Stress_Observations.csv'))
        y, low, high = [data[key].to_numpy() for key in
                        ['stress_MPa', 'error_lower_MPa', 'error_upper_MPa']]
        if not np.all((low <= y) & (y <= high)):
            raise ValueError('Invalid stress ranges')
        pa, pb = profiles(physical / file_a, data), profiles(physical / file_b, data)
        a, b = [np.array([np.interp(0, x, v) for x, v in p]) for p in (pa, pb)]
        delta = (b - y)**2 - (a - y)**2
        order = np.argsort(-delta)
        for label, L, U in [('Centre', y, y), ('Span', low, high)]:
            for limit in [0, 5]:
                out.append(dict(plate_mm=thickness, model_a=model_a, model_b=model_b, markers=len(y),
                                values=label, limit_mm=limit, **extrema(pa, pb, L, U, limit)))
        for size in [0, 2]:
            keep = order[size:]
            for name, prediction in [('Zero', np.zeros_like(y)), (model_a, a), (model_b, b)]:
                error = prediction[keep] - y[keep]
                summary.append(dict(plate_mm=thickness, model=name, markers=len(keep),
                                    rmse_MPa=np.sqrt(np.mean(error**2)), mae_MPa=np.abs(error).mean(),
                                    bias_MPa=error.mean(), omitted='|'.join(data.point_id.iloc[order[:size]]),
                                    omitted_share_pct=100 * delta[order[:size]].sum() / delta.sum()))
    write(folder, 'ranking', out)
    write(folder, 'marker_errors', summary)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('destination', type=Path)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=False)
    plates(args.source, args.destination)
    rank(args.source, args.destination)
    strips(args.source, args.destination)
