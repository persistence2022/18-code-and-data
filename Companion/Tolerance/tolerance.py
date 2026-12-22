import argparse
import csv
import os
import sys
from pathlib import Path
from time import perf_counter

sys.dont_write_bytecode = True
for key in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
companion = root.parent
sys.path.insert(0, str(companion / 'Batch'))
import benchmark as b

methods = [
    ('T', 'tight', b.tight),
    ('Q3', 'quadratic', 0.001),
    ('Q2', 'quadratic', 0.01),
    ('SQ2', 'shift_quadratic', 0.01),
    ('SP2', 'shift_projection', 0.01),
    ('SP1', 'shift_projection', 0.1),
]
tolerances = [0.1, 0.05, 0.025, 0.01, 0.001, 0.0001, 1e-6, 1e-8, 1e-10]


def write(folder, name, columns, rows):
    with (folder / name).open('w', newline='', encoding='utf-8') as stream:
        table = csv.writer(stream)
        table.writerow(columns.split())
        table.writerows(rows)


def scan(folder):
    rows = []
    for path in ('A', 'B'):
        model = b.assemble(path)
        values, _, _ = b.predict(model, b.strides)
        _, _, target = b.compare(values, b.assess(model, 'tight'))
        if np.any(target == 0):
            raise ArithmeticError('Tight comparison unresolved')
        for force in tolerances:
            b.study['comparison_force_N'] = force
            for kind in ('quadratic', 'shift_projection', 'shift_quadratic', 'projection'):
                aux = b.assess(model, kind)
                lo, hi, flag = b.compare(values, aux)
                if np.any((flag != 0) & (flag != target)):
                    raise ArithmeticError('Inconsistent stress decision')
                uncertain = flag == 0
                passed = flag == 1
                failed = flag == -1
                rows.append([path, kind, force, *aux[2:], uncertain.sum(),
                             uncertain.any(axis=1).sum(), passed.sum(), failed.sum(),
                             hi[passed].max(), lo[failed].min()])
    write(folder, 'sensitivity.csv',
          'input method force_N solves updates open_outputs open_schedules '
          'passes fails max_pass_upper_MPa min_fail_lower_MPa', rows)


def configuration_costs(folder):
    bounds = pd.read_csv(companion / 'Outputs/results/bounds.csv')
    work = pd.read_csv(companion / 'Strip/results/work.csv')
    predictions = work.loc[work.role == 'candidate', 'material_returns'].sum()
    comparisons = work[work.role != 'candidate'].pivot(
        index='case', columns='force_N', values='material_returns')
    if len(comparisons) != 24 or comparisons.isna().any().any():
        raise ValueError('Missing strip configurations')
    tight = comparisons[b.tight].sum()
    rows = []
    for force in (0.1, 0.01, 0.0001):
        for kind in ('quadratic', 'projection', 'shift_quadratic', 'shift_projection'):
            batch = bounds[(bounds.scope == 'history') & (bounds.method == kind)
                           & (bounds.force_N == force)]
            if len(batch) != 1296 or batch.duplicated(['case', 'stride', 'output']).any():
                raise ValueError('Incomplete set of hydrostatic outputs')
            target = (batch.reference_hi <= b.tau) | (batch.reference_lo > b.tau)
            if not target.all():
                raise ArithmeticError('Tight comparison unresolved')
            uncertain = (batch.lower <= b.tau) & (batch.upper > b.tau)
            cases = batch.loc[uncertain, 'case'].unique()
            initial = comparisons[force].sum()
            fallback = comparisons.loc[cases, b.tight].sum()
            total = initial + fallback
            rows.append([force, kind, uncertain.sum(), len(cases), initial, fallback, total,
                         tight, predictions, total / tight, (total + predictions) / (tight + predictions)])
    columns = 'tol method open cases original fallback total tight pred comparison_ratio total_ratio'
    pd.DataFrame(rows, columns=columns.split()).to_csv(folder / 'configuration_costs.csv', index=False)


def time_batches(folder):
    rows = []
    for rep in range(-1, 12):
        for path in ('AB' if rep % 2 == 0 else 'BA'):
            start = perf_counter()
            model = b.assemble(path)
            values, _, prediction_updates = b.predict(model, b.strides)
            candidate = perf_counter() - start
            offset = rep % len(methods)
            decisions = []
            for name, kind, force in methods[offset:] + methods[:offset]:
                b.study['comparison_force_N'] = force
                start = perf_counter()
                unresolved, solves, updates, _, _, flags = b.resolve(model, values, kind)
                elapsed = perf_counter() - start
                decisions.append(flags)
                if rep >= 0:
                    rows.append([path, rep, name, candidate, elapsed, candidate + elapsed,
                                 unresolved, solves, updates, prediction_updates])
            if not np.all(np.array(decisions) == decisions[0]):
                raise ArithmeticError('Inconsistent final decisions')
    write(folder, 'paired_times.csv',
          'input rep method candidate compare total open solves updates pred_updates', rows)


def summarize(source, folder):
    times = pd.read_csv(source)
    if set(times.input) != {'A', 'B'} or not np.allclose(times.total, times.candidate + times['compare']):
        raise ValueError('Incomplete timing data')
    rows = []
    for path, group in times.groupby('input'):
        table = group.pivot(index='rep', columns='method', values='total')
        if table.shape != (12, 6) or table.isna().any().any() or set(table) != {k[0] for k in methods}:
            raise ValueError('Incomplete timing pairs')
        ratios = table.div(table['T'], axis=0)
        for name, subset in group.groupby('method'):
            if (subset[['open', 'updates', 'pred_updates']].nunique() != 1).any():
                raise ArithmeticError('Inconsistent operation counts')
            rows.append([path, name, len(subset), subset.open.iloc[0], subset.updates.iloc[0],
                         subset.pred_updates.iloc[0], *ratios[name].quantile([0.25, 0.5, 0.75]),
                         (ratios[name] < 1).sum(), subset.total.sum() / table['T'].sum()])
    columns = 'input method pairs open updates pred_updates p25 median p75 faster pooled'
    pd.DataFrame(rows, columns=columns.split()).to_csv(folder / 'timing_summary.csv', index=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('destination', type=Path)
    parser.add_argument('--timing', action='store_true')
    args = parser.parse_args()
    folder = args.destination
    folder.mkdir(parents=True, exist_ok=False)
    configuration_costs(folder)
    scan(folder)
    if args.timing:
        time_batches(folder)
    source = folder if args.timing else root / 'results'
    summarize(source / 'paired_times.csv', folder)

