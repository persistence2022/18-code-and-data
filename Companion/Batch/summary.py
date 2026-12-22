import argparse
import json
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

base = Path(__file__).resolve().parent
design = json.loads((base / 'design.json').read_text(encoding='utf-8-sig'))
keys = ['path','size','stride_rotation','method_rotation']


def summarize(folder):
    data = pd.read_csv(folder/'times.csv')
    counts = pd.read_csv(folder/'intervals.csv')
    if data.empty:
        raise ValueError('No timed cycles')
    if data.duplicated(keys+['method']).any() or (data.groupby(keys).size()!=5).any():
        raise ValueError('Incomplete groups of methods')
    if (data.passes+data.failures!=data['size']*6).any():
        raise ArithmeticError('Incomplete decisions')
    if not np.allclose(data.total_s,data.candidate_s+data.comparison_s):
        raise ArithmeticError('Time accounting')
    data['returns'] = data.candidate_returns+data.comparison_returns
    data['solves'] = data.candidate_solves+data.comparison_solves
    baseline = data.loc[data.method=='tight',keys+['total_s','comparison_s','returns','solves','comparison_returns']]
    pair = data.merge(baseline,on=keys,validate='many_to_one',suffixes=('','_tight'))
    pair['time_ratio'] = pair.total_s/pair.total_s_tight
    pair['comparison_ratio'] = pair.comparison_s/pair.comparison_s_tight
    stats = []
    for (name,n,method),rows in pair.groupby(['path','size','method'],sort=True):
        if len(rows)%len(design['strides']) or not np.all(rows.groupby('stride_rotation').size()==len(rows)//len(design['strides'])):
            raise ValueError('Incomplete rotations')
        D = rows.comparison_returns_tight.to_numpy()
        A = rows.comparison_returns.to_numpy()-rows.fallback.to_numpy()*D
        if np.ptp(D) or np.ptp(A):
            raise ArithmeticError('Nonconstant comparison work')
        raw = counts.loc[(counts.path==name)&(counts.method==method)]
        candidates = len(design['strides'])
        h = raw.loc[raw.initial=='open','stride'].nunique()
        p = 1-comb(candidates-h,n)/comb(candidates,n)
        entry = {'path':name,'size':n,'method':method,'repetitions':len(rows),
                 'open_full_set':int((raw.initial=='open').sum()),
                 'pass_full_set':int((raw.final=='pass').sum()),
                 'fail_full_set':int((raw.final=='fail').sum()),
                 'affected_strides':h,'uniform_subset_fallback':p,
                 'uniform_subset_comparison_returns':A[0]+p*D[0],
                 'tight_returns':int(D[0]),'initial_returns':int(A[0]),
                 'break_even_fallback':1-A[0]/D[0],
                 'fallback_batches':int(rows.fallback.sum()),'fallback_fraction':rows.fallback.mean(),
                 'median_total_s':rows.total_s.median(),'median_comparison_s':rows.comparison_s.median(),
                 'total_ratio_q25':rows.time_ratio.quantile(.25),'total_ratio_median':rows.time_ratio.median(),
                 'total_ratio_q75':rows.time_ratio.quantile(.75),
                 'comparison_ratio_median':rows.comparison_ratio.median(),
                 'faster_batches':int((rows.time_ratio<1).sum()),
                 'mean_total_returns':rows.returns.mean(),'mean_total_solves':rows.solves.mean(),
                 'returns_ratio':rows.returns.sum()/rows.returns_tight.sum(),
                 'solves_ratio':rows.solves.sum()/rows.solves_tight.sum()}
        stats.append(entry)
    pd.DataFrame(stats).to_csv(folder/'summary.csv',index=False)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('folder',type=Path)
    summarize(parser.parse_args().folder)
