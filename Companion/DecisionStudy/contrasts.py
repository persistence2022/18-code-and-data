from pathlib import Path
import argparse
import pandas as pd
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument('destination', type=Path)
args = parser.parse_args()
out = args.destination
out.mkdir(parents=True, exist_ok=False)
base = Path(__file__).resolve().parents[1]
raw = base / 'Enclosure' / 'Complement' / 'Results'


def write(rows, columns, name):
    pd.DataFrame(rows, columns=columns.split()).to_csv(out / (name + '.csv'), index=False, float_format='%.15g')


v = pd.read_csv(raw / 'Intervals.csv')
v = v.query("Case <= 10 and Method in ['Residual', 'ShiftSquare', 'Projection']").copy()
v['half'] = (v.Upper - v.Lower) / 2
keys = ['Case', 'Index', 'Variant']
rows = []
for force, b in v.groupby('ForceTol'):
    widths = b.pivot(index=keys, columns='Method', values='half')
    assert len(widths) == 67 and widths.notna().all().all()
    for name in ['Residual', 'ShiftSquare']:
        g = widths[[name, 'Projection']]
        ratio = g.Projection / g[name]
        per_case = g.groupby(level=0).median()
        for t in [3.5, 8.75, 17.5, 26.25, 35.0]:
            tmp = b.assign(unresolved=(b.Lower <= t) & (b.Upper > t))
            flags = tmp.pivot(index=keys, columns='Method', values='unresolved')
            gained = flags[name] & ~flags.Projection
            lost = ~flags[name] & flags.Projection
            rows.append([force, t, name, len(g), g[name].median(), g.Projection.median(),
                         100*(1-g.Projection.median()/g[name].median()), 100*(1-ratio).median(),
                         100*(1-per_case.Projection/per_case[name]).median(),
                         flags[name].sum(), flags.Projection.sum(), gained.sum(), lost.sum(),
                         flags[gained].index.get_level_values('Case').nunique()])
write(rows, 'force_N threshold_MPa comparator predictions comparator_half_MPa projection_half_MPa reduction_pct median_paired_reduction_pct median_case_reduction_pct open_comparator open_projection gained lost cases_gained', 'paired_blocks')

v = pd.read_csv(base / 'Outputs' / 'results' / 'bounds.csv')
rows = []
for key, b in v.groupby(['force_N', 'scope', 'method']):
    t = 17.5
    uncertain = (b.lower <= t) & (t < b.upper)
    assert len(b) == 1296
    assert not b.duplicated(['case', 'stride', 'output']).any()
    assert not ((b.upper <= t) & (b.reference_lo > t)).any()
    assert not ((b.lower > t) & (b.reference_hi <= t)).any()
    rows.append([*key, len(b), b[['case', 'stride']].drop_duplicates().shape[0],
                 (b.reference_hi <= t).sum(), uncertain.sum(),
                 b.loc[uncertain, ['case', 'stride']].drop_duplicates().shape[0],
                 b.loc[uncertain, 'case'].nunique()])
write(rows, 'force_N scope method comparisons candidates reference_pass open_outputs open_candidates open_configurations', 'strip_decisions')

rows = []
for domain, name, key, comparisons in [
        ('fixed', 'Timing', 'Case', [('Compatible', 'Reuse'), ('Compatible', 'Separate'), ('Compatible', 'Fresh')]),
        ('plate', 'PlateDurations', 'Target', [('Reset', 'Direct'), ('Interface', 'Direct')])]:
    pairs = pd.read_csv(raw / (name + '.csv')).pivot(index=[key, 'Repeat'], columns='Method', values='Total_s')
    for method, reference in comparisons:
        ratio = pairs[method] / pairs[reference]
        assert ratio.notna().all()
        for group, subset in ratio.groupby(level=0):
            rows.append([domain, group, method, reference, len(subset), (subset < 1).sum(), subset.median()])
write(rows, 'geometry input method reference pairs faster median_ratio', 'paired_costs')

v = pd.read_csv(raw / 'marker_contrasts.csv')
v = v.query("State == 'released' and Width_mm == 0 and B == 'Contact'").copy()
pick = v.ID.isin(['fig12c_bot_12', 'fig12c_bot_13'])
assert len(v) == 88 and pick.sum() == 2
rows = []
for label, b in [('all', v), ('without_two_root_positions', v.loc[~pick])]:
    ref = b.Observed
    a, c = (b.PredictionA-ref)**2, (b.PredictionB-ref)**2
    rows.append([label, len(b), np.sqrt((ref**2).mean()), np.sqrt(a.mean()), np.sqrt(c.mean()), (c-a).sum()])
write(rows, 'markers count zero_RMS_MPa bilateral_RMSE_MPa contact_RMSE_MPa change_in_SSE_MPa2', 'root_sensitivity')
