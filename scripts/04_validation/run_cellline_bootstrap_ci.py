#!/usr/bin/env python3
"""Cell-line joint bootstrap for the across-drug median GDSC association.

Resamples the 1,013 GDSC cell lines with replacement (one shared index per
replicate); for every drug, recomputes raw Spearman rho and the within-cancer-
type rank-residualised partial rho; then takes the across-drug median.
This preserves the shared cell-line structure across the 286 drugs.

Outputs: results/control/bootstrap_gdsc_ci_summary.json
         results/control/bootstrap_gdsc_ci_replicates.csv
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/control'
B = 2000
SEED = 42

net = pd.read_csv(ROOT / 'results/gdsc/gdsc_netith_cell_lines.csv')
ic = pd.read_csv('/Volumes/Mac DS/data/gdsc_download/GDSC2_IC50_all.csv',
                 usecols=['DATASET', 'CELL_LINE_NAME', 'CANCER_TYPE', 'DRUG_NAME', 'LN_IC50'])
ic = ic[ic.DATASET == 'GDSC2'].dropna(subset=['LN_IC50'])
# restrict to the 1,013 NetITH cell lines
ic = ic[ic.CELL_LINE_NAME.isin(set(net.cell_line))].copy()
ic = ic.merge(net, left_on='CELL_LINE_NAME', right_on='cell_line', how='inner')
# stable cell-line index
lines = net.cell_line.tolist()
line_idx = {l: i for i, l in enumerate(lines)}
ic['line_i'] = ic.CELL_LINE_NAME.map(line_idx)
ic['drug'] = ic.DRUG_NAME
ic = ic.dropna(subset=['NetITH', 'LN_IC50', 'CANCER_TYPE'])

drugs = sorted(ic.drug.unique())
data = {}
for d, g in ic.groupby('drug'):
    if len(g) < 30:
        continue
    # store full row indices / values for this drug
    data[d] = {
        'i': g.line_i.to_numpy(np.int64),
        'x': g.NetITH.to_numpy(float),
        'y': g.LN_IC50.to_numpy(float),
        'grp': pd.Categorical(g.CANCER_TYPE).codes.astype(np.int64),
        'k': int(g.CANCER_TYPE.nunique()),
    }
drugs = list(data)
print(f'drugs: {len(drugs)}; cell lines: {len(lines)}')


def one_drug(arr, take):
    """take = row counts for the 1013 cell lines (bincount of bootstrap)."""
    # expand rows according to counts; arr['i'] refers to cell-line index
    cnt = take[arr['i']]
    keep = cnt > 0
    if keep.sum() == 0:
        return np.nan, np.nan
    ii = arr['i'][keep]
    cntk = cnt[keep]
    # rows repeated by count
    x = np.repeat(arr['x'][keep], cntk)
    y = np.repeat(arr['y'][keep], cntk)
    g = np.repeat(arr['grp'][keep], cntk)
    if len(x) < 30:
        return np.nan, np.nan
    # raw Spearman with ties (rankdata default average)
    rho = np.corrcoef(rankdata(x), rankdata(y))[0, 1]
    # partial: center ranks within cancer type
    rx = rankdata(x).astype(float)
    ry = rankdata(y).astype(float)
    for code in np.unique(g):
        m = g == code
        rx[m] -= rx[m].mean()
        ry[m] -= ry[m].mean()
    sx, sy = rx.std(), ry.std()
    partial = np.corrcoef(rx, ry)[0, 1] if sx > 0 and sy > 0 else np.nan
    return rho, partial


rng = np.random.default_rng(SEED)
rows = []
for b in range(B):
    # one shared resample of the 1,013 cell lines
    idx = rng.integers(0, len(lines), size=len(lines))
    take = np.bincount(idx, minlength=len(lines))
    rhos, parts = [], []
    for d in drugs:
        r, p = one_drug(data[d], take)
        if np.isfinite(r):
            rhos.append(r)
        if np.isfinite(p):
            parts.append(p)
    rows.append({'replicate': b, 'median_rho': float(np.median(rhos)),
                 'median_partial': float(np.median(parts)),
                 'n_drugs': len(rhos)})
    if (b + 1) % 100 == 0:
        print(f'{b+1}/{B}', flush=True)

bs = pd.DataFrame(rows)
bs.to_csv(OUT / 'bootstrap_gdsc_ci_replicates.csv', index=False)
q = lambda col: [float(np.quantile(bs[col], 0.025)), float(np.quantile(bs[col], 0.975))]
summ = {
    'B': B, 'seed': SEED,
    'n_cell_lines': len(lines), 'n_drugs': len(drugs),
    'median_rho_point': float(np.median([np.corrcoef(rankdata(data[d]['x']), rankdata(data[d]['y']))[0,1] for d in drugs])),
    'median_partial_point': float(np.median([one_drug(data[d], np.ones(len(lines), dtype=int))[1] for d in drugs])),
    'median_rho_ci95': q('median_rho'),
    'median_partial_ci95': q('median_partial'),
    'n_drugs_per_replicate_min': int(bs.n_drugs.min()),
    'n_drugs_per_replicate_median': float(bs.n_drugs.median()),
}
(OUT / 'bootstrap_gdsc_ci_summary.json').write_text(json.dumps(summ, indent=2))
print(json.dumps(summ, indent=2))
