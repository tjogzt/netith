#!/usr/bin/env python3
"""Correlate the published-SCENT signaling entropy on GDSC with the 286-drug panel.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
Inputs  : Dataset paths resolved through `scripts/netith_paths.py` and the path definitions in this file.
Outputs : Result tables and figures under the repository `results/` tree (paths defined in this file).
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[3]
SR = ROOT / 'results/control/scent_sr_gdsc.csv'
IC50 = Path(str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv"))
MIN_LINES = 30

sr = pd.read_csv(SR).set_index('cell_line')['SR']
ic = pd.read_csv(IC50); ic = ic[ic.DATASET == 'GDSC2']
piv = ic.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')
net = pd.read_csv(ROOT / 'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH']
common = sorted(set(sr.index) & set(piv.index) & set(net.index))
rows = []
for d in piv.columns:
    y = piv.loc[common, d]; ok = y.notna()
    if ok.sum() < MIN_LINES: continue
    rho, p = spearmanr(sr.loc[common][ok.to_numpy()], y[ok.to_numpy()])
    rows.append({'drug': d, 'n': int(ok.sum()), 'rho': float(rho), 'p': float(p)})
df = pd.DataFrame(rows); df['fdr'] = multipletests(df['p'], method='fdr_bh')[1]
df.to_csv(ROOT / 'results/control/scent_sr_drugs.csv', index=False)
out = {
    'implementation': 'SCENT v1.2 (GitHub aet21/SCENT, commit 149687320240c34d5b4818e1d598730b1634e854), '
                      'DoIntegPPI + CompSRana sourced from the package; HPRD PPI net13Jun12.m',
    'n_lines': len(common), 'n_drugs': int(len(df)), 'sr_min': float(sr.loc[common].min()),
    'sr_max': float(sr.loc[common].max()), 'sr_cv': float(sr.loc[common].std() / sr.loc[common].mean()),
    'scent_drug': {'median_rho': float(df.rho.median()), 'n_positive': int((df.rho > 0).sum()),
                   'n_fdr05': int((df.fdr < 0.05).sum())},
    'sr_vs_netith_spearman': float(spearmanr(sr.loc[common], net.loc[common]).statistic),
}
netrho = []
for d in piv.columns:
    y = piv.loc[common, d]; ok = y.notna()
    if ok.sum() >= MIN_LINES:
        netrho.append(spearmanr(net.loc[common][ok.to_numpy()], y[ok.to_numpy()]).statistic)
out['netith_drug'] = {'median_rho': float(pd.Series(netrho).median()),
                      'n_positive': int((pd.Series(netrho) > 0).sum()),
                      'n_drugs': len(netrho)}
with open(ROOT / 'results/control/scent_external_pipeline.json', 'w') as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))
