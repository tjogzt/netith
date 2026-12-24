#!/usr/bin/env python3
"""P0 supplement E: observational CRISPR (DepMap 26Q1 Chronos) support for AP-1 drivers.
Pre-specified in results/P01_supplement/P01_PROTOCOL.md.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : results/submission/tables/Supplementary_Table_01_gdsc_netith_cell_lines.csv; data/external/depmap_metadata.csv; $NETITH_DATA_ROOT/CRISPRGeneEffect.csv; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv
Outputs : results/P01_supplement/crispr_observational_summary.json
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import csv, json, time
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, wilcoxon

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement'
CHRONOS = str(DATA_ROOT / "CRISPRGeneEffect.csv")
META = str(REPO_ROOT / "data/external/depmap_metadata.csv")
IC50 = str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv")

def norm(x): return ''.join(ch for ch in str(x).upper() if ch.isalnum())

t0=time.time()
TFS = ['JUN', 'FOS', 'FOSL1', 'ATF3', 'STAT3']
rows = {tf: [] for tf in TFS}
accs = []
with open(CHRONOS) as f:
    rd = csv.reader(f)
    header = next(rd)
    gidx = {g.split(' ')[0]: i for i, g in enumerate(header)}
    idx = {tf: gidx[tf] for tf in TFS}
    for line in rd:
        if not line: continue
        accs.append(line[0])
        for tf in TFS:
            v = line[idx[tf]] if idx[tf] < len(line) else ''
            rows[tf].append(float(v) if v else np.nan)
print('chronos loaded %.0fs' % (time.time()-t0), flush=True)

meta = pd.read_csv(META)
id2name = {r['depmap_id']: norm(r['stripped_cell_line_name']) for _, r in meta.iterrows()}
colnames = [id2name.get(a, norm(a)) for a in accs]
chr_df = pd.DataFrame(rows, index=colnames).dropna()

net = pd.read_csv(ROOT/'results/submission/tables/Supplementary_Table_01_gdsc_netith_cell_lines.csv')
net['norm'] = net['cell_line'].map(norm)
chr_df.index.name='norm'
m = net.set_index('norm').join(chr_df, how='inner')
print('matched cell lines', len(m), '%.0fs' % (time.time()-t0), flush=True)

res = {'n_matched': len(m)}
for tf in TFS:
    r, p = spearmanr(m[tf], m['NetITH'])
    res['chronos_'+tf] = dict(rho=float(r), p=float(p), n=len(m))

# JUN-dependency stratified drug association
med = m['JUN'].median()
hi = m[m['JUN'] >= med].index
lo = m[m['JUN'] < med].index
ic = pd.read_csv(IC50, usecols=['CELL_LINE_NAME','DRUG_ID','LN_IC50'])
ic['norm'] = ic['CELL_LINE_NAME'].map(norm)
drugs = ic.groupby('DRUG_ID').size()
use = drugs[drugs>=30].index
rows_h, rows_l = [], []
for d in use:
    sub = ic[ic['DRUG_ID']==d]
    sh = sub[sub['norm'].isin(hi)].dropna(subset=['LN_IC50'])
    sl = sub[sub['norm'].isin(lo)].dropna(subset=['LN_IC50'])
    if len(sh) < 30 or len(sl) < 30: continue
    nh = sh.set_index('norm').reindex(hi)['LN_IC50'].dropna()
    nl = sl.set_index('norm').reindex(lo)['LN_IC50'].dropna()
    rh = spearmanr(nh.values, m.loc[nh.index, 'NetITH'].values)[0]
    rl = spearmanr(nl.values, m.loc[nl.index, 'NetITH'].values)[0]
    rows_h.append(rh); rows_l.append(rl)
res['jun_dep_stratified'] = dict(
    n_drugs=len(rows_h),
    high_dep_median_rho=float(np.median(rows_h)), high_dep_pct_positive=float(np.mean(np.array(rows_h)>0)*100),
    low_dep_median_rho=float(np.median(rows_l)), low_dep_pct_positive=float(np.mean(np.array(rows_l)>0)*100),
    wilcoxon_p=float(wilcoxon(rows_h, rows_l).pvalue),
)
print(json.dumps(res, indent=1))
(OUT/'crispr_observational_summary.json').write_text(json.dumps(res, indent=1))
print('DONE %.0fs' % (time.time()-t0))
