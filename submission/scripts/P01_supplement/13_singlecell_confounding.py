#!/usr/bin/env python3
"""P1: single-cell compendium outcome signal — confounding adjustment.
M1 unadjusted; M2 +log10(n_cells); M3 +log10(n_cells)+cancer_type FE.
Pre-specified in results/P01_supplement/P01_PROTOCOL.md.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
Inputs  : Dataset paths resolved through `scripts/netith_paths.py` and the path definitions in this file.
Outputs : Result tables and figures under the repository `results/` tree (paths defined in this file).
"""
import json
import numpy as np
import pandas as pd
from pathlib import Path
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement'
df = pd.read_csv(ROOT / 'results' / 'netith_collectri_results.csv')
df['y'] = (df['outcome'] == 'Favourable').astype(int)
df['z_e'] = (df['netith_e'] - df['netith_e'].mean()) / df['netith_e'].std()
df['log_n'] = np.log10(df['n_cells'])

def run(Xd, label):
    m = sm.Logit(df['y'], Xd).fit(disp=0)
    return dict(model=label, or_per_sd=float(np.exp(m.params['z_e'])),
                p=float(m.pvalues['z_e']),
                ci=[float(np.exp(m.conf_int().loc['z_e',0])), float(np.exp(m.conf_int().loc['z_e',1]))],
                n=len(df), loglik=float(m.llf))

res = []
res.append(run(sm.add_constant(df[['z_e']]), 'M1_unadjusted'))
res.append(run(sm.add_constant(df[['z_e','log_n']]), 'M2_ncells'))
ct = pd.get_dummies(df['cancer_type'], prefix='ct', drop_first=True).astype(float)
X = pd.concat([df[['z_e','log_n']], ct], axis=1)
res.append(run(sm.add_constant(X), 'M3_ncells_cancertype'))

# per-cancer-type counts
counts = df.groupby('cancer_type')['y'].agg(['count','sum']).to_dict('index')
out = {'models': res, 'n': len(df), 'n_cancer_types': df.cancer_type.nunique(),
       'per_cancer': {k: {'n': int(v['count']), 'favourable': int(v['sum'])} for k,v in counts.items()},
       'netith_e_mean': float(df.netith_e.mean()), 'netith_e_sd': float(df.netith_e.std())}
(OUT / 'singlecell_confounding_summary.json').write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
