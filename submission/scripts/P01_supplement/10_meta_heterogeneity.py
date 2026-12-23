#!/usr/bin/env python3
"""P1: meta-analysis heterogeneity decomposition (subgroups + meta-regression).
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
df = pd.read_csv(ROOT / 'results' / 'meta_analysis' / 'cross_cohort_results.csv')
df = df[df['endpoint'] == 'OS'].copy()
df = df[(df['category']=='per_cancer') & (df['n_events']>=50)].copy()
df = df.dropna(subset=['log_hr', 'se'])
df['v'] = df['se'] ** 2

LINEAGE = {
 'Adenocarcinoma': ['BRCA','COAD','LUAD','PAAD','PRAD','STAD','UCEC','OV','READ'],
 'Squamous/HeadNeck': ['BLCA','CESC','ESCA','HNSC','LUSC'],
 'Hematologic': ['DLBC','LAML'],
 'Brain': ['GBM','LGG'],
 'Other': ['KIRC','KIRP','LIHC','SARC','SKCM','TGCT','THCA','PCPG','MESO','ACC','CHOL','UVM'],
}

def dl(lo, se):
    """DerSimonian-Laird random effects estimate + 95% CI, I2."""
    w = 1 / se ** 2
    fe = (lo * w).sum() / w.sum()
    Q = (w * (lo - fe) ** 2).sum()
    k = len(lo)
    if k <= 1:
        return dict(theta=fe, se=np.sqrt(1 / w.sum()), tau2=0.0, Q=Q, k=k, I2=0.0)
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    w2 = 1 / (se ** 2 + tau2)
    theta = (lo * w2).sum() / w2.sum()
    se_theta = np.sqrt(1 / w2.sum())
    I2 = max(0.0, (Q - (k - 1)) / Q * 100) if Q > 0 else 0.0
    return dict(theta=theta, se=se_theta, tau2=tau2, Q=Q, k=k, I2=I2)

res = {}
overall = dl(df['log_hr'].values, df['se'].values)
res['overall'] = dict(theta=overall['theta'], se=overall['se'],
                      hr=float(np.exp(overall['theta'])),
                      ci=[float(np.exp(overall['theta']-1.96*overall['se'])), float(np.exp(overall['theta']+1.96*overall['se']))],
                      Q=overall['Q'], I2=overall['I2'], k=overall['k'], tau2=overall['tau2'])
subgroups = {}
for name, types in LINEAGE.items():
    sub = df[df['cancer'].isin(types)]
    if len(sub) == 0: continue
    r = dl(sub['log_hr'].values, sub['se'].values)
    subgroups[name] = dict(k=r['k'], hr=float(np.exp(r['theta'])), se=r['se'],
                           ci=[float(np.exp(r['theta']-1.96*r['se'])), float(np.exp(r['theta']+1.96*r['se']))],
                           I2=r['I2'], Q=r['Q'])
res['subgroups'] = subgroups

# Q-between
th_all, se_all = overall['theta'], overall['se']
q_b = sum(1/(subgroups[g]['se']**2) * (np.log(subgroups[g]['hr']) - th_all)**2 for g in subgroups)
df_qb = len(subgroups) - 1
import scipy.stats as st
res['Q_between'] = dict(Q=q_b, df=df_qb, p=float(1-st.chi2.cdf(q_b, df_qb)))

# meta-regression
def meta_reg(x):
    """RE meta-regression: iterate tau2 (DL on residuals) + WLS with weights 1/(v+tau2)."""
    Xd = sm.add_constant(x)
    tau2 = 0.0
    for _ in range(100):
        w = 1.0 / (df['v'].values + tau2)
        fit = sm.WLS(df['log_hr'].values, Xd, weights=w).fit()
        res_ = df['log_hr'].values - Xd @ fit.params
        Q = (w * res_**2).sum()
        k = len(df)
        denom = (w.sum() - (w**2).sum() / w.sum())
        tau2_new = max(0.0, (Q - (k - Xd.shape[1])) / denom) if denom > 0 else 0.0
        if abs(tau2_new - tau2) < 1e-8:
            tau2 = tau2_new; break
        tau2 = tau2_new
    w = 1.0 / (df['v'].values + tau2)
    fit = sm.WLS(df['log_hr'].values, Xd, weights=w).fit()
    return dict(slope=float(fit.params[1]), se=float(fit.bse[1]), p=float(fit.pvalues[1]),
                intercept=float(fit.params[0]), tau2=float(tau2))
res['meta_regression'] = {
  'log_n_events': meta_reg(np.log(df['n_events'].values.astype(float))),
}
res['meta_regression']['log_n'] = meta_reg(np.log(df['n'].values.astype(float)))

(OUT / 'meta_heterogeneity_summary.json').write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
# also save per-cancer subgroup table
df['lineage'] = df['cancer'].map({t:g for g,ts in LINEAGE.items() for t in ts})
df.to_csv(OUT / 'meta_heterogeneity_per_cancer.csv', index=False)
