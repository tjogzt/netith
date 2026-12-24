#!/usr/bin/env python3
"""P01 supplement: bulk-level cross-validation of the AP-1 CRISPRi result.
Uses the official figshare bulk pseudobulk file
(K562_gwps_normalized_bulk_01.h5ad; figshare 20029387 / file 35773217)
obtained via Zenodo record 14237197 on 2026-12-06.
Computes NetITH per guide pseudobulk row with the identical construction as
run_gwps_full_ap1.py, then compares AP-1-targeting guides with non-targeting
controls present in the file. Pre-specified in P01_PROTOCOL.md addendum H.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : results/P01_supplement/k562_gwps_normalized_bulk_01.h5ad; results/focused_genes_collectri.txt; data/collectri_network.csv
Outputs : results/P01_supplement/{k562_gwps_bulk_netith_crossval.csv, k562_gwps_bulk_netith_crossval_summary.json}
"""
import json
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement'
BULK = OUT / 'k562_gwps_normalized_bulk_01.h5ad'

a = ad.read_h5ad(BULK)
rownames = np.array(a.obs.index.astype(str))
gene_of = np.array([r.split('_')[1] for r in rownames])

foc = [g.strip() for g in (ROOT / 'results/focused_genes_collectri.txt')
       .read_text().splitlines() if g.strip()]
var_genes = np.array(a.var.gene_name.astype(str))
genes = [g for g in foc if g in set(var_genes)]
net = pd.read_csv(ROOT / 'data/collectri_network.csv')
gs = set(genes)
nf = net[net.source.isin(gs) & net.target.isin(gs)]
gi = {g: i for i, g in enumerate(genes)}
edges = [(gi[r.source], gi[r.target], abs(float(r.weight))) for _, r in nf.iterrows()]

gcol = {g: int(np.where(var_genes == g)[0][0]) for g in genes}
X = a.X
if hasattr(X, 'toarray'):
    X = X.toarray()
Xf = X.astype(np.float64)

def netith_of(z):
    ng = len(genes)
    A = np.zeros((ng, ng))
    for (i, j, w) in edges:
        v = w * abs(z[i]) * abs(z[j])
        A[i, j] = v
        A[j, i] = v
    deg = A.sum(1)
    L = np.diag(deg) - A
    ev = np.linalg.eigvalsh(L)
    ev = ev[ev > 1e-12]
    tot = ev.sum()
    if tot <= 0:
        return 0.0
    rho = ev / tot
    return -float(np.sum(rho * np.log2(rho)))

mu = Xf.mean(0)
sd = Xf.std(0, ddof=0)
sd[sd == 0] = np.nan

rows = []
for k, gn in enumerate(gene_of):
    z = np.full(len(genes), 0.0)
    for i, g in enumerate(genes):
        v = Xf[k, gcol[g]]
        s = sd[gcol[g]]
        z[i] = np.clip((v - mu[gcol[g]]) / s, -3, 3) if s and not np.isnan(s) else 0.0
    rows.append((rownames[k], gn, netith_of(z)))
df = pd.DataFrame(rows, columns=['row', 'gene', 'netith'])

AP1 = ['JUN', 'FOS', 'FOSL1', 'ATF3', 'STAT3', 'JUNB', 'JUND', 'FOSB']
ctrl_m = df.gene == 'non-targeting'
rest_m = ~ctrl_m & ~df.gene.isin(AP1)
ap1_m = df.gene.isin(AP1)

def pooled_d(x, y):
    n1, n2 = len(x), len(y)
    s = np.sqrt(((n1 - 1) * x.var(ddof=1) + (n2 - 1) * y.var(ddof=1)) / (n1 + n2 - 2))
    return (x.mean() - y.mean()) / s if s > 0 else np.nan

def boot_ci(x, y, n=2000, seed=42):
    rng = np.random.default_rng(seed)
    ds = []
    xa, ya = np.asarray(x), np.asarray(y)
    for _ in range(n):
        xb = rng.choice(xa, len(xa), replace=True)
        yb = rng.choice(ya, len(ya), replace=True)
        ds.append(pooled_d(xb, yb))
    ds = np.array(ds)
    return float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))

ctrl = df.loc[ctrl_m, 'netith'].values
rest = df.loc[rest_m, 'netith'].values
print('rows total', len(df), '| non-targeting', len(ctrl), '| other-gene guides',
      len(rest), '| genes in NetITH', len(genes), '| edges', len(edges))

def test(x, y, label):
    d = pooled_d(x, y)
    mw = mannwhitneyu(x, y, alternative='two-sided').pvalue
    lo, hi = boot_ci(x, y)
    print(f'{label}: n1={len(x)} n2={len(y)} mean1={x.mean():.4f} mean2={y.mean():.4f} '
          f'd={d:+.4f} 95%CI [{lo:+.4f},{hi:+.4f}] MW p={mw:.4g}')
    return d, mw, lo, hi

ap1 = df.loc[ap1_m, 'netith'].values
out = {'n_rows': int(len(df)), 'n_controls': int(len(ctrl)), 'n_genes': len(genes),
       'n_edges': len(edges), 'n_ap1_guides': int(len(ap1))}
out['ap1_vs_ctrl'] = dict(zip(['d', 'mw_p', 'ci_lo', 'ci_hi'], test(ap1, ctrl, 'AP-1 vs control')))
test(rest, ctrl, 'other genes vs control (calibration)')

per = []
fe = a.obs.fold_expr.values
for g in AP1:
    m = df.gene == g
    if not m.any():
        print(g, 'absent')
        continue
    x = df.loc[m, 'netith'].values
    d, mw, lo, hi = test(x, ctrl, f'{g} vs control')
    kfe = fe[m]
    per.append({'target': g, 'n': int(m.sum()), 'd': d, 'ci_lo': lo, 'ci_hi': hi,
                'mw_p': mw, 'fold_expr_median': float(np.nanmedian(kfe))})
per_df = pd.DataFrame(per)
per_df.to_csv(OUT / 'k562_gwps_bulk_netith_crossval.csv', index=False)

# knockdown dose-response within AP-1 guides
m2 = ap1_m & ~np.isnan(fe)
r, p = spearmanr(fe[m2], df.loc[m2, 'netith'].values)
out['kd_dose_response'] = {'spearman_r': float(r), 'p': float(p), 'n': int(m2.sum())}
print(f'NetITH vs fold_expr (AP-1 guides): Spearman r={r:.3f} p={p:.4g} n={int(m2.sum())}')

json.dump(out, open(OUT / 'k562_gwps_bulk_netith_crossval_summary.json', 'w'), indent=2)
print('wrote', OUT / 'k562_gwps_bulk_netith_crossval_summary.json')
print(per_df.to_string(index=False))
