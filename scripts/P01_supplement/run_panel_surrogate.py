#!/usr/bin/env python3
"""P1: panel-compatible surrogate for NetITH. GDSC-trained ridge -> TCGA transfer with recalibration.
Pre-specified in results/P01_supplement/P01_PROTOCOL.md. seed 42.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; results/submission/tables/Supplementary_Table_01_gdsc_netith_cell_lines.csv; Supplementary_Table_02_tcga_netith.csv; results/focused_genes_collectri.txt; $NETITH_DATA_ROOT/xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz
Outputs : results/P01_supplement/panel_surrogate_summary.json
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import json, time
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV, Ridge
from sklearn.model_selection import KFold
from sklearn.linear_model import LinearRegression

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement'
SEED = 42

def zscore(X):
    mu = X.mean(0); sd = X.std(0) + 1e-10
    return (X - mu) / sd

t0 = time.time()
# --- GDSC ---
expr = pd.read_csv(str(REPO_ROOT / "data/gdsc/rna_expr.csv"), index_col=0)
annot = pd.read_csv(str(REPO_ROOT / "data/gdsc/cell_annot.csv"), index_col=0)
def norm(x):
    return ''.join(ch for ch in str(x).upper() if ch.isalnum())
idmap = {norm(k): norm(v) for k, v in annot['cellid'].items()}
expr.columns = [idmap.get(norm(c), norm(c)) for c in expr.columns]
expr = expr.loc[:, ~expr.columns.duplicated(keep='first')]
netg = pd.read_csv(ROOT/'results/submission/tables/Supplementary_Table_01_gdsc_netith_cell_lines.csv')
cells = [c for c in netg['cell_line'] if norm(c) in expr.columns]
netg = netg[netg['cell_line'].isin(cells)]
expr.columns = [norm(c) for c in expr.columns]
expr = expr[[norm(c) for c in cells]]
sym = pd.read_csv(str(REPO_ROOT / "data/gdsc/ensg_symbol_map.csv"), nrows=5)
print('sym cols', sym.columns.tolist())
print('gdsc matched cells', len(cells), 'of', len(netg))
# map ensg->symbol
smap = pd.read_csv(str(REPO_ROOT / "data/gdsc/ensg_symbol_map.csv"))
smap = smap.set_index(smap.columns[0])[smap.columns[1]].to_dict()
expr.index = [smap.get(g, g) for g in expr.index]
expr = expr[~expr.index.duplicated(keep='first')]
netg = netg.set_index('cell_line').loc[cells]
y = netg['NetITH'].values.astype(float)
genes = expr.index.tolist()
G = expr.values.astype(np.float64)  # genes x cells
G = np.log2(G + 1.0)
std = G.std(1)
keep = std > 0.05
G = G[keep]; genes = [genes[i] for i in range(len(genes)) if keep[i]]
# gene-level z across cells, clip +/-4
Gz = (G - G.mean(1, keepdims=True)) / (G.std(1, keepdims=True) + 1e-10)
Gz = np.clip(Gz, -4, 4)
X = Gz.T  # cells x genes
print('GDSC X', X.shape, '%.0fs' % (time.time()-t0), flush=True)

# correlation-based ranking (pre-specified)
ranks = pd.DataFrame(X).rank().values
yr = pd.Series(y).rank().values
rho = np.array([np.corrcoef(ranks[:, j], yr)[0,1] for j in range(X.shape[1])])
order = np.argsort(-np.abs(rho))

Ks = [25, 50, 100, 200, 500, 1000]
results = {}
for k in Ks:
    idx = order[:k]
    Xk = X[:, idx]
    rcv = RidgeCV(alphas=np.logspace(-2, 4, 13), cv=KFold(5, shuffle=True, random_state=SEED))
    rcv.fit(Xk, y)
    preds = np.zeros(len(y))
    for tr, te in KFold(5, shuffle=True, random_state=SEED).split(Xk):
        m = Ridge(alpha=rcv.alpha_).fit(Xk[tr], y[tr])
        preds[te] = m.predict(Xk[te])
    ss = 1 - np.sum((y-preds)**2)/np.sum((y-y.mean())**2)
    results[k] = dict(cv_r2=float(ss), alpha=float(rcv.alpha_), top_genes=genes[idx[0]] if k==1 else [genes[i] for i in idx[:5]])
    print(k, 'cv_r2 %.3f alpha %.3f' % (ss, rcv.alpha_), flush=True)

# focused-set reference (238 genes)
foc = [g.strip() for g in open(ROOT/'results/focused_genes_collectri.txt').read().splitlines()]
focset = set(foc)
fi = [i for i, g in enumerate(genes) if g in focset]
Xf = X[:, fi]
preds = np.zeros(len(y))
for tr, te in KFold(5, shuffle=True, random_state=SEED).split(Xf):
    m = Ridge(alpha=1.0).fit(Xf[tr], y[tr])
    preds[te] = m.predict(Xf[te])
ss = 1 - np.sum((y-preds)**2)/np.sum((y-y.mean())**2)
results['focused238'] = dict(cv_r2=float(ss), n_genes=len(fi))
print('focused238 cv_r2 %.3f' % ss, flush=True)

# --- TCGA transfer ---
print('loading TCGA xena...', flush=True)
xena = pd.read_csv(str(DATA_ROOT / "xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"), sep='\t', index_col=0)
xena = xena[~xena.index.duplicated(keep='first')]
nett = pd.read_csv(ROOT/'results/submission/tables/Supplementary_Table_02_tcga_netith.csv')
nett['sample'] = nett['sample'].astype(str)
xena.columns = [c for c in xena.columns]
common = [s for s in nett['sample'] if s in xena.columns]
xena = xena[common]
nett = nett.set_index('sample').loc[common]
y_t = nett['netith_bulk'].values.astype(float)
T = np.log2(xena.values.astype(np.float64) + 1.0)
std_t = T.std(1)
keep_t = std_t > 0.05
T = T[keep_t]
xena = xena[keep_t]
Tz = (T - T.mean(1, keepdims=True)) / (T.std(1, keepdims=True) + 1e-10)
Tz = np.clip(Tz, -4, 4)
Xt = Tz.T
print('TCGA', Xt.shape, '%.0fs' % (time.time()-t0), flush=True)

rng = np.random.RandomState(SEED)
cal_idx = rng.choice(len(Xt), len(Xt)//2, replace=False)
test_idx = np.array([i for i in range(len(Xt)) if i not in set(cal_idx)])
tgi = {g: i for i, g in enumerate(xena.index.tolist())}
transfer = {}
for k in Ks + ['focused238']:
    if k == 'focused238':
        gset = [genes[i] for i in fi]
    else:
        gset = [genes[i] for i in order[:k]]
    both = [(i, tgi[g]) for i, g in enumerate(gset) if g in tgi]
    idx = [i for i, _ in both]
    tidx = [j for _, j in both]
    Xk_g = X[:, idx]; Xk_t = Xt[:, tidx]
    # train on GDSC
    pred_t = Ridge(alpha=1.0).fit(Xk_g, y).predict(Xk_t)
    # recalibrate on TCGA 50%
    lr = LinearRegression().fit(pred_t[cal_idx].reshape(-1,1), y_t[cal_idx])
    cal = lr.predict(pred_t.reshape(-1,1)).ravel()
    r = float(np.corrcoef(cal[test_idx], y_t[test_idx])[0,1])
    r2 = 1 - np.sum((cal[test_idx]-y_t[test_idx])**2)/np.sum((y_t[test_idx]-y_t[test_idx].mean())**2)
    transfer[k] = dict(pearson_r=float(r), r2=float(r2), cal_slope=float(lr.coef_[0]), cal_intercept=float(lr.intercept_))
    print(k, 'transfer r=%.3f r2=%.3f' % (r, r2), flush=True)

out = dict(gdsc_n=len(y), tcga_n=len(y_t), panel_results=results, transfer=transfer,
           top10_genes=[genes[i] for i in order[:10]])
(OUT/'panel_surrogate_summary.json').write_text(json.dumps(out, indent=1))
print('DONE %.0fs' % (time.time()-t0))
