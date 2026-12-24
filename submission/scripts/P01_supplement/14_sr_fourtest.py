#!/usr/bin/env python3
"""Complete the four-test demonstration for Teschendorff STRING signaling entropy (SR).
Pre-specified construction (2026-11-28): high-confidence STRING v12 edges (combined_score>=900),
symbols via protein.info preferred_name; 800 most variable GDSC genes among STRING-covered genes;
adjacency A_ij = (combined_score/1000) * |Pearson corr(i,j) across GDSC|; per-sample masking of
genes with z < -2; SR = mean node signaling entropy of the row-normalized A; drugs with >=30 lines.
Test 4 not assessable (PRISM expression unavailable locally).

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/external/string_ppi_human_v12_highconf.csv; results/P01_supplement/string_protein_info.gz; data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; results/submission/tables/Supplementary_Table_01_gdsc_netith_cell_lines.csv; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv
Outputs : results/P01_supplement/sr_fourtest/{sr_fourtest_summary.json, sr_perdrug_correlations.csv}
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
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement' / 'sr_fourtest'
OUT.mkdir(parents=True, exist_ok=True)
SEED = 42
t0 = time.time()

def norm(x): return ''.join(ch for ch in str(x).upper() if ch.isalnum())

# --- inputs ---
edges = pd.read_csv(str(REPO_ROOT / "data/external/string_ppi_human_v12_highconf.csv"))
info = pd.read_csv(OUT.parent / 'string_protein_info.gz', compression='gzip', sep='\t')
p2s = dict(zip(info['#string_protein_id'], info['preferred_name']))
edges['s1'] = edges['protein1'].map(p2s); edges['s2'] = edges['protein2'].map(p2s)
edges = edges.dropna(subset=['s1','s2'])
edges = edges[(edges.s1!='') & (edges.s2!='')]
print('symbol edges', len(edges), '%.0fs' % (time.time()-t0), flush=True)

expr = pd.read_csv(str(REPO_ROOT / "data/gdsc/rna_expr.csv"), index_col=0)
annot = pd.read_csv(str(REPO_ROOT / "data/gdsc/cell_annot.csv"), index_col=0)
idmap = {norm(k): norm(v) for k, v in annot['cellid'].items()}
expr.columns = [idmap.get(norm(c), norm(c)) for c in expr.columns]
expr = expr.loc[:, ~expr.columns.duplicated(keep='first')]
netg = pd.read_csv(ROOT/'results/submission/tables/Supplementary_Table_01_gdsc_netith_cell_lines.csv')
cells = [c for c in netg['cell_line'] if norm(c) in expr.columns]
expr.columns = [norm(c) for c in expr.columns]
expr = expr[[norm(c) for c in cells]]
smap = pd.read_csv(str(REPO_ROOT / "data/gdsc/ensg_symbol_map.csv"))
smap = smap.set_index(smap.columns[0])[smap.columns[1]].to_dict()
expr.index = [smap.get(g, g) for g in expr.index]
expr = expr[~expr.index.duplicated(keep='first')]
G = np.log2(expr.values.astype(np.float64) + 1.0)
std = G.std(1); G = G[std > 0.05]; genes = expr.index.tolist()
gs = [g for g in genes]
top800 = np.argsort(-G.std(1))[:800]
top_genes = [genes[i] for i in top800]
print('GDSC', G.shape, '%.0fs' % (time.time()-t0), flush=True)

# adjacency among top800 with STRING edges
symset = set(top_genes)
e2 = edges[edges.s1.isin(symset) & edges.s2.isin(symset)].copy()
gi = {g:i for i,g in enumerate(top_genes)}
G800 = G[top800]
# per-gene z across cell lines
Z800 = (G800 - G800.mean(1, keepdims=True)) / (G800.std(1, keepdims=True) + 1e-10)
# correlation among the 800 genes across cells
C = np.corrcoef(Z800)
A = np.zeros((800,800))
for _, r in e2.iterrows():
    i, j = gi[r['s1']], gi[r['s2']]
    w = (r['combined_score']/1000.0) * abs(C[i,j])
    A[i,j] = max(A[i,j], w)
A = A + A.T
print('A edges', int((A>0).sum()/2), '%.0fs' % (time.time()-t0), flush=True)

def sr_all(A, Z):
    """per-sample SR: mask genes with z < -2, row-normalize, mean node entropy."""
    n = Z.shape[1]
    out = np.zeros(n)
    mask = Z >= -2.0
    for s in range(n):
        m = mask[:, s]
        As = A[np.ix_(m, m)]
        rs = As.sum(1)
        if rs.size == 0 or rs.sum() <= 0:
            out[s] = np.nan; continue
        P = As / rs[:, None]
        with np.errstate(divide='ignore', invalid='ignore'):
            ent = -(P * np.log(P))
            ent = np.where(np.isfinite(ent), ent, 0.0)
        out[s] = ent.sum(1).mean()
    return out

sr_g = sr_all(A, Z800)
print('SR GDSC n=%d median=%.4f (%.0fs)' % (np.isfinite(sr_g).sum(), np.nanmedian(sr_g), time.time()-t0), flush=True)

# drug associations
ic = pd.read_csv(str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv"), usecols=['CELL_LINE_NAME','DRUG_ID','LN_IC50'])
ic['norm'] = ic['CELL_LINE_NAME'].map(norm)
cell_of = {c: i for i, c in enumerate(expr.columns)}
sr_idx = {c: i for i, c in enumerate(expr.columns)}
res_drugs = []
for d, sub in ic.groupby('DRUG_ID'):
    sub = sub.dropna(subset=['LN_IC50'])
    idx = sub[sub.norm.isin(sr_idx)]
    if len(idx) < 30: continue
    v = idx.LN_IC50.values
    s = np.array([sr_g[sr_idx[x]] for x in idx.norm.values])
    ok = np.isfinite(s)
    if ok.sum() < 30: continue
    r, p = spearmanr(s[ok], v[ok])
    res_drugs.append((d, r, p, ok.sum()))
dd = pd.DataFrame(res_drugs, columns=['drug','rho','p','n'])
print('drugs', len(dd), 'median rho=%.4f' % dd.rho.median(), '%d/%d positive' % ((dd.rho>0).sum(), len(dd)), flush=True)

# Test 1: degree-preserving rewiring null
rng = np.random.RandomState(SEED)
null_med = []
for b in range(50):
    Ap = A.copy()
    # config-model rewiring of positive entries preserving degrees
    iu = np.triu_indices(800, 1)
    vals = A[iu]
    nz = vals > 0
    nzidx = np.where(nz)[0]
    edges_i = iu[0][nzidx]
    edges_j = iu[1][nzidx]
    wts = vals[nzidx]
    perm = rng.permutation(len(edges_i))
    Anew = np.zeros((800,800))
    for k in range(len(edges_i)):
        i2, j2 = edges_i[k], edges_j[perm[k]]
        Anew[i2, j2] = wts[k]
    Anew = Anew + Anew.T
    srn = sr_all(Anew, Z800)
    meds = []
    for d, sub in ic.groupby('DRUG_ID'):
        sub = sub.dropna(subset=['LN_IC50'])
        idx = sub[sub.norm.isin(sr_idx)]
        if len(idx) < 30: continue
        v = idx.LN_IC50.values
        s = np.array([srn[sr_idx[x]] for x in idx.norm.values])
        ok = np.isfinite(s)
        if ok.sum() < 30: continue
        meds.append(spearmanr(s[ok], v[ok])[0])
    null_med.append(np.median(meds))
null_med = np.array(null_med)
emp_p = (np.sum(null_med >= dd.rho.median()) + 1) / 51
print('Test1 null median %.4f (%.4f-%.4f) empirical p=%.4f' % (null_med.mean(), null_med.min(), null_med.max(), emp_p), flush=True)

# Test 2: MAD baseline on same 800 genes
mad = np.median(np.abs(Z800 - np.median(Z800, axis=1, keepdims=True)), axis=0)
mad_drugs = []
for d, sub in ic.groupby('DRUG_ID'):
    sub = sub.dropna(subset=['LN_IC50'])
    idx = sub[sub.norm.isin(sr_idx)]
    if len(idx) < 30: continue
    v = idx.LN_IC50.values
    m = np.array([mad[sr_idx[x]] for x in idx.norm.values])
    mad_drugs.append((d, spearmanr(m, v)[0]))
md = pd.DataFrame(mad_drugs, columns=['drug','rho'])
print('Test2 MAD median rho=%.4f %d/%d positive' % (md.rho.median(), (md.rho>0).sum(), len(md)), flush=True)

# Test 3: TCGA depth proxy
xena = pd.read_csv(str(DATA_ROOT / "xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"), sep='\t', index_col=0)
xena = xena[~xena.index.duplicated(keep='first')]
tg = [g for g in top_genes if g in xena.index]
T = np.log2(xena.loc[tg].values.astype(np.float64) + 1.0)
Zt = (T - T.mean(1, keepdims=True)) / (T.std(1, keepdims=True) + 1e-10)
At = np.zeros((len(tg), len(tg)))
tgset = set(tg); tgi = {g:i for i,g in enumerate(tg)}
e3 = edges[edges.s1.isin(tgset) & edges.s2.isin(tgset)]
Ct = np.corrcoef(Zt)
for _, r in e3.iterrows():
    i, j = tgi[r['s1']], tgi[r['s2']]
    w = (r['combined_score']/1000.0)*abs(Ct[i,j])
    At[i,j] = max(At[i,j], w)
At = At + At.T
sr_t = sr_all(At, Zt)
depth = T.sum(0)
r3, p3 = spearmanr(sr_t, depth)
print('Test3 TCGA n=%d SR-depth rho=%.4f p=%.3g (%.0fs)' % (len(sr_t), r3, p3, time.time()-t0), flush=True)

out = dict(
  n_gdsc_lines=int(np.isfinite(sr_g).sum()),
  sr_gdsc_median=float(np.nanmedian(sr_g)),
  n_drugs=len(dd), median_drug_rho=float(dd.rho.median()), pct_positive=float((dd.rho>0).mean()*100),
  test1=dict(null_mean=float(null_med.mean()), null_range=[float(null_med.min()), float(null_med.max())], empirical_p=float(emp_p)),
  test2=dict(mad_median_rho=float(md.rho.median()), mad_pct_positive=float((md.rho>0).mean()*100)),
  test3=dict(tcga_n=int(len(sr_t)), sr_depth_rho=float(r3), p=float(p3)),
  test4='not assessable: PRISM expression matrix unavailable locally',
)
(OUT / 'sr_fourtest_summary.json').write_text(json.dumps(out, indent=1))
dd.to_csv(OUT / 'sr_perdrug_correlations.csv', index=False)
print('DONE', json.dumps(out, indent=1))
