#!/usr/bin/env python3
"""Independent PRISM 19Q4 re-estimation with the frozen CCLE-expression construction.

Earlier PRISM analyses carried GDSC NetITH to PRISM by cell-line identity. This script instead
recomputes NetITH from the CCLE RNA-seq matrix (DepMap 18Q2 RPKM) under the frozen 239-gene
CollecTRI construction and correlates it with the PRISM 19Q4 secondary-screen response
(replicate-collapsed logfold change; lower values denote greater sensitivity). Both the expression
matrix and the response screen are independent of GDSC.

Inputs (data disk, not redistributed):
  PRISM 19Q4 secondary repl.-collapsed logfold change and treatment info, from the Broad
  cell-health repository / PRISM release; CCLE 18Q2 RNAseq RPKM; CCLE/PRISM cell-line info.

Outputs:
  results/control/prism_independent_reevaluation.json
  results/control/prism_independent_reevaluation_drugs.csv

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

from pathlib import Path
import json
import re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
PRISM_DIR = Path(str(DATA_ROOT / "prism"))
CCLE_EXPR = Path(str(DATA_ROOT / "xena/ccle/CCLE_DepMap_18Q2_RNAseq_RPKM_20180502.gct"))
MIN_LINES = 30


def load_ccle_scores():
    df = pd.read_csv(CCLE_EXPR, sep='\t', skiprows=2)
    symbols = df['Description'].astype(str).str.strip()
    vals = df.drop(columns=['Name', 'Description']).apply(pd.to_numeric, errors='coerce')
    vals.index = symbols
    vals = vals[~vals.index.duplicated(keep='first')]
    focused = {l.strip() for l in open(ROOT / 'results/focused_genes_collectri.txt') if l.strip()}
    genes = sorted(focused & set(vals.index))
    X = np.log2(vals.loc[genes] + 1.0)
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1) + 1e-10, axis=0).clip(-3, 3)
    net = pd.read_csv(ROOT / 'data/collectri_network.csv')
    gi = {g: i for i, g in enumerate(genes)}
    edges = [(gi[r.source], gi[r.target], float(r.weight)) for _, r in net.iterrows()
             if r.source in gi and r.target in gi]
    I = np.array([e[0] for e in edges]); J = np.array([e[1] for e in edges])
    W = np.array([e[2] for e in edges]); n = len(genes)
    scores = np.empty(Z.shape[1])
    for c in range(Z.shape[1]):
        z = Z.iloc[:, c].to_numpy(float)
        w = W * np.abs(z[I]) * np.abs(z[J])
        A = np.zeros((n, n)); A[I, J] = w; A = A + A.T
        deg = A.sum(1); tr = deg.sum()
        if tr < 1e-12:
            scores[c] = 0.0; continue
        lam = np.clip(np.linalg.eigvalsh(np.diag(deg) - A), 0, None)
        rho = np.clip(lam / tr, 1e-12, 1.0)
        scores[c] = float(-np.sum(rho * np.log2(rho)))
    return pd.Series(scores, index=Z.columns), len(genes), len(edges)


def norm(s):
    return re.sub(r'[^A-Z0-9]', '', str(s).upper())


def main():
    print('loading CCLE expression and computing NetITH...', flush=True)
    netith, n_genes, n_edges = load_ccle_scores()
    ccle_key = {str(c).split('_')[0].upper(): c for c in netith.index}
    print('CCLE lines', len(netith), 'genes', n_genes, 'edges', n_edges)
    # PRISM cell-line info and matrix
    info = pd.read_csv(PRISM_DIR / 'secondary-screen-cell-line-info.csv')
    row_map = {}
    for _, r in info.iterrows():
        ccle = str(r.get('ccle_name', ''))
        key = str(ccle).split('_')[0].upper()
        if key in ccle_key:
            row_map[str(r['row_name'])] = ccle_key[key]
    print('mapped PRISM rows -> CCLE lines:', len(row_map))
    mat = pd.read_csv(PRISM_DIR / 'secondary-screen-replicate-collapsed-logfold-change.csv', index_col=0)
    treat = pd.read_csv(PRISM_DIR / 'secondary-screen-replicate-collapsed-treatment-info.csv')
    print('PRISM matrix', mat.shape, 'treatment rows', len(treat))
    treat = treat[treat['column_name'].isin(mat.columns)]
    # aggregate dose columns to compound-level mean logfold change per cell line
    compound_cols = {}
    for comp, g in treat.groupby('name'):
        cols = [c for c in g['column_name'].astype(str).unique() if c in mat.columns]
        if cols:
            compound_cols[str(comp)] = cols
    rows = []
    for comp, cols in compound_cols.items():
        sub = mat[cols].mean(axis=1, skipna=True)
        sub = sub.reindex(row_map.keys())
        sub.index = [row_map[i] for i in sub.index]
        sub = sub.groupby(level=0).mean().dropna()
        if len(sub) < MIN_LINES:
            continue
        common = sorted(set(sub.index) & set(netith.index))
        if len(common) < MIN_LINES:
            continue
        x = netith.loc[common].to_numpy(float)
        y = sub.loc[common].to_numpy(float)
        rho, p = spearmanr(x, y)
        rows.append({'compound': comp, 'n': len(common), 'rho': float(rho), 'p': float(p)})
    df = pd.DataFrame(rows)
    if len(df) == 0:
        raise SystemExit('no compounds with sufficient matched lines')
    df['fdr'] = multipletests(df['p'], method='fdr_bh')[1]
    df.to_csv(ROOT / 'results/control/prism_independent_reevaluation_drugs.csv', index=False)
    out = {'n_ccle_lines': int(len(netith)), 'n_genes': int(n_genes), 'n_edges': int(n_edges),
           'n_prism_rows_mapped': int(len(row_map)), 'n_compounds': int(len(df)),
           'median_rho': float(df['rho'].median()),
           'n_positive': int((df['rho'] > 0).sum()),
           'n_fdr05': int((df['fdr'] < 0.05).sum()),
           'direction': 'positive rho = higher NetITH -> higher logfold change = greater resistance'}
    # carried-over GDSC NetITH on the same response matrix (comparison)
    gdsc = pd.read_csv(ROOT / 'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH']
    gdsc_key = {norm(k): v for k, v in gdsc.items()}
    rows2 = []
    for c in netith.index:
        k = norm(str(c).split('_')[0])
        if k in gdsc_key:
            rows2.append((c, gdsc_key[k]))
    if rows2:
        out['gdsc_concordance'] = {'n': len(rows2),
                                   'spearman': float(spearmanr(netith.loc[[r[0] for r in rows2]],
                                                               [r[1] for r in rows2]).statistic)}
    # carried-over GDSC scores on the same PRISM matrix
    gdsc_key2 = {norm(str(k).split('_')[0]): v for k, v in gdsc.items()}
    carry = netith.copy()
    mapped = []
    for c in netith.index:
        k = norm(str(c).split('_')[0])
        mapped.append(gdsc_key2.get(k))
    carry = pd.Series(mapped, index=netith.index).dropna()
    carry_rows = []
    for comp, cols in compound_cols.items():
        sub = mat[cols].mean(axis=1, skipna=True)
        sub = sub.reindex(row_map.keys())
        sub.index = [row_map[i] for i in sub.index]
        sub = sub.groupby(level=0).mean().dropna()
        common = sorted(set(sub.index) & set(carry.index))
        if len(common) < MIN_LINES:
            continue
        rho, p = spearmanr(carry.loc[common].to_numpy(float), sub.loc[common].to_numpy(float))
        carry_rows.append({'compound': comp, 'n': len(common), 'rho': float(rho), 'p': float(p)})
    cdf = pd.DataFrame(carry_rows)
    cdf['fdr'] = multipletests(cdf['p'], method='fdr_bh')[1]
    out['gdsc_carryover_same_matrix'] = {'n_compounds': int(len(cdf)),
                                         'median_rho': float(cdf['rho'].median()),
                                         'n_positive': int((cdf['rho'] > 0).sum()),
                                         'n_fdr05': int((cdf['fdr'] < 0.05).sum())}
    out['prism_source'] = ('PRISM Repurposing 19Q4 secondary screen, replicate-collapsed '
                           'logfold change (Broad cell-health repository LFS object '
                           'a358beb9efbc96b3d777cbb0212e4cd724080f17970d241627ccd17855d21939)')
    with open(ROOT / 'results/control/prism_independent_reevaluation.json', 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
