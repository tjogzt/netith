#!/usr/bin/env python3
"""Recompute the Laplacian-normalization comparison with an archived implementation.

The primary construction is the non-normalized signed Laplacian used throughout the manuscript
(L = D - A, D from signed row sums, negative eigenvalues clipped, unclipped trace normalization).
The normalized alternative is the symmetric normalized Laplacian of the same signed adjacency,
implemented as in src/network_entropy/von_neumann.py: degrees from absolute incident weights,
L_norm = I - D^{-1/2} A D^{-1/2}, rho = L_norm / Tr(L_norm), eigenvalues clipped to
[1e-12, 1] and renormalized.

Outputs (results/control/):
  laplacian_scores.csv            per-cell-line primary and normalized scores
  laplacian_comparison_v2.json    range, CV, median drug rho, positive count for both constructions

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; data/collectri_network.csv; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv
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

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data/gdsc'
IC50 = Path(str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv"))
OUT = ROOT / 'results/control'
MIN_CELLS = 30


def load_expression():
    expr_raw = pd.read_csv(DATA / 'rna_expr.csv', index_col=0)
    annot = pd.read_csv(DATA / 'cell_annot.csv', index_col=0)
    clmap = {str(i): str(r.get('Characteristics.cell.line.', '')) for i, r in annot.iterrows()}
    cels = [c for c in expr_raw.columns if c in clmap]
    expr = expr_raw[cels].copy(); expr.columns = [clmap[c] for c in cels]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    gm = pd.read_csv(DATA / 'ensg_symbol_map.csv'); e2s = dict(zip(gm.ensg, gm.symbol))
    expr.index = expr.index.astype(str); m = expr.index.isin(e2s)
    expr = expr.loc[m].copy(); expr.index = [e2s[g] for g in expr.index]
    expr = expr[~expr.index.duplicated(keep='first')]
    focused = {l.strip() for l in open(ROOT / 'results/focused_genes_collectri.txt') if l.strip()}
    genes = sorted(focused & set(expr.index))
    X = expr.loc[genes]
    net = pd.read_csv(ROOT / 'data/collectri_network.csv')
    gi = {g: i for i, g in enumerate(genes)}
    edges = [(gi[r.source], gi[r.target], float(r.weight)) for _, r in net.iterrows()
             if r.source in gi and r.target in gi]
    return X, np.array([e[0] for e in edges]), np.array([e[1] for e in edges]), np.array([e[2] for e in edges])


def scores(X, I, J, W):
    vals = X.values.T.astype(float)
    mu = vals.mean(0); sd = vals.std(0) + 1e-10
    Z = np.clip((vals - mu) / sd, -3, 3)
    n = X.shape[0]
    primary = np.empty(len(Z)); normalized = np.empty(len(Z))
    for c in range(len(Z)):
        w = W * np.abs(Z[c, I]) * np.abs(Z[c, J])
        A = np.zeros((n, n)); A[I, J] = w; A = A + A.T
        # primary: signed row-sum degrees, trace-normalized unnormalized Laplacian
        deg_signed = A.sum(1); tr = deg_signed.sum()
        if tr < 1e-12:
            primary[c] = 0.0
        else:
            lam = np.clip(np.linalg.eigvalsh(np.diag(deg_signed) - A), 0, None)
            rho = np.clip(lam / tr, 1e-12, 1.0)
            primary[c] = float(-np.sum(rho * np.log2(rho)))
        # normalized: symmetric normalized Laplacian on absolute-strength degrees
        deg = np.abs(A).sum(1)
        dinv = np.diag(np.where(deg > 0, 1.0 / np.sqrt(deg), 0.0))
        L = np.eye(n) - dinv @ A @ dinv
        trn = float(np.trace(L))
        rho = L / trn
        lam = np.linalg.eigvalsh((rho + rho.T) / 2)
        lam = np.clip(lam, 1e-12, 1.0)
        p = lam / lam.sum()
        normalized[c] = float(-np.sum(p * np.log2(p)))
    return pd.DataFrame({'cell_line': X.columns, 'NetITH_primary': primary,
                         'NetITH_normalized': normalized})


def drug_stats(score):
    ic = pd.read_csv(IC50); ic = ic[ic.DATASET == 'GDSC2']
    piv = ic.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')
    s = score.set_index('cell_line')
    common = sorted(set(s.index) & set(piv.index))
    rhos = []
    for d in piv.columns:
        y = piv[d].reindex(common); ok = y.notna()
        if ok.sum() >= MIN_CELLS:
            rhos.append(spearmanr(s.loc[common][ok.to_numpy()], y[ok.to_numpy()]).statistic)
    r = pd.Series(rhos)
    return {'n_drugs': int(len(r)), 'median_rho': float(r.median()),
            'n_positive': int((r > 0).sum())}


def main():
    X, I, J, W = load_expression()
    df = scores(X, I, J, W)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / 'laplacian_scores.csv', index=False)
    out = {}
    for name, col in [('non_normalized_primary', 'NetITH_primary'), ('normalized_symmetric', 'NetITH_normalized')]:
        e = df[col].to_numpy()
        out[name] = {'mean': float(e.mean()), 'sd': float(e.std()),
                     'cv': float(e.std() / abs(e.mean())),
                     'min': float(e.min()), 'max': float(e.max()),
                     'drug': drug_stats(df[['cell_line', col]].rename(columns={col: 'NetITH'}))}
    with open(OUT / 'laplacian_comparison_v2.json', 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
