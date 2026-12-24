#!/usr/bin/env python3
"""Matched node/edge Teschendorff signaling-entropy comparator.

R2-M1 asks for a comparison against a prior network-entropy score on the same nodes and edges.
This script implements the signaling-entropy rate formula of Teschendorff & Enver (2017) exactly
as in the archived benchmark (W_ij = A_ij * sqrt(f_i f_j), row-normalised P, stationary
distribution from the leading left eigenvector, SR = -sum_i pi_i sum_j P_ij log2 P_ij) on the
same 224-gene CollecTRI edge set. The expression weighting intrinsic to the SR formula is used;
the NetITH weights are expression-dependent by construction, so the two scores share nodes and
edges but not a common weighting rule. This is a matched node/edge comparator, not a bit-identical
reimplementation of any one published SR pipeline.

Output: results/control/matched_sr_teschendorff.json

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; data/collectri_network.csv; results/focused_genes_collectri.txt; results/gdsc/gdsc_netith_cell_lines.csv; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv
Outputs : results/control/matched_sr_teschendorff.json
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
MIN_LINES = 30


def main():
    expr_raw = pd.read_csv(DATA / 'rna_expr.csv', index_col=0)
    annot = pd.read_csv(DATA / 'cell_annot.csv', index_col=0)
    cmap = {str(i): str(r.get('Characteristics.cell.line.', '')) for i, r in annot.iterrows()}
    cols = [c for c in expr_raw.columns if c in cmap]
    expr = expr_raw[cols].copy(); expr.columns = [cmap[c] for c in cols]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    gm = pd.read_csv(DATA / 'ensg_symbol_map.csv'); e2s = dict(zip(gm.ensg, gm.symbol))
    expr.index = expr.index.astype(str); keep = expr.index.isin(e2s)
    expr = expr.loc[keep].copy(); expr.index = [e2s[g] for g in expr.index]
    expr = expr[~expr.index.duplicated(keep='first')]
    focused = {l.strip() for l in open(ROOT / 'results/focused_genes_collectri.txt') if l.strip()}
    genes = sorted(focused & set(expr.index)); n = len(genes)
    X = expr.loc[genes]
    net = pd.read_csv(ROOT / 'data/collectri_network.csv')
    gi = {g: i for i, g in enumerate(genes)}
    edges = [(gi[r.source], gi[r.target]) for _, r in net.iterrows()
             if r.source in gi and r.target in gi]
    I = np.array([e[0] for e in edges]); J = np.array([e[1] for e in edges])
    A = np.zeros((n, n)); A[I, J] = 1.0; A = A + A.T
    vals = X.values.T.astype(float)
    z = np.clip((vals - vals.mean(0)) / (vals.std(0) + 1e-10), -3, 3)
    sr = np.empty(len(z))
    for c in range(len(z)):
        e = z[c]
        f = (e - e.min()) / (e.max() - e.min() + 1e-10)
        W = A * np.outer(np.sqrt(f + 1e-10), np.sqrt(f + 1e-10))
        rs = W.sum(1); rs[rs < 1e-10] = 1.0
        P = W / rs[:, None]
        try:
            evals, evecs = np.linalg.eigh(P.T)
            idx = int(np.argmax(evals))
            pi = np.abs(evecs[:, idx]); pi = pi / pi.sum()
        except Exception:
            pi = rs / rs.sum()
        with np.errstate(divide='ignore', invalid='ignore'):
            logP = np.log(np.where(P > 1e-10, P, 1.0))
            node_h = -np.sum(P * logP, 1)
        sr[c] = float(np.sum(pi * node_h))
    sr = pd.Series(sr, index=X.columns)
    ic = pd.read_csv(IC50); ic = ic[ic.DATASET == 'GDSC2']
    piv = ic.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')
    netith = pd.read_csv(ROOT / 'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH']
    shared = sorted(set(sr.index) & set(piv.index) & set(netith.index))
    drugs = [d for d in piv.columns if piv.loc[shared, d].notna().sum() >= MIN_LINES]
    def stats(score):
        rhos = []
        for d in drugs:
            y = piv.loc[shared, d]; ok = y.notna()
            rhos.append(spearmanr(score.loc[shared][ok.to_numpy()], y[ok.to_numpy()]).statistic)
        r = pd.Series(rhos)
        return {'n_drugs': int(len(r)), 'median_rho': float(r.median()),
                'n_positive': int((r > 0).sum())}
    out = {'n_genes': n, 'n_edges': int(len(edges)), 'n_lines': len(shared),
           'signaling_entropy_same_edges': stats(sr),
           'netith_primary': stats(netith),
           'construct_spearman': float(spearmanr(sr.loc[shared], netith.loc[shared]).statistic),
           'note': 'same 224-gene CollecTRI edge set; SR uses its own expression weighting'}
    with open(ROOT / 'results/control/matched_sr_teschendorff.json', 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
