#!/usr/bin/env python3
"""Matched-graph comparator: random-walk (signaling-entropy-style) entropy on the same graph.

R2-M1 asks for a comparison against a prior network-entropy score on identical nodes, edges and
weights. Full identity with an external implementation is not possible here, but this script
computes a signaling-entropy-style random-walk entropy on exactly the same per-sample signed
CollecTRI graph and expression weights (absolute weights for the non-negative Markov chain) and
compares its 286-drug association with NetITH's.

Entropy definition: for the weighted undirected graph with absolute weights A_ij and strengths
d_i = sum_j A_ij, the random walk has transition P_ij = A_ij/d_i and stationary distribution
pi_i = d_i / sum_j d_j. The entropy rate is H = -sum_i pi_i sum_j P_ij log2 P_ij.
Outputs: results/control/matched_graph_entropy.json

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; data/collectri_network.csv; results/focused_genes_collectri.txt; results/gdsc/gdsc_netith_cell_lines.csv; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv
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

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data/gdsc'
IC50 = Path(str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv"))
MIN_LINES = 30


def main():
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
    genes = sorted(focused & set(expr.index)); n = len(genes)
    X = expr.loc[genes]
    net = pd.read_csv(ROOT / 'data/collectri_network.csv')
    gi = {g: i for i, g in enumerate(genes)}
    edges = [(gi[r.source], gi[r.target], float(r.weight)) for _, r in net.iterrows()
             if r.source in gi and r.target in gi]
    I = np.array([e[0] for e in edges]); J = np.array([e[1] for e in edges])
    W = np.array([e[2] for e in edges])
    vals = X.values.T.astype(float)
    mu = vals.mean(0); sd = vals.std(0) + 1e-10
    Z = np.clip((vals - mu) / sd, -3, 3)
    sr = np.empty(len(Z))
    for c in range(len(Z)):
        w = np.abs(W) * np.abs(Z[c, I]) * np.abs(Z[c, J])
        A = np.zeros((n, n)); A[I, J] = w; A = A + A.T
        d = A.sum(1); total = d.sum()
        if total < 1e-12:
            sr[c] = 0.0; continue
        pi = d / total
        h = 0.0
        for i in range(n):
            if d[i] <= 0:
                continue
            p = A[i] / d[i]
            p = p[p > 0]
            if len(p):
                h += pi[i] * float(-np.sum(p * np.log2(p)))
        sr[c] = h
    sr = pd.Series(sr, index=X.columns)
    netith = pd.read_csv(ROOT / 'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH']
    ic = pd.read_csv(IC50); ic = ic[ic.DATASET == 'GDSC2']
    piv = ic.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')
    shared = sorted(set(sr.index) & set(piv.index) & set(netith.index))
    drugs = [d for d in piv.columns if piv.loc[shared, d].notna().sum() >= MIN_LINES]
    def stats(score):
        rhos, ps = [], []
        for d in drugs:
            y = piv.loc[shared, d]; ok = y.notna()
            r, p = spearmanr(score.loc[shared][ok.to_numpy()], y[ok.to_numpy()])
            rhos.append(r); ps.append(p)
        r = pd.Series(rhos)
        fdr = multipletests(ps, method='fdr_bh')[1]
        return {'n_drugs': int(len(r)), 'median_rho': float(r.median()),
                'n_positive': int((r > 0).sum()),
                'n_fdr05': int((fdr < 0.05).sum())}
    out = {'n_genes': n, 'n_edges': int(len(edges)), 'n_lines': len(shared),
           'random_walk_entropy_same_graph': stats(sr),
           'netith_primary': stats(netith),
           'construct_spearman': float(spearmanr(sr.loc[shared], netith.loc[shared]).statistic)}
    with open(ROOT / 'results/control/matched_graph_entropy.json', 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
