#!/usr/bin/env python3
"""Independent-expression/independent-response panel: CCLE NP24.

Recomputes NetITH from the CCLE RNA-seq matrix under the frozen 239-gene CollecTRI construction
and correlates it with the independent CCLE NP24 drug-response panel (24 compounds). This is not a
re-estimation of the GDSC association on the same response data; the response panel and the
expression matrix are independent of GDSC. It is reported as a sensitivity analysis because the
NP24 panel is small and old, and the PRISM matrix was not available on this workstation.

Outputs:
  results/control/ccle_independent_panel.json   overlap, NetITH-vs-GDSC concordance, per-readout stats
  results/control/ccle_independent_panel_drugs.csv

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : $NETITH_DATA_ROOT/xena/ccle/CCLE_DepMap_18Q2_RNAseq_RPKM_20180502.gct; $NETITH_DATA_ROOT/xena/ccle/CCLE_NP24.2009_Drug_data_2015.02.24.csv; data/collectri_network.csv; results/focused_genes_collectri.txt; results/gdsc/gdsc_netith_cell_lines.csv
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
CCLE_EXPR = Path(str(DATA_ROOT / "xena/ccle/CCLE_DepMap_18Q2_RNAseq_RPKM_20180502.gct"))
CCLE_DRUG = Path(str(DATA_ROOT / "xena/ccle/CCLE_NP24.2009_Drug_data_2015.02.24.csv"))
MIN_LINES = 30


def load_expression():
    df = pd.read_csv(CCLE_EXPR, sep='\t', skiprows=2)
    symbols = df['Description'].astype(str).str.strip()
    vals = df.drop(columns=['Name', 'Description']).apply(pd.to_numeric, errors='coerce')
    vals.index = symbols
    vals = vals[~vals.index.duplicated(keep='first')]
    focused = {l.strip() for l in open(ROOT / 'results/focused_genes_collectri.txt') if l.strip()}
    genes = sorted(focused & set(vals.index))
    X = vals.loc[genes]
    # log2(RPKM+1), then z-score per gene across cell lines, clip to +/-3
    X = np.log2(X + 1.0)
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1) + 1e-10, axis=0).clip(-3, 3)
    return Z, genes


def netith_scores(Z, genes):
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
    return pd.Series(scores, index=Z.columns), len(edges)


def main():
    Z, genes = load_expression()
    print('genes', len(genes), 'lines', Z.shape[1])
    netith, n_edges = netith_scores(Z, genes)
    print('edges', n_edges, 'range', netith.min(), netith.max())
    drug = pd.read_csv(CCLE_DRUG)
    drug['log10_IC50'] = np.log10(pd.to_numeric(drug['IC50 (uM)'], errors='coerce'))
    drug['ActArea'] = pd.to_numeric(drug['ActArea'], errors='coerce')
    # match names: exact CCLE names -> strip suffix/upper fallback
    expr_names = {str(c).upper(): c for c in netith.index}
    def match(name):
        u = str(name).upper()
        if u in expr_names:
            return expr_names[u]
        # fallback: primary cell-line token
        first = u.split('_')[0]
        hits = [c for k, c in expr_names.items() if k.split('_')[0] == first]
        return hits[0] if len(hits) == 1 else None
    drug['matched'] = drug['CCLE Cell Line Name'].map(match)
    drug = drug.dropna(subset=['matched'])
    rows = []
    for compound, g in drug.groupby('Compound'):
        g = g.dropna(subset=['matched'])
        for readout in ('log10_IC50', 'ActArea'):
            g2 = g.dropna(subset=[readout])
            common = sorted(set(g2['matched']) & set(netith.index))
            if len(common) < MIN_LINES:
                continue
            y = g2.set_index('matched').loc[common, readout].to_numpy(float)
            x = netith.loc[common].to_numpy(float)
            rho, p = spearmanr(x, y)
            rows.append({'compound': compound, 'readout': readout, 'n': len(common),
                         'rho': float(rho), 'p': float(p)})
    df = pd.DataFrame(rows)
    df['fdr'] = multipletests(df['p'], method='fdr_bh')[1]
    df.to_csv(ROOT / 'results/control/ccle_independent_panel_drugs.csv', index=False)
    summary = {'n_genes': int(len(genes)), 'n_edges': int(n_edges), 'n_lines': int(len(netith)),
               'netith_range': [float(netith.min()), float(netith.max())]}
    for readout in ('log10_IC50', 'ActArea'):
        d = df[df['readout'] == readout]
        summary[readout] = {'n_compounds': int(len(d)),
                            'median_rho': float(d['rho'].median()) if len(d) else None,
                            'n_positive': int((d['rho'] > 0).sum()) if len(d) else None,
                            'n_fdr05': int((d['fdr'] < 0.05).sum()) if len(d) else None}
    # concordance with GDSC NetITH on overlapping cell lines (name-normalized matching)
    import re
    def key(name):
        return re.sub(r'[^A-Z0-9]', '', str(name).upper())
    gdsc = pd.read_csv(ROOT / 'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH']
    gdsc_map = {key(k): (k, v) for k, v in gdsc.items()}
    cc_norm = {key(str(c).split('_')[0]): c for c in netith.index}
    pairs = [(cc_norm[k], gdsc_map[k][1]) for k in cc_norm if k in gdsc_map]
    if pairs:
        names = [p[0] for p in pairs]; vals = [p[1] for p in pairs]
        summary['gdsc_overlap'] = {'n': len(pairs),
                                   'spearman': float(spearmanr(netith.loc[names], vals).statistic)}
    # readout direction: lower ActArea denotes resistance (IC50 and ActArea are negatively correlated)
    rs = []
    for compound, g in drug.groupby('Compound'):
        g2 = g.dropna(subset=['log10_IC50', 'ActArea'])
        if len(g2) > 30:
            rs.append(spearmanr(g2['log10_IC50'], g2['ActArea']).statistic)
    summary['readout_direction_note'] = ('higher log10(IC50) and lower ActArea both denote '
                                         'resistance; median within-compound Spearman(IC50, ActArea) '
                                         '= %.3f' % float(np.median(rs)))
    with open(ROOT / 'results/control/ccle_independent_panel.json', 'w') as f:
        json.dump(summary, f, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
