#!/usr/bin/env python3
"""Construction-selection split-sample analysis for the GDSC NetITH-IC50 association.

The non-normalized Laplacian and the z-clip threshold were chosen after inspecting the drug
association. To quantify the selection optimism and provide selection-aware inference, the
candidate construction is selected on a random half of the cell lines (maximising the median
per-drug Spearman rho) and its association is evaluated on the held-out half. Repeated random
splits give the out-of-sample distribution after selection; a label-permutation variant gives
the selection-adjusted null (select on discovery half, evaluate on test half, with shuffled
IC50 labels).

Outputs (results/control/):
  construction_selection_scores_full_menu.csv   per-cell-line NetITH for the candidate constructions
  construction_selection_splits_full_menu.csv   per-split discovery/test statistics
  construction_selection_split_full_menu.json   summary (selection frequency, held-out distribution,
                                      optimism, selection-adjusted permutation p)

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; results/focused_genes_collectri.txt; data/collectri_network.csv; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import argparse, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

ROOT = str(REPO_ROOT)
DATA = ROOT + 'data/gdsc/'
IC50 = str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv")
OUT = ROOT + 'results/control/'
SEED = 49
MIN_LINES = 30


def load_inputs():
    expr_raw = pd.read_csv(DATA + 'rna_expr.csv', index_col=0)
    annot = pd.read_csv(DATA + 'cell_annot.csv', index_col=0)
    clmap = {str(i): str(r.get('Characteristics.cell.line.', '')) for i, r in annot.iterrows()}
    cels = [c for c in expr_raw.columns if c in clmap]
    expr = expr_raw[cels].copy(); expr.columns = [clmap[c] for c in cels]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    gm = pd.read_csv(DATA + 'ensg_symbol_map.csv'); e2s = dict(zip(gm.ensg, gm.symbol))
    expr.index = expr.index.astype(str); m = expr.index.isin(e2s)
    expr = expr.loc[m].copy(); expr.index = [e2s[g] for g in expr.index]
    expr = expr[~expr.index.duplicated(keep='first')]
    focused = {l.strip() for l in open(ROOT + 'results/focused_genes_collectri.txt') if l.strip()}
    genes = sorted(focused & set(expr.index))
    X = expr.loc[genes]
    net = pd.read_csv(ROOT + 'data/collectri_network.csv')
    gi = {g: i for i, g in enumerate(genes)}
    edges = [(gi[r.source], gi[r.target], float(r.weight)) for _, r in net.iterrows()
             if r.source in gi and r.target in gi]
    I = np.array([e[0] for e in edges]); J = np.array([e[1] for e in edges])
    W = np.array([e[2] for e in edges])
    # IC50 matrix
    ic = pd.read_csv(IC50); ic = ic[ic.DATASET == 'GDSC2']
    ic = ic[['CELL_LINE_NAME', 'DRUG_NAME', 'LN_IC50']].dropna()
    piv = ic.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')
    return X, I, J, W, piv


def netith_scores(X, I, J, W, signed=True, clip=3.0):
    vals = X.values.T.astype(float)
    mu = vals.mean(0); sd = vals.std(0) + 1e-10
    Z = (vals - mu) / sd
    if clip is not None:
        Z = np.clip(Z, -clip, clip)
    n = X.shape[0]; out = np.empty(Z.shape[0])
    for i in range(Z.shape[0]):
        w = (W if signed else np.abs(W)) * np.abs(Z[i, I]) * np.abs(Z[i, J])
        A = np.zeros((n, n)); A[I, J] = w; A = A + A.T
        deg = A.sum(1); L = np.diag(deg) - A; tr = deg.sum()
        if tr < 1e-10:
            out[i] = 0.0; continue
        lam = np.clip(np.linalg.eigvalsh(L), 0, None)
        rho = np.clip(lam / (tr + 1e-10), 1e-12, 1.0)
        out[i] = float(-np.sum(rho * np.log2(rho)))
    return pd.Series(out, index=X.columns)


def drug_rhos(score, piv, lines):
    """Per-drug Spearman rho on the supplied lines; returns a Series over drugs."""
    s = score.loc[[l for l in lines if l in score.index]]
    out = {}
    for d in piv.columns:
        y = piv[d].reindex(s.index)
        ok = y.notna()
        if ok.sum() >= MIN_LINES:
            out[d] = spearmanr(s[ok.to_numpy()], y[ok.to_numpy()]).statistic
    return pd.Series(out)


def summarise(rho_df):
    return dict(median=float(rho_df.median()), mean=float(rho_df.mean()),
                n_positive=int((rho_df > 0).sum()), n_drugs=int(len(rho_df)))


def select_and_evaluate(scores, piv, train, test):
    cand = {}
    for name, sc in scores.items():
        cand[name] = drug_rhos(sc, piv, train)
    meds = {k: float(v.median()) for k, v in cand.items()}
    best = max(meds, key=meds.get)
    test_rho = drug_rhos(scores[best], piv, test)
    return best, meds, test_rho



def netith_scores_normalized(X, I, J, W):
    """Symmetric normalized Laplacian score of the signed adjacency (archived implementation)."""
    vals = X.values.T.astype(float)
    mu = vals.mean(0); sd = vals.std(0) + 1e-10
    Z = np.clip((vals - mu) / sd, -3, 3)
    n = X.shape[0]; out = np.empty(Z.shape[0])
    for i in range(Z.shape[0]):
        w = W * np.abs(Z[i, I]) * np.abs(Z[i, J])
        A = np.zeros((n, n)); A[I, J] = w; A = A + A.T
        deg = np.abs(A).sum(1)
        dinv = np.diag(np.where(deg > 0, 1.0 / np.sqrt(deg), 0.0))
        L = np.eye(n) - dinv @ A @ dinv
        tr = float(np.trace(L))
        rho = L / tr
        lam = np.linalg.eigvalsh((rho + rho.T) / 2)
        lam = np.clip(lam, 1e-12, 1.0)
        p = lam / lam.sum()
        out[i] = float(-np.sum(p * np.log2(p)))
    return pd.Series(out, index=X.columns)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--splits', type=int, default=200)
    ap.add_argument('--null-perms', type=int, default=100)
    ap.add_argument('--null-splits', type=int, default=5)
    args = ap.parse_args()
    X, I, J, W, piv = load_inputs()
    rng = np.random.RandomState(SEED)
    scores = {
        'signed_z3': netith_scores(X, I, J, W, signed=True, clip=3),
        'signed_z2': netith_scores(X, I, J, W, signed=True, clip=2),
        'signed_z4': netith_scores(X, I, J, W, signed=True, clip=4),
        'signed_noclip': netith_scores(X, I, J, W, signed=True, clip=None),
        'unsigned_z3': netith_scores(X, I, J, W, signed=False, clip=3),
        'normalized_symmetric': netith_scores_normalized(X, I, J, W),
    }
    scores_df = pd.DataFrame(scores)
    scores_df.index.name = 'cell_line'
    scores_df.to_csv(OUT + 'construction_selection_scores_full_menu.csv')
    lines = np.array(scores_df.index)
    # full-data statistics, to confirm the candidate implementations
    full = {k: summarise(drug_rhos(v, piv, lines)) for k, v in scores.items()}
    rows = []
    for b in range(args.splits):
        perm = rng.permutation(len(lines)); half = len(lines) // 2
        train = lines[perm[:half]]; test = lines[perm[half:]]
        best, meds, test_rho = select_and_evaluate(scores, piv, train, test)
        rows.append(dict(split=b, selected=best, discovery_median=meds[best],
                         test_median=float(test_rho.median()),
                         test_mean=float(test_rho.mean()),
                         test_n_positive=int((test_rho > 0).sum()),
                         test_n_drugs=int(len(test_rho)),
                         primary_test_median=float(drug_rhos(scores['signed_z3'], piv, test).median()),
                         **{f'discovery_{k}': v for k, v in meds.items()}))
    splits = pd.DataFrame(rows)
    splits.to_csv(OUT + 'construction_selection_splits_full_menu.csv', index=False)
    sel_freq = splits.selected.value_counts(normalize=True).to_dict()
    test_med = splits.test_median.to_numpy()
    optim = (splits.discovery_median - splits.test_median).to_numpy()
    # selection-adjusted null: permute IC50 labels (columns stay; rows shuffled per permutation),
    # run the same select-on-train/evaluate-on-test procedure
    null_vals = []
    for p in range(args.null_perms):
        order = rng.permutation(len(piv.index))
        piv_perm = piv.iloc[order].copy(); piv_perm.index = piv.index  # labels shuffled
        for b in range(args.null_splits):
            perm = rng.permutation(len(lines)); half = len(lines) // 2
            train = lines[perm[:half]]; test = lines[perm[half:]]
            _, _, test_rho = select_and_evaluate(scores, piv_perm, train, test)
            null_vals.append(float(test_rho.median()))
    null_vals = np.array(null_vals)
    p_adj = (1 + int((null_vals >= test_med.mean()).sum())) / (1 + len(null_vals))
    summary = dict(
        n_splits=int(args.splits), seed=SEED, candidates=list(scores.keys()),
        full_data=full, selection_frequency=sel_freq,
        discovery_median_mean=float(splits.discovery_median.mean()),
        test_median_mean=float(test_med.mean()),
        test_median_ci95=[float(np.percentile(test_med, 2.5)), float(np.percentile(test_med, 97.5))],
        test_positive_fraction_mean=float((splits.test_n_positive / splits.test_n_drugs).mean()),
        optimism_mean=float(optim.mean()),
        primary_test_median_mean=float(splits.primary_test_median.mean()),
        wilcoxon_test_median_positive_p=float(wilcoxon(test_med, alternative='greater').pvalue),
        null_n=int(len(null_vals)), null_splits=int(args.null_splits),
        null_test_median_mean=float(null_vals.mean()),
        null_test_median_ci95=[float(np.percentile(null_vals, 2.5)), float(np.percentile(null_vals, 97.5))],
        p_selection_adjusted=float(p_adj),
    )
    with open(OUT + 'construction_selection_split_full_menu.json', 'w') as f:
        json.dump(summary, f, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != 'full_data'}, indent=1))
    print('full_data:', json.dumps(full, indent=1))


if __name__ == '__main__':
    main()
