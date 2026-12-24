#!/usr/bin/env python3
"""Common-split cross-validated reconstructability of NetITH from expression features.

R1-M4 asked for one common cross-validated metric across model classes (single TF, small TF
panel, expression panel) instead of mixing in-sample and nested-CV numbers from different
definitions. This script fits all models on identical 5-fold splits of the 1,013 GDSC cell lines
and reports in-sample R2 and pooled out-of-fold R2.

Features: expression z-scores across cell lines. Models:
  - JUN expression only (OLS)
  - four-TF panel (JUN, ATF4, FOS, STAT1; OLS)
  - all focused TF-role genes (OLS)
  - top-200 variable genes (LassoCV inside each training fold)
  - top-1,000 variable genes (LassoCV inside each training fold; gene ranking done on the full
    matrix, as in the manuscript, so the CV value is optimistic)
Output: results/control/reconstructability_common_cv.json

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; results/focused_genes_collectri.txt; results/gdsc/gdsc_netith_cell_lines.csv; results/depmap/tf_combinatorial_model_comparison.csv
Outputs : results/control/reconstructability_common_cv.json
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression, LassoCV
from sklearn.model_selection import KFold
from sklearn.metrics import r2_score

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data/gdsc'


def load():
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
    net = pd.read_csv(ROOT / 'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH'].dropna()
    common = sorted(set(expr.columns) & set(net.index))
    X = expr[common].T
    y = net.loc[common].to_numpy()
    focused = {l.strip() for l in open(ROOT / 'results/focused_genes_collectri.txt') if l.strip()}
    return X, y, focused


def zscore(X):
    mu = X.mean(axis=0); sd = X.std(axis=0) + 1e-10
    return (X - mu) / sd


def cv_r2(X, y, model_fn, seed=42, n_splits=5):
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=seed)
    oof = np.zeros(len(y))
    for tr, te in kf.split(X):
        model = model_fn()
        model.fit(X[tr], y[tr])
        oof[te] = model.predict(X[te])
    return float(r2_score(y, oof)), float(1 - np.sum((y - oof) ** 2) / np.sum((y - y.mean()) ** 2))


def main():
    Xdf, y, focused = load()
    Xz = np.clip(zscore(Xdf), -5, 5)
    tf_genes = sorted(focused & set(Xz.columns))
    results = {}

    def add(name, cols, model_fn):
        X = Xz[cols].to_numpy(float)
        model = model_fn(); model.fit(X, y)
        r2_in = float(model.score(X, y))
        r2_cv, r2_oof = cv_r2(X, y, model_fn)
        results[name] = {'n_features': len(cols), 'r2_in_sample': r2_in,
                         'r2_out_of_fold': r2_oof, 'r2_cv_mean_sklearn': r2_cv}

    # all models use identical KFold splits (seed 42)
    add('JUN_expression_OLS', ['JUN'], lambda: LinearRegression())
    four = [g for g in ['JUN', 'ATF4', 'FOS', 'STAT1'] if g in Xz.columns]
    add('four_TF_panel_OLS', four, lambda: LinearRegression())
    add('all_focused_TF_OLS', tf_genes, lambda: LinearRegression())

    var = Xz.var(axis=0).sort_values(ascending=False)
    for k in (200, 1000):
        cols = var.head(k).index.tolist()
        add(f'top_{k}_variable_genes_LassoCV', cols,
            lambda: LassoCV(cv=3, random_state=42, max_iter=5000, n_alphas=30))
    # Archived common 5-fold CV metrics for the TF-activity feature space
    act = pd.read_csv(ROOT / 'results/depmap/tf_combinatorial_model_comparison.csv')
    activity = {}
    for _, r in act.iterrows():
        activity[str(r['Model'])] = {'n_features': int(r['n_features']),
                                      'r2_in_sample': float(r['R² (Full)']),
                                      'r2_out_of_fold': float(r['R² (CV mean)'])}
    out = {'expression_features': results, 'activity_features_archived': activity,
           'note': ('Expression models use identical 5-fold splits (seed 42) on GDSC '
                    'expression z-scores. Activity models are the archived 5-fold CV results '
                    '(results/depmap/tf_combinatorial_model_comparison.csv) on the '
                    'CollecTRI TF-activity matrix; the splits are not shared with the '
                    'expression models.')}
    with open(ROOT / 'results/control/reconstructability_common_cv.json', 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(results, indent=1))


if __name__ == '__main__':
    main()
