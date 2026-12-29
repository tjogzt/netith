#!/usr/bin/env python3
"""Lineage-adjusted DepMap CRISPR differential-dependency analysis.

For each gene, fit OLS of Chronos gene effect on NetITH with OncotreeLineage
fixed effects (27 lineages).  The NetITH coefficient is the lineage-adjusted
association.  Also run the same model excluding Lymphoid and Myeloid lineages.
Outputs go to results/control/ (not overwriting the original pan-cancer table).
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import t as tdist

ROOT = Path(__file__).resolve().parents[2]
CRISPR = Path('/Volumes/Mac DS/data/CRISPRGeneEffect.csv')
MODEL = Path('/Volumes/Mac DS/submission/paralog_sl/paralog_sl_predictor/data/Model.csv')
CL = ROOT / 'results/depmap/depmap_cell_level.csv'
OUT = ROOT / 'results/control'
OUT.mkdir(exist_ok=True)


def bh(p):
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p)
    q = np.empty(m)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        prev = min(prev, p[o[i]] * m / (i + 1))
        q[o[i]] = prev
    return np.clip(q, 0, 1)


def fit_models(Y, x, D, gene_names, label):
    """Y: n x g, x: n, D: n x k design; returns DataFrame."""
    n, g = Y.shape
    # residualize on D
    DtD_inv = np.linalg.pinv(D.T @ D)
    P = D @ DtD_inv @ D.T
    xr = x - P @ x
    Yr = Y - P @ Y
    xx = float(xr @ xr)
    beta = (xr @ Yr) / xx
    resid = Yr - np.outer(xr, beta)
    rank = int(np.linalg.matrix_rank(D))
    df = n - rank - 1
    s2 = np.sum(resid * resid, axis=0) / max(df, 1)
    se = np.sqrt(s2 / xx)
    tt = beta / se
    p = 2 * tdist.sf(np.abs(tt), df)
    q = bh(p)
    return pd.DataFrame({
        'gene': gene_names,
        'beta_per_sd': beta * np.std(x, ddof=1),
        't': tt,
        'p_value': p,
        'fdr': q,
        'n': n,
        'n_lineages': int(D.shape[1] - 1),
        'df': df,
        'label': label,
    })


def main():
    cl = pd.read_csv(CL)
    model = pd.read_csv(MODEL, usecols=['ModelID', 'OncotreeLineage'])
    cl = cl.merge(model, left_on='depmap_id', right_on='ModelID', how='left')
    assert cl.OncotreeLineage.notna().all(), 'missing lineage'
    ids = cl.depmap_id.tolist()
    x = cl.NetITH.to_numpy(float)
    # Design: intercept + lineage dummies
    D_full = pd.concat([
        pd.Series(1.0, index=cl.index, name='intercept'),
        pd.get_dummies(cl.OncotreeLineage, prefix='lin', drop_first=True).astype(float)
    ], axis=1).to_numpy(float)

    # Read only the 605 rows
    crispr = pd.read_csv(CRISPR, index_col=0)
    sub = crispr.loc[crispr.index.isin(ids)].copy()
    assert len(sub) == len(cl), (len(sub), len(cl))
    # Align order to cl
    sub = sub.loc[ids]
    # filter std > 0.05, matching original pipeline (pandas std skipna)
    std = sub.std()
    genes = std[std > 0.05].index.tolist()
    sub = sub[genes]
    gene_names = [g.split(' (')[0] for g in genes]

    # Complete genes: no missing values in 605 rows
    na = sub.isna().sum(axis=0)
    comp = na[na == 0].index.tolist()
    miss = [g for g in genes if g not in set(comp)]
    print(f'genes std>0.05: {len(genes)}; complete: {len(comp)}; missing: {len(miss)}')

    res_comp = fit_models(sub[comp].to_numpy(float), x, D_full,
                          [g.split(' (')[0] for g in comp], 'all_lineage_FE')
    # For missing genes, use complete cases per gene and rebuild design
    rows = []
    lin = cl.OncotreeLineage.to_numpy()
    for g in miss:
        y = sub[g].to_numpy(float)
        m = ~np.isnan(y)
        if m.sum() < 20:
            continue
        # design on observed rows, drop empty lineages within subset
        cats = pd.Categorical(lin[m])
        D = np.column_stack([np.ones(m.sum())] + [ (cats.codes == k).astype(float) for k in range(1, len(cats.categories)) ])
        if np.linalg.matrix_rank(D) < 2:
            continue
        rows.append(fit_models(y[m, None], x[m], D, [g.split(' (')[0]],
                           'all_lineage_FE').iloc[0].to_dict())
    res_miss = pd.DataFrame(rows)
    res = pd.concat([res_comp, res_miss], ignore_index=True)
    res['fdr'] = bh(res['p_value'].to_numpy(float))
    res.to_csv(OUT / 'depmap_lineage_adjusted.csv', index=False)

    # exclude hematopoietic lineages (Lymphoid + Myeloid)
    keep = ~cl.OncotreeLineage.isin(['Lymphoid', 'Myeloid']).to_numpy()
    cl2 = cl[keep].reset_index(drop=True)
    D2 = pd.concat([
        pd.Series(1.0, index=cl2.index, name='intercept'),
        pd.get_dummies(cl2.OncotreeLineage, prefix='lin', drop_first=True).astype(float)
    ], axis=1).to_numpy(float)
    sub2 = sub.loc[cl2.depmap_id.tolist()]
    comp2 = [g for g in comp if sub2[g].notna().all()]
    res2 = fit_models(sub2[comp2].to_numpy(float), cl2.NetITH.to_numpy(float), D2,
                      [g.split(' (')[0] for g in comp2], 'excl_hematopoietic')
    res2.to_csv(OUT / 'depmap_lineage_adjusted_excl_hematopoietic.csv', index=False)

    # lineage R2 for NetITH and JUN
    def r2_lineage(v):
        v = np.asarray(v, float)
        ok = ~np.isnan(v)
        D = pd.concat([
            pd.Series(1.0, index=cl.index[ok], name='intercept'),
            pd.get_dummies(cl.OncotreeLineage[ok], prefix='lin', drop_first=True).astype(float)
        ], axis=1).to_numpy(float)
        y = v[ok]
        b = np.linalg.lstsq(D, y, rcond=None)[0]
        fit = D @ b
        return float(1 - np.sum((y - fit) ** 2) / np.sum((y - y.mean()) ** 2))

    # baseline pan-cancer model for comparison (no lineage FE)
    Yc = sub[comp].to_numpy(float)
    # correlation p-values for baseline (Spearman) not needed; use OLS beta only
    summ = {
        'n_cells': int(len(cl)),
        'n_lineages': int(cl.OncotreeLineage.nunique()),
        'n_genes_tested': int(len(res)),
        'fdr_lt_0.05': int((res.fdr < 0.05).sum()),
        'fdr_lt_0.05_excl_hematopoietic': int((res2.fdr < 0.05).sum()),
        'n_cells_excl_hematopoietic': int(keep.sum()),
        'min_fdr': float(res.fdr.min()),
        'top_gene': res.sort_values('p_value').iloc[0].to_dict() if len(res) else None,
        'top10': res.sort_values('p_value').head(10).to_dict('records'),
        'r2_lineage_netith': r2_lineage(cl.NetITH.to_numpy(float)),
    }
    (OUT / 'depmap_lineage_adjusted_summary.json').write_text(json.dumps(summ, indent=2, default=str))
    print(json.dumps({k: summ[k] for k in ['n_cells','n_lineages','n_genes_tested','fdr_lt_0.05','fdr_lt_0.05_excl_hematopoietic','r2_lineage_netith']}, indent=2))
    print(res.sort_values('p_value').head(8)[['gene','beta_per_sd','t','p_value','fdr']].to_string(index=False))
    print('top excl:', res2.sort_values('p_value').head(5)[['gene','beta_per_sd','p_value','fdr']].to_string(index=False))


if __name__ == '__main__':
    main()
