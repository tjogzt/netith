"""Extract key NetITH numbers from results/ for old-vs-new comparison.

Run after rerun:  python3 scripts/extract_key_numbers.py
Reads the backup (results_backup_pre_rerun/) and current (results/) and
prints a side-by-side of the numbers that appear in the manuscript.

Only reads files; never modifies anything.
"""
import pandas as pd, numpy as np, json, os, sys

NEW = 'results'
OLD = 'results_backup_pre_rerun'

def load(p, base=NEW):
    fp = os.path.join(base, p)
    if not os.path.exists(fp):
        return None
    if p.endswith('.json'):
        with open(fp) as f:
            return json.load(f)
    return pd.read_csv(fp)

def med(f, col='NetITH'):
    df = load(f)
    if df is None: return None
    if col not in df.columns: return None
    v = df[col].dropna()
    return v.median(), v.min(), v.max(), len(v)

rows = []
def row(name, old, new):
    rows.append((name, old, new))

# GDSC / TCGA NetITH
for label, path in [('GDSC NetITH (median/range/n)', 'gdsc/gdsc_netith_cell_lines.csv'),
                    ('TCGA NetITH (median/range/n)', 'tcga/tcga_netith.csv')]:
    o, n = med(path, OLD), med(path, NEW)
    row(label, o, n)

# 药物敏感性 286（方向一致性 + FDR 计数）
def drug_stats(path):
    df = load(path)
    if df is None: return None
    cols = df.columns.tolist()
    # 找 ρ 列和 p 列
    rho_col = [c for c in cols if 'rho' in c.lower() or 'corr' in c.lower() or 'spearman' in c.lower()]
    p_col = [c for c in cols if c.lower() in ('p', 'pvalue', 'p-value', 'fdr')]
    if not rho_col: return None
    r = df[rho_col[0]].dropna()
    n_pos = (r > 0).sum(); n_neg = (r < 0).sum()
    n_fdr = 0
    if p_col:
        pv = df[p_col[0]].dropna()
        n_fdr = (pv < 0.05).sum()
    return f"n={len(r)}, rho>0={n_pos}, rho<0={n_neg}, p<0.05={n_fdr}"

row('GDSC drug sensitivity (286)', drug_stats('depmap/gdsc_drug_netith_correlations.csv', ), drug_stats('depmap/gdsc_drug_netith_correlations.csv'))
for label, path in [('Meta-analysis (26 cancer)', 'tcga/multicancer_meta_analysis.csv'),
                    ('TMB comparison', 'tcga/tmb_netith_merged.csv')]:
    pass

print(f"{'Metric':48s} {'OLD':36s} {'NEW':36s}")
for name, o, n in rows:
    print(f"{name:48s} {str(o):36s} {str(n):36s}")
