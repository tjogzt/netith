"""
P0-1: TF Activity → NetITH Regression (Minimal Gene Panel)

Computes TF activity and builds progressive regression models.
Fast version: Lasso only, no CV grid search.
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
from sklearn.linear_model import Lasso, Ridge
import warnings
warnings.filterwarnings("ignore")

DATA_DIR = str(REPO_ROOT / "data/gdsc")
OUTPUT_DIR = Path(str(REPO_ROOT / "results/depmap"))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
np.random.seed(SEED)

print("=" * 70)
print("P0-1: TF Activity → NetITH Regression")
print("=" * 70)

# ═══════════════════════════════════════════════════════════
# 1. Load
# ═══════════════════════════════════════════════════════════
print("\n[1] Loading...", flush=True)

# TF importance
lasso_imp = pd.read_csv(str(REPO_ROOT / "results/depmap/tf_lasso_coefficients.csv"))
rf_imp = pd.read_csv(str(REPO_ROOT / "results/depmap/tf_rf_importance.csv"))
lasso_imp['lasso_rank'] = lasso_imp['abs_coef'].rank(ascending=False)
rf_imp['rf_rank'] = rf_imp['rf_permutation'].rank(ascending=False)
tf_rank = pd.merge(lasso_imp[['TF', 'lasso_rank']], rf_imp[['TF', 'rf_rank']], on='TF', how='outer').fillna(60)
tf_rank['avg_rank'] = (tf_rank['lasso_rank'] + tf_rank['rf_rank']) / 2
tf_rank = tf_rank.sort_values('avg_rank').reset_index(drop=True)

# CollecTRI
net = pd.read_csv(str(REPO_ROOT / "data/collectri_network.csv"))
net = net[['source', 'target']].drop_duplicates()

# GDSC expression
expr_raw = pd.read_csv(f"{DATA_DIR}/rna_expr.csv", index_col=0)
annot = pd.read_csv(f"{DATA_DIR}/cell_annot.csv", index_col=0)
cell_line_map = {}
for cel, row in annot.iterrows():
    cl = str(row.get('Characteristics.cell.line.', ''))
    if cl and cl != 'nan' and cl != 'NA':
        cell_line_map[cel] = cl
common_cels = [c for c in expr_raw.columns if c in cell_line_map]
expr_named = expr_raw[common_cels].copy()
expr_named.columns = [cell_line_map[c] for c in common_cels]
expr_named = expr_named.loc[:, ~expr_named.columns.duplicated()]
gene_map = pd.read_csv(f"{DATA_DIR}/ensg_symbol_map.csv")
ensg_to_sym = dict(zip(gene_map['ensg'].astype(str), gene_map['symbol']))
expr_named.index = expr_named.index.astype(str)
matched = expr_named.index.isin(ensg_to_sym.keys())
expr_sym = expr_named.loc[matched].copy()
expr_sym.index = [ensg_to_sym[g] for g in expr_sym.index]
expr_sym = expr_sym[~expr_sym.index.duplicated(keep='first')]

# Focused genes
focused_file = str(REPO_ROOT / "results/focused_genes_collectri.txt")
with open(focused_file) as f:
    focused_genes = set(line.strip() for line in f if line.strip())

collectri_tfs = set(net['source']); gdsc_genes = set(expr_sym.index)
focused_in_gdsc = sorted(focused_genes & gdsc_genes)
focused_tfs = sorted(focused_genes & collectri_tfs & gdsc_genes)

# Full NetITH
netith_full = pd.read_csv(str(REPO_ROOT / "results/gdsc/gdsc_netith_cell_lines.csv"), index_col=0)
all_cells = sorted(set(netith_full.index) & set(expr_sym.columns))
print(f"  TFs: {len(focused_tfs)}, Cells: {len(all_cells)}", flush=True)

# ═══════════════════════════════════════════════════════════
# 2. TF Activities (mean Z-score of targets, quick)
# ═══════════════════════════════════════════════════════════
print("\n[2] Computing TF activities...", flush=True)

# Build target map
tf_targets = {}
for _, row in net.iterrows():
    tf, target = row['source'], row['target']
    if tf in focused_tfs and target in focused_in_gdsc:
        tf_targets.setdefault(tf, []).append(target)

# Z-score (vectorized)
expr_sub = expr_sym.loc[focused_in_gdsc, all_cells].values.astype(float)
expr_mean = expr_sub.mean(axis=1, keepdims=True)
expr_std = expr_sub.std(axis=1, keepdims=True) + 1e-10
expr_z = np.clip((expr_sub - expr_mean) / expr_std, -3, 3)

gene_idx = {g: i for i, g in enumerate(focused_in_gdsc)}

# TF activity
tf_activity = np.zeros((len(focused_tfs), len(all_cells)))
tf_list = []
for idx, tf in enumerate(focused_tfs):
    tf_list.append(tf)
    if tf in tf_targets:
        target_idxs = [gene_idx[t] for t in tf_targets[tf] if t in gene_idx]
        if target_idxs:
            tf_activity[idx] = expr_z[target_idxs].mean(axis=0)
        else:
            if tf in gene_idx:
                tf_activity[idx] = expr_z[gene_idx[tf]]
    else:
        if tf in gene_idx:
            tf_activity[idx] = expr_z[gene_idx[tf]]

print(f"  Activity matrix: {tf_activity.shape}", flush=True)

# Sort by importance
tf_importance = tf_rank[tf_rank['TF'].isin(focused_tfs)].set_index('TF')['avg_rank']
order = sorted(range(len(focused_tfs)), 
               key=lambda i: tf_importance.get(focused_tfs[i], 99))
tf_activity_sorted = tf_activity[order]
tf_list_sorted = [focused_tfs[i] for i in order]

netith_vals = netith_full.loc[all_cells, 'NetITH'].values

# ═══════════════════════════════════════════════════════════
# 3. Progressive Regression
# ═══════════════════════════════════════════════════════════
print("\n[3] Progressive regression...\n", flush=True)

K_RANGE = list(range(1, 11)) + list(range(12, min(21, len(focused_tfs)+1), 2)) + \
          list(range(25, min(61, len(focused_tfs)+1), 5))

print(f"{'k':>4} {'ρ_lasso':>8} {'R2_lasso':>8} {'ρ_ridge':>8} {'R2_ridge':>8}")
print("-" * 50)

results = []
for k in K_RANGE:
    if k > len(focused_tfs): break
    
    X = tf_activity_sorted[:k].T
    n, p = X.shape
    
    # Lasso
    lm = Lasso(alpha=0.01, max_iter=5000, random_state=SEED)
    lm.fit(X, netith_vals)
    yp_l = lm.predict(X)
    rho_l, _ = spearmanr(yp_l, netith_vals)
    r2_l = max(0, 1 - np.sum((netith_vals - yp_l)**2) / np.sum((netith_vals - netith_vals.mean())**2))
    
    # Ridge
    rm = Ridge(alpha=1.0)
    rm.fit(X, netith_vals)
    yp_r = rm.predict(X)
    rho_r, _ = spearmanr(yp_r, netith_vals)
    r2_r = max(0, 1 - np.sum((netith_vals - yp_r)**2) / np.sum((netith_vals - netith_vals.mean())**2))
    
    results.append({'k': k, 'rho_lasso': rho_l, 'r2_lasso': r2_l,
                   'rho_ridge': rho_r, 'r2_ridge': r2_r,
                   'tfs': ','.join(tf_list_sorted[:k])})
    
    mark = " ✓" if rho_l >= 0.95 else ""
    print(f"{k:>4d} {rho_l:>8.4f} {r2_l:>8.4f} {rho_r:>8.4f} {r2_r:>8.4f}{mark}", flush=True)

# ═══════════════════════════════════════════════════════════
# 4. Results
# ═══════════════════════════════════════════════════════════
results_df = pd.DataFrame(results)

print("\n[4] Analysis:\n", flush=True)

for model, col, name in [('LASSO', 'rho_lasso', 'Lasso'), ('Ridge', 'rho_ridge', 'Ridge')]:
    above = results_df[results_df[col] >= 0.95]
    if len(above) > 0:
        best = above.iloc[0]
        r2c = col.replace('rho', 'r2')
        print(f"  {name}: ρ≥0.95 at k={int(best['k'])} TFs (ρ={best[col]:.4f}, R2={best[r2c]:.4f})", flush=True)
    else:
        bi = results_df[col].idxmax()
        br = results_df.loc[bi]
        print(f"  {name}: Best ρ={br[col]:.4f} at k={int(br['k'])}", flush=True)

# Top TF individual correlations
print("\n  Top TF → NetITH correlations:", flush=True)
for i in range(min(15, len(focused_tfs))):
    rho, _ = spearmanr(tf_activity_sorted[i], netith_vals)
    print(f"    {tf_list_sorted[i]:15s}: ρ={rho:+.4f}", flush=True)

# ═══════════════════════════════════════════════════════════
# 5. Save
# ═══════════════════════════════════════════════════════════
results_df.to_csv(OUTPUT_DIR / "p0_tf_activity_prediction.csv", index=False)
print(f"\n  → {OUTPUT_DIR / 'p0_tf_activity_prediction.csv'}", flush=True)

# Clinical recommendation
rho_col = 'rho_lasso'
above = results_df[results_df[rho_col] >= 0.90]
if len(above) > 0:
    k90 = int(above.iloc[0]['k'])
    tfs90 = tf_list_sorted[:k90]
    genes90 = set(tfs90)
    for tf in tfs90:
        if tf in tf_targets:
            genes90.update(tf_targets[tf])
    n90 = len(genes90)
    
    print(f"\n  RECOMMENDATION (ρ≥0.90):", flush=True)
    print(f"    TFs: {k90}", flush=True)
    print(f"    Total genes: {n90}", flush=True)
    print(f"    Fits MSK-IMPACT? {'YES' if n90 <= 468 else 'BORDERLINE' if n90 <= 550 else 'NO'}", flush=True)

print("\nDone.")
