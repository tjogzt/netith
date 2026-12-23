"""
P0-1: TF Subset NetITH — Clinical Panel Feasibility (Gene-Capped Approach)

Simulates clinical panel constraints by capping total gene count.
For each k, selects top-k TFs + their most variable targets,
capped at a fixed total gene budget.
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import numpy as np
import pandas as pd
import os, sys, warnings, time
from pathlib import Path
from scipy.linalg import eigvalsh
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")

DATA_DIR = str(REPO_ROOT / "data/gdsc")
OUTPUT_DIR = Path(str(REPO_ROOT / "results/depmap"))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
np.random.seed(SEED)

# Clinical panel gene budgets
GENE_BUDGETS = [200, 300, 500, 1000, 2000]
TARGET_RHO = 0.95

print("=" * 70)
print("P0-1: TF Subset NetITH — Clinical Panel Simulation")
print("=" * 70)

# ═══════════════════════════════════════════════════════════
# 1. Load
# ═══════════════════════════════════════════════════════════
print("\n[1] Loading...", flush=True)

# TF rankings
lasso = pd.read_csv(str(REPO_ROOT / "results/depmap/tf_lasso_coefficients.csv"))
rf = pd.read_csv(str(REPO_ROOT / "results/depmap/tf_rf_importance.csv"))
lasso['lasso_rank'] = lasso['abs_coef'].rank(ascending=False)
rf['rf_rank'] = rf['rf_permutation'].rank(ascending=False)
tf_rank = pd.merge(lasso[['TF', 'lasso_rank']], rf[['TF', 'rf_rank']], on='TF', how='outer').fillna(60)
tf_rank['avg_rank'] = (tf_rank['lasso_rank'] + tf_rank['rf_rank']) / 2
tf_rank = tf_rank.sort_values('avg_rank').reset_index(drop=True)

# CollecTRI
net = pd.read_csv(str(REPO_ROOT / "data/collectri_network.csv"))
net = net[['source', 'target', 'weight']].drop_duplicates()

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

all_collectri = set(net['source']) | set(net['target'])
gdsc_genes = set(expr_sym.index)
collectri_in_gdsc = all_collectri & gdsc_genes

# Full NetITH
netith_full = pd.read_csv(str(REPO_ROOT / "results/gdsc/gdsc_netith_cell_lines.csv"), index_col=0)
all_cells = sorted(set(netith_full.index) & set(expr_sym.columns))

# Use 200 cells for exploration
EXPLORE_N = min(200, len(all_cells))
explore_cells = sorted(np.random.choice(all_cells, EXPLORE_N, replace=False))
print(f"  Cells: {len(all_cells)} total, {len(explore_cells)} for exploration", flush=True)

# Build TF→target map
tf_to_targets = {}
for _, row in net.iterrows():
    tf, target = row['source'], row['target']
    if tf in collectri_in_gdsc and target in collectri_in_gdsc:
        tf_to_targets.setdefault(tf, []).append(target)

# ═══════════════════════════════════════════════════════════
# 2. Pre-compute gene variance (for target filtering)
# ═══════════════════════════════════════════════════════════
print("\n[2] Computing gene variances...", flush=True)

gene_var = {}
for gene in collectri_in_gdsc:
    vals = expr_sym.loc[gene, explore_cells].values.astype(float)
    gene_var[gene] = vals.var()

# Z-scores for explore cells
expr_z_explore = {}
for gene in collectri_in_gdsc:
    vals = expr_sym.loc[gene, explore_cells].values.astype(float)
    mean, std = vals.mean(), vals.std()
    expr_z_explore[gene] = np.clip((vals - mean) / (std + 1e-10), -3, 3) if std > 1e-10 else np.zeros(len(explore_cells))

print(f"  Z-scored: {len(expr_z_explore)} genes", flush=True)

# ═══════════════════════════════════════════════════════════
# 3. Compute Subset NetITH for each budget × k combination
# ═══════════════════════════════════════════════════════════
print("\n[3] Computing...\n", flush=True)

def build_gene_set_capped(tf_list, budget, gene_var, tf_to_targets):
    """Build gene set: TFs + their most variable targets, capped at budget."""
    genes = set(tf_list)
    all_targets = []
    for tf in tf_list:
        if tf in tf_to_targets:
            for t in tf_to_targets[tf]:
                if t not in genes:
                    all_targets.append(t)
    
    # Remove duplicates, sort by variance
    unique_targets = list(set(all_targets))
    var_scores = [(t, gene_var.get(t, 0)) for t in unique_targets]
    var_scores.sort(key=lambda x: x[1], reverse=True)
    
    # Add top variable targets until budget reached
    remaining = budget - len(genes)
    for t, _ in var_scores[:remaining]:
        genes.add(t)
    
    return sorted(genes)

def compute_netith_capped(genes, cell_list, expr_z, tf_to_targets, net):
    """Compute per-cell NetITH for a gene-capped set."""
    n_genes = len(genes)
    if n_genes < 5:
        return None
    
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    
    # Build edges for genes in set
    edge_pairs = []
    for _, row in net.iterrows():
        s, t = row['source'], row['target']
        if s in gene_to_idx and t in gene_to_idx:
            edge_pairs.append((gene_to_idx[s], gene_to_idx[t], float(row.get('weight', 1.0))))
    
    if len(edge_pairs) < 3:
        return None
    
    n_cells = len(cell_list)
    entropies = np.full(n_cells, np.nan)
    
    for ci in range(n_cells):
        A = np.zeros((n_genes, n_genes))
        for si, ti, w in edge_pairs:
            val = w * abs(expr_z[genes[si]][ci]) * abs(expr_z[genes[ti]][ci])
            if val > 0:
                A[si, ti] = val
        
        deg = A.sum(axis=1)
        trace = deg.sum()
        if trace < 1e-10:
            entropies[ci] = 0.0; continue
        
        try:
            L = np.diag(deg) - A
            eigs = eigvalsh(L)
            eigs = np.clip(eigs, 0, None)
            rho = eigs / (trace + 1e-10)
            rho = np.clip(rho, 1e-12, 1.0)
            entropies[ci] = float(-np.sum(rho * np.log2(rho)))
        except:
            entropies[ci] = np.nan
    
    valid = ~np.isnan(entropies)
    if valid.sum() < 10:
        return None
    
    return pd.Series(entropies[valid], index=np.array(cell_list)[valid], name='NetITH')

# K values: reasonable TF counts
K_VALUES = [3, 5, 7, 10, 15, 20, 30, 50]

all_results = []
t0_total = time.time()

for budget in GENE_BUDGETS:
    print(f"  Budget={budget}:", flush=True)
    for k in K_VALUES:
        if k > len(tf_rank):
            break
        
        top_tfs = tf_rank.head(k)['TF'].tolist()
        genes = build_gene_set_capped(top_tfs, budget, gene_var, tf_to_targets)
        actual_n_genes = len(genes)
        
        t0 = time.time()
        netith_k = compute_netith_capped(genes, explore_cells, expr_z_explore, tf_to_targets, net)
        elapsed = time.time() - t0
        
        if netith_k is None:
            print(f"    k={k:3d} ({actual_n_genes:4d}g): FAILED", flush=True)
            all_results.append({'budget': budget, 'k_tfs': k, 'n_genes': actual_n_genes,
                               'rho': np.nan, 'time_s': elapsed})
            continue
        
        common = netith_k.index.intersection(netith_full.index)
        k_aligned = netith_k.loc[common]
        full_aligned = netith_full.loc[common, 'NetITH']
        rho, _ = spearmanr(k_aligned, full_aligned)
        
        all_results.append({'budget': budget, 'k_tfs': k, 'n_genes': actual_n_genes,
                           'rho': rho, 'time_s': elapsed})
        
        status = "✓" if rho >= TARGET_RHO else "→"
        print(f"    k={k:3d} ({actual_n_genes:4d}g): ρ={rho:.4f} ({elapsed:.0f}s) {status}", flush=True)
        
        # Early skip: if ρ is flat across k, jump
        if k >= 10:
            prev = [r for r in all_results if r['budget'] == budget and r['k_tfs'] == k - max(5, k//3)]
            if prev and rho - prev[0]['rho'] < 0.01:
                pass  # continue exploring

elapsed_total = time.time() - t0_total
print(f"\n  Total: {elapsed_total:.0f}s", flush=True)

# ═══════════════════════════════════════════════════════════
# 4. Results
# ═══════════════════════════════════════════════════════════
print("\n[4] Results...\n", flush=True)

all_df = pd.DataFrame(all_results)
print(f"{'Budget':>7} {'k':>4} {'Genes':>6} {'ρ':>8} {'Status':>8}")
print("-" * 40)

summary = []
for budget in GENE_BUDGETS:
    df = all_df[all_df['budget'] == budget].sort_values('k_tfs')
    best_rho = df['rho'].max()
    best_k = df.loc[df['rho'].idxmax(), 'k_tfs']
    best_genes = df.loc[df['rho'].idxmax(), 'n_genes']
    
    above = df[df['rho'] >= TARGET_RHO]
    if len(above) > 0:
        first = above.iloc[0]
        print(f"{budget:>7d} {int(first['k_tfs']):>4d} {int(first['n_genes']):>6d} {first['rho']:>8.4f}   ✓ ρ≥0.95", flush=True)
        summary.append({'budget': budget, 'k_min': int(first['k_tfs']), 
                       'n_genes': int(first['n_genes']), 'rho': first['rho']})
    else:
        print(f"{budget:>7d} {int(best_k):>4d} {int(best_genes):>6d} {best_rho:>8.4f}   ← best", flush=True)
        summary.append({'budget': budget, 'k_min': int(best_k),
                       'n_genes': int(best_genes), 'rho': best_rho})

# ═══════════════════════════════════════════════════════════
# 5. Validate best configuration on all cells
# ═══════════════════════════════════════════════════════════
print("\n[5] Validating best configuration on all cells...", flush=True)

# Find the smallest budget that reaches ρ≥0.95
passed = [s for s in summary if s['rho'] >= TARGET_RHO]
if passed:
    best_config = min(passed, key=lambda x: x['budget'])
    print(f"  Best: budget={best_config['budget']}, k={best_config['k_min']}, genes={best_config['n_genes']}", flush=True)
    
    # Full Z-scores
    expr_z_all = {}
    for gene in collectri_in_gdsc:
        vals = expr_sym.loc[gene, all_cells].values.astype(float)
        mean, std = vals.mean(), vals.std()
        expr_z_all[gene] = np.clip((vals - mean) / (std + 1e-10), -3, 3) if std > 1e-10 else np.zeros(len(all_cells))
    
    # Build gene set
    top_tfs = tf_rank.head(best_config['k_min'])['TF'].tolist()
    genes_final = build_gene_set_capped(top_tfs, best_config['budget'], gene_var, tf_to_targets)
    
    print(f"  Final gene set: {len(genes_final)} genes ({len(top_tfs)} TFs)", flush=True)
    print(f"  Computing on all {len(all_cells)} cells...", flush=True)
    
    t0 = time.time()
    netith_final = compute_netith_capped(genes_final, all_cells, expr_z_all, tf_to_targets, net)
    elapsed = time.time() - t0
    
    if netith_final is not None:
        common = netith_final.index.intersection(netith_full.index)
        final_aligned = netith_final.loc[common]
        full_aligned = netith_full.loc[common, 'NetITH']
        rho_final, _ = spearmanr(final_aligned, full_aligned)
        
        print(f"  Final ρ: {rho_final:.4f} ({elapsed:.0f}s)", flush=True)
        
        # Drug verification
        print("  Drug direction...", flush=True)
        ic50_raw = pd.read_csv(str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv"))
        ic50_mat = ic50_raw.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')
        
        drug_cells = sorted(set(common) & set(ic50_mat.index))
        n_pos = 0; n_tot = 0
        for drug in ic50_mat.columns:
            ic50_vals = ic50_mat[drug].dropna()
            ci = sorted(ic50_vals.index.intersection(drug_cells))
            if len(ci) < 30: continue
            r, _ = spearmanr(final_aligned.loc[ci], ic50_vals.loc[ci])
            n_tot += 1
            if r > 0: n_pos += 1
        
        print(f"  Directional consistency: {n_pos}/{n_tot} ({100*n_pos/n_tot if n_tot else 0:.1f}%)", flush=True)
        
        # Save
        pd.DataFrame({
            'cell_line': common,
            'NetITH_reduced': final_aligned.loc[common].values,
            'NetITH_full': full_aligned.loc[common].values
        }).to_csv(OUTPUT_DIR / "p0_tf_subset_netith.csv", index=False)
        
        print(f"\n{'='*70}")
        print(f"FINAL RESULT")
        print(f"{'='*70}")
        print(f"  Gene budget:        {best_config['budget']}")
        print(f"  TFs needed:         {best_config['k_min']}")
        print(f"  Total genes:        {len(genes_final)}")
        print(f"  ρ (explore):        {best_config['rho']:.4f}")
        print(f"  ρ (all cells):      {rho_final:.4f}")
        print(f"  Drug direction:     {100*n_pos/n_tot if n_tot else 0:.1f}%")
        print(f"  Fits clinical panel? {'YES' if best_config['budget'] <= 500 else 'YES (custom)' if best_config['budget'] <= 1000 else 'LARGE PANEL'}")
else:
    print("  ⚠ No configuration reached ρ≥0.95", flush=True)
    best_config = max(summary, key=lambda x: x['rho'])
    print(f"  Best: budget={best_config['budget']}, ρ={best_config['rho']:.4f}", flush=True)

all_df.to_csv(OUTPUT_DIR / "p0_tf_subset_correlation.csv", index=False)
print(f"\n  → {OUTPUT_DIR}/p0_tf_subset_*.csv")
print("Done.")
