"""
P0-1: Gene Variance Subset — Minimum Gene Set for NetITH

Subsets the focused gene set by expression variance to find
the minimum number of genes needed for ρ≥0.95 with full NetITH.
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import numpy as np
import pandas as pd
from pathlib import Path
from scipy.linalg import eigvalsh
from scipy.stats import spearmanr
import time, warnings
warnings.filterwarnings("ignore")

DATA_DIR = str(REPO_ROOT / "data/gdsc")
OUTPUT_DIR = Path(str(REPO_ROOT / "results/depmap"))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
np.random.seed(SEED)

print("=" * 70)
print("P0-1: Gene Variance Subset NetITH")
print("=" * 70)

# ═══════════════════════════════════════════════════════════
# 1. Load
# ═══════════════════════════════════════════════════════════
print("\n[1] Loading...", flush=True)

# CollecTRI
net = pd.read_csv(str(REPO_ROOT / "data/collectri_network.csv"))
net = net[['source', 'target', 'weight']].drop_duplicates()

# GDSC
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

gdsc_genes = set(expr_sym.index)
focused_in_gdsc = sorted(focused_genes & gdsc_genes)

# Full NetITH
netith_full = pd.read_csv(str(REPO_ROOT / "results/gdsc/gdsc_netith_cell_lines.csv"), index_col=0)
all_cells = sorted(set(netith_full.index) & set(expr_sym.columns))

# Use 200 cells for exploration
EXPLORE_N = min(200, len(all_cells))
explore_cells = sorted(np.random.choice(all_cells, EXPLORE_N, replace=False))
print(f"  Focused genes: {len(focused_in_gdsc)}, Explore cells: {len(explore_cells)}", flush=True)

# ═══════════════════════════════════════════════════════════
# 2. Gene Variance Ranking & Subsets
# ═══════════════════════════════════════════════════════════
print("\n[2] Ranking genes by variance...", flush=True)

gene_vars = {}
for gene in focused_in_gdsc:
    vals = expr_sym.loc[gene, explore_cells].values.astype(float)
    gene_vars[gene] = vals.var()

genes_by_var = sorted(focused_in_gdsc, key=lambda g: gene_vars.get(g, 0), reverse=True)

# Build edge index
all_gene_idx = {g: i for i, g in enumerate(focused_in_gdsc)}
all_edges = []
for _, row in net.iterrows():
    s, t = row['source'], row['target']
    if s in all_gene_idx and t in all_gene_idx:
        all_edges.append((all_gene_idx[s], all_gene_idx[t], float(row.get('weight', 1.0))))
print(f"  Edges in focused set: {len(all_edges)}", flush=True)

# Z-scores
expr_sub = expr_sym.loc[focused_in_gdsc, explore_cells].values.astype(float)
expr_mean = expr_sub.mean(axis=1, keepdims=True)
expr_std = expr_sub.std(axis=1, keepdims=True) + 1e-10
expr_z = np.clip((expr_sub - expr_mean) / expr_std, -3, 3)  # n_genes × n_cells

n_cells_explore = len(explore_cells)

# ═══════════════════════════════════════════════════════════
# 3. Compute Subset NetITH
# ═══════════════════════════════════════════════════════════
print("\n[3] Computing...\n", flush=True)

BUDGETS = [50, 75, 100, 125, 150, 175, 200, 224]
print(f"{'Budget':>7} {'ρ':>8} {'t(s)':>6}")
print("-" * 25)

results = []

for budget in BUDGETS:
    genes = genes_by_var[:budget]
    idx_map = {g: i for i, g in enumerate(genes)}
    
    # Filter edges
    edge_pairs = []
    for si, ti, w in all_edges:
        gs = focused_in_gdsc[si]
        gt = focused_in_gdsc[ti]
        if gs in idx_map and gt in idx_map:
            edge_pairs.append((idx_map[gs], idx_map[gt], w))
    
    n_genes = len(genes)
    n_edges = len(edge_pairs)
    
    if n_edges < 3:
        print(f"{budget:>7d} (n_edges={n_edges}): FAILED", flush=True)
        results.append({'budget': budget, 'n_genes': n_genes, 'n_edges': n_edges, 'rho': np.nan})
        continue
    
    # Z-scores for these genes
    gene_orig_idx = [focused_in_gdsc.index(g) for g in genes]
    z_sub = expr_z[gene_orig_idx]  # n_genes × n_cells
    
    t0 = time.time()
    entropies = np.full(n_cells_explore, np.nan)
    
    for ci in range(n_cells_explore):
        A = np.zeros((n_genes, n_genes))
        for si, ti, w in edge_pairs:
            val = w * abs(z_sub[si, ci]) * abs(z_sub[ti, ci])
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
    
    elapsed = time.time() - t0
    valid = ~np.isnan(entropies)
    
    if valid.sum() < 10:
        print(f"{budget:>7d}: FAILED (valid={valid.sum()})", flush=True)
        results.append({'budget': budget, 'n_genes': n_genes, 'n_edges': n_edges, 'rho': np.nan})
        continue
    
    sub_netith = pd.Series(entropies[valid], index=np.array(explore_cells)[valid])
    common = sub_netith.index.intersection(netith_full.index)
    aligned = sub_netith.loc[common]
    full_aligned = netith_full.loc[common, 'NetITH']
    rho, _ = spearmanr(aligned, full_aligned)
    
    results.append({'budget': budget, 'n_genes': n_genes, 'n_edges': n_edges,
                   'rho': rho, 'time_s': elapsed})
    
    mark = " ✓" if rho >= 0.95 else ""
    print(f"{budget:>7d} {rho:>8.4f} {elapsed:>6.1f}{mark}", flush=True)

# ═══════════════════════════════════════════════════════════
# 4. Results
# ═══════════════════════════════════════════════════════════
print("\n[4] Results...\n", flush=True)

results_df = pd.DataFrame(results)
print(results_df[['budget', 'n_genes', 'rho', 'time_s']].to_string(index=False), flush=True)

above_95 = results_df[results_df['rho'] >= 0.95]
above_90 = results_df[results_df['rho'] >= 0.90]

if len(above_95) > 0:
    best = above_95.iloc[0]
    print(f"\n  ρ≥0.95 at {int(best['n_genes'])} genes (ρ={best['rho']:.4f})", flush=True)
elif len(above_90) > 0:
    best = above_90.iloc[0]
    print(f"\n  ρ≥0.90 at {int(best['n_genes'])} genes (ρ={best['rho']:.4f})", flush=True)
else:
    bi = results_df['rho'].idxmax()
    br = results_df.loc[bi]
    print(f"\n  Best ρ={br['rho']:.4f} at {int(br['n_genes'])} genes", flush=True)

results_df.to_csv(OUTPUT_DIR / "p0_gene_subset_correlation.csv", index=False)
print(f"\n  → {OUTPUT_DIR / 'p0_gene_subset_correlation.csv'}", flush=True)

# Summary
rho_max = results_df['rho'].max()
n_at_095 = results_df[results_df['rho'] >= 0.95]['n_genes'].min() if len(above_95) > 0 else None
n_at_090 = results_df[results_df['rho'] >= 0.90]['n_genes'].min() if len(above_90) > 0 else None

print(f"\n{'='*70}")
print(f"SUMMARY")
print(f"{'='*70}")
print(f"  Full focused set: 224 genes")
print(f"  Max ρ achieved:   {rho_max:.4f}")
print(f"  ρ≥0.95 at:        {n_at_095 if n_at_095 else 'NOT REACHED'} genes")
print(f"  ρ≥0.90 at:        {n_at_090 if n_at_090 else 'NOT REACHED'} genes")
print("\nDone.")
