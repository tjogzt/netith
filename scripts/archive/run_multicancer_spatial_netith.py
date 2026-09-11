import os
"""
Multi-Cancer Visium Spatial NetITH (C2)
========================================
CRC (3,200 spots), LUAD (2,500), OV (4,205) — spatial-neighborhood CollecTRI NetITH.

Goal: Validate generalization of BRCA spatial gradient findings across cancer types.

For each cancer:
  1. Load data, filter to CollecTRI-focused genes (TFs + top 300 targets + markers)
  2. k=50 spatial neighbors per spot → local Spearman → A → W → von Neumann entropy
  3. Spatial gradient (NetITH vs distance from centroid)
  4. Immune score associations
  5. Save per-spot results + summary

Output:
  - results/depmap/spatial_visium_{cancer}_netith.csv
  - results/depmap/figures/spatial_visium_multicancer.png (combined figure)
"""

import numpy as np
import pandas as pd
import scanpy as sc
import decoupler as dc
from scipy.linalg import eigvalsh
from scipy.stats import spearmanr as sp_corr_func
from scipy.stats import mannwhitneyu
from scipy.spatial import KDTree
from scipy.sparse import issparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns
from pathlib import Path
import warnings, os, sys, time
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

# ─── Config ────────────────────────────────────────────────────
DATA_DIR = f"{DATA_ROOT}/data/GraphHMM/processed/multi_cancer"
OUTPUT_DIR = Path(f"{ROOT}/results/depmap")
FIG_DIR = OUTPUT_DIR / "figures"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(exist_ok=True)

CANCERS = ['CRC', 'LUAD', 'OV']
K_NEIGHBORS = 50
SEED = 42
np.random.seed(SEED)

# ─── Helper Functions ──────────────────────────────────────────

def rankdata_matrix(X):
    n, p = X.shape
    R = np.zeros_like(X, dtype=np.float64)
    for j in range(p):
        col = X[:, j]
        order = np.argsort(col)
        ranks = np.empty(n, dtype=np.float64)
        ranks[order] = np.arange(1, n + 1)
        _, inv, cnt = np.unique(col, return_inverse=True, return_counts=True)
        for u in range(len(cnt)):
            mask = inv == u
            ranks[mask] = np.mean(ranks[mask])
        R[:, j] = ranks
    return R

def compute_spearman_corr(X):
    R = rankdata_matrix(X)
    R_c = R - R.mean(axis=0, keepdims=True)
    norms = np.sqrt(np.sum(R_c ** 2, axis=0))
    norms[norms < 1e-12] = 1.0
    R_n = R_c / norms
    corr = R_n.T @ R_n
    return np.clip(corr, -1.0, 1.0)

def compute_vn_entropy(A):
    W = A @ A.T
    D_diag = W.sum(axis=1)
    trace_L = D_diag.sum()
    if trace_L < 1e-12:
        return 0.0
    L = np.diag(D_diag) - W
    rho = L / trace_L
    eigenvalues = eigvalsh(rho)
    eigenvalues = eigenvalues[eigenvalues > 1e-12]
    return float(-np.sum(eigenvalues * np.log2(eigenvalues)))

def process_cancer(cancer_name, adata_path):
    """Process one cancer type and return results dict."""
    print(f"\n{'='*60}")
    print(f"  Processing: {cancer_name}")
    print(f"{'='*60}")

    # Load
    adata = sc.read_h5ad(adata_path)
    if issparse(adata.X):
        X_full = adata.X.toarray()
    else:
        X_full = adata.X

    coords = adata.obsm['spatial']
    n_spots = adata.n_obs

    print(f"  {n_spots} spots × {adata.n_vars} genes")

    # CollecTRI overlap (use cached copy to avoid network dependency)
    collectri_path = Path(f"{ROOT}/data/collectri_network.csv")
    if collectri_path.exists():
        collectri = pd.read_csv(collectri_path)
    else:
        collectri = dc.op.collectri(organism='human')
        collectri.to_csv(collectri_path, index=False)
    if 'sign_decision' in collectri.columns:
        collectri = collectri[~collectri['sign_decision'].str.startswith('default')]

    brca_gene_set = set(adata.var_names)
    collectri_brca = collectri[
        collectri['source'].isin(brca_gene_set) &
        collectri['target'].isin(brca_gene_set)
    ]

    tfs_brca = sorted(collectri_brca['source'].unique())
    tf_target_counts = collectri_brca['target'].value_counts()
    top_targets = tf_target_counts.head(300).index.tolist()

    # Add marker genes
    marker_genes = ['KRT8','KRT18','KRT19','EPCAM','VIM','MKI67','CDH1','CDH2',
                    'COL1A1','ACTA2','PECAM1','CD3E','CD8A','CD4','CD68','CD163']
    marker_found = [g for g in marker_genes if g in brca_gene_set]
    focused_genes = sorted(set(tfs_brca + top_targets + marker_found))
    n_genes_focused = len(focused_genes)

    print(f"  CollecTRI edges: {len(collectri_brca)}, TFs: {len(tfs_brca)}")
    print(f"  Focused genes: {n_genes_focused}")

    # Build gene index maps
    brca_var_names = list(adata.var_names)
    gene_to_brca_idx = {g: brca_var_names.index(g) for g in focused_genes if g in brca_var_names}
    gene_to_idx = {g: i for i, g in enumerate(focused_genes)}

    # Extract focused expression
    X_focused = np.zeros((n_spots, n_genes_focused), dtype=np.float32)
    for g, brca_idx in gene_to_brca_idx.items():
        X_focused[:, gene_to_idx[g]] = X_full[:, brca_idx]
    del X_full

    # Z-score
    X_mean = np.mean(X_focused, axis=0)
    X_std = np.std(X_focused, axis=0) + 1e-8
    X_z = np.clip((X_focused - X_mean) / X_std, -3, 3)
    del X_focused

    # A matrix setup
    tf_list_a = [g for g in tfs_brca if g in gene_to_idx]
    tgt_list_a = [g for g in top_targets if g in gene_to_idx]
    n_tf_a = len(tf_list_a)
    n_tgt_a = len(tgt_list_a)
    tf_to_ai = {g: i for i, g in enumerate(tf_list_a)}
    tgt_to_ai = {g: i for i, g in enumerate(tgt_list_a)}

    # Build CollecTRI edge mask for focused genes
    collectri_focused = collectri_brca[
        collectri_brca['source'].isin(focused_genes) &
        collectri_brca['target'].isin(focused_genes)
    ]
    # Map edges to A matrix
    edge_pairs = []  # (tf_amat_idx, tgt_amat_idx)
    for _, row in collectri_focused.iterrows():
        s, t = row['source'], row['target']
        if s in tf_to_ai and t in tgt_to_ai:
            edge_pairs.append((tf_to_ai[s], tgt_to_ai[t]))

    # Also build gene-level edge index for fast correlation lookup
    edge_gene_pairs = []  # (tf_gene_idx_in_focused, tgt_gene_idx_in_focused)
    for _, row in collectri_focused.iterrows():
        s, t = row['source'], row['target']
        if s in gene_to_idx and t in gene_to_idx:
            edge_gene_pairs.append((gene_to_idx[s], gene_to_idx[t]))

    n_edges = len(edge_pairs)
    print(f"  A matrix: {n_tf_a} TFs × {n_tgt_a} targets, {n_edges} edges")

    if n_edges < 20:
        print(f"  ⚠ Insufficient edges ({n_edges}) — skipping NetITH computation")
        return None

    # KDTree
    tree = KDTree(coords)

    # Compute per-spot NetITH
    print(f"  Computing per-spot NetITH (k={K_NEIGHBORS})...")
    spot_netith = np.zeros(n_spots, dtype=np.float64)
    t_start = time.time()

    for spot_i in range(n_spots):
        dists, neighbor_idx = tree.query(coords[spot_i], k=K_NEIGHBORS+1)
        neighbors = neighbor_idx

        X_neigh = X_z[neighbors, :]
        R_corr = compute_spearman_corr(X_neigh)

        # Build A from CollecTRI edges
        A = np.zeros((n_tf_a, n_tgt_a), dtype=np.float64)
        for (tf_g, tgt_g), (tf_a, tgt_a) in zip(edge_gene_pairs, edge_pairs):
            rho_val = R_corr[tf_g, tgt_g]
            A[tf_a, tgt_a] = abs(rho_val)

        S = compute_vn_entropy(A)
        spot_netith[spot_i] = S

        if (spot_i + 1) % 500 == 0:
            elapsed = time.time() - t_start
            eta = elapsed / (spot_i + 1) * (n_spots - spot_i - 1)
            print(f"    Spot {spot_i+1}/{n_spots} | NetITH={S:.3f} | ETA={eta:.0f}s")

    elapsed = time.time() - t_start
    print(f"    Completed in {elapsed:.0f}s")

    # Distance metrics
    centroid = np.median(coords, axis=0)
    dist_from_centroid = np.sqrt((coords[:,0]-centroid[0])**2 + (coords[:,1]-centroid[1])**2)
    dist_norm = (dist_from_centroid - dist_from_centroid.min()) / \
                (dist_from_centroid.max() - dist_from_centroid.min() + 1e-8)

    # Spatial gradient
    r_dist, p_dist = sp_corr_func(dist_norm, spot_netith)

    # Immune score correlations
    immune_scores = [c for c in adata.obs.columns if
                     c.endswith('_score') or c.endswith('_proportion')]
    immune_corrs = []
    for score in immune_scores:
        vals = adata.obs[score].values.astype(float)
        valid = ~(np.isnan(vals) | np.isnan(spot_netith))
        if valid.sum() > 10:
            r, p = sp_corr_func(vals[valid], spot_netith[valid])
            immune_corrs.append({'score': score, 'rho': r, 'p': p})

    immune_corr_df = pd.DataFrame(immune_corrs) if immune_corrs else pd.DataFrame()

    # Compile results
    results = {
        'cancer': cancer_name,
        'n_spots': n_spots,
        'n_genes_focused': n_genes_focused,
        'n_edges': n_edges,
        'n_tf': n_tf_a,
        'n_tgt': n_tgt_a,
        'netith_mean': float(spot_netith.mean()),
        'netith_std': float(spot_netith.std()),
        'netith_min': float(spot_netith.min()),
        'netith_max': float(spot_netith.max()),
        'gradient_rho': r_dist,
        'gradient_p': p_dist,
        'gradient_significant': p_dist < 0.05,
    }

    # Per-spot DataFrame
    spot_df = pd.DataFrame({
        'spot_id': adata.obs.index,
        'x': coords[:, 0],
        'y': coords[:, 1],
        'dist_norm': dist_norm,
        'NetITH': spot_netith,
    })
    # Add cancer-specific annotations
    if 'leiden_clusters' in adata.obs.columns:
        spot_df['leiden_cluster'] = adata.obs['leiden_clusters'].values
    if 'predicted_immune_state' in adata.obs.columns:
        spot_df['immune_state'] = adata.obs['predicted_immune_state'].values

    # Add immune scores
    for score in immune_scores:
        spot_df[score] = adata.obs[score].values

    # Save
    spot_df.to_csv(OUTPUT_DIR / f"spatial_visium_{cancer_name}_netith.csv", index=False)
    if len(immune_corr_df) > 0:
        immune_corr_df.to_csv(OUTPUT_DIR / f"spatial_visium_{cancer_name}_immune_corrs.csv", index=False)

    return {
        'results': results,
        'spot_df': spot_df,
        'coords': coords,
        'immune_corr_df': immune_corr_df,
        'adata': adata,
    }

# ═══════════════════════════════════════════════════════════════
print("=" * 70)
print("MULTI-CANCER VISIUM SPATIAL NetITH")
print("=" * 70)

all_data = {}
summaries = []

for cancer in CANCERS:
    path = f"{DATA_DIR}/{cancer}_standardized.h5ad"
    if not os.path.exists(path):
        print(f"  ⚠ {cancer} not found at {path}")
        continue
    data = process_cancer(cancer, path)
    if data is not None:
        all_data[cancer] = data
        summaries.append(data['results'])

# ═══════════════════════════════════════════════════════════════
# MULTI-CANCER COMPARISON VISUALIZATION
# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("Creating multi-cancer comparison figure...")

summary_df = pd.DataFrame(summaries)
print(summary_df.to_string(index=False))

n_cancers = len(all_data)
fig, axes = plt.subplots(2, n_cancers + 1, figsize=(5*(n_cancers+1), 10))
if n_cancers == 1:
    axes = axes.reshape(2, 2)

fig.suptitle('Multi-Cancer Visium Spatial NetITH Validation',
             fontsize=14, fontweight='bold', y=0.99)

# Row 1: Per-cancer spatial NetITH heatmap
for idx, (cancer, data) in enumerate(all_data.items()):
    ax = axes[0, idx]
    spot_df = data['spot_df']
    coords = data['coords']
    sc_plot = ax.scatter(coords[:, 0], coords[:, 1],
                         c=spot_df['NetITH'], cmap='plasma', s=8, alpha=0.85,
                         edgecolors='none')
    ax.set_xlabel('X', fontsize=8)
    ax.set_ylabel('Y', fontsize=8)
    ax.set_title(f'{cancer}\nNetITH={spot_df["NetITH"].mean():.2f}±{spot_df["NetITH"].std():.2f}',
                 fontsize=9)
    ax.set_aspect('equal')
    plt.colorbar(sc_plot, ax=ax, shrink=0.8)

# Row 1 last panel: Gradient comparison barplot
ax = axes[0, -1]
cancer_names = list(all_data.keys())
gradient_rhos = [all_data[c]['results']['gradient_rho'] for c in cancer_names]
gradient_colors = ['#d62728' if r > 0 else '#1f77b4' for r in gradient_rhos]
bars = ax.bar(range(len(cancer_names)), gradient_rhos, color=gradient_colors, alpha=0.8)
ax.set_xticks(range(len(cancer_names)))
ax.set_xticklabels(cancer_names, fontsize=9)
ax.axhline(y=0, color='black', linewidth=0.8)
ax.set_ylabel('NetITH vs Distance (Spearman ρ)', fontsize=9)
ax.set_title('Spatial Gradient\n(ρ > 0 = margin ↑)', fontsize=9)
# Add BRCA reference
ax.axhline(y=0.1515, color='gray', linestyle='--', alpha=0.5, linewidth=1)
ax.annotate('BRCA ref', xy=(len(cancer_names)-0.5, 0.1515),
            fontsize=7, color='gray', va='bottom')
for i, (r, p) in enumerate(zip(gradient_rhos, [all_data[c]['results']['gradient_p'] for c in cancer_names])):
    sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
    ax.text(i, r + 0.01*np.sign(r) if abs(r) > 0.01 else 0.02, sig,
            ha='center', fontsize=10)

# Row 2: Immune correlations per cancer
for idx, (cancer, data) in enumerate(all_data.items()):
    ax = axes[1, idx]
    ic_df = data['immune_corr_df']
    if len(ic_df) > 0:
        ic_df['rho_abs'] = ic_df['rho'].abs()
        ic_df = ic_df.nlargest(8, 'rho_abs')
        colors_ic = ['#d62728' if r < 0 else '#2ca02c' for r in ic_df['rho']]
        ax.barh(range(len(ic_df)), ic_df['rho'], color=colors_ic, alpha=0.8)
        ax.set_yticks(range(len(ic_df)))
        ax.set_yticklabels([s.replace('_score','').replace('_proportion','')[:20]
                           for s in ic_df['score']], fontsize=7)
        ax.axvline(x=0, color='black', linewidth=0.8)
        ax.set_xlabel('ρ with NetITH', fontsize=8)
        ax.set_title(f'{cancer}: Immune associations', fontsize=9)

# Row 2 last panel: Summary table
ax = axes[1, -1]
ax.axis('off')

summary_text = "Multi-Cancer Visium NetITH\n" + "━"*35 + "\n\n"
for _, row in summary_df.iterrows():
    summary_text += f"{row['cancer']}:\n"
    summary_text += f"  Spots: {row['n_spots']}, Genes: {row['n_genes_focused']}\n"
    summary_text += f"  Edges: {row['n_edges']} ({row['n_tf']}TFs×{row['n_tgt']}tgts)\n"
    summary_text += f"  NetITH: {row['netith_mean']:.3f}±{row['netith_std']:.3f}\n"
    summary_text += f"  Gradient ρ: {row['gradient_rho']:.4f} "
    summary_text += f"(p={row['gradient_p']:.1e})\n"
    summary_text += f"  Significant: {row['gradient_significant']}\n\n"

# Add BRCA comparison
summary_text += "BRCA (reference):\n"
summary_text += "  Spots: 3377, Genes: 1030\n"
summary_text += "  Edges: 8942 (806TFs×300tgts)\n"
summary_text += "  NetITH: 9.473±0.060\n"
summary_text += "  Gradient ρ: +0.1515 (p=8.6e-19) ***\n"

ax.text(0.02, 0.98, summary_text, transform=ax.transAxes,
        fontsize=7.5, va='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.4))

plt.tight_layout(rect=[0, 0, 1, 0.96])
fig_path = FIG_DIR / "spatial_visium_multicancer.png"
fig.savefig(fig_path, dpi=150, bbox_inches='tight')
print(f"  Figure saved: {fig_path}")

# Save summary
summary_df.to_csv(OUTPUT_DIR / "spatial_visium_multicancer_summary.csv", index=False)

# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("MULTI-CANCER VISIUM — COMPLETE")
print("=" * 70)
for _, row in summary_df.iterrows():
    sig = '***' if row['gradient_p'] < 0.001 else '**' if row['gradient_p'] < 0.01 else '*' if row['gradient_p'] < 0.05 else 'ns'
    print(f"  {row['cancer']:6s}: NetITH={row['netith_mean']:.3f}±{row['netith_std']:.3f}, "
          f"gradient ρ={row['gradient_rho']:+.4f} ({sig}), "
          f"{row['n_spots']} spots, {row['n_edges']} edges")
