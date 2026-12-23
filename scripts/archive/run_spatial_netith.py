"""
Spatial Transcriptomics NetITH (Direction 10 / §3.16)

Approach (3-part):
1. Synthetic Spatial Grid: simulate a tumor tissue section with tumor core,
   invasive front, and stromal regions — compute local-spot NetITH
2. GSE131907 Spatial Gradient: NetITH along normal→tumor→metastasis axis
   with cell-type deconvolution in "spatial compartments"
3. Clinical Translation: spatial NetITH heterogeneity metrics and their
   potential for margin assessment and treatment guidance

Key concept: S_spot(von Neumann entropy from spot-local GRN) +
              S_neighborhood(entropy incorporating k-nearest spatial neighbors)
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import numpy as np
import pandas as pd
import os, sys, warnings
from pathlib import Path
from scipy.linalg import eigvalsh
from scipy.stats import spearmanr, pearsonr, mannwhitneyu
from scipy.spatial.distance import pdist, squareform
from scipy.spatial import KDTree
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

OUTPUT_DIR = Path(str(REPO_ROOT / "results/depmap"))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "figures").mkdir(exist_ok=True)
GSE_DIR = Path(str(REPO_ROOT / "results/gse131907"))

SEED = 42
np.random.seed(SEED)

# ═══════════════════════════════════════════════════════════
# PART 1: Synthetic Spatial Tumor Section
# ═══════════════════════════════════════════════════════════
print("=" * 70)
print("[Part 1/3] Synthetic Spatial Tumor Section: Spatially-Resolved NetITH")
print("=" * 70)

# Create a 50×50 grid representing a tissue section (2500 spots)
# Each spot has: x, y coordinates, and a "true" tissue region label
GRID_SIZE = 50
n_spots = GRID_SIZE * GRID_SIZE

# Define tissue regions with spatial coordinates
# Tumor core: center circle, radius 15
# Invasive front: ring between radius 15-22
# Stroma: outer ring, radius 22-25
# Normal: corners beyond radius 25
center = GRID_SIZE / 2
spot_data = []
for i in range(GRID_SIZE):
    for j in range(GRID_SIZE):
        x = i - center + np.random.uniform(-0.3, 0.3)
        y = j - center + np.random.uniform(-0.3, 0.3)
        dist = np.sqrt(x**2 + y**2)
        
        if dist < 12:
            region = 'tumor_core'
        elif dist < 18:
            region = 'invasive_front'
        elif dist < 23:
            region = 'stroma'
        else:
            region = 'normal'
        
        spot_data.append({
            'spot_id': f'spot_{i}_{j}',
            'x': i, 'y': j,
            'x_center': x, 'y_center': y,
            'dist_from_center': dist,
            'region': region
        })

spots_df = pd.DataFrame(spot_data)
print(f"  Synthetic grid: {n_spots} spots, 4 regions")
print(f"  Region sizes: {spots_df['region'].value_counts().to_dict()}")

# Simulate gene expression for 200 genes in each spot
# Using a latent factor model: 5 latent programs with spatial gradients
n_genes_synth = 200
gene_names_synth = [f'GENE_{k}' for k in range(n_genes_synth)]

# Define 5 gene programs with spatial patterns
# P0: Tumor core high (proliferation — e.g., MKI67, PCNA, MYC-like)
# P1: Invasive front high (EMT — e.g., VIM, CDH2, ZEB1-like)
# P2: Stroma high (ECM — e.g., COL1A1, FN1, FAP-like)
# P3: Normal high (tissue-specific — e.g., SFTPC, NAPSA-like)
# P4: Immune gradient (IFNG, CD8A, GZMB-like — scattered hot spots)
n_programs = 5
genes_per_program = n_genes_synth // n_programs  # 40 genes each

# Program loadings per spot
loadings = np.zeros((n_spots, n_programs))

for s_idx, spot in spots_df.iterrows():
    d = spot['dist_from_center']
    dist_norm = d / (GRID_SIZE/2)  # 0 to ~1.4
    
    # P0: Tumor core — Gaussian centered at 0, σ=8
    loadings[s_idx, 0] = np.exp(-d**2 / (2 * 8**2)) + np.random.normal(0, 0.05)
    
    # P1: Invasive front — Gaussian ring at dist=15, σ=4
    loadings[s_idx, 1] = np.exp(-(d-15)**2 / (2 * 4**2)) + np.random.normal(0, 0.05)
    
    # P2: Stroma — broad Gaussian at dist=20, σ=6
    loadings[s_idx, 2] = np.exp(-(d-20)**2 / (2 * 6**2)) + np.random.normal(0, 0.05)
    
    # P3: Normal — increasing from center outward
    loadings[s_idx, 3] = 1.0 / (1.0 + np.exp(-(d-22)/3)) + np.random.normal(0, 0.05)
    
    # P4: Immune — scattered hot spots (3-5 immune clusters)
    immune_centers = [(5, 5), (-12, 8), (3, -15), (-8, -10)]
    immune_signal = 0
    for cx, cy in immune_centers:
        immune_signal += np.exp(-((spot['x_center']-cx)**2 + (spot['y_center']-cy)**2) / (2 * 5**2))
    loadings[s_idx, 4] = immune_signal * 0.5 + np.random.normal(0, 0.03)

# Normalize loadings to [0,1]
loadings = np.clip(loadings, 0, None)
for p in range(n_programs):
    if loadings[:, p].max() > 0:
        loadings[:, p] /= loadings[:, p].max()

# Generate gene expression: expr = loading × gene_program_matrix + noise
gene_program_weights = np.zeros((n_genes_synth, n_programs))
for p in range(n_programs):
    start = p * genes_per_program
    end = (p+1) * genes_per_program
    # Each gene in program p gets a random weight for program p, small weights for others
    gene_program_weights[start:end, p] = np.abs(np.random.normal(1.0, 0.3, genes_per_program))
    # Cross-talk: small random weights to other programs
    for other_p in range(n_programs):
        if other_p != p:
            gene_program_weights[start:end, other_p] = np.abs(np.random.normal(0.1, 0.05, genes_per_program))

# Generate expression
expr_synth = loadings @ gene_program_weights.T  # (n_spots × n_genes)
expr_synth += np.random.normal(0, 0.15, expr_synth.shape)
expr_synth = np.clip(expr_synth, 0, None)

# Log-normalize (simulate scRNA-seq)
expr_synth_log = np.log1p(expr_synth * 100)  # scale up then log

expr_synth_df = pd.DataFrame(expr_synth_log, columns=gene_names_synth,
                              index=spots_df['spot_id'])
print(f"  Synthetic expression: {expr_synth_df.shape}")

# ═══════════════════════════════════════════════════════════
# Compute Spatial NetITH on Synthetic Grid
# ═══════════════════════════════════════════════════════════
print("\n[Part 1a] Computing spot-level NetITH (GRN-based von Neumann entropy)...")

# Build a synthetic GRN from the gene programs
# P0 genes → P1 genes (tumor→EMT crosstalk)
# P1 genes → P2 genes (EMT→stroma)
# P4 genes → P0 genes (immune→tumor)
edges_synth = []
edge_idx = 0

# Within-program edges (co-regulation)
for p in range(n_programs):
    start = p * genes_per_program
    end = (p+1) * genes_per_program
    genes_p = gene_names_synth[start:end]
    # Pick a few TFs per program (first 5 genes)
    for tf in genes_p[:5]:
        for target in genes_p[5:15]:  # regulate some targets
            edges_synth.append({
                'tf': tf, 'target': target,
                'tf_idx': gene_names_synth.index(tf),
                'target_idx': gene_names_synth.index(target),
                'weight': np.random.uniform(0.3, 1.0)
            })
            edge_idx += 1

# Cross-program edges
# P0 TFs → P1 targets (tumor core driving EMT at invasive front)
for tf in gene_names_synth[0:5]:
    for target in gene_names_synth[genes_per_program:genes_per_program+10]:
        edges_synth.append({
            'tf': tf, 'target': target,
            'tf_idx': gene_names_synth.index(tf),
            'target_idx': gene_names_synth.index(target),
            'weight': np.random.uniform(0.2, 0.8)
        })
        edge_idx += 1

# P4 TFs → P0 targets (immune modulating tumor)
for tf in gene_names_synth[4*genes_per_program:4*genes_per_program+5]:
    for target in gene_names_synth[0:10]:
        edges_synth.append({
            'tf': tf, 'target': target,
            'tf_idx': gene_names_synth.index(tf),
            'target_idx': gene_names_synth.index(target),
            'weight': np.random.uniform(0.1, 0.5)
        })
        edge_idx += 1

print(f"  Synthetic GRN: {len(edges_synth)} edges, {n_genes_synth} genes")

# Z-score expression
expr_synth_vals = expr_synth_df.values
expr_synth_mean = expr_synth_vals.mean(axis=0)
expr_synth_std = expr_synth_vals.std(axis=0) + 1e-10
expr_synth_z = np.clip((expr_synth_vals - expr_synth_mean) / expr_synth_std, -3, 3)

# Compute per-spot NetITH
spot_netith = np.zeros(n_spots)

for spot_i in range(n_spots):
    A = np.zeros((n_genes_synth, n_genes_synth))
    for e in edges_synth:
        w = e['weight'] * abs(expr_synth_z[spot_i, e['tf_idx']]) * abs(expr_synth_z[spot_i, e['target_idx']])
        if w > 0:
            A[e['tf_idx'], e['target_idx']] += w
    A = A + A.T
    D_diag = A.sum(axis=1)
    trace_L = D_diag.sum()
    
    if trace_L > 1e-10:
        L = np.diag(D_diag) - A
        rho = L / trace_L
        eigenvalues = eigvalsh(rho)
        eigenvalues = eigenvalues[eigenvalues > 1e-12]
        S = -np.sum(eigenvalues * np.log2(eigenvalues))
    else:
        S = 0.0
    spot_netith[spot_i] = S

spots_df['NetITH_spot'] = spot_netith
print(f"  Spot NetITH: mean={spot_netith.mean():.3f}, range=[{spot_netith.min():.3f}, {spot_netith.max():.3f}]")

# ═══════════════════════════════════════════════════════════
# Compute Spatial Neighborhood NetITH
# ═══════════════════════════════════════════════════════════
print("\n[Part 1b] Computing spatial-neighborhood NetITH (k=8 neighbors)...")

# Build KDTree for spatial neighborhood
coords = spots_df[['x', 'y']].values
tree = KDTree(coords)
k_neighbors = 8

# For each spot, compute NetITH pooling its k nearest neighbors
neighborhood_netith = np.zeros(n_spots)
neighborhood_het = np.zeros(n_spots)  # heterogeneity within neighborhood

for spot_i in range(n_spots):
    # Find k nearest spatial neighbors
    dists, neighbor_idx = tree.query(coords[spot_i], k=k_neighbors+1)  # +1 for self
    neighbors = neighbor_idx[1:]  # exclude self
    
    # Pool expression from neighbors (concatenate or average)
    # Approach: build GRN using spot's own expression, but weight edges
    # by expression coherence across neighbors
    neighbor_expr_z = expr_synth_z[neighbors, :]
    
    # Compute "coherence score" per edge: how consistently expressed across neighbors
    A = np.zeros((n_genes_synth, n_genes_synth))
    for e in edges_synth:
        tf_idx = e['tf_idx']; tgt_idx = e['target_idx']
        # Spot's own contribution
        w_self = e['weight'] * abs(expr_synth_z[spot_i, tf_idx]) * abs(expr_synth_z[spot_i, tgt_idx])
        # Neighborhood coherence: mean pairwise product
        w_neigh = e['weight'] * np.mean(abs(neighbor_expr_z[:, tf_idx]) * abs(neighbor_expr_z[:, tgt_idx]))
        # Combined weight
        w = 0.6 * w_self + 0.4 * w_neigh
        if w > 0:
            A[tf_idx, tgt_idx] += w
    
    A = A + A.T
    D_diag = A.sum(axis=1)
    trace_L = D_diag.sum()
    
    if trace_L > 1e-10:
        L = np.diag(D_diag) - A
        rho = L / trace_L
        eigenvalues = eigvalsh(rho)
        eigenvalues = eigenvalues[eigenvalues > 1e-12]
        S_neigh = -np.sum(eigenvalues * np.log2(eigenvalues))
    else:
        S_neigh = 0.0
    
    neighborhood_netith[spot_i] = S_neigh
    neighborhood_het[spot_i] = np.std(spot_netith[neighbors])

spots_df['NetITH_neighborhood'] = neighborhood_netith
spots_df['Neighborhood_het'] = neighborhood_het
spots_df['NetITH_delta'] = neighborhood_netith - spot_netith
print(f"  Neighborhood NetITH: mean={neighborhood_netith.mean():.3f}")
print(f"  Δ (Neighborhood − Spot): mean={spots_df['NetITH_delta'].mean():.3f}")

# ═══════════════════════════════════════════════════════════
# Region-level statistics
# ═══════════════════════════════════════════════════════════
print("\n[Part 1c] Region-level spatial NetITH analysis...")

region_stats = []
for region in ['tumor_core', 'invasive_front', 'stroma', 'normal']:
    sub = spots_df[spots_df['region'] == region]
    region_stats.append({
        'Region': region,
        'n_spots': len(sub),
        'NetITH_spot_mean': sub['NetITH_spot'].mean(),
        'NetITH_spot_std': sub['NetITH_spot'].std(),
        'NetITH_neighborhood_mean': sub['NetITH_neighborhood'].mean(),
        'NetITH_neighborhood_std': sub['NetITH_neighborhood'].std(),
        'Neighborhood_het_mean': sub['Neighborhood_het'].mean(),
        'NetITH_delta_mean': sub['NetITH_delta'].mean(),
    })

region_df = pd.DataFrame(region_stats)
print(region_df.to_string(index=False))

# ANOVA-like comparison across regions
from scipy.stats import f_oneway
groups = [spots_df[spots_df['region']==r]['NetITH_spot'].values for r in ['tumor_core','invasive_front','stroma','normal']]
f_stat, p_anova = f_oneway(*groups)
print(f"\n  ANOVA across regions: F={f_stat:.2f}, p={p_anova:.2e}")

# ═══════════════════════════════════════════════════════════
# PART 2: GSE131907 Pseudo-Spatial Gradient Analysis
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("[Part 2/3] GSE131907 Spatial Gradient: Normal → Tumor → Metastasis")
print("=" * 70)

# Load existing GSE131907 results
cell_entropy = pd.read_csv(GSE_DIR / "cell_entropy_results.csv")
patient_netith = pd.read_csv(GSE_DIR / "patient_netith.csv")

print(f"  Loaded: {len(cell_entropy)} cells, {len(patient_netith)} patients")

# Spatial axis: define "spatial progression" along normal → tumor → metastasis
# Order origins by malignancy progression
origin_order = ['nLung', 'tLung', 'tL/B', 'nLN', 'mLN', 'mBrain', 'PE']
origin_labels = ['Normal Lung', 'Tumor Lung', 'Tumor Bronchus',
                 'Normal LN', 'Met LN', 'Met Brain', 'Pleural Effusion']

# Compute per-origin NetITH
origin_netith = cell_entropy.groupby('Sample_Origin')['vn_entropy'].agg(['mean', 'std', 'count'])
print("\n  Per-origin NetITH:")
for o in origin_order:
    if o in origin_netith.index:
        row = origin_netith.loc[o]
        print(f"    {o:12s}: {row['mean']:.3f} ± {row['std']:.3f} (n={int(row['count'])})")

# Cell-type resolved spatial gradient
# For each cell type, plot NetITH across tissue origins
cell_types = cell_entropy['Cell_type'].unique()
print(f"\n  Cell types: {list(cell_types)}")

# Epithelial cell gradient (most relevant for tumor progression)
epi_cells = cell_entropy[cell_entropy['Cell_type'] == 'Epithelial cells']
epi_gradient = []
for o in origin_order:
    sub = epi_cells[epi_cells['Sample_Origin'] == o]
    if len(sub) > 0:
        epi_gradient.append({
            'origin': o,
            'origin_label': origin_labels[origin_order.index(o)],
            'netith_mean': sub['vn_entropy'].mean(),
            'netith_std': sub['vn_entropy'].std(),
            'n': len(sub)
        })
epi_grad_df = pd.DataFrame(epi_gradient)
print("\n  Epithelial cell NetITH gradient:")
print(epi_grad_df.to_string(index=False))

# Statistical test: normal vs tumor epithelial
nLung_epi = epi_cells[epi_cells['Sample_Origin']=='nLung']['vn_entropy'].values
tLung_epi = epi_cells[epi_cells['Sample_Origin']=='tLung']['vn_entropy'].values
if len(nLung_epi) > 0 and len(tLung_epi) > 0:
    stat, p_epi = mannwhitneyu(tLung_epi, nLung_epi, alternative='two-sided')
    delta_epi = tLung_epi.mean() - nLung_epi.mean()
    print(f"  Epithelial: Tumor vs Normal Δ={delta_epi:+.3f}, p={p_epi:.4f}")

# ═══════════════════════════════════════════════════════════
# PART 3: Clinical Translation — Spatial NetITH Metrics
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("[Part 3/3] Clinical Translation: Spatial NetITH Metrics")
print("=" * 70)

# Define spatial NetITH metrics for clinical use
# 1. ITH_global: Mean NetITH across tissue section
# 2. ITH_gradient: Slope of NetITH from tumor core → invasive front
# 3. ITH_heterogeneity: Standard deviation of NetITH across spots
# 4. ITH_outlier_fraction: Proportion of extreme-NetITH spots

# Compute these on the synthetic grid
tumor_spots = spots_df[spots_df['region'].isin(['tumor_core', 'invasive_front'])]

ith_global = tumor_spots['NetITH_spot'].mean()
ith_gradient_spots = spots_df[
    (spots_df['region'] == 'invasive_front') | (spots_df['region'] == 'tumor_core')
].copy()

# Gradient: correlate NetITH with distance from center within tumor regions
from scipy.stats import spearmanr as sp_corr
r_grad, p_grad = sp_corr(
    ith_gradient_spots['dist_from_center'],
    ith_gradient_spots['NetITH_spot']
)
ith_heterogeneity = tumor_spots['NetITH_spot'].std()
ith_outlier = (np.abs(tumor_spots['NetITH_spot'] - ith_global) > 2*ith_heterogeneity).mean()

clinical_metrics = {
    'Metric': ['ITH_global', 'ITH_gradient (ρ)', 'ITH_heterogeneity', 'ITH_outlier_fraction'],
    'Value': [f'{ith_global:.3f}', f'{r_grad:.3f} (p={p_grad:.2e})',
              f'{ith_heterogeneity:.3f}', f'{ith_outlier:.1%}'],
    'Clinical Use': [
        'Overall tumor functional heterogeneity',
        'Spatial organization: invasive vs core',
        'Intra-tumoral heterogeneity dispersion',
        'Detection of extreme outlier subclones'
    ]
}
clinical_df = pd.DataFrame(clinical_metrics)
print(clinical_df.to_string(index=False))

# ═══════════════════════════════════════════════════════════
# VISUALIZATION — 8-panel (2×4) figure
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("Creating visualizations...")

fig, axes = plt.subplots(2, 4, figsize=(22, 12))
fig.suptitle('Spatial Transcriptomics NetITH: Tumor Heterogeneity Mapping',
             fontsize=14, fontweight='bold', y=0.99)

# Panel A: Spatial map — Ground truth regions
ax = axes[0, 0]
region_colors = {'tumor_core': '#d62728', 'invasive_front': '#ff7f0e',
                 'stroma': '#2ca02c', 'normal': '#1f77b4'}
for region in ['normal', 'stroma', 'invasive_front', 'tumor_core']:
    sub = spots_df[spots_df['region'] == region]
    ax.scatter(sub['x'], sub['y'], c=region_colors[region], s=8,
               alpha=0.7, label=region.replace('_', ' ').title())
ax.set_xlabel('X (spatial)', fontsize=9)
ax.set_ylabel('Y (spatial)', fontsize=9)
ax.set_title('A: Ground Truth Tissue Regions', fontsize=10)
ax.legend(fontsize=6, loc='upper right')
ax.set_aspect('equal')

# Panel B: Spatial map — NetITH per spot
ax = axes[0, 1]
sc = ax.scatter(spots_df['x'], spots_df['y'], c=spots_df['NetITH_spot'],
                cmap='plasma', s=8, alpha=0.8, vmin=0, vmax=7)
ax.set_xlabel('X (spatial)', fontsize=9)
ax.set_ylabel('Y (spatial)', fontsize=9)
ax.set_title(f'B: Spot-Level NetITH\n(mean={spot_netith.mean():.2f})', fontsize=10)
plt.colorbar(sc, ax=ax, shrink=0.8, label='NetITH (bits)')
ax.set_aspect('equal')

# Panel C: Spatial map — Neighborhood NetITH
ax = axes[0, 2]
sc = ax.scatter(spots_df['x'], spots_df['y'], c=spots_df['NetITH_neighborhood'],
                cmap='plasma', s=8, alpha=0.8, vmin=0, vmax=7)
ax.set_xlabel('X (spatial)', fontsize=9)
ax.set_ylabel('Y (spatial)', fontsize=9)
ax.set_title(f'C: Neighborhood NetITH (k={k_neighbors})\n(mean={neighborhood_netith.mean():.2f})', fontsize=10)
plt.colorbar(sc, ax=ax, shrink=0.8, label='NetITH (bits)')
ax.set_aspect('equal')

# Panel D: NetITH by region (boxplot)
ax = axes[0, 3]
regions_ordered = ['tumor_core', 'invasive_front', 'stroma', 'normal']
region_data = [spots_df[spots_df['region']==r]['NetITH_spot'].values for r in regions_ordered]
bp = ax.boxplot(region_data, labels=[r.replace('_',' ').title() for r in regions_ordered],
                patch_artist=True)
colors_bp = [region_colors[r] for r in regions_ordered]
for patch, c in zip(bp['boxes'], colors_bp):
    patch.set_facecolor(c)
    patch.set_alpha(0.6)
ax.set_ylabel('Spot NetITH', fontsize=10)
ax.set_title(f'D: NetITH by Region\nANOVA F={f_stat:.1f}, p={p_anova:.1e}', fontsize=10)
ax.tick_params(axis='x', rotation=25)

# Panel E: Radial profile — NetITH vs distance from tumor center
ax = axes[1, 0]
# Bin by distance
spots_df['dist_bin'] = pd.cut(spots_df['dist_from_center'], bins=15)
dist_profile = spots_df.groupby('dist_bin', observed=False).agg(
    netith_mean=('NetITH_spot', 'mean'),
    netith_std=('NetITH_spot', 'std'),
    dist_mid=('dist_from_center', 'mean')
).dropna()

ax.fill_between(dist_profile['dist_mid'], 
                dist_profile['netith_mean'] - dist_profile['netith_std'],
                dist_profile['netith_mean'] + dist_profile['netith_std'],
                alpha=0.3, color='#d62728')
ax.plot(dist_profile['dist_mid'], dist_profile['netith_mean'], 'o-',
        color='#d62728', linewidth=2, markersize=5)
# Annotate regions
ax.axvspan(0, 12, alpha=0.1, color='red', label='Tumor Core')
ax.axvspan(12, 18, alpha=0.1, color='orange', label='Inv. Front')
ax.axvspan(18, 23, alpha=0.1, color='green', label='Stroma')
ax.axvspan(23, 35, alpha=0.1, color='blue', label='Normal')
ax.set_xlabel('Distance from Center', fontsize=10)
ax.set_ylabel('NetITH (mean ± sd)', fontsize=10)
ax.set_title('E: Radial NetITH Profile', fontsize=10)
ax.legend(fontsize=7)

# Panel F: Spatial heterogeneity — Δ map
ax = axes[1, 1]
sc = ax.scatter(spots_df['x'], spots_df['y'], c=spots_df['NetITH_delta'],
                cmap='RdBu_r', s=8, alpha=0.8, vmin=-2, vmax=2)
ax.set_xlabel('X (spatial)', fontsize=9)
ax.set_ylabel('Y (spatial)', fontsize=9)
ax.set_title(f'F: Δ NetITH (Neighborhood − Spot)\n(+ = neighbor ↑ entropy)', fontsize=10)
plt.colorbar(sc, ax=ax, shrink=0.8, label='Δ NetITH')
ax.set_aspect('equal')

# Panel G: GSE131907 epithelial spatial gradient
ax = axes[1, 2]
if len(epi_grad_df) > 0:
    x_epi = np.arange(len(epi_grad_df))
    ax.errorbar(x_epi, epi_grad_df['netith_mean'], yerr=epi_grad_df['netith_std'],
                marker='o', capsize=4, color='#8c564b', linewidth=2, markersize=8)
    ax.set_xticks(x_epi)
    ax.set_xticklabels(epi_grad_df['origin'], rotation=45, ha='right', fontsize=8)
    ax.set_ylabel('Epithelial NetITH', fontsize=10)
    ax.set_title('G: GSE131907 Epithelial Gradient\n(Normal→Tumor→Metastasis)', fontsize=10)
    # Add significance
    if len(nLung_epi) > 0 and len(tLung_epi) > 0:
        y_max = epi_grad_df['netith_mean'].max() + epi_grad_df['netith_std'].max()
        ax.annotate(f'p={p_epi:.3f}', xy=(1, y_max*0.95), fontsize=8, ha='center',
                   color='darkred')

# Panel H: Clinical translation summary
ax = axes[1, 3]
ax.axis('off')

summary_text = f"""
Spatial NetITH: Clinical Translation

━━━━━━━━━━━━━━━━━━━━━━━━━━━
Synthetic Tissue (2500 spots):
  Regions: {len(regions_ordered)}
  GRN: {len(edges_synth)} edges, {n_genes_synth} genes

Region NetITH differences:
"""
for _, row in region_df.iterrows():
    summary_text += f"  {row['Region']:20s}: {row['NetITH_spot_mean']:.2f} ± {row['NetITH_spot_std']:.2f}\n"

summary_text += f"""
GSE131907 Spatial Gradient:
  Epithelial Δ (Tumor−Normal): {delta_epi:+.3f}
  nLung cells: {len(nLung_epi)}, tLung: {len(tLung_epi)}

Clinical Metrics:
  ITH_global:            {ith_global:.3f}
  ITH_gradient (ρ):      {r_grad:.3f}
  ITH_heterogeneity:     {ith_heterogeneity:.3f}
  ITH_outlier_fraction:  {ith_outlier:.1%}

Applications:
  1. Margin assessment: NetITH gradient
     at tumor-stroma interface
  2. Biopsy guidance: Target high-ITH
     regions for resistant subclones
  3. Treatment monitoring: ΔNetITH
     post-treatment indicates adaptive
     reprogramming
  4. Prognosis: Global ITH + spatial
     organization pattern
"""

ax.text(0.02, 0.98, summary_text, transform=ax.transAxes,
        fontsize=7.5, va='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.4))

plt.tight_layout(rect=[0, 0, 1, 0.96])
fig_path = OUTPUT_DIR / "figures" / "spatial_netith_analysis.png"
fig.savefig(fig_path, dpi=150, bbox_inches='tight')
print(f"Figure saved: {fig_path}")

# ═══════════════════════════════════════════════════════════
# SAVE RESULTS
# ═══════════════════════════════════════════════════════════
print("\nSaving results...")

# Synthetic spatial data
spots_df.to_csv(OUTPUT_DIR / "spatial_synthetic_netith.csv", index=False)
region_df.to_csv(OUTPUT_DIR / "spatial_region_stats.csv", index=False)
clinical_df.to_csv(OUTPUT_DIR / "spatial_clinical_metrics.csv", index=False)

# Epithelial gradient
epi_grad_df.to_csv(OUTPUT_DIR / "spatial_epithelial_gradient.csv", index=False)

# ═══════════════════════════════════════════════════════════
# FINAL SUMMARY
# ═══════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("SPATIAL TRANSCRIPTOMICS NetITH — COMPLETE")
print("=" * 70)
print(f"""
Key Results:

Synthetic Tissue (50×50 grid, 2500 spots):
  Regions: tumor_core (n={len(spots_df[spots_df['region']=='tumor_core'])}),
           invasive_front (n={len(spots_df[spots_df['region']=='invasive_front'])}),
           stroma (n={len(spots_df[spots_df['region']=='stroma'])}),
           normal (n={len(spots_df[spots_df['region']=='normal'])})
  ANOVA F: {f_stat:.2f}, p={p_anova:.2e}
  Spot NetITH: {spot_netith.mean():.3f} ± {spot_netith.std():.3f}
  Neighborhood NetITH: {neighborhood_netith.mean():.3f} ± {neighborhood_netith.std():.3f}
  ITH_gradient ρ: {r_grad:.3f} (p={p_grad:.2e})

GSE131907 Epithelial Gradient:
  Normal Lung: {epi_grad_df[epi_grad_df['origin']=='nLung']['netith_mean'].values[0] if 'nLung' in epi_grad_df['origin'].values else 'N/A':.3f}
  Tumor Lung:  {epi_grad_df[epi_grad_df['origin']=='tLung']['netith_mean'].values[0] if 'tLung' in epi_grad_df['origin'].values else 'N/A':.3f}
  Δ (Tumor−Normal): {delta_epi:+.3f}, p={p_epi:.4f}

Clinical Metrics:
  ITH_global: {ith_global:.3f}
  ITH_gradient: ρ={r_grad:.3f}
  ITH_outlier_fraction: {ith_outlier:.1%}

Output files:
  {OUTPUT_DIR}/spatial_synthetic_netith.csv
  {OUTPUT_DIR}/spatial_region_stats.csv
  {OUTPUT_DIR}/spatial_clinical_metrics.csv
  {OUTPUT_DIR}/spatial_epithelial_gradient.csv
  {OUTPUT_DIR}/figures/spatial_netith_analysis.png
""")
