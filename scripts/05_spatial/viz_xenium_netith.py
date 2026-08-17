import os
"""
Xenium Spatial NetITH Visualization
====================================
Generate figures from pre-computed CSV results.

Input:
  - results/depmap/spatial_xenium_netith.csv (30K sampled cells)
  - results/depmap/spatial_xenium_grid_netith.csv (80x80 grid)
  
Output:
  - results/depmap/figures/spatial_xenium_netith_main.png
  - results/depmap/figures/spatial_xenium_tf_overlay.png
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.gridspec import GridSpec
from scipy.stats import gaussian_kde
from pathlib import Path
import warnings, json

warnings.filterwarnings("ignore")

# ─── Paths ────────────────────────────────────────────────────
DATA_DIR = Path(f"{ROOT}/results/depmap")
FIG_DIR = DATA_DIR / "figures"
FIG_DIR.mkdir(exist_ok=True)

# ─── Load data ────────────────────────────────────────────────
print("Loading Xenium NetITH data...")
spot_df = pd.read_csv(DATA_DIR / "spatial_xenium_netith.csv")
grid_df = pd.read_csv(DATA_DIR / "spatial_xenium_grid_netith.csv")

n_cells = len(spot_df)
print(f"  Loaded {n_cells:,} sampled cells from 30K sample")
print(f"  Cell types: {spot_df['cell_type'].value_counts().to_dict()}")

# ─── Core statistics (re-compute from CSV) ────────────────────
tumor_mask = spot_df['cell_type'] == 'tumor'
tumor_netith = spot_df.loc[tumor_mask, 'NetITH'].values
nontumor_netith = spot_df.loc[~tumor_mask, 'NetITH'].values
print(f"  Tumor: {len(tumor_netith):,} cells, NetITH={tumor_netith.mean():.3f}±{tumor_netith.std():.3f}")
print(f"  Non-tumor: {len(nontumor_netith):,} cells, NetITH={nontumor_netith.mean():.3f}±{nontumor_netith.std():.3f}")

# ═══════════════════════════════════════════════════════════════
# FIGURE 1: Main multi-panel figure
# ═══════════════════════════════════════════════════════════════
print("\nGenerating Figure 1: Main spatial analysis...")
fig = plt.figure(figsize=(20, 16))
gs = GridSpec(2, 3, figure=fig, hspace=0.35, wspace=0.35)

# Custom colormap
netith_cmap = LinearSegmentedColormap.from_list('netith', 
    ['#313695', '#4575b4', '#abd9e9', '#fee090', '#fdae61', '#f46d43', '#a50026'])

# ─── Panel A: Spatial point map (subsampled for rendering) ───
axA = fig.add_subplot(gs[0, 0])
plot_n = min(50000, n_cells)
plot_idx = np.random.default_rng(42).choice(n_cells, size=plot_n, replace=False)
plot_sub = spot_df.iloc[plot_idx]

sc = axA.scatter(plot_sub['x'], plot_sub['y'], 
                 c=plot_sub['NetITH'], cmap=netith_cmap, s=1.5, alpha=0.7,
                 edgecolors='none', rasterized=True, vmin=1.5, vmax=3.5)
axA.set_xlabel('X (µm)', fontsize=11)
axA.set_ylabel('Y (µm)', fontsize=11)
axA.set_title('A. Xenium Breast IDC: Single-Cell Spatial NetITH\n(574,852 cells, 30K sampled)', 
              fontsize=12, fontweight='bold')
axA.set_aspect('equal')
cbarA = plt.colorbar(sc, ax=axA, shrink=0.7)
cbarA.set_label('NetITH', fontsize=10)

# ─── Panel B: Tumor vs Non-tumor comparison ───
axB = fig.add_subplot(gs[0, 1])
from scipy.stats import mannwhitneyu as mw
p_tn = mw(tumor_netith, nontumor_netith, alternative='two-sided').pvalue

positions = [1, 2]
data_list = [tumor_netith, nontumor_netith]
labels = ['Tumor', 'Non-tumor']
colors_box = ['#c0392b', '#3498db']

bp = axB.boxplot(data_list, positions=positions, widths=0.5, patch_artist=True,
                 showfliers=False)
for patch, color in zip(bp['boxes'], colors_box):
    patch.set_facecolor(color)
    patch.set_alpha(0.6)

# Add violin-like scatter
for i, (d, pos) in enumerate(zip(data_list, positions)):
    # Downsample for scatter
    s_n = min(2000, len(d))
    s_idx = np.random.default_rng(i).choice(len(d), size=s_n, replace=False)
    jitter = np.random.default_rng(i+100).normal(0, 0.06, s_n)
    axB.scatter(np.full(s_n, pos) + jitter, d[s_idx], s=2, alpha=0.4, 
                color=colors_box[i], edgecolors='none', rasterized=True)

axB.set_xticks(positions)
axB.set_xticklabels(labels, fontsize=12)
axB.set_ylabel('NetITH', fontsize=11)
axB.set_title(f'B. Tumor vs Non-tumor\n(Tumor: {tumor_netith.mean():.3f} vs Non-tumor: {nontumor_netith.mean():.3f})\nMW p={p_tn:.2e}', 
              fontsize=11, fontweight='bold')

# ─── Panel C: Grid-based spatial heatmap ───
axC = fig.add_subplot(gs[0, 2])
grid_size = int(np.sqrt(len(grid_df)))
grid_vals = grid_df['NetITH'].values.reshape(grid_size, grid_size)
grid_x = grid_df['x_bin_center'].values.reshape(grid_size, grid_size)
grid_y = grid_df['y_bin_center'].values.reshape(grid_size, grid_size)

# Mask empty bins
masked_grid = np.ma.masked_invalid(grid_vals)
im = axC.pcolormesh(grid_x, grid_y, masked_grid, cmap=netith_cmap, 
                    shading='auto', vmin=1.5, vmax=3.5)
axC.set_xlabel('X (µm)', fontsize=11)
axC.set_ylabel('Y (µm)', fontsize=11)
axC.set_title(f'C. 80×80 Grid NetITH Heatmap', fontsize=12, fontweight='bold')
axC.set_aspect('equal')
cbarC = plt.colorbar(im, ax=axC, shrink=0.7)
cbarC.set_label('Mean Grid NetITH', fontsize=10)

# ─── Panel D: Tumor spatial gradient ───
axD = fig.add_subplot(gs[1, 0])
tumor_sub = spot_df[spot_df['cell_type'] == 'tumor']
if len(tumor_sub) > 5000:
    tumor_sub = tumor_sub.sample(5000, random_state=42)

from scipy.stats import spearmanr
dist_t = tumor_sub['dist_norm'].values
netith_t = tumor_sub['NetITH'].values
r_t, p_t = spearmanr(dist_t, netith_t)

# Hexbin
hb = axD.hexbin(dist_t, netith_t, gridsize=40, cmap='YlOrRd', 
                mincnt=1, alpha=0.8)
axD.set_xlabel('Normalized Distance from Centroid', fontsize=11)
axD.set_ylabel('NetITH', fontsize=11)
axD.set_title(f'D. Tumor Core→Margin Spatial Gradient\nρ={r_t:.3f}, p={p_t:.2e}'
              f'\n({"negative" if r_t < 0 else "positive"}: {"core>margin" if r_t < 0 else "margin>core"})', 
              fontsize=11, fontweight='bold')
cbarD = plt.colorbar(hb, ax=axD, shrink=0.7)
cbarD.set_label('Count', fontsize=9)

# Add LOESS-like trend line
from scipy.interpolate import make_interp_spline
try:
    bins = np.linspace(0, 1, 30)
    bin_means = [netith_t[(dist_t >= bins[i]) & (dist_t < bins[i+1])].mean() 
                 for i in range(len(bins)-1)]
    bin_centers = (bins[:-1] + bins[1:]) / 2
    valid = ~np.isnan(bin_means)
    if sum(valid) > 3:
        spl = make_interp_spline(bin_centers[valid], np.array(bin_means)[valid], k=min(3, sum(valid)-1))
        xs = np.linspace(0.05, 0.95, 200)
        axD.plot(xs, spl(xs), 'b-', linewidth=2.5, alpha=0.8, label='Trend')
        axD.legend(fontsize=9)
except Exception as e:
    print(f"  Trend line skipped: {e}")

# ─── Panel E: NetITH distribution by cell type ───
axE = fig.add_subplot(gs[1, 1])
cell_types = spot_df['cell_type'].value_counts()
top_types = cell_types.head(6).index.tolist()

type_data = []
type_labels = []
for ct in top_types:
    ct_vals = spot_df[spot_df['cell_type'] == ct]['NetITH'].values
    type_data.append(ct_vals)
    type_labels.append(f'{ct}\n(n={len(ct_vals):,})')

bpE = axE.boxplot(type_data, widths=0.5, patch_artist=True, showfliers=False)
for patch in bpE['boxes']:
    patch.set_facecolor('#5DADE2')
    patch.set_alpha(0.7)
axE.set_xticklabels(type_labels, fontsize=9)
axE.set_ylabel('NetITH', fontsize=11)
axE.set_title('E. NetITH Distribution by Cell Type', fontsize=11, fontweight='bold')

# ─── Panel F: Density comparison ───
axF = fig.add_subplot(gs[1, 2])
from scipy.stats import gaussian_kde
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

for label, data, color in [('Tumor', tumor_netith, '#c0392b'), 
                            ('Non-tumor', nontumor_netith, '#3498db')]:
    kde = gaussian_kde(data)
    xs = np.linspace(data.min(), data.max(), 300)
    density = kde(xs)
    axF.fill_between(xs, density, alpha=0.3, color=color)
    axF.plot(xs, density, color=color, linewidth=2, label=f'{label} (μ={data.mean():.3f})')

axF.set_xlabel('NetITH', fontsize=11)
axF.set_ylabel('Density', fontsize=11)
axF.set_title('F. NetITH Density: Tumor vs Non-tumor', fontsize=11, fontweight='bold')
axF.legend(fontsize=10)

# ─── Suptitle───────────────────────────────────────────────────
fig.suptitle('Xenium Single-Cell Spatial NetITH — Breast IDC (574,852 cells)',
             fontsize=14, fontweight='bold', y=0.98)

fig_path1 = FIG_DIR / "spatial_xenium_netith_main.png"
fig.savefig(fig_path1, dpi=150, bbox_inches='tight', facecolor='white')
print(f"  Main figure saved: {fig_path1}")
plt.close()

# ═══════════════════════════════════════════════════════════════
# FIGURE 2: NetITH extremes spatial overlay
# ═══════════════════════════════════════════════════════════════
print("\nGenerating Figure 2: NetITH extremes overlay...")
fig2, axes2 = plt.subplots(1, 3, figsize=(20, 6.5))
fig2.suptitle('Xenium Breast IDC: Spatial Distribution of NetITH Extremes', 
              fontsize=13, fontweight='bold')

# Subsample for background
bg_n = min(80000, n_cells)
bg_idx = np.random.default_rng(123).choice(n_cells, size=bg_n, replace=False)
bg_sub = spot_df.iloc[bg_idx]

# NetITH extremes
netith_thresh = np.percentile(spot_df['NetITH'].values, [10, 90])
high_mask = spot_df['NetITH'].values > netith_thresh[1]
low_mask = spot_df['NetITH'].values < netith_thresh[0]
print(f"  High NetITH (>{netith_thresh[1]:.3f}): {high_mask.sum():,} cells")
print(f"  Low NetITH (<{netith_thresh[0]:.3f}): {low_mask.sum():,} cells")

# Panel 1: Full tissue with high/low overlay
ax1 = axes2[0]
ax1.scatter(bg_sub['x'], bg_sub['y'], c='lightgray', s=0.5, alpha=0.5, 
            edgecolors='none', rasterized=True)
ax1.scatter(spot_df.loc[high_mask, 'x'], spot_df.loc[high_mask, 'y'],
            c='#e74c3c', s=2, alpha=0.6, marker='s', label=f'High NetITH (>{netith_thresh[1]:.2f})')
ax1.scatter(spot_df.loc[low_mask, 'x'], spot_df.loc[low_mask, 'y'],
            c='#2ecc71', s=2, alpha=0.6, marker='o', label=f'Low NetITH (<{netith_thresh[0]:.2f})')
ax1.set_xlabel('X (µm)', fontsize=10)
ax1.set_ylabel('Y (µm)', fontsize=10)
ax1.set_title('NetITH Extremes Overlay', fontsize=11, fontweight='bold')
ax1.legend(fontsize=8, markerscale=3, loc='upper right')
ax1.set_aspect('equal')

# Panel 2: High NetITH spatial density
ax2 = axes2[1]
high_x = spot_df.loc[high_mask, 'x'].values
high_y = spot_df.loc[high_mask, 'y'].values
if len(high_x) > 100:
    hb2 = ax2.hexbin(high_x, high_y, gridsize=60, cmap='Reds', mincnt=1, alpha=0.9)
    plt.colorbar(hb2, ax=ax2, shrink=0.7, label='Cells per bin')
ax2.set_xlabel('X (µm)', fontsize=10)
ax2.set_ylabel('Y (µm)', fontsize=10)
ax2.set_title(f'High NetITH Region Density', fontsize=11, fontweight='bold')
ax2.set_aspect('equal')

# Panel 3: Low NetITH spatial density
ax3 = axes2[2]
low_x = spot_df.loc[low_mask, 'x'].values
low_y = spot_df.loc[low_mask, 'y'].values
if len(low_x) > 100:
    hb3 = ax3.hexbin(low_x, low_y, gridsize=60, cmap='Greens', mincnt=1, alpha=0.9)
    plt.colorbar(hb3, ax=ax3, shrink=0.7, label='Cells per bin')
ax3.set_xlabel('X (µm)', fontsize=10)
ax3.set_ylabel('Y (µm)', fontsize=10)
ax3.set_title(f'Low NetITH Region Density', fontsize=11, fontweight='bold')
ax3.set_aspect('equal')

plt.tight_layout(rect=[0, 0, 1, 0.94])
fig_path2 = FIG_DIR / "spatial_xenium_tf_overlay.png"
fig2.savefig(fig_path2, dpi=150, bbox_inches='tight', facecolor='white')
print(f"  Extremes overlay saved: {fig_path2}")
plt.close()

# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("XENIUM VISUALIZATION — COMPLETE")
print(f"  Figures: {fig_path1.name}, {fig_path2.name}")
print("=" * 70)
