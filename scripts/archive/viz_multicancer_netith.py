import os
"""
Multi-Cancer Visium Spatial NetITH Visualization
=================================================
Generate multi-panel figure from pre-computed CSV results.

Input:
  - results/depmap/spatial_visium_OV_netith.csv
  - results/depmap/spatial_visium_multicancer_summary.csv
  
Output:
  - results/depmap/figures/spatial_visium_multicancer.png
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from scipy.stats import spearmanr
from pathlib import Path
import warnings
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

warnings.filterwarnings("ignore")

# ─── Paths ────────────────────────────────────────────────────
DATA_DIR = Path(f"{ROOT}/results/depmap")
FIG_DIR = DATA_DIR / "figures"
FIG_DIR.mkdir(exist_ok=True)

# ─── Load OV data ─────────────────────────────────────────────
print("Loading multi-cancer NetITH data...")
ov_df = pd.read_csv(DATA_DIR / "spatial_visium_OV_netith.csv")
summary_df = pd.read_csv(DATA_DIR / "spatial_visium_multicancer_summary.csv")

print(f"  OV: {len(ov_df):,} spots, NetITH={ov_df['NetITH'].mean():.3f}±{ov_df['NetITH'].std():.3f}")

# ═══════════════════════════════════════════════════════════════
# FIGURE: Multi-cancer Visium NetITH
# ═══════════════════════════════════════════════════════════════
print("Generating multi-cancer figure...")
fig = plt.figure(figsize=(20, 18))
gs = GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.35)

netith_cmap = LinearSegmentedColormap.from_list('netith',
    ['#313695', '#4575b4', '#abd9e9', '#fee090', '#fdae61', '#f46d43', '#a50026'])

# ─── Panel A: OV Spatial NetITH map ───────────────────────────
axA = fig.add_subplot(gs[0, 0])
ov_plot = ov_df.sample(min(3000, len(ov_df)), random_state=42)
scA = axA.scatter(ov_plot['x'], ov_plot['y'], c=ov_plot['NetITH'], 
                  cmap=netith_cmap, s=12, alpha=0.8, edgecolors='none',
                  vmin=4.0, vmax=7.7)
axA.set_xlabel('X', fontsize=10)
axA.set_ylabel('Y', fontsize=10)
axA.set_title('A. Ovarian Cancer (OV): Visium Spatial NetITH\n(4,205 spots)', 
              fontsize=12, fontweight='bold')
axA.set_aspect('equal')
cbarA = plt.colorbar(scA, ax=axA, shrink=0.7)
cbarA.set_label('NetITH', fontsize=9)

# ─── Panel B: OV Gradient ─────────────────────────────────────
axB = fig.add_subplot(gs[0, 1])
dist = ov_df['dist_norm'].values
netith = ov_df['NetITH'].values
r_ov, p_ov = spearmanr(dist, netith)

hb = axB.hexbin(dist, netith, gridsize=50, cmap='YlOrRd', mincnt=1, alpha=0.8)
axB.set_xlabel('Normalized Distance from Centroid', fontsize=10)
axB.set_ylabel('NetITH', fontsize=10)
sig_label = 'ns' if p_ov >= 0.05 else ('*' if p_ov >= 0.01 else ('**' if p_ov >= 0.001 else '***'))
axB.set_title(f'B. OV: Core→Margin Gradient\nρ={r_ov:.4f}, p={p_ov:.3f} ({sig_label})', 
              fontsize=11, fontweight='bold')
cbarB = plt.colorbar(hb, ax=axB, shrink=0.7)
cbarB.set_label('Spots', fontsize=9)

# Add trend
try:
    bins = np.linspace(0, 1, 25)
    bin_means = [netith[(dist >= bins[i]) & (dist < bins[i+1])].mean() 
                 for i in range(len(bins)-1)]
    bin_centers = (bins[:-1] + bins[1:]) / 2
    valid = ~np.isnan(bin_means)
    if sum(valid) > 3:
        from scipy.interpolate import make_interp_spline
        spl = make_interp_spline(bin_centers[valid], np.array(bin_means)[valid], 
                                 k=min(3, sum(valid)-1))
        xs_smooth = np.linspace(0.05, 0.95, 200)
        axB.plot(xs_smooth, spl(xs_smooth), 'b-', linewidth=2.5, alpha=0.8)
except:
    pass

# ─── Panel C: NetITH Distribution ─────────────────────────────
axC = fig.add_subplot(gs[0, 2])
axC.hist(ov_df['NetITH'], bins=60, color='#8E44AD', alpha=0.7, edgecolor='white',
         linewidth=0.3)
axC.axvline(ov_df['NetITH'].mean(), color='red', linestyle='--', linewidth=2,
            label=f'Mean={ov_df["NetITH"].mean():.3f}')
axC.axvline(ov_df['NetITH'].median(), color='blue', linestyle=':', linewidth=2,
            label=f'Median={ov_df["NetITH"].median():.3f}')
axC.set_xlabel('NetITH', fontsize=10)
axC.set_ylabel('Number of Spots', fontsize=10)
axC.set_title(f'C. OV: NetITH Distribution\n(μ={ov_df["NetITH"].mean():.3f}, σ={ov_df["NetITH"].std():.3f})',
              fontsize=11, fontweight='bold')
axC.legend(fontsize=9)

# ─── Panel D: Cancer comparison — mean NetITH ─────────────────
axD = fig.add_subplot(gs[1, 0])
cancers = summary_df['cancer'].tolist() + ['BRCA']
means = summary_df['netith_mean'].tolist() + [9.473]
stds = summary_df['netith_std'].tolist() + [0.060]
colors_bar = ['#8E44AD', '#E67E22', '#27AE60', '#3498DB']  # OV, plus BRCA

bars = axD.bar(range(len(cancers)), means, color=colors_bar[:len(cancers)], 
               alpha=0.8, edgecolor='black', linewidth=0.8)
axD.errorbar(range(len(cancers)), means, yerr=stds, fmt='none', 
             ecolor='black', capsize=6, linewidth=1.2, capthick=0.8)
axD.set_xticks(range(len(cancers)))
axD.set_xticklabels(cancers, fontsize=11)
axD.set_ylabel('Mean NetITH', fontsize=10)
axD.set_title('D. Cross-Cancer NetITH Comparison', fontsize=11, fontweight='bold')

for i, (m, s) in enumerate(zip(means, stds)):
    axD.text(i, m + s + 0.02, f'{m:.2f}', ha='center', fontsize=9, fontweight='bold')

# ─── Panel E: Gradient comparison ─────────────────────────────
axE = fig.add_subplot(gs[1, 1])
grad_rhos = summary_df['gradient_rho'].tolist() + [0.1515]
grad_ps = summary_df['gradient_p'].tolist() + [8.6e-19]

bar_colors = ['#2ecc71' if r > 0 else '#e74c3c' for r in grad_rhos]
barsE = axE.bar(range(len(cancers)), grad_rhos, color=bar_colors, alpha=0.8,
                edgecolor='black', linewidth=0.8)
axE.axhline(y=0, color='black', linewidth=1)
axE.set_xticks(range(len(cancers)))
axE.set_xticklabels(cancers, fontsize=11)
axE.set_ylabel('Spatial Gradient ρ', fontsize=10)
axE.set_title('E. Core→Margin Gradient\n(ρ > 0 = margin ↑, ρ < 0 = core ↑)', 
              fontsize=11, fontweight='bold')

for i, (r, p) in enumerate(zip(grad_rhos, grad_ps)):
    sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
    offset = 0.015 if r >= 0 else -0.015
    axE.text(i, r + offset, sig, ha='center', fontsize=10, fontweight='bold')

# ─── Panel F: Summary table ───────────────────────────────────
axF = fig.add_subplot(gs[1, 2])
axF.axis('off')

summary_text = "Multi-Cancer Visium NetITH Summary\n" + "━" * 42 + "\n\n"
for _, row in summary_df.iterrows():
    summary_text += f"{row['cancer']:6s}:\n"
    summary_text += f"  Spots: {int(row['n_spots']):,}  |  Genes: {int(row['n_genes_focused']):,}\n"
    summary_text += f"  Edges: {int(row['n_edges']):,} ({int(row['n_tf'])} TFs × {int(row['n_tgt'])} targets)\n"
    summary_text += f"  NetITH: {row['netith_mean']:.3f} ± {row['netith_std']:.3f}\n"
    summary_text += f"  Gradient ρ: {row['gradient_rho']:+0.4f} (p={row['gradient_p']:.1e})\n"
    summary_text += f"  Significant: {row['gradient_significant']}\n\n"

summary_text += "━" * 42 + "\n"
summary_text += "BRCA (reference):\n"
summary_text += "  Spots: 3,377  |  Genes: 1,030\n"
summary_text += "  Edges: 8,942 (806 TFs × 300 targets)\n"
summary_text += "  NetITH: 9.473 ± 0.060\n"
summary_text += "  Gradient ρ: +0.1515 (p=8.6e-19) ***\n\n"
summary_text += "━" * 42 + "\n"
summary_text += "CRC & LUAD: Insufficient CollecTRI overlap\n"
summary_text += "  → Excluded (CRC: 0 edges, LUAD: 3 edges)\n"

axF.text(0.02, 0.98, summary_text, transform=axF.transAxes,
         fontsize=8.5, va='top', fontfamily='monospace',
         bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.5, 
                   edgecolor='gray', linewidth=0.5))

# ─── Suptitle ─────────────────────────────────────────────────
fig.suptitle('Multi-Cancer Visium Spatial NetITH Validation\nBRCA → Ovarian Cancer Extension',
             fontsize=14, fontweight='bold', y=0.98)

fig_path = FIG_DIR / "spatial_visium_multicancer.png"
fig.savefig(fig_path, dpi=150, bbox_inches='tight', facecolor='white')
print(f"  Figure saved: {fig_path}")
plt.close()

# ═══════════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("MULTI-CANCER VISUALIZATION — COMPLETE")
print(f"  Figure: {fig_path.name}")
print("=" * 70)
