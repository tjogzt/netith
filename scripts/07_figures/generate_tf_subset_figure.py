"""Supplementary Figure 3 — random 50% TF-subset robustness of NetITH (GDSC)

Pipeline: scripts/07_figures/ (see repository README for pipeline order)

Summary:
    Reads the per-subset robustness statistics produced by
    scripts/02_controls/run_tf_subset_50pct.py (50 random 50% TF subsets, 286 GDSC
    drugs) together with the full-set summary JSON, then renders the 3-panel
    Supplementary Figure 3: (A) boxplot of per-subset median Spearman rho vs the
    full-set value (dashed line), (B) histogram of the per-subset count of drugs
    with rho > 0, (C) histogram of the Spearman correlation between subset and
    full-set NetITH. Writes vector PDF and 300-dpi PNG to the manuscript figure
    directory.

Inputs (paths relative to repository root; DATA_ROOT = $NETITH_DATA_ROOT or <repo>/data):
    - results/control/tf_subset_50pct_per_subset.csv: per-subset median_rho, n_pos, rho_with_full
    - results/control/tf_subset_50pct_summary.json: full-set reference values (full_median_rho, full_n_pos, n_drugs)

Outputs:
    - results/figures/manuscript/FigS3_tf_subset_50pct.pdf / .png: Supplementary Figure 3 (50% TF-subset robustness)

Usage:
    python3 scripts/07_figures/generate_tf_subset_figure.py
"""

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd, numpy as np, json
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
# --- panel export (per-panel PDF + 300dpi PNG for review/patchwork assembly) ---
PANEL_DIR = ROOT / "results/figures/panels"
def export_panels(fig, base_name):
    PANEL_DIR.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for i, ax in enumerate(fig.axes):
        if not ax.get_visible():
            continue
        letter = chr(65 + i)
        extent = ax.get_tightbbox(renderer).transformed(fig.dpi_scale_trans.inverted())
        for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
            fig.savefig(PANEL_DIR / f"{base_name}_panel{letter}.{ext}",
                        bbox_inches=extent, facecolor="white", **kw)
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

OUT = Path(f'{ROOT}/results/figures/manuscript')
OUT.mkdir(parents=True, exist_ok=True)
# Robustness stats for 50 random 50% TF subsets: median_rho (286 GDSC drugs), n_pos (drugs with rho>0), rho_with_full.
df = pd.read_csv(f'{ROOT}/results/control/tf_subset_50pct_per_subset.csv')
# Full-set reference values (e.g. full_median_rho, n_drugs = 286) used for the dashed benchmark lines.
summ = json.load(open(f'{ROOT}/results/control/tf_subset_50pct_summary.json'))

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(1, 3, figsize=(7.0866, 2.0247))

# A: median rho
ax = axes[0]
# Per-subset median Spearman rho across drugs; dashed red line = full-set median rho (association strength).
ax.boxplot(df.median_rho, widths=0.5, showfliers=True, patch_artist=True,
           boxprops=dict(facecolor='#b3cde3'), medianprops=dict(color='k'))
ax.axhline(summ['full_median_rho'], color='#e41a1c', ls='--', lw=1)
ax.set_ylabel('median Spearman ρ (286 drugs)')
ax.set_xlabel('50 random 50% TF subsets')
ax.set_title('A: association strength', loc='left', fontsize=10)
ax.set_ylim(0, 0.35)

# B: n_pos
ax = axes[1]
# Count of drugs with rho > 0 per subset; dashed line at 286 = full-set count (directionality preserved).
ax.hist(df.n_pos, bins=12, color='#b3cde3', edgecolor='k', alpha=0.9)
ax.axvline(286, color='#e41a1c', ls='--', lw=1)
ax.set_xlabel('drugs with ρ>0 (of 286)')
ax.set_ylabel('subsets')
ax.set_title('B: directionality', loc='left', fontsize=10)

# C: rho with full
ax = axes[2]
# Spearman correlation of each subset's NetITH with the full-set NetITH (construct consistency).
ax.hist(df.rho_with_full, bins=12, color='#ccebc5', edgecolor='k', alpha=0.9)
ax.set_xlabel('Spearman ρ (subset vs full-set NetITH)')
ax.set_ylabel('subsets')
ax.set_title('C: construct consistency', loc='left', fontsize=10)

fig.tight_layout()
# Export vector PDF and 300-dpi PNG for Supplementary Figure 3.

fig.savefig(OUT / 'FigS3_tf_subset_50pct.pdf')
export_panels(fig, "FigS3_tf_subset_50pct")

fig.savefig(OUT / 'FigS3_tf_subset_50pct.png', dpi=300)
print("FigS3 saved:", OUT / 'FigS3_tf_subset_50pct.pdf')


