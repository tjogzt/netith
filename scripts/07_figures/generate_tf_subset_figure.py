import os
"""Supplementary Figure 3: random 50% TF-subset robustness (GDSC).
Panel A: per-subset median Spearman rho (box) vs full-set value (dashed line).
Panel B: per-subset count of drugs with rho>0 (median 283/286).
Panel C: per-subset correlation of subset NetITH with full-set NetITH.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd, numpy as np, json
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

OUT = Path(f'{ROOT}/results/figures/manuscript')
OUT.mkdir(parents=True, exist_ok=True)
df = pd.read_csv(f'{ROOT}/results/control/tf_subset_50pct_per_subset.csv')
summ = json.load(open(f'{ROOT}/results/control/tf_subset_50pct_summary.json'))

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.0))

# A: median rho
ax = axes[0]
ax.boxplot(df.median_rho, widths=0.5, showfliers=True, patch_artist=True,
           boxprops=dict(facecolor='#b3cde3'), medianprops=dict(color='k'))
ax.axhline(summ['full_median_rho'], color='#e41a1c', ls='--', lw=1)
ax.set_ylabel('median Spearman ρ (286 drugs)')
ax.set_xlabel('50 random 50% TF subsets')
ax.set_title('A: association strength', loc='left', fontsize=10)
ax.set_ylim(0, 0.35)

# B: n_pos
ax = axes[1]
ax.hist(df.n_pos, bins=12, color='#b3cde3', edgecolor='k', alpha=0.9)
ax.axvline(286, color='#e41a1c', ls='--', lw=1)
ax.set_xlabel('drugs with ρ>0 (of 286)')
ax.set_ylabel('subsets')
ax.set_title('B: directionality', loc='left', fontsize=10)

# C: rho with full
ax = axes[2]
ax.hist(df.rho_with_full, bins=12, color='#ccebc5', edgecolor='k', alpha=0.9)
ax.set_xlabel('Spearman ρ (subset vs full-set NetITH)')
ax.set_ylabel('subsets')
ax.set_title('C: construct consistency', loc='left', fontsize=10)

fig.tight_layout()
fig.savefig(OUT / 'FigS3_tf_subset_50pct.pdf')
fig.savefig(OUT / 'FigS3_tf_subset_50pct.png', dpi=300)
print("FigS3 saved:", OUT / 'FigS3_tf_subset_50pct.pdf')
