import numpy as np, pandas as pd, matplotlib.pyplot as plt
from _utils.plot_utils import setup_style, save_fig, PALETTE, COLORS, _lighten
setup_style()

surv = pd.read_csv('/Volumes/thinkplus/network/subject10/results/tcga/tcga_survival_results.csv')
surv = surv[surv.cox_hr.notna() & (surv.cox_hr > 0)].sort_values('cox_hr')
meta = pd.read_csv('/Volumes/thinkplus/network/subject10/results/tcga/multicancer_meta_analysis.csv').iloc[0]

labels  = surv.cancer_type.tolist()
coefs   = np.log2(surv.cox_hr.values)
se      = surv.cox_se.values
ci_lo   = coefs - 1.96 * se / np.log(2)
ci_hi   = coefs + 1.96 * se / np.log(2)
weights = surv.n.values
sig     = [(lo < 0 and hi < 0) or (lo > 0 and hi > 0) for lo, hi in zip(ci_lo, ci_hi)]

pooled_coef = np.log2(meta.re_hr)
pooled_lo   = np.log2(meta.re_ci_lower)
pooled_hi   = np.log2(meta.re_ci_upper)

# ------- layout: two column groups, print-size canvas 180 mm wide -------
FIG_W = 7.09
n = len(labels)
half = (n + 1) // 2
idxL = np.arange(half)            # rows in left group
idxR = np.arange(half, n)         # rows in right group
ROW_H = 0.26                      # inches per row at print size
FIG_H = max(half, n - half) * ROW_H + 1.60

fig = plt.figure(figsize=(FIG_W, FIG_H), facecolor='white')
gs  = fig.add_gridspec(1, 2, wspace=0.02, left=0.01, right=0.99,
                       top=1 - 1.05 / FIG_H, bottom=0.72 / FIG_H)
axL = fig.add_subplot(gs[0, 0])
axR = fig.add_subplot(gs[0, 1], sharey=axL)

X_TEXT_L = -3.20   # cancer names
X_HR     = 1.18    # HR [95% CI] column
X_N      = 3.40    # n column
X_L, X_R = -1.45, 1.05   # forest data window (CI clipped here)
XLIM = (-3.35, 3.40)

def draw_group(ax, idx):
    y = (max(half, n - half) - 1 - np.arange(len(idx))) * 1.0
    for k, i in enumerate(idx):
        c, lo, hi = coefs[i], ci_lo[i], ci_hi[i]
        clip_l, clip_r = lo < X_L, hi > X_R
        dl, dr = max(lo, X_L), min(hi, X_R)
        ax.plot([dl, dr], [y[k], y[k]], color=COLORS['text'], linewidth=1.2,
                zorder=2, solid_capstyle='round')
        if clip_l:
            ax.annotate('', xy=(X_L, y[k]), xytext=(X_L + 0.16, y[k]),
                        arrowprops=dict(arrowstyle='->', color=COLORS['text'], lw=1.0))
        else:
            ax.plot([lo, lo], [y[k]-0.07, y[k]+0.07], color=COLORS['text'], linewidth=0.8)
        if clip_r:
            ax.annotate('', xy=(X_R, y[k]), xytext=(X_R - 0.16, y[k]),
                        arrowprops=dict(arrowstyle='->', color=COLORS['text'], lw=1.0))
        else:
            ax.plot([hi, hi], [y[k]-0.07, y[k]+0.07], color=COLORS['text'], linewidth=0.8)
        ax.plot(c, y[k], 'o', color=PALETTE[0] if sig[i] else 'white',
                markersize=3.4, markeredgecolor=PALETTE[0], markeredgewidth=0.8, zorder=3)
        ax.text(X_TEXT_L, y[k], labels[i], ha='left', va='center', fontsize=9, color=COLORS['text'])
        ax.text(X_HR, y[k], f'{2**c:.2f} [{2**lo:.2f}\u2013{2**hi:.2f}]',
                ha='left', va='center', fontsize=8, fontfamily='monospace',
                color=PALETTE[0] if sig[i] else COLORS['ref_line'])

    ax.axvline(x=0, color=COLORS['ref_line'], linestyle='--', linewidth=0.9, zorder=1)
    ax.set_xlim(*XLIM)
    ax.set_ylim(-2.45, max(half, n - half) - 1 + 0.62)
    ax.set_yticks([])
    ax.tick_params(axis='x', labelsize=8.5, length=2.5)
    ax.set_xticks(np.log2(np.array([0.5, 1.0, 2.0])))
    ax.set_xticklabels(['0.5', '1', '2'])
    ax.spines['top'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_bounds(-1.45, 1.05)

draw_group(axL, idxL)
draw_group(axR, idxR)
axL.set_xlabel('Hazard ratio (log2 scale)', fontsize=9)
axR.set_xlabel('Hazard ratio (log2 scale)', fontsize=9)

# column headers above each group
for ax, idx in ((axL, idxL), (axR, idxR)):
    yh = max(half, n - half) - 1 + 0.50
    ax.text(X_TEXT_L, yh, 'Cancer', ha='left', va='bottom', fontsize=9.5,
            fontweight='bold', color=COLORS['text'])
    ax.text(X_HR, yh, 'HR [95% CI]', ha='left', va='bottom', fontsize=9.5,
            fontweight='bold', color=COLORS['text'])


# pooled RE diamond + label in left group
yd = -2.20
dh = 0.16
for ax in (axL, axR):
    ax.fill([pooled_lo, pooled_coef, pooled_hi, pooled_coef],
            [yd, yd + dh, yd, yd - dh], color=PALETTE[1], alpha=0.95, zorder=4)
    ax.plot([pooled_lo, pooled_coef, pooled_hi, pooled_coef, pooled_lo],
            [yd, yd + dh, yd, yd - dh, yd], color=COLORS['text'], linewidth=0.8, zorder=5)
    ax.text(X_TEXT_L, yd, 'Pooled (RE)', ha='left', va='center',
            fontsize=9.5, fontweight='bold', color=PALETTE[1])
    ax.text(X_HR, yd, f'{2**pooled_coef:.2f} [{2**pooled_lo:.2f}\u2013{2**pooled_hi:.2f}]',
            ha='left', va='center', fontsize=8, fontfamily='monospace',
            fontweight='bold', color=PALETTE[1])

# heterogeneity line under both groups
het = (f'I\u00b2 = {meta.I2:.1f}%   \u00b7   Q = {meta.Q:.1f} (df = {meta.df:.0f})   \u00b7   '
       f'p = {meta.p_heterogeneity:.2e}')
fig.text(0.5, 0.006, het, ha='center', va='bottom', fontsize=8.5, color=COLORS['text'])

# title / panel letter
fig.text(0.01, 0.985, 'A', ha='left', va='top', fontsize=12, fontweight='bold',
         color=COLORS['text'])
fig.text(0.05, 0.985, 'Pan-cancer survival meta-analysis (high vs low NetITH)',
         ha='left', va='top', fontsize=10.5, fontweight='bold', color=COLORS['text'])

save_fig(fig, 'figures/fig_forest.pdf')
