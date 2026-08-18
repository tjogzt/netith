#!/usr/bin/env python3
"""
Fig S11: Within-system neoadjuvant chemotherapy validation (GSE25066)
=====================================================================
(A) Forest plot: NetITH per SD -> pCR OR (Pooled / MD Anderson / I-SPY)
(B) pCR rate by NetITH tertile (12.7 / 18.6 / 24.5 %)
(C) NetITH distribution by pCR status (pCR vs RD; Mann-Whitney p)
Data: results/neoadjuvant/gse25066_netith_pcr.csv (2026-08-15, real data)

Inputs (paths relative to repository root; DATA_ROOT = $NETITH_DATA_ROOT or <repo>/data):
    - results/neoadjuvant/gse25066_netith_pcr.csv
Outputs:
    - FigS11_neoadjuvant_pcr.pdf
    - FigS11_neoadjuvant_pcr.png
Usage:
    NETITH_DATA_ROOT=/path/to/data python3 scripts/07_figures/generate_figS11_neoadjuvant.py
"""
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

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
OUT = ROOT / "results/figures/manuscript"
OUT.mkdir(parents=True, exist_ok=True)

C = {"netith": "#4DBBD5", "gdsc": "#E64B35", "tcga": "#3C5488", "sig": "#DC0000",
     "ns": "#AAAAAA", "ap1": "#00A087", "kirc": "#4DAF4A"}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "pdf.fonttype": 42, "ps.fonttype": 42,
})

df = pd.read_csv(ROOT / "results/neoadjuvant/gse25066_netith_pcr.csv")

# -- statistics (consistent with run_neoadjuvant_validation.py) ----------------
import statsmodels.api as sm
c = df.dropna(subset=['pcr_bin']).copy()
c['netith_z'] = (c['NetITH'] - c['NetITH'].mean()) / c['NetITH'].std()

def or_per_sd(sub):
    if len(sub) < 20:
        return np.nan, np.nan, np.nan, np.nan
    m = sm.Logit(sub['pcr_bin'], sm.add_constant(sub['netith_z'])).fit(disp=0)
    return (np.exp(m.params['netith_z']), *np.exp(m.conf_int().loc['netith_z']),
            m.pvalues['netith_z'])

rows = []
for label, sub in [("Pooled (n=306)", c), ("MD Anderson (n=227)", c[c['source'] == 'MDACC']),
                   ("I-SPY (n=79)", c[c['source'] == 'ISPY'])]:
    if len(sub) == 0:
        continue
    orv, lo, hi, p = or_per_sd(sub)
    rows.append({'label': label, 'or': orv, 'lo': lo, 'hi': hi, 'p': p, 'n': len(sub)})
forest = pd.DataFrame(rows)

tert = pd.qcut(c['NetITH'], 3, labels=['Low', 'Mid', 'High'])
tr = c.groupby(tert, observed=True)['pcr_bin'].agg(['mean', 'count'])
u, mw_p = mannwhitneyu(c.loc[c['pcr_bin'] == 1, 'NetITH'], c.loc[c['pcr_bin'] == 0, 'NetITH'])

# -- plotting ---------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(7.0866, 2.8906), constrained_layout=True)

# (A) forest plot
ax = axes[0]
ax.axvline(1.0, color="grey", lw=0.8, ls="--")
for i, r in forest.iterrows():
    y = len(forest) - i - 1
    ax.errorbar(r['or'], y, xerr=[[r['or'] - r['lo']], [r['hi'] - r['or']]],
                fmt='o', color=C['netith'] if r['p'] < 0.05 else C['ns'],
                markersize=5.5, capsize=3, elinewidth=1.2, zorder=3)
    sig = '***' if r['p'] < 0.001 else '**' if r['p'] < 0.01 else '*' if r['p'] < 0.05 else 'ns'
    ax.text(r['hi'] + 0.03, y, f"{r['or']:.2f} [{r['lo']:.2f}-{r['hi']:.2f}] {sig}",
            va='center', fontsize=7)
ax.set_yticks(range(len(forest)))
ax.set_yticklabels(forest['label'][::-1], fontsize=7)
ax.set_xscale('log')
ax.set_xlim(0.5, 3.2)
ax.set_xticks([0.5, 1, 2])
ax.set_xticklabels(['0.5', '1', '2'])
ax.set_xlabel("OR per SD (pCR, 95% CI)")
ax.set_title("(A)  NetITH → pCR", loc="left", fontweight="bold", fontsize=9)

# (B) tertile pCR rates
ax = axes[1]
bars = ax.bar(range(3), tr['mean'] * 100, width=0.55, color=[C['tcga'], C['ns'], C['sig']],
              edgecolor='black', lw=0.5)
for i, (rate, n) in enumerate(zip(tr['mean'] * 100, tr['count'])):
    ax.text(i, rate + 0.8, f"{rate:.1f}%", ha='center', fontsize=7.5, fontweight='bold')
    ax.text(i, -3.2, f"n={int(n)}", ha='center', fontsize=7, color='dimgray')
ax.set_xticks(range(3))
ax.set_xticklabels(['Low', 'Mid', 'High'], fontsize=8)
ax.set_ylim(0, 32)
ax.set_ylabel("pCR rate (%)")
ax.set_title("(B)  pCR by NetITH tertile", loc="left", fontweight="bold", fontsize=9)

# (C) distribution
ax = axes[2]
data = [c.loc[c['pcr_bin'] == 1, 'NetITH'], c.loc[c['pcr_bin'] == 0, 'NetITH']]
bp = ax.boxplot(data, positions=[0, 1], widths=0.45, patch_artist=True, showfliers=False,
                medianprops=dict(color='black', lw=1.0))
for patch, col in zip(bp['boxes'], [C['sig'], C['tcga']]):
    patch.set_facecolor(col); patch.set_alpha(0.75); patch.set_edgecolor('black'); patch.set_linewidth(0.6)
rng = np.random.RandomState(42)
for j, d in enumerate(data):
    xj = rng.normal(j, 0.05, size=len(d))
    ax.scatter(xj, d, s=3, alpha=0.35, color='black', rasterized=True)
ax.set_xticks([0, 1])
ax.set_xticklabels(['pCR\n(n=57)', 'RD\n(n=249)'], fontsize=7.5)
ax.set_ylabel("NetITH")
sig_txt = '*' if mw_p < 0.05 else 'ns'
ax.text(0.5, max(c['NetITH']) + 0.12, f"Mann-Whitney {sig_txt} (p={mw_p:.3f})",
        ha='center', fontsize=7)
ax.set_title("(C)  NetITH by response", loc="left", fontweight="bold", fontsize=9)

for _a in axes:
    _a.xaxis.set_minor_formatter(plt.NullFormatter())
    _a.yaxis.set_minor_formatter(plt.NullFormatter())

fig.savefig(OUT / "FigS11_neoadjuvant_pcr.pdf", facecolor='white')
export_panels(fig, "EDFig9_neoadjuvant_pcr")

fig.savefig(OUT / "FigS11_neoadjuvant_pcr.png", dpi=300, facecolor='white')
print("Fig S11 saved:", OUT / "FigS11_neoadjuvant_pcr.pdf")
for _, r in forest.iterrows():
    print(f"  {r['label']}: OR={r['or']:.3f} [{r['lo']:.3f}-{r['hi']:.3f}] p={r['p']:.4f}")
print("  tertile rates:", (tr['mean']*100).round(1).tolist(), "| MW p:", round(mw_p, 4))


