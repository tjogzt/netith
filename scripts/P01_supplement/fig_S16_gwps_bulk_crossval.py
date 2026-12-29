#!/usr/bin/env python3
"""Supplementary Figure 16: guide-pseudobulk cross-validation of AP-1 CRISPRi
(official figshare K562_gwps bulk file; SI-N24C addendum).
Panels: (A) forest plot of NetITH effect (d vs non-targeting controls),
(B) knockdown efficacy of individual AP-1 guides, (C) genome-wide calibration
of bulk NetITH versus knockdown efficiency.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : results/P01_supplement/k562_gwps_normalized_bulk_01.h5ad; results/focused_genes_collectri.txt; data/collectri_network.csv
Outputs : results/submission/figures/FigS16_gwps_bulk_crossval.{png,pdf}
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import json
import numpy as np
import pandas as pd
import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(str(REPO_ROOT))
RES = ROOT / 'results' / 'P01_supplement'
OUT = ROOT / 'results' / 'submission' / 'figures'

rng = np.random.default_rng(42)

# ---------- reload inputs and recompute per-row NetITH ----------
a = ad.read_h5ad(RES / 'k562_gwps_normalized_bulk_01.h5ad')
rownames = np.array(a.obs.index.astype(str))
gene_of = np.array([r.split('_')[1] for r in rownames])
fe = a.obs.fold_expr.values.astype(float)

foc = [g.strip() for g in (ROOT / 'results/focused_genes_collectri.txt')
       .read_text().splitlines() if g.strip()]
var_genes = np.array(a.var.gene_name.astype(str))
genes = [g for g in foc if g in set(var_genes)]
net = pd.read_csv(ROOT / 'data/collectri_network.csv')
gs = set(genes)
nf = net[net.source.isin(gs) & net.target.isin(gs)]
gi = {g: i for i, g in enumerate(genes)}
edges = [(gi[r.source], gi[r.target], abs(float(r.weight))) for _, r in nf.iterrows()]
gcol = {g: int(np.where(var_genes == g)[0][0]) for g in genes}
X = a.X
if hasattr(X, 'toarray'):
    X = X.toarray()
X = X.astype(np.float64)
mu = X.mean(0)
sd = X.std(0, ddof=0)
sd[sd == 0] = np.nan

def netith_of(z):
    ng = len(genes)
    A = np.zeros((ng, ng))
    for (i, j, w) in edges:
        v = w * abs(z[i]) * abs(z[j])
        A[i, j] = v
        A[j, i] = v
    deg = A.sum(1)
    L = np.diag(deg) - A
    ev = np.linalg.eigvalsh(L)
    ev = ev[ev > 1e-12]
    tot = ev.sum()
    if tot <= 0:
        return 0.0
    rho = ev / tot
    return -float(np.sum(rho * np.log2(rho)))

neth = np.empty(X.shape[0])
for k in range(X.shape[0]):
    z = np.zeros(len(genes))
    for i, g in enumerate(genes):
        s = sd[gcol[g]]
        z[i] = np.clip((X[k, gcol[g]] - mu[gcol[g]]) / s, -3, 3) if s and not np.isnan(s) else 0.0
    neth[k] = netith_of(z)

AP1 = ['JUN', 'FOS', 'FOSL1', 'ATF3', 'STAT3', 'JUNB', 'JUND', 'FOSB']
ctrl_m = gene_of == 'non-targeting'
ctrl = neth[ctrl_m]

def pooled_sd(x, y):
    n1, n2 = len(x), len(y)
    v = ((n1 - 1) * np.var(x, ddof=1) + (n2 - 1) * np.var(y, ddof=1)) / (n1 + n2 - 2)
    return np.sqrt(v)

def d_of(x, y):
    x = np.asarray(x)
    if len(x) == 1:
        return (x[0] - np.mean(y)) / np.std(y, ddof=1)
    s = pooled_sd(x, y)
    return (np.mean(x) - np.mean(y)) / s

def ctrl_only_ci(x, y, n=2000):
    """CI in bits reflecting control sampling only (per-target n=1-2 guides)."""
    y = np.asarray(y)
    ds = np.empty(n)
    for b in range(n):
        yb = rng.choice(y, len(y), replace=True)
        ds[b] = np.mean(x) - np.mean(yb)
    return float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))

def full_ci(x, y, n=2000):
    xa, ya = np.asarray(x), np.asarray(y)
    ds = np.empty(n)
    for b in range(n):
        ds[b] = np.mean(rng.choice(xa, len(xa), replace=True)) - \
                np.mean(rng.choice(ya, len(ya), replace=True))
    return float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))

rows = []
for g in AP1:
    m = gene_of == g
    if not m.any():
        continue
    x = neth[m]
    d = np.mean(x) - np.mean(ctrl)
    lo, hi = ctrl_only_ci(x, ctrl)
    mw = mannwhitneyu(x, ctrl, alternative='two-sided').pvalue
    kd = np.nanmedian(fe[m])
    rows.append(dict(target=g, n=int(m.sum()), d=d, lo=lo, hi=hi, p=mw, kd=kd))

ap1_x = neth[np.isin(gene_of, AP1)]
d_pool = np.mean(ap1_x) - np.mean(ctrl)
lo_p, hi_p = full_ci(ap1_x, ctrl)
mw_p = mannwhitneyu(ap1_x, ctrl, alternative='two-sided').pvalue
rows.append(dict(target='AP-1 pooled', n=int(len(ap1_x)), d=d_pool, lo=lo_p, hi=hi_p,
                 p=mw_p, kd=np.nan))
forest = pd.DataFrame(rows)
print(forest.to_string(index=False))
forest.to_csv(RES / 'k562_gwps_bulk_netith_rawbits.csv', index=False)

# ---------- figure ----------
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42,
                     'font.family': 'Arial', 'font.size': 8.5, 'axes.linewidth': 0.5,
                     'mathtext.fontset': 'custom', 'mathtext.default': 'regular',
                     'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic',
                     'mathtext.bf': 'Arial:bold',
                     'xtick.direction': 'out', 'ytick.direction': 'out',
                     'axes.spines.top': False, 'axes.spines.right': False})


def fmt_num(v, d):
    """Fixed-decimal string with a Unicode minus sign."""
    return f'{v:.{d}f}'.replace('-', '\u2212')
# Palette constants mirroring code/R/00_global_config.R COL_* where available
C_AP1 = '#A9832F'      # COL_NER
C_CTRL = '#89918A'     # COL_NS
C_GREY = '#EFE1A2'     # COL_GREY
C_NETITH = '#244E45'   # COL_NETITH
C_REF = '#6F7A73'      # COL_REF
C_TCGA = '#7B9D83'     # COL_TCGA
C_BAND = '#B6C8B4'     # one-off band colour (not in COL_*)
C_PAPER = '#F6F2E4'    # one-off map floor (not in COL_*)

fig = plt.figure(figsize=(6.85, 5.20), facecolor='white')
gs = fig.add_gridspec(2, 4, height_ratios=[1.15, 1.0],
                      wspace=0.50, hspace=0.55, left=0.19, right=0.985, top=0.94, bottom=0.11)

# (A) forest
axA = fig.add_subplot(gs[0, 0:2])
f = forest.iloc[::-1].reset_index(drop=True)
y = np.arange(len(f))
for i, r in f.iterrows():
    is_pool = r.target == 'AP-1 pooled'
    col = C_NETITH if is_pool else C_AP1
    axA.errorbar(r.d, y[i], xerr=[[r.d - r.lo], [r.hi - r.d]],
                 fmt='o', ms=5.2 if is_pool else 4.2, color=col,
                 elinewidth=1.6 if is_pool else 1.1, capsize=2.5,
                 zorder=3, markeredgecolor='white', markeredgewidth=0.4)
rest_guides = neth[(gene_of != 'non-targeting') & ~np.isin(gene_of, AP1)]
rest_sd = np.std(rest_guides, ddof=1)
axA.axvline(0, color=C_REF, lw=0.9)
axA.axvspan(-rest_sd, rest_sd, color=C_BAND, alpha=0.35, zorder=0)
axA.set_yticks(y)
axA.set_yticklabels([f'{r.target}  (n={r.n})' for _, r in f.iterrows()], fontsize=8.5)
axA.tick_params(axis='x', labelsize=8.5)
axA.set_xlabel("ΔNetITH vs non-targeting controls (bits)\n"
               f"shaded band: ±1 SD of other-gene guides ({rest_sd:.3f})",
               fontsize=8.5, labelpad=2, linespacing=1.35)
axA.text(0.02, 1.04, 'A', transform=axA.transAxes, fontsize=10, fontweight='bold', va='bottom')
axA.set_xlim(-0.45, 0.45)

# (B) knockdown efficiency per guide
axB = fig.add_subplot(gs[0, 2:4])
ap1_rows = np.isin(gene_of, AP1)
guide_lab = [r.split('_')[1] + '_' + r.split('_')[2] for r in rownames[ap1_rows]]
kd = 100 * (1 - fe[ap1_rows])
order = np.argsort(kd)
axB.barh(np.arange(len(kd)), kd[order], height=0.62, color=C_AP1, alpha=0.85)
axB.axvline(0, color=C_REF, lw=0.9)
axB.set_yticks(np.arange(len(kd)))
axB.set_yticklabels([guide_lab[i] for i in order], fontsize=8.5)
axB.tick_params(axis='x', labelsize=8.5)
axB.set_xlabel('Knockdown efficiency (%)', fontsize=8.5)
axB.set_xlim(-80, 140)
for j, i in enumerate(order):
    ha = 'left' if kd[i] >= 0 else 'right'
    dx = 3 if kd[i] >= 0 else -3
    axB.text(kd[i] + dx, j, f'{kd[i]:.0f}%'.replace('-', '\u2212'),
             va='center', ha=ha, fontsize=8.5)
axB.text(0.02, 1.04, 'B', transform=axB.transAxes, fontsize=10, fontweight='bold', va='bottom')

# (C) genome-wide calibration
axC = fig.add_subplot(gs[1, 0:4])
gm = (gene_of != 'non-targeting') & ~np.isnan(fe) & np.isfinite(neth)
pos_mask = gm & (fe > 0)
xc = np.log10(fe[pos_mask] + 1e-4)
yc = neth[pos_mask]
from matplotlib.colors import LinearSegmentedColormap
CMAP_MOLV = LinearSegmentedColormap.from_list(
    'molv_jin', [C_PAPER, C_GREY, C_BAND, C_TCGA, C_NETITH])

hb = axC.hexbin(xc, yc, gridsize=42, bins='log', cmap=CMAP_MOLV, mincnt=1,
                linewidths=0)
axC.grid(False)
axB.grid(False)
axC.scatter(np.log10(fe[ap1_rows] + 1e-4), neth[ap1_rows],
            s=26, facecolors='none', edgecolors=C_AP1, linewidths=1.1, zorder=5)
# label each AP-1 gene once at the mean guide position (fixed offsets avoid point overlap)
label_offsets = {
    'JUN': (0, -6, 'center', 'top'),
    'FOS': (-6, 0, 'right', 'center'),
    'FOSL1': (0, 5, 'center', 'bottom'),
    'ATF3': (-6, 0, 'right', 'center'),
    'STAT3': (9, 6, 'center', 'bottom'),
    'JUNB': (-5, 0, 'right', 'center'),
    'JUND': (-2, -6, 'right', 'top'),
    'FOSB': (13, 0, 'left', 'center'),
}
for gene in AP1:
    m = ap1_rows & (gene_of == gene)
    if m.any():
        gx = float(np.mean(np.log10(fe[m] + 1e-4)))
        gy = float(np.mean(neth[m]))
        dx, dy, ha, va = label_offsets[gene]
        axC.annotate(gene, xy=(gx, gy), xytext=(dx, dy), textcoords='offset points',
                     ha=ha, va=va, fontsize=8.5, color=C_AP1, zorder=8)
r_all, p_all = spearmanr(fe[gm], neth[gm])
m2 = gm & (fe < 0.5)
r_kd, p_kd = spearmanr(fe[m2], neth[m2])
axC.set_ylim(3.20, 4.75)
axC.tick_params(axis='both', labelsize=8.5)
axC.text(0.025, 0.035,
         f'all: r = {fmt_num(r_all, 3)}, p = {p_all:.2f}, n = {int(gm.sum()):,}\n'
         f'fold < 0.5: r = {fmt_num(r_kd, 3)}, p = {p_kd:.2f}, n = {int(m2.sum()):,}',
         transform=axC.transAxes, fontsize=8.5, va='bottom', ha='left',
         linespacing=1.35,
         bbox=dict(boxstyle='round,pad=0.25', fc='white', ec=C_CTRL, lw=0.4, alpha=0.95))
axC.set_xlabel(r'$\log_{10}$(fold_expr + $10^{-4}$)', fontsize=8.5)
axC.set_ylabel('Bulk-level NetITH (bits)', fontsize=8.5)
axC.text(0.02, 1.04, 'C', transform=axC.transAxes, fontsize=10, fontweight='bold', va='bottom')

for ext in ['png', 'pdf']:
    fig.savefig(OUT / f'FigS16_gwps_bulk_crossval.{ext}', dpi=300, facecolor='white')
print('saved', OUT / 'FigS16_gwps_bulk_crossval.png')
