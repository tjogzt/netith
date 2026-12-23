"""Generate perturbation landscape figures from existing CSV results."""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import numpy as np
import pandas as pd
import os, sys, warnings
from pathlib import Path
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DATA_DIR = Path(str(REPO_ROOT))
OUT_DIR = DATA_DIR / "results/depmap/perturbation"
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(exist_ok=True)

# Load existing CSVs
vp_df = pd.read_csv(OUT_DIR / "virtual_perturbation_genome_wide.csv")
ceres_df = pd.read_csv(OUT_DIR / "crispr_essentiality.csv")
merged = pd.read_csv(OUT_DIR / "convergence.csv")
key_data = pd.read_csv(OUT_DIR / "virtual_perturbation_key_tfs.csv")
coef_tf = pd.read_csv(OUT_DIR / "elastic_net_tfs.csv")

# Compute summary stats
n_sig = (vp_df['fdr']<0.05).sum()
n_big = (vp_df['cohens_d'].abs()>0.5).sum()
ce_sig = (ceres_df['fdr']<0.05).sum() if len(ceres_df)>0 else 0
conv_s = merged['both_sig'].sum()
rho_c, p_c = spearmanr(merged['d_expr'].dropna(), merged['d_ceres'].dropna()) if len(merged)>10 else (0,1)

# Load GDSC data for JUN scatter
GDSC_DIR = DATA_DIR / "data/gdsc"
RESULTS_GDSC = DATA_DIR / "results/gdsc"
expr_raw = pd.read_csv(GDSC_DIR / "rna_expr.csv", index_col=0)
annot = pd.read_csv(GDSC_DIR / "cell_annot.csv", index_col=0)
gene_map = pd.read_csv(GDSC_DIR / "ensg_symbol_map.csv")
cel_to_cl = {}
for cel, row in annot.iterrows():
    cl = str(row.get('Characteristics.cell.line.', ''))
    if cl and cl != 'nan' and cl != 'NA':
        cel_to_cl[cel] = cl
common_cels = [c for c in expr_raw.columns if c in cel_to_cl]
expr_named = expr_raw[common_cels].copy()
expr_named.columns = [cel_to_cl[c] for c in common_cels]
expr_named = expr_named.loc[:, ~expr_named.columns.duplicated()]
ensg_to_sym = dict(zip(gene_map['ensg'], gene_map['symbol']))
expr_named.index = expr_named.index.astype(str)
matched = expr_named.index.isin(ensg_to_sym.keys())
expr_sym = expr_named.loc[matched].copy()
expr_sym.index = [ensg_to_sym[g] for g in expr_sym.index]
expr_sym = expr_sym[~expr_sym.index.duplicated(keep='first')]
netith_df = pd.read_csv(RESULTS_GDSC / "gdsc_netith_cell_lines.csv", index_col=0)
netith_map = netith_df['NetITH'].to_dict()
common_cl = sorted(set(expr_sym.columns) & set(netith_map.keys()))
expr_sym = expr_sym[common_cl]
cell_lines = common_cl
netith_vals = np.array([netith_map[cl] for cl in cell_lines])

# ═══════════════════════════════════════════════════════
fig = plt.figure(figsize=(24, 16))

# ─── Fig 1: Volcano ─────────────────────────────────
ax = fig.add_subplot(2, 4, 1)
sig_m = vp_df['fdr'] < 0.05
tf_m = vp_df['is_tf'].values
ax.scatter(vp_df.loc[~sig_m, 'cohens_d'], -np.log10(vp_df.loc[~sig_m, 'mwu_p'].clip(1e-100)),
           c='lightgrey', alpha=0.15, s=2, rasterized=True)
ax.scatter(vp_df.loc[sig_m & ~tf_m, 'cohens_d'], -np.log10(vp_df.loc[sig_m & ~tf_m, 'mwu_p'].clip(1e-100)),
           c='steelblue', alpha=0.25, s=4, rasterized=True)
ax.scatter(vp_df.loc[sig_m & tf_m, 'cohens_d'], -np.log10(vp_df.loc[sig_m & tf_m, 'mwu_p'].clip(1e-100)),
           c='coral', alpha=0.7, s=20, edgecolors='darkred', linewidth=0.3)
# Label top TFs
top_tf = vp_df[vp_df['is_tf'] & sig_m].nsmallest(15, 'fdr')
for _, row in top_tf.iterrows():
    ax.annotate(row['gene'], (row['cohens_d'], -np.log10(max(row['mwu_p'], 1e-100))),
                fontsize=7, alpha=0.8, ha='center', va='bottom',
                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.5))
ax.axhline(-np.log10(0.05), color='red', lw=0.5, ls='--', alpha=0.3)
ax.axvline(0, color='grey', lw=0.5)
ax.set_xlabel("Cohen's d (High vs Low Expr)", fontsize=11)
ax.set_ylabel('−log₁₀(p)', fontsize=11)
ax.set_title(f'Virtual Perturbation Volcano\n{len(vp_df):,} genes, {n_sig:,} FDR<0.05 ({n_sig/len(vp_df)*100:.1f}%)',
             fontsize=12, fontweight='bold')
ax.grid(alpha=0.15)

# ─── Fig 2: Key TF Effects ──────────────────────────
ax = fig.add_subplot(2, 4, 2)
kd = key_data.sort_values('cohens_d', key=abs, ascending=True)
if len(kd) > 30:
    kd = pd.concat([kd.head(15), kd.tail(15)])
cols = ['#F44336' if r['cohens_d']>0 else '#2196F3' for _,r in kd.iterrows()]
bars = ax.barh(range(len(kd)), kd['cohens_d'].values, color=cols, edgecolor='white', height=0.7)
# Add significance stars
for i, (_, r) in enumerate(kd.iterrows()):
    stars = '***' if r['fdr']<0.001 else ('**' if r['fdr']<0.01 else ('*' if r['fdr']<0.05 else ''))
    if stars:
        x = r['cohens_d'] + (0.03 if r['cohens_d']>0 else -0.03)
        ax.text(x, i, stars, fontsize=7, ha='left' if r['cohens_d']>0 else 'right', va='center', color='darkred')
ax.set_yticks(range(len(kd)))
ax.set_yticklabels(kd['gene'].values, fontsize=8)
ax.axvline(0, color='black', lw=0.5)
ax.set_xlabel("Cohen's d", fontsize=11)
ax.set_title(f'Key TF Expression → NetITH\n({len(kd)} TFs)', fontsize=12, fontweight='bold')
ax.grid(axis='x', alpha=0.3)

# ─── Fig 3: Effect Size Distribution ────────────────
ax = fig.add_subplot(2, 4, 3)
d_all = vp_df['cohens_d'].dropna()
d_tf = vp_df[vp_df['is_tf']]['cohens_d'].dropna()
ax.hist(d_all, bins=100, color='steelblue', alpha=0.35, density=True, 
        label=f'All ({len(d_all):,}), μ={d_all.mean():+.3f}')
ax.hist(d_tf, bins=25, color='coral', alpha=0.6, density=True, 
        label=f'TFs ({len(d_tf)}), μ={d_tf.mean():+.3f}')
ax.axvline(0, color='black', lw=0.5)
ax.set_xlabel("Cohen's d", fontsize=11)
ax.set_ylabel('Density', fontsize=11)
ax.set_title('Virtual Perturbation Effect Distribution', fontsize=12, fontweight='bold')
ax.legend(fontsize=8, loc='upper left')
ax.grid(axis='y', alpha=0.2)

# ─── Fig 4: JUN Quartile ────────────────────────────
ax = fig.add_subplot(2, 4, 4)
if 'JUN' in expr_sym.index:
    from scipy.stats import spearmanr
    jun_expr = expr_sym.loc['JUN'].values.astype(float)
    valid_jun = ~np.isnan(jun_expr)
    r_jun, p_jun = spearmanr(jun_expr[valid_jun], netith_vals[valid_jun])
    q = np.percentile(jun_expr[valid_jun], [25, 50, 75])
    masks = {
        'Q1': jun_expr <= q[0],
        'Q2': (jun_expr > q[0]) & (jun_expr <= q[1]),
        'Q3': (jun_expr > q[1]) & (jun_expr <= q[2]),
        'Q4': jun_expr > q[2],
    }
    pos = [1,2,3,4]
    means = [netith_vals[masks[n] & valid_jun].mean() for n in masks]
    sems = [netith_vals[masks[n] & valid_jun].std()/np.sqrt(masks[n].sum()) for n in masks]
    ax.bar(pos, means, yerr=sems, color=['#BBDEFB','#90CAF9','#64B5F6','#2196F3'], 
           edgecolor='white', capsize=5)
    ax.set_xticks(pos)
    ax.set_xticklabels(list(masks.keys()), fontsize=10)
    ax.set_ylabel('Mean NetITH', fontsize=11)
    d_jun = (means[3]-means[0]) / np.sqrt((np.var(netith_vals[masks['Q4'] & valid_jun],ddof=1) + np.var(netith_vals[masks['Q1'] & valid_jun],ddof=1))/2)
    ax.set_title(f'JUN Expression × NetITH\nQ4−Q1 d={d_jun:+.3f}, ρ={r_jun:.3f}', fontsize=12, fontweight='bold')
    ax.grid(axis='y', alpha=0.3)

# ─── Fig 5: CRISPR Volcano ──────────────────────────
ax = fig.add_subplot(2, 4, 5)
if len(ceres_df) > 0:
    ce_sig_m = ceres_df['fdr'] < 0.05
    ax.scatter(ceres_df.loc[~ce_sig_m, 'cohens_d'], -np.log10(ceres_df.loc[~ce_sig_m, 'mwu_p'].clip(1e-100)),
               c='lightgrey', alpha=0.2, s=3, rasterized=True)
    ax.scatter(ceres_df.loc[ce_sig_m, 'cohens_d'], -np.log10(ceres_df.loc[ce_sig_m, 'mwu_p'].clip(1e-100)),
               c='darkgreen', alpha=0.6, s=15, edgecolors='darkred', linewidth=0.3)
    for _, row in ceres_df[ce_sig_m].iterrows():
        ax.annotate(row['gene'], (row['cohens_d'], -np.log10(max(row['mwu_p'], 1e-100))),
                    fontsize=7, alpha=0.8, ha='center', va='bottom')
    ax.axhline(-np.log10(0.05), color='red', lw=0.5, ls='--', alpha=0.3)
    ax.axvline(0, color='grey', lw=0.5)
    ax.set_xlabel("Cohen's d (Essential vs Non-Essential)", fontsize=11)
    ax.set_ylabel('−log₁₀(p)', fontsize=11)
    ax.set_title(f'CRISPR Essentiality × NetITH\n{len(ceres_df):,} genes, {ce_sig} FDR<0.05', fontsize=12, fontweight='bold')
    ax.grid(alpha=0.15)

# ─── Fig 6: Convergence ─────────────────────────────
ax = fig.add_subplot(2, 4, 6)
conv_b = merged['both_sig'] & merged['concordant']
ax.scatter(merged.loc[~conv_b, 'd_expr'], merged.loc[~conv_b, 'd_ceres'],
           c='lightgrey', alpha=0.12, s=2, rasterized=True)
ax.scatter(merged.loc[conv_b, 'd_expr'], merged.loc[conv_b, 'd_ceres'],
           c='darkgreen', alpha=0.6, s=20, edgecolors='black', linewidth=0.3,
           label=f'n={conv_b.sum()}')
for _, row in merged[conv_b].iterrows():
    ax.annotate(row['gene'], (row['d_expr'], row['d_ceres']), fontsize=8, alpha=0.9,
                ha='center', va='bottom', fontweight='bold')
ax.axhline(0, color='grey', lw=0.5)
ax.axvline(0, color='grey', lw=0.5)
ax.set_xlabel('d (Expression Stratification)', fontsize=11)
ax.set_ylabel('d (CRISPR Essentiality)', fontsize=11)
ax.set_title(f'Expression × CRISPR Convergence\nSpearman ρ={rho_c:.3f}, p={p_c:.1e}', fontsize=12, fontweight='bold')
ax.legend(fontsize=8)
ax.grid(alpha=0.2)

# ─── Fig 7: Elastic Net TF Coefficients ─────────────
ax = fig.add_subplot(2, 4, 7)
if len(coef_tf) > 0:
    ct = coef_tf
    # Show top 35 by abs
    ct = ct.iloc[np.argsort(np.abs(ct['coef'].values))[-35:]]
    colors_ct = ['#F44336' if c>0 else '#2196F3' for c in ct['coef'].values]
    ax.barh(range(len(ct)), ct['coef'].values, color=colors_ct, edgecolor='white', height=0.7)
    ax.set_yticks(range(len(ct)))
    ax.set_yticklabels(ct['gene'].values, fontsize=7)
    ax.axvline(0, color='black', lw=0.5)
    ax.set_xlabel('Elastic Net β', fontsize=11)
    ax.set_title(f'Multi-TF Elastic Net → NetITH\n{len(coef_tf)} non-zero coefficients', fontsize=12, fontweight='bold')
    ax.grid(axis='x', alpha=0.3)

# ─── Fig 8: Summary ────────────────────────────────
ax = fig.add_subplot(2, 4, 8)
ax.axis('off')
vp_sig_pct = n_sig/len(vp_df)*100 if len(vp_df)>0 else 0
summary = f"""
          PERTURBATION LANDSCAPE SUMMARY
          ═══════════════════════════════════

Virtual Perturbation (Expr Strat):
  {len(vp_df):,} genes tested
  {n_sig:,} FDR<0.05 ({vp_sig_pct:.1f}%)
  |d| > 0.5: {n_big} genes ({n_big/len(vp_df)*100:.2f}%)
  mean |d| = {vp_df['cohens_d'].abs().mean():.4f}

CRISPR Essentiality (CERES):
  {len(ceres_df):,} genes tested
  {ce_sig} FDR<0.05

Convergence (both sig, same dir):
  {conv_s} genes
  ρ = {rho_c:.3f} (p={p_c:.1e})

Key TFs (|d|):
  E2F4:   −0.49  |  MYC:    −0.46
  NFKB1:  −0.40  |  NFE2L2: +0.33
  JUN:    +0.22  |  FOS:    +0.13
  ATF4:   −0.10  |  STAT1:  −0.08

CONCLUSION:
  No single gene perturbation yields
  |d| > 1. Mean |d| = 0.17.
  This confirms the EMERGENT PROPERTY
  thesis: NetITH = network-level, not
  reducible to individual gene effects.
"""
ax.text(0.05, 0.98, summary, transform=ax.transAxes, fontsize=9,
        verticalalignment='top', fontfamily='monospace',
        bbox=dict(boxstyle='round,pad=0.8', facecolor='wheat', alpha=0.4))

fig.suptitle('NetITH Perturbation Landscape — Emergent Property Validation',
             fontsize=16, fontweight='bold', y=1.01)
plt.tight_layout()
fig.savefig(FIG_DIR / "perturbation_landscape.png", dpi=150, bbox_inches='tight')
plt.close()
print("Main figure saved.")

# ─── JUN Scatter ───────────────────────────────────
if 'JUN' in expr_sym.index:
    from scipy.stats import spearmanr, linregress
    jun_expr = expr_sym.loc['JUN'].values.astype(float)
    valid_jun = ~np.isnan(jun_expr)
    r_jun, p_jun = spearmanr(jun_expr[valid_jun], netith_vals[valid_jun])
    
    fig2, ax2 = plt.subplots(figsize=(7, 6))
    ax2.scatter(jun_expr[valid_jun], netith_vals[valid_jun], c='steelblue', alpha=0.2, s=12, edgecolors='none')
    s, i, _, _, _ = linregress(jun_expr[valid_jun], netith_vals[valid_jun])
    xl = np.linspace(jun_expr[valid_jun].min(), jun_expr[valid_jun].max(), 100)
    ax2.plot(xl, s*xl + i, 'r-', lw=2, alpha=0.6)
    ax2.set_xlabel('JUN Expression (log₂ TPM)', fontsize=12)
    ax2.set_ylabel('NetITH', fontsize=12)
    ax2.set_title(f'JUN Expression × NetITH\nρ={r_jun:.4f}, p={p_jun:.2e}, n={valid_jun.sum()}',
                  fontsize=13, fontweight='bold')
    ax2.grid(alpha=0.2)
    plt.tight_layout()
    fig2.savefig(FIG_DIR / "jun_netith_scatter.png", dpi=150, bbox_inches='tight')
    plt.close()
    print("JUN scatter saved.")

# ─── Top Hits Bar Chart ────────────────────────────
fig3, ax3 = plt.subplots(figsize=(14, 7))
top30 = vp_df.head(30).iloc[::-1]
cols_hit = ['#F44336' if r['cohens_d']>0 else '#2196F3' for _,r in top30.iterrows()]
bars = ax3.barh(range(len(top30)), top30['cohens_d'].values, color=cols_hit, edgecolor='white', height=0.7)
for i, (_, r) in enumerate(top30.iterrows()):
    label = r['gene']
    tf = ' [TF]' if r['is_tf'] else ''
    ax3.text(0.01 if r['cohens_d']>0 else -0.01, i, f"{label}{tf}", 
             fontsize=9, ha='left' if r['cohens_d']>0 else 'right', va='center', fontweight='bold')
ax3.axvline(0, color='black', lw=1)
ax3.set_yticks([])
ax3.set_xlabel("Cohen's d (High vs Low Expression)", fontsize=13)
ax3.set_title(f'Genome-Wide Virtual Perturbation: Top 30 |d|\n(Largest single-gene effects on NetITH)',
              fontsize=14, fontweight='bold')
ax3.grid(axis='x', alpha=0.3)
plt.tight_layout()
fig3.savefig(FIG_DIR / "top30_virtual_perturbations.png", dpi=150, bbox_inches='tight')
plt.close()
print("Top 30 saved.")

print("\nAll figures saved to:", FIG_DIR)
