"""
E: DepMap Genome-wide Synthetic Lethality Screen
— Find genes selectively essential in high-NetITH cells (extreme grouping)

Strategy: Top 10% vs Bottom 10% NetITH → Mann-Whitney U per gene.
Focus on genes where CERES is strongly negative in high-NetITH 
but near-zero in low-NetITH — these are "high-NetITH selective dependencies".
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
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

DATA_DIR = str(DATA_ROOT)
OUTPUT_DIR = Path(str(REPO_ROOT / "results/depmap"))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "figures").mkdir(exist_ok=True)

SEED = 42
np.random.seed(SEED)

# ═══════════════════════════════════════════════════════════
# 1. Load NetITH + align with CRISPR
# ═══════════════════════════════════════════════════════════
print("[1/5] Loading NetITH and CRISPR data...")

# Load DepMap cell-level data (NetITH + JUN_CERES + depmap_id)
cell_df = pd.read_csv(OUTPUT_DIR / "depmap_cell_level.csv", index_col=0)
print(f"  Cell-level data: {len(cell_df)} cell lines")

# Load DepMap metadata for ACH ID mapping
meta = pd.read_csv(Path(str(REPO_ROOT / "data/external")) / "depmap_metadata.csv")
ach_to_name = {}
for _, row in meta.iterrows():
    name = str(row.get('cell_line_name', ''))
    ach = str(row.get('depmap_id', ''))
    if name and name != 'nan' and ach and ach != 'nan':
        ach_to_name[ach] = name

# Load CRISPR data
print("  Loading CRISPR matrix (440MB)...")
crispr = pd.read_csv(f"{DATA_DIR}/CRISPRGeneEffect.csv", index_col=0)
print(f"  CRISPR: {crispr.shape[0]} lines × {crispr.shape[1]} genes")

# Match: depmap_id in cell_df (from GDSC-DepMap matching)
depmap_ids = set(cell_df.index)
crispr_ids = set(crispr.index)
common_ids = sorted(depmap_ids & crispr_ids)
print(f"  Matched cell lines: {len(common_ids)}")

# Build expression matrix for matched lines
crispr_sub = crispr.loc[common_ids]
netith_sub = cell_df.loc[common_ids, 'NetITH']

# Filter genes: keep those with sufficient variance and non-NA
gene_stds = crispr_sub.std()
gene_valid = gene_stds[gene_stds > 0.05].index  # at least some variance
crispr_genes = crispr_sub[gene_valid]
print(f"  Genes with std>0.05: {len(gene_valid)}")

# ═══════════════════════════════════════════════════════════
# 2. Extreme grouping: Top 10% vs Bottom 10% NetITH
# ═══════════════════════════════════════════════════════════
print("\n[2/5] Extreme grouping (Top 10% vs Bottom 10%)...")

n_extreme = max(20, len(common_ids) // 10)  # at least 20
high_cut = netith_sub.nlargest(n_extreme).iloc[-1]
low_cut = netith_sub.nsmallest(n_extreme).iloc[-1]

high_group = netith_sub[netith_sub >= high_cut].index
low_group = netith_sub[netith_sub <= low_cut].index

print(f"  High NetITH (≥{high_cut:.3f}): {len(high_group)} cells")
print(f"  Low NetITH (≤{low_cut:.3f}): {len(low_group)} cells")

# ═══════════════════════════════════════════════════════════
# 3. Per-gene Mann-Whitney U + effect size
# ═══════════════════════════════════════════════════════════
print("\n[3/5] Running genome-wide synthetic lethality screen...")

results = []
n_genes = len(crispr_genes.columns)

for i, gene in enumerate(crispr_genes.columns):
    high_vals = crispr_genes.loc[high_group, gene].dropna().values
    low_vals = crispr_genes.loc[low_group, gene].dropna().values
    
    if len(high_vals) < 10 or len(low_vals) < 10:
        continue
    
    # Mann-Whitney U
    stat, p = mannwhitneyu(high_vals, low_vals, alternative='two-sided')
    
    # Effect: mean difference (high - low)
    delta = np.mean(high_vals) - np.mean(low_vals)
    
    # Cohen's d
    pooled_std = np.sqrt((np.var(high_vals) + np.var(low_vals)) / 2)
    d = delta / (pooled_std + 1e-10)
    
    # Mean CERES in each group
    mean_high = np.mean(high_vals)
    mean_low = np.mean(low_vals)
    
    results.append({
        'gene': gene,
        'mean_high': mean_high,
        'mean_low': mean_low,
        'delta': delta,
        'cohens_d': d,
        'p_value': p,
        'n_high': len(high_vals),
        'n_low': len(low_vals),
    })
    
    if (i+1) % 3000 == 0:
        print(f"  {i+1}/{n_genes} genes...")

res_df = pd.DataFrame(results)

# Multiple testing correction
reject, fdr, _, _ = multipletests(res_df['p_value'], method='fdr_bh')
res_df['fdr'] = fdr
res_df['significant'] = reject

n_sig = reject.sum()
print(f"\n  FDR < 0.05: {n_sig} genes")
print(f"  FDR < 0.01: {(fdr < 0.01).sum()} genes")
print(f"  FDR < 0.001: {(fdr < 0.001).sum()} genes")

# ═══════════════════════════════════════════════════════════
# 4. Identify high-NetITH selective dependencies
# ═══════════════════════════════════════════════════════════
print("\n[4/5] Identifying selective dependencies...")

# "Selective dependency": CERES < -0.5 in high group AND CERES > -0.2 in low group
# AND significant by FDR
res_df['selective'] = (
    (res_df['fdr'] < 0.05) & 
    (res_df['mean_high'] < -0.3) & 
    (res_df['delta'] < -0.2)  # more negative in high = more essential
)

selective_df = res_df[res_df['selective']].sort_values('delta')
print(f"  Selective dependencies (FDR<0.05, CERES_high<-0.3, Δ<-0.2): {len(selective_df)}")

if len(selective_df) > 0:
    print(f"\n  Top 20 high-NetITH selective dependencies:")
    for _, row in selective_df.head(20).iterrows():
        print(f"    {row['gene']:15s}: High={row['mean_high']:+.3f}, Low={row['mean_low']:+.3f}, "
              f"Δ={row['delta']:+.3f}, d={row['cohens_d']:+.2f}, FDR={row['fdr']:.1e}")

# Also find "protective" genes (essential in low-NetITH but not high)
res_df['protective'] = (
    (res_df['fdr'] < 0.05) & 
    (res_df['mean_low'] < -0.3) & 
    (res_df['delta'] > 0.2)  # more negative in low
)

protective_df = res_df[res_df['protective']].sort_values('delta', ascending=False)
print(f"\n  Protective dependencies (FDR<0.05, CERES_low<-0.3, Δ>+0.2): {len(protective_df)}")

if len(protective_df) > 0:
    print(f"\n  Top 10 protective dependencies:")
    for _, row in protective_df.head(10).iterrows():
        print(f"    {row['gene']:15s}: High={row['mean_high']:+.3f}, Low={row['mean_low']:+.3f}, "
              f"Δ={row['delta']:+.3f}, d={row['cohens_d']:+.2f}, FDR={row['fdr']:.1e}")

# ═══════════════════════════════════════════════════════════
# 5. Pathway enrichment of selective hits (manual mapping)
# ═══════════════════════════════════════════════════════════
print("\n[5/5] Functional categorization of selective dependencies...")

# Manual functional categories based on gene function
functional_map = {
    'chromatin': ['ARID', 'SMARC', 'CHD', 'BAZ', 'SETD', 'KMT', 'KDM', 'EZH', 'SUZ', 'EED',
                  'HDAC', 'SIRT', 'BRD', 'DNMT', 'TET', 'MLL', 'NSD', 'PRDM', 'CBX', 'RING',
                  'PHF', 'JMJ', 'KAT', 'HAT', 'EP300', 'CREBBP', 'MEN1', 'WDR5', 'ASH', 'RCOR'],
    'transcription': ['MED', 'POLR', 'GTF', 'TAF', 'TBP', 'CDK7', 'CDK8', 'CDK9', 'CDK12', 'CDK13',
                      'ELL', 'SUPT', 'BRD4', 'CCNT', 'HEXIM', 'LDB', 'SSRP', 'SUPT', 'PAF'],
    'dna_repair': ['BRCA', 'RAD', 'XRCC', 'ATM', 'ATR', 'FANC', 'PARP', 'ERCC', 'MSH', 'MLH',
                   'PMS', 'EXO', 'BLM', 'WRN', 'RECQ', 'MRE', 'NBS', 'RPA', 'MCM', 'ORC',
                   'CDC', 'PRIM', 'POL', 'LIG', 'FEN', 'UNG', 'OGG', 'MUTY', 'APEX', 'TOP'],
    'apoptosis': ['BCL', 'BAX', 'BAK', 'BID', 'BIM', 'BAD', 'MCL', 'CASP', 'APAF', 'CYCS',
                  'XIAP', 'BIRC', 'DIAB', 'SMAC', 'HTRA', 'AIFM'],
    'kinase_signaling': ['AKT', 'PIK3', 'MTOR', 'MAP', 'RAF', 'MEK', 'ERK', 'JAK', 'STAT',
                         'SRC', 'ABL', 'BTK', 'SYK', 'JNK', 'P38', 'AMPK', 'GSK', 'CDK',
                         'PLK', 'AUR', 'CHK', 'WEE', 'PKC', 'PKA', 'CAMK', 'DAPK', 'IKK'],
    'ubiquitin': ['UBE', 'UBA', 'UBB', 'UBC', 'UBD', 'CUL', 'RNF', 'FBX', 'VHL', 'SKP',
                  'DDB', 'NEDD', 'SUMO', 'SENP', 'USP', 'OTU', 'JOSD', 'ATXN'],
    'splicing': ['SF', 'SNR', 'U2', 'U4', 'U5', 'U6', 'PRP', 'SRSF', 'HNRNP', 'RBFOX',
                 'PTBP', 'QKI', 'NOVA', 'CELF', 'ELAV', 'TIA', 'RBM'],
}

# Categorize selective genes
categories = {}
for _, row in selective_df.iterrows():
    gene = row['gene']
    cats = []
    for cat, prefixes in functional_map.items():
        for prefix in prefixes:
            if gene.upper().startswith(prefix.upper()):
                cats.append(cat)
                break
    if not cats:
        cats = ['other']
    for c in cats:
        if c not in categories:
            categories[c] = []
        categories[c].append(row.to_dict())

print("\n  Functional categories of selective dependencies:")
for cat in sorted(categories.keys(), key=lambda c: len(categories[c]), reverse=True):
    genes_list = [g['gene'] for g in categories[cat]]
    print(f"    {cat:20s}: {len(genes_list)} genes — {', '.join(genes_list[:10])}"
          f"{'...' if len(genes_list)>10 else ''}")

# ═══════════════════════════════════════════════════════════
# VISUALIZATION
# ═══════════════════════════════════════════════════════════
print("\nCreating visualizations...")

fig, axes = plt.subplots(2, 3, figsize=(20, 13))
fig.suptitle('DepMap Genome-wide Synthetic Lethality: High-NetITH Selective Dependencies',
             fontsize=14, fontweight='bold', y=0.99)

# Panel A: Volcano plot
ax = axes[0, 0]
sig_mask = res_df['fdr'] < 0.05
sel_mask = res_df['selective']
prot_mask = res_df['protective']

ax.scatter(res_df.loc[~sig_mask, 'delta'], -np.log10(res_df.loc[~sig_mask, 'p_value']),
           c='gray', alpha=0.2, s=5, edgecolors='none', label='NS')
ax.scatter(res_df.loc[sig_mask & ~sel_mask & ~prot_mask, 'delta'],
           -np.log10(res_df.loc[sig_mask & ~sel_mask & ~prot_mask, 'p_value']),
           c='steelblue', alpha=0.4, s=8, edgecolors='none', label=f'FDR<0.05 ({sig_mask.sum()})')
ax.scatter(res_df.loc[sel_mask, 'delta'], -np.log10(res_df.loc[sel_mask, 'p_value']),
           c='#d62728', alpha=0.7, s=15, edgecolors='black', linewidth=0.5,
           label=f'High-NetITH Selective ({sel_mask.sum()})')
if prot_mask.sum() > 0:
    ax.scatter(res_df.loc[prot_mask, 'delta'], -np.log10(res_df.loc[prot_mask, 'p_value']),
               c='#2ca02c', alpha=0.7, s=15, edgecolors='black', linewidth=0.5,
               label=f'Protective ({prot_mask.sum()})')

# Label top selective genes
for _, row in selective_df.head(10).iterrows():
    ax.annotate(row['gene'], (row['delta'], -np.log10(row['p_value'])),
                fontsize=7, ha='center', va='bottom', color='darkred', fontweight='bold',
                xytext=(0, 3), textcoords='offset points')

ax.axhline(y=-np.log10(0.05), color='gray', linestyle='--', alpha=0.5)
ax.axvline(x=0, color='gray', linestyle=':', alpha=0.5)
ax.set_xlabel('Δ CERES (High − Low NetITH)', fontsize=11)
ax.set_ylabel('−log₁₀(p)', fontsize=11)
ax.set_title('A: Volcano — Selective Dependencies', fontsize=10)
ax.legend(fontsize=7)

# Panel B: Top selective dependencies barplot
ax = axes[0, 1]
top_n = min(25, len(selective_df))
top_sel = selective_df.head(top_n)
colors_b = ['#d62728' if d < -0.5 else '#ff7f0e' for d in top_sel['delta']]
ax.barh(range(len(top_sel)), top_sel['delta'].values[::-1], color=colors_b[::-1],
        edgecolor='gray', linewidth=0.5)
ax.set_yticks(range(len(top_sel)))
ax.set_yticklabels(top_sel['gene'].values[::-1], fontsize=8)
ax.axvline(x=0, color='black', linewidth=0.8)
ax.set_xlabel('Δ CERES (High − Low NetITH)', fontsize=11)
ax.set_title(f'B: Top {top_n} Selective Dependencies', fontsize=10)

# Panel C: Scatter — mean CERES high vs low
ax = axes[0, 2]
ax.scatter(res_df['mean_low'], res_df['mean_high'], c='steelblue', alpha=0.15,
           s=5, edgecolors='none')
ax.scatter(selective_df['mean_low'], selective_df['mean_high'],
           c='#d62728', alpha=0.7, s=15, edgecolors='black', linewidth=0.5, zorder=5)
lims = [min(res_df['mean_low'].min(), res_df['mean_high'].min()),
        max(res_df['mean_low'].max(), res_df['mean_high'].max())]
ax.plot(lims, lims, 'k--', alpha=0.5)
ax.axhline(y=-0.3, color='red', linestyle=':', alpha=0.5, label='CERES=-0.3')
ax.axvline(x=-0.3, color='red', linestyle=':', alpha=0.5)
ax.set_xlabel('Mean CERES (Low NetITH)', fontsize=11)
ax.set_ylabel('Mean CERES (High NetITH)', fontsize=11)
ax.set_title(f'C: Essentiality: High vs Low NetITH\n({len(selective_df)} selective)', fontsize=10)
ax.legend(fontsize=8)

# Panel D: Top selective genes — CERES distribution
ax = axes[1, 0]
if len(selective_df) >= 3:
    top_genes_dist = selective_df.head(3)['gene'].values
    positions = []
    labels = []
    colors_set = []
    for gi, gene in enumerate(top_genes_dist):
        high_vals = crispr_genes.loc[high_group, gene].dropna().values
        low_vals = crispr_genes.loc[low_group, gene].dropna().values
        
        bp = ax.boxplot([high_vals, low_vals], positions=[gi*3, gi*3+1],
                         widths=0.6, patch_artist=True)
        bp['boxes'][0].set_facecolor('#d62728')
        bp['boxes'][0].set_alpha(0.6)
        bp['boxes'][1].set_facecolor('#1f77b4')
        bp['boxes'][1].set_alpha(0.6)
    
    ax.set_xticks([gi*3+0.5 for gi in range(len(top_genes_dist))])
    ax.set_xticklabels(top_genes_dist, fontsize=9)
    ax.axhline(y=0, color='gray', linestyle='-', alpha=0.5)
    ax.axhline(y=-0.5, color='red', linestyle='--', alpha=0.3)
    ax.set_ylabel('CERES Score', fontsize=11)
    ax.set_title('D: Top Hits — CERES Distribution', fontsize=10)
    
    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor='#d62728', alpha=0.6, label='High NetITH'),
                       Patch(facecolor='#1f77b4', alpha=0.6, label='Low NetITH')]
    ax.legend(handles=legend_elements, fontsize=8)

# Panel E: Functional category summary
ax = axes[1, 1]
if categories:
    cat_counts = {cat: len(genes) for cat, genes in categories.items()}
    cats_sorted = sorted(cat_counts.items(), key=lambda x: x[1], reverse=True)
    colors_cat = plt.cm.Set3(np.linspace(0, 1, len(cats_sorted)))
    ax.barh(range(len(cats_sorted)), [c[1] for c in cats_sorted],
            color=colors_cat, edgecolor='gray', linewidth=0.8)
    ax.set_yticks(range(len(cats_sorted)))
    ax.set_yticklabels([c[0].replace('_',' ').title() for c in cats_sorted], fontsize=9)
    ax.set_xlabel('Number of Selective Genes', fontsize=11)
    ax.set_title('E: Functional Categories', fontsize=10)

# Panel F: Summary
ax = axes[1, 2]
ax.axis('off')

summary_text = f"""
DepMap Synthetic Lethality Screen
High-NetITH Selective Dependencies

━━━━━━━━━━━━━━━━━━━━━━━━━━━
Cell lines: {len(common_ids)}
High NetITH: {len(high_group)} (top {100*n_extreme/len(common_ids):.0f}%)
Low NetITH: {len(low_group)} (bottom {100*n_extreme/len(common_ids):.0f}%)
Genes tested: {len(res_df)}

FDR < 0.05:      {n_sig} genes
FDR < 0.01:      {(fdr < 0.01).sum()} genes
Selective (Δ<−0.2): {len(selective_df)} genes
Protective (Δ>+0.2): {len(protective_df)} genes

Selective dependency (high-NetITH):
  CERES_high < -0.3 AND Δ < -0.2
  → genes needed by high-ITH cells

Protective dependency (low-NetITH):
  CERES_low < -0.3 AND Δ > +0.2
  → genes needed by low-ITH cells

Functional categories of selective hits:
"""
for cat, count in cats_sorted[:8]:
    summary_text += f"  {cat:20s}: {count} genes\n"

summary_text += f"""
Translation: selective dependencies
represent potential drug targets for
high-NetITH (drug-resistant) tumors.
"""

ax.text(0.02, 0.98, summary_text, transform=ax.transAxes,
        fontsize=7.5, va='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.4))

plt.tight_layout(rect=[0, 0, 1, 0.96])
fig_path = OUTPUT_DIR / "figures" / "depmap_synthetic_lethality.png"
fig.savefig(fig_path, dpi=150, bbox_inches='tight')
print(f"Figure saved: {fig_path}")

# ═══════════════════════════════════════════════════════════
# SAVE
# ═══════════════════════════════════════════════════════════
res_df.to_csv(OUTPUT_DIR / "depmap_genome_wide_lethality.csv", index=False)
selective_df.to_csv(OUTPUT_DIR / "depmap_selective_dependencies.csv", index=False)
if len(protective_df) > 0:
    protective_df.to_csv(OUTPUT_DIR / "depmap_protective_dependencies.csv", index=False)

print("\n" + "=" * 70)
print("DEPMAP SYNTHETIC LETHALITY — COMPLETE")
print("=" * 70)
print(f"""
  FDR<0.05: {n_sig} / {len(res_df)}
  Selective dependencies: {len(selective_df)} genes
  Protective dependencies: {len(protective_df)} genes

Output:
  {OUTPUT_DIR}/depmap_genome_wide_lethality.csv
  {OUTPUT_DIR}/depmap_selective_dependencies.csv
  {OUTPUT_DIR}/figures/depmap_synthetic_lethality.png
""")
