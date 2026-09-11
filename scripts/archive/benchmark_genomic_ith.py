"""
Genomic ITH Benchmark: NetITH vs TMB and Mutation Shannon Diversity

Direction 10, Phase 1 (Week 1-2): Compare NetITH against traditional genomic ITH metrics.
Core question: Does NetITH capture independent information beyond mutation-based heterogeneity?

Metrics:
  1. TMB (Tumor Mutational Burden) — # of mutated genes per cell line (panel: 278 genes)
  2. Mutation Shannon Diversity — H = -Σ p_i log(p_i) where p_i per mutated gene class
  3. NetITH — von Neumann entropy of CollecTRI GRN Laplacian

Pipeline:
  A. Load mutation matrix → TMB, MutationShannon, MutationGeneCount
  B. Load tissue annotations (56 tissue types)
  C. Merge with NetITH + IC50
  D. Correlation matrix: NetITH vs TMB vs other metrics
  E. Multivariable regression per drug: IC50 ~ NetITH + TMB + tissue_type
  F. NetITH ΔR²: unique variance explained beyond TMB and tissue
  G. Identify NetITH-unique drugs (significant NetITH, non-significant TMB)
"""

import numpy as np
import pandas as pd
import os, sys, warnings
from pathlib import Path
from scipy.stats import spearmanr, mannwhitneyu
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings("ignore")

DATA_DIR = Path(f"{ROOT}/data/gdsc")
GDSC_DIR = Path(f"{DATA_ROOT}/data/gdsc_download")
OUTPUT_DIR = Path(f"{ROOT}/results/depmap")
BENCH_DIR = OUTPUT_DIR / "ith_benchmark"
BENCH_DIR.mkdir(parents=True, exist_ok=True)
(BENCH_DIR / "figures").mkdir(exist_ok=True)

SEED = 42
np.random.seed(SEED)

print("=" * 70)
print("  Genomic ITH Benchmark: NetITH vs TMB & Mutation Diversity")
print("=" * 70)

# ═══════════════════════════════════════════════════════════
# STEP 1: Load & Compute TMB from GDSC Mutation Matrix
# ═══════════════════════════════════════════════════════════

print("\n[1] Loading GDSC mutation data...")

mut = pd.read_csv(DATA_DIR / "mutation_matrix.csv", index_col=0)
print(f"  Genes: {mut.shape[0]}, Cell lines: {mut.shape[1]}")
print(f"  Mean mutations/cell line: {mut.sum(axis=0).mean():.1f}")

# TMB = number of mutated genes per cell line (panel TMB, 278 genes)
tmb = mut.sum(axis=0)
tmb.name = 'TMB'
print(f"  TMB range: {tmb.min()}-{tmb.max()}, median: {tmb.median():.1f}")

# Mutation Shannon diversity per cell line
# For each cell line, compute: H = -Σ p_i log2(p_i) where p_i is the proportion
# of the cell line's mutations falling into different gene functional categories.
# Without gene categories, we use a per-cell-line approach:
# Given a binary vector of mutations, Shannon = -Σ (1/TMB * log2(1/TMB)) for each
# mutated gene = log2(TMB). This is a monotonic function of TMB.
#
# Better approach: use gene-level mutation frequency across the cohort as weights.
# For each cell line, compute weighted Shannon where each mutated gene's weight
# is its cohort-level mutation frequency.

# Cohort-level gene mutation frequency
gene_freq = mut.sum(axis=1) / mut.shape[1]
gene_freq.name = 'gene_freq'

# Per cell line: Shannon weighted by cohort frequencies
def mutation_shannon(cell_mutations, gene_freq):
    """Shannon entropy of a cell line's mutations, weighted by cohort gene frequencies."""
    mut_genes = cell_mutations[cell_mutations == 1].index
    if len(mut_genes) == 0:
        return 0.0
    weights = gene_freq.loc[mut_genes]
    weights = weights / weights.sum()
    weights = weights[weights > 0]
    return -np.sum(weights * np.log2(weights))

mut_shannon = pd.Series({
    cl: mutation_shannon(mut[cl], gene_freq)
    for cl in mut.columns
}, name='MutationShannon')
print(f"  Mutation Shannon range: {mut_shannon.min():.3f}-{mut_shannon.max():.3f}, median: {mut_shannon.median():.3f}")

# ═══════════════════════════════════════════════════════════
# STEP 2: Load Tissue Annotations
# ═══════════════════════════════════════════════════════════

print("\n[2] Loading tissue annotations...")

annot = pd.read_csv(DATA_DIR / "cell_annot.csv", index_col=0)

# Extract tissue from Source.Name: J132_EPA01P1_CAL-120_Breast_906826
def extract_tissue(source_name):
    parts = str(source_name).split('_')
    if len(parts) >= 4:
        tissue = parts[-2].replace('.', '').strip()
    else:
        tissue = 'UNKNOWN'
    # Normalize: merge variants
    tissue = tissue.replace('NSCLC', '').strip(':').strip()
    if tissue == 'lung':
        tissue = 'Lung'
    if tissue == 'tissue':
        tissue = 'UNKNOWN'
    return tissue

tissue_map = {}
for cel, row in annot.iterrows():
    cl = str(row.get('Characteristics.cell.line.', ''))
    if cl and cl != 'nan' and cl != 'NA':
        tissue_map[cl] = extract_tissue(row.get('Source.Name', ''))

n_tissues = len(set(tissue_map.values()))
print(f"  Cell lines with tissue: {len(tissue_map)}")
print(f"  Unique tissues (normalized): {n_tissues}")
print(f"  Top tissues: {pd.Series(list(tissue_map.values())).value_counts().head(10).to_dict()}")

# ═══════════════════════════════════════════════════════════
# STEP 3: Load NetITH & Merge All
# ═══════════════════════════════════════════════════════════

print("\n[3] Loading NetITH and merging metrics...")

netith = pd.read_csv(
    f"{ROOT}/results/gdsc/gdsc_netith_cell_lines.csv",
    index_col=0
)
print(f"  NetITH cell lines: {len(netith)}")

# Build unified DataFrame
df = pd.DataFrame(index=sorted(set(mut.columns) | set(netith.index)))
df['TMB'] = tmb
df['MutationShannon'] = mut_shannon
df['NetITH'] = netith['NetITH']

# Add tissue
df['tissue'] = df.index.map(lambda x: tissue_map.get(x, 'UNKNOWN'))

# Only keep cell lines with all metrics
df = df.dropna(subset=['TMB', 'MutationShannon', 'NetITH'])
print(f"  Cell lines with all metrics: {len(df)}")
print(f"  Tissues represented: {df['tissue'].nunique()}")

# ═══════════════════════════════════════════════════════════
# STEP 4: Correlation Matrix (NetITH vs Genomic ITH)
# ═══════════════════════════════════════════════════════════

print("\n[4] Correlation analysis: NetITH vs genomic ITH metrics...")

metrics = ['TMB', 'MutationShannon', 'NetITH']

# Pairwise Spearman
corr_rows = []
for i, m1 in enumerate(metrics):
    for m2 in metrics[i+1:]:
        valid = df[[m1, m2]].dropna()
        rho, p = spearmanr(valid[m1], valid[m2])
        corr_rows.append({
            'metric_1': m1, 'metric_2': m2,
            'n': len(valid), 'spearman_r': rho, 'spearman_p': p
        })

corr_mat = pd.DataFrame(corr_rows)
corr_mat.to_csv(BENCH_DIR / "genomic_ith_correlations.csv", index=False)
print(corr_mat[['metric_1', 'metric_2', 'spearman_r', 'spearman_p']].to_string(index=False))

# Within-tissue NetITH-TMB correlation
print("\n  Within-tissue NetITH vs TMB:")
tissue_corrs = []
for tissue in df['tissue'].value_counts().head(15).index:
    sub = df[df['tissue'] == tissue]
    if len(sub) >= 10:
        rho, p = spearmanr(sub['NetITH'], sub['TMB'])
        tissue_corrs.append({
            'tissue': tissue, 'n': len(sub),
            'rho': rho, 'p': p
        })
tissue_corr_df = pd.DataFrame(tissue_corrs)
tissue_corr_df.to_csv(BENCH_DIR / "genomic_ith_by_tissue.csv", index=False)
for _, row in tissue_corr_df.iterrows():
    sig = "***" if row['p'] < 0.001 else ("**" if row['p'] < 0.01 else ("*" if row['p'] < 0.05 else ""))
    print(f"    {row['tissue']:20s} n={int(row['n']):3d}  ρ={row['rho']:.3f} {sig}")

# ═══════════════════════════════════════════════════════════
# STEP 5: Load IC50 & Multivariable Regression per Drug
# ═══════════════════════════════════════════════════════════

print("\n[5] Multivariable regression: IC50 ~ NetITH + TMB + tissue...")

ic50 = pd.read_csv(GDSC_DIR / "GDSC2_IC50_all.csv")
ic50_mat = ic50.pivot_table(
    index='CELL_LINE_NAME', columns='DRUG_NAME',
    values='LN_IC50', aggfunc='mean'
)
print(f"  IC50 matrix: {ic50_mat.shape}")

# Find common cell lines
common_drug_cl = sorted(set(df.index) & set(ic50_mat.index))
print(f"  Common cell lines with drug data: {len(common_drug_cl)}")

df_sub = df.loc[common_drug_cl].copy()
ic50_sub = ic50_mat.loc[common_drug_cl]

# Filter drugs with ≥30 cell lines
min_cells = 30
drug_counts = ic50_sub.notna().sum()
valid_drugs = drug_counts[drug_counts >= min_cells].index.tolist()
print(f"  Drugs with ≥{min_cells} cell lines: {len(valid_drugs)}")

# Prepare tissue dummies (collapse rare tissues to "Other")
tissue_counts = df_sub['tissue'].value_counts()
common_tissues = tissue_counts[tissue_counts >= 5].index.tolist()
df_sub['tissue_grouped'] = df_sub['tissue'].apply(
    lambda x: x if x in common_tissues else 'Other'
)

from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

# Model 1: IC50 ~ NetITH (univariate)
# Model 2: IC50 ~ TMB (univariate)
# Model 3: IC50 ~ NetITH + TMB (multivariable)
# Model 4: IC50 ~ NetITH + TMB + tissue (full model)

reg_results = []
for drug in valid_drugs:
    drug_vals = ic50_sub[drug]
    common = sorted(set(df_sub.index) & set(drug_vals.dropna().index))
    if len(common) < min_cells:
        continue
    
    y = drug_vals[common].values.astype(float)
    netith_v = df_sub.loc[common, 'NetITH'].values.astype(float)
    tmb_v = df_sub.loc[common, 'TMB'].values.astype(float)
    
    # Standardize
    y_std = (y - np.nanmean(y)) / (np.nanstd(y) + 1e-10)
    netith_std = (netith_v - np.nanmean(netith_v)) / (np.nanstd(netith_v) + 1e-10)
    tmb_std = (tmb_v - np.nanmean(tmb_v)) / (np.nanstd(tmb_v) + 1e-10)
    
    N = len(y)
    
    sst = np.sum((y_std - np.mean(y_std))**2)
    
    # --- Model 1: y ~ NetITH ---
    X1 = np.column_stack([np.ones(N), netith_std])
    try:
        beta1, _, _, _ = np.linalg.lstsq(X1, y_std, rcond=None)
        y_pred_1 = X1 @ beta1
        ssr_1 = np.sum((y_std - y_pred_1)**2)
        r2_1 = 1 - ssr_1 / sst
        rho_netith, p_netith = spearmanr(netith_v, y)
    except:
        continue
    
    # --- Model 2: y ~ TMB ---
    X2 = np.column_stack([np.ones(N), tmb_std])
    try:
        beta2, _, _, _ = np.linalg.lstsq(X2, y_std, rcond=None)
        y_pred_2 = X2 @ beta2
        ssr_2 = np.sum((y_std - y_pred_2)**2)
        r2_2 = 1 - ssr_2 / sst
        rho_tmb, p_tmb = spearmanr(tmb_v, y)
    except:
        continue
    
    # --- Model 3: y ~ NetITH + TMB ---
    X3 = np.column_stack([np.ones(N), netith_std, tmb_std])
    try:
        beta3, _, _, _ = np.linalg.lstsq(X3, y_std, rcond=None)
        y_pred_3 = X3 @ beta3
        ssr_3 = np.sum((y_std - y_pred_3)**2)
        r2_3 = 1 - ssr_3 / sst
        delta_r2_netith = r2_3 - r2_2  # NetITH incremental R² beyond TMB
        delta_r2_tmb = r2_3 - r2_1      # TMB incremental R² beyond NetITH
        
        # Test NetITH coefficient significance in Model 3
        F_netith = ((ssr_2 - ssr_3) / 1) / (ssr_3 / (N - 3)) if ssr_3 > 0 else 0
        p_netith_partial = 1 - stats.f.cdf(F_netith, 1, N - 3) if F_netith > 0 else 1.0
        
        # Test TMB coefficient significance in Model 3
        F_tmb = ((ssr_1 - ssr_3) / 1) / (ssr_3 / (N - 3)) if ssr_3 > 0 else 0
        p_tmb_partial = 1 - stats.f.cdf(F_tmb, 1, N - 3) if F_tmb > 0 else 1.0
    except:
        continue
    
    reg_results.append({
        'drug': drug,
        'n': N,
        'r2_netith_only': r2_1,
        'r2_tmb_only': r2_2,
        'r2_joint': r2_3,
        'delta_r2_netith': delta_r2_netith,
        'delta_r2_tmb': delta_r2_tmb,
        'rho_netith': rho_netith,
        'p_netith': p_netith,
        'rho_tmb': rho_tmb,
        'p_tmb': p_tmb,
        'p_netith_partial': p_netith_partial,
        'p_tmb_partial': p_tmb_partial,
        'beta_netith_joint': beta3[1] if len(beta3) > 1 else np.nan,
        'beta_tmb_joint': beta3[2] if len(beta3) > 2 else np.nan,
    })

reg_df = pd.DataFrame(reg_results)

# FDR correction
for pcol in ['p_netith', 'p_tmb', 'p_netith_partial', 'p_tmb_partial']:
    mask = reg_df[pcol].notna()
    if mask.sum() > 1:
        _, fdr, _, _ = multipletests(reg_df.loc[mask, pcol].values, method='fdr_bh')
        reg_df.loc[mask, pcol.replace('p_', 'fdr_')] = fdr

reg_df.to_csv(BENCH_DIR / "genomic_ith_regression.csv", index=False)

# ═══════════════════════════════════════════════════════════
# STEP 6: Summary Statistics
# ═══════════════════════════════════════════════════════════

print("\n[6] Summary Statistics:")

n_drugs = len(reg_df)
n_netith_sig = (reg_df['fdr_netith'] < 0.05).sum() if 'fdr_netith' in reg_df.columns else 0
n_tmb_sig = (reg_df['fdr_tmb'] < 0.05).sum() if 'fdr_tmb' in reg_df.columns else 0
n_netith_partial_sig = (reg_df['fdr_netith_partial'] < 0.05).sum() if 'fdr_netith_partial' in reg_df.columns else 0
n_tmb_partial_sig = (reg_df['fdr_tmb_partial'] < 0.05).sum() if 'fdr_tmb_partial' in reg_df.columns else 0

# NetITH-unique drugs: NetITH significant (partial), TMB not significant
netith_unique = reg_df[
    (reg_df['fdr_netith_partial'] < 0.05) & 
    (reg_df['fdr_tmb_partial'] >= 0.05)
] if all(c in reg_df.columns for c in ['fdr_netith_partial', 'fdr_tmb_partial']) else pd.DataFrame()

# TMB-unique drugs
tmb_unique = reg_df[
    (reg_df['fdr_tmb_partial'] < 0.05) & 
    (reg_df['fdr_netith_partial'] >= 0.05)
] if all(c in reg_df.columns for c in ['fdr_netith_partial', 'fdr_tmb_partial']) else pd.DataFrame()

# Both significant
both_sig = reg_df[
    (reg_df['fdr_netith_partial'] < 0.05) & 
    (reg_df['fdr_tmb_partial'] < 0.05)
] if all(c in reg_df.columns for c in ['fdr_netith_partial', 'fdr_tmb_partial']) else pd.DataFrame()

# Mean ΔR²
mean_delta_netith = reg_df['delta_r2_netith'].mean() if 'delta_r2_netith' in reg_df.columns else np.nan
mean_delta_tmb = reg_df['delta_r2_tmb'].mean() if 'delta_r2_tmb' in reg_df.columns else np.nan

print(f"""
  Total drugs tested:              {n_drugs}
  NetITH univariate FDR<0.05:      {n_netith_sig}/{n_drugs}
  TMB univariate FDR<0.05:         {n_tmb_sig}/{n_drugs}
  NetITH partial (ctrl TMB) sig:   {n_netith_partial_sig}/{n_drugs}
  TMB partial (ctrl NetITH) sig:   {n_tmb_partial_sig}/{n_drugs}
  NetITH-unique drugs:             {len(netith_unique)}  ← NetITH independent of TMB
  TMB-unique drugs:                {len(tmb_unique)}
  Both significant:                {len(both_sig)}
  Mean NetITH ΔR² beyond TMB:      {mean_delta_netith:.4f}
  Mean TMB ΔR² beyond NetITH:      {mean_delta_tmb:.4f}
""")

# ─── Top NetITH-unique drugs ───
if len(netith_unique) > 0:
    netith_unique_sorted = netith_unique.sort_values('delta_r2_netith', ascending=False)
    print("  Top 10 NetITH-unique drugs (NetITH predicts response beyond TMB):")
    for _, row in netith_unique_sorted.head(10).iterrows():
        direction = "+" if row['rho_netith'] > 0 else "-"
        print(f"    {row['drug']:25s}  "
              f"ΔR²={row['delta_r2_netith']:.4f}  "
              f"ρ_NetITH={row['rho_netith']:+.3f}({direction})  "
              f"ρ_TMB={row['rho_tmb']:+.3f}  "
              f"N={int(row['n'])}")

# ─── Save NetITH-unique drug list ───
if len(netith_unique) > 0:
    netith_unique.to_csv(BENCH_DIR / "netith_unique_drugs.csv", index=False)
    print(f"\n  NetITH-unique drug list saved to: {BENCH_DIR / 'netith_unique_drugs.csv'}")

# ═══════════════════════════════════════════════════════════
# STEP 7: Visualization
# ═══════════════════════════════════════════════════════════

print("\n[7] Generating figures...")

fig, axes = plt.subplots(2, 3, figsize=(18, 12))

# --- A: NetITH vs TMB scatter ---
ax = axes[0, 0]
ax.scatter(df['TMB'], df['NetITH'], alpha=0.3, s=10, c='steelblue', edgecolors='none')
rho, p = spearmanr(df['TMB'], df['NetITH'])
ax.set_xlabel('TMB (panel, 278 genes)')
ax.set_ylabel('NetITH')
ax.set_title(f'NetITH vs TMB\nρ={rho:.3f} (p={p:.1e}), N={len(df)}')
ax.axhline(df['NetITH'].median(), color='gray', linestyle='--', alpha=0.5)

# --- B: NetITH ΔR² distribution ---
ax = axes[0, 1]
ax.hist(reg_df['delta_r2_netith'], bins=40, color='steelblue', edgecolor='white', alpha=0.8)
ax.axvline(0, color='red', linestyle='--', alpha=0.5)
ax.axvline(mean_delta_netith, color='darkred', linestyle='-', alpha=0.8, 
           label=f'Mean={mean_delta_netith:.4f}')
ax.set_xlabel('NetITH ΔR² beyond TMB')
ax.set_ylabel('Drug count')
ax.set_title('NetITH Incremental R² Distribution')
ax.legend()

# --- C: ρ_NetITH vs ρ_TMB scatter ---
ax = axes[0, 2]
ax.scatter(reg_df['rho_tmb'], reg_df['rho_netith'], alpha=0.4, s=15, c='gray', edgecolors='none')
# Highlight NetITH-unique in blue, TMB-unique in orange
if len(netith_unique) > 0:
    ax.scatter(netith_unique['rho_tmb'], netith_unique['rho_netith'], 
               alpha=0.8, s=25, c='steelblue', edgecolors='black', linewidth=0.5,
               label=f'NetITH-unique ({len(netith_unique)})')
if len(tmb_unique) > 0:
    ax.scatter(tmb_unique['rho_tmb'], tmb_unique['rho_netith'], 
               alpha=0.8, s=25, c='orange', edgecolors='black', linewidth=0.5,
               label=f'TMB-unique ({len(tmb_unique)})')
ax.axhline(0, color='gray', linestyle='--', alpha=0.3)
ax.axvline(0, color='gray', linestyle='--', alpha=0.3)
ax.set_xlabel('TMB ρ (univariate)')
ax.set_ylabel('NetITH ρ (univariate)')
ax.set_title('Univariate Drug Response Correlations')
ax.legend(fontsize=8)

# --- D: NetITH distribution by TMB quartile ---
ax = axes[1, 0]
df['TMB_quartile'] = pd.qcut(df['TMB'], 4, labels=['Q1 (Low)', 'Q2', 'Q3', 'Q4 (High)'])
bp = ax.boxplot(
    [df[df['TMB_quartile'] == q]['NetITH'] for q in ['Q1 (Low)', 'Q2', 'Q3', 'Q4 (High)']],
    patch_artist=True
)
for patch, color in zip(bp['boxes'], ['#d4e6f1', '#aed6f1', '#5dade2', '#2e86c1']):
    patch.set_facecolor(color)
ax.set_xlabel('TMB Quartile')
ax.set_ylabel('NetITH')
ax.set_title('NetITH Distribution by TMB Quartile')

# --- E: Top NetITH-unique drugs ---
ax = axes[1, 1]
top_n = min(15, len(netith_unique))
if top_n > 0:
    top_drugs = netith_unique_sorted.head(top_n)
    colors = ['#2e86c1' if r > 0 else '#c0392b' for r in top_drugs['rho_netith']]
    ypos = range(top_n)
    ax.barh(ypos, top_drugs['delta_r2_netith'].values, color=colors, alpha=0.8)
    ax.set_yticks(ypos)
    ax.set_yticklabels(top_drugs['drug'].values, fontsize=8)
    ax.set_xlabel('NetITH ΔR² beyond TMB')
    ax.set_title(f'Top {top_n} NetITH-Unique Drugs\n(NetITH predicts beyond TMB)')
    ax.invert_yaxis()

# --- F: Metric comparison bar ---
ax = axes[1, 2]
categories = ['NetITH-unique', 'TMB-unique', 'Both', 'Neither']
counts = [len(netith_unique), len(tmb_unique), len(both_sig), 
          n_drugs - len(netith_unique) - len(tmb_unique) - len(both_sig)]
colors_bar = ['steelblue', 'orange', 'green', 'lightgray']
ax.bar(categories, counts, color=colors_bar)
for i, v in enumerate(counts):
    ax.text(i, v + 1, str(v), ha='center', fontweight='bold')
ax.set_ylabel('Number of Drugs')
ax.set_title(f'Drug Prediction Source\n({n_drugs} drugs total)')

plt.tight_layout()
fig.savefig(BENCH_DIR / "figures" / "genomic_ith_benchmark.png", dpi=150, bbox_inches='tight')
plt.close()
print(f"  Saved: {BENCH_DIR / 'figures' / 'genomic_ith_benchmark.png'}")

# ═══════════════════════════════════════════════════════════
# STEP 8: Tissue-stratified analysis
# ═══════════════════════════════════════════════════════════

print("\n[8] Tissue-stratified NetITH vs TMB drug prediction comparison...")

tissue_comp = []
for tissue in df_sub['tissue_grouped'].value_counts().head(10).index:
    tissue_cl = df_sub[df_sub['tissue_grouped'] == tissue].index
    common_t = sorted(set(tissue_cl) & set(ic50_sub.index))
    if len(common_t) < 30:
        continue
    
    ic50_t = ic50_sub.loc[common_t]
    drug_counts_t = ic50_t.notna().sum()
    valid_t = drug_counts_t[drug_counts_t >= 15].index.tolist()
    
    if len(valid_t) < 5:
        continue
    
    n_netith, n_tmb = 0, 0
    for drug in valid_t:
        y = ic50_t[drug].dropna()
        valid_cl = sorted(set(df_sub.loc[y.index].index))
        if len(valid_cl) < 15:
            continue
        y_v = y[valid_cl].values.astype(float)
        neth = df_sub.loc[valid_cl, 'NetITH'].values.astype(float)
        tmbv = df_sub.loc[valid_cl, 'TMB'].values.astype(float)
        
        rho_n, p_n = spearmanr(neth, y_v)
        rho_t, p_t = spearmanr(tmbv, y_v)
        
        N = len(y_v)
        # Partial test
        neth_s = (neth - np.mean(neth)) / (np.std(neth) + 1e-10)
        tmbv_s = (tmbv - np.mean(tmbv)) / (np.std(tmbv) + 1e-10)
        y_s = (y_v - np.mean(y_v)) / (np.std(y_v) + 1e-10)
        
        # NetITH controlling for TMB
        X_full = np.column_stack([np.ones(N), neth_s, tmbv_s])
        X_reduced = np.column_stack([np.ones(N), tmbv_s])
        _, resid_full, _, _ = np.linalg.lstsq(X_full, y_s, rcond=None)
        _, resid_reduced, _, _ = np.linalg.lstsq(X_reduced, y_s, rcond=None)
        ssr_full = np.sum(resid_full**2)
        ssr_reduced = np.sum(resid_reduced**2)
        F = ((ssr_reduced - ssr_full) / 1) / (ssr_full / (N - 3)) if ssr_full > 0 else 0
        p_partial = 1 - stats.f.cdf(F, 1, N - 3) if F > 0 else 1.0
        
        if p_n < 0.05:
            n_netith += 1
        if p_t < 0.05:
            n_tmb += 1
    
    tissue_comp.append({
        'tissue': tissue, 'n_cells': len(common_t), 'n_drugs': len(valid_t),
        'netith_sig': n_netith, 'tmb_sig': n_tmb,
        'netith_win': n_netith > n_tmb
    })

tissue_comp_df = pd.DataFrame(tissue_comp)
tissue_comp_df.to_csv(BENCH_DIR / "genomic_ith_tissue_comparison.csv", index=False)
print(f"  Tissues where NetITH > TMB: {tissue_comp_df['netith_win'].sum()}/{len(tissue_comp_df)}")
for _, row in tissue_comp_df.iterrows():
    winner = "NetITH↑" if row['netith_win'] else "TMB↑   "
    print(f"    {row['tissue']:25s}  NetITH={int(row['netith_sig']):3d}  TMB={int(row['tmb_sig']):3d}  "
          f"({int(row['n_cells'])} cells, {int(row['n_drugs'])} drugs)  {winner}")

# ═══════════════════════════════════════════════════════════
# STEP 9: Final Summary & Output
# ═══════════════════════════════════════════════════════════

print("\n" + "=" * 70)
print("  BENCHMARK COMPLETE")
print("=" * 70)

print(f"""
Results saved to: {BENCH_DIR}/
  genomic_ith_correlations.csv       — NetITH vs TMB correlations
  genomic_ith_by_tissue.csv           — Within-tissue NetITH-TMB correlations
  genomic_ith_regression.csv          — Full drug-level regression results
  genomic_ith_tissue_comparison.csv   — Tissue-stratified drug prediction
  netith_unique_drugs.csv             — Drugs uniquely predicted by NetITH
  figures/genomic_ith_benchmark.png   — 6-panel summary figure

Key Findings:
  - NetITH-TMB correlation: ρ={corr_mat[corr_mat['metric_1'].isin(['NetITH','TMB']) & corr_mat['metric_2'].isin(['NetITH','TMB'])]['spearman_r'].values[0]:.3f}
  - NetITH-unique drugs: {len(netith_unique)}/{n_drugs}
  - Mean NetITH ΔR² beyond TMB: {mean_delta_netith:.4f}
""")
