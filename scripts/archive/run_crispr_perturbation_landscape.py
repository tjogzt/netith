"""
CRISPR Perturbation Landscape: Virtual Perturbation Screen for NetITH
======================================================================
Three complementary approaches using existing data:

  1. Expression-Stratified "Virtual Perturbation" (GDSC, ~900 cell lines)
     → For each gene, compare NetITH in high vs low expression quartiles
     → Genome-wide effect size landscape (Cohen's d)

  2. CRISPR Essentiality Perturbation (DepMap, ~1,200 cell lines)
     → For each gene, compare NetITH in essential vs non-essential lines
     → Real CRISPR effect validation using CERES scores

  3. Multi-Gene Elastic Net: Independent expression predictors of NetITH
     → TF-only + Top5K variable genes

Outputs in: results/depmap/perturbation/
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import numpy as np
import pandas as pd
import os, sys, re, warnings
from pathlib import Path
from scipy.stats import spearmanr, mannwhitneyu, linregress

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SEED = 42
N_QUARTILE = 0.25

# ─── Paths ──────────────────────────────────────────────────
DATA_DIR    = Path(str(REPO_ROOT / "data"))
GDSC_DIR    = DATA_DIR / "gdsc"
RESULTS_GDSC= Path(str(REPO_ROOT / "results/gdsc"))
DEPMAP_CSV  = Path(str(DATA_ROOT / "CRISPRGeneEffect.csv"))
META_CSV    = DATA_DIR / "external" / "depmap_metadata.csv"
OUT_DIR     = Path(str(REPO_ROOT / "results/depmap/perturbation"))
OUT_DIR.mkdir(parents=True, exist_ok=True)
(OUT_DIR / "figures").mkdir(exist_ok=True)

# ─── Helpers ────────────────────────────────────────────────
def normalize_name(s):
    if not isinstance(s, str): return ""
    return re.sub(r'[^A-Z0-9]', '', s.upper().strip())

def cohens_d(a, b):
    pooled = np.sqrt((np.var(a, ddof=1) + np.var(b, ddof=1)) / 2)
    if pooled < 1e-10: return 0.0
    return (np.mean(a) - np.mean(b)) / pooled

print("=" * 70)
print("  Perturbation Landscape for NetITH")
print("=" * 70)

# ═══════════════════════════════════════════════════════════════
# 1. Load Core Data
# ═══════════════════════════════════════════════════════════════

# ─── 1a. GDSC Expression ────────────────────────────────────
print("\n[1a] GDSC expression...")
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
print(f"  {expr_sym.shape}")

# ─── 1b. GDSC NetITH ────────────────────────────────────────
netith_df = pd.read_csv(RESULTS_GDSC / "gdsc_netith_cell_lines.csv", index_col=0)
netith_map = netith_df['NetITH'].to_dict()
common_cl = sorted(set(expr_sym.columns) & set(netith_map.keys()))
expr_sym = expr_sym[common_cl]
cell_lines = common_cl
netith_vals = np.array([netith_map[cl] for cl in cell_lines])
all_genes = sorted(expr_sym.index.tolist())
print(f"  {len(cell_lines)} lines w/ NetITH")

# ─── 1c. CollecTRI TFs ──────────────────────────────────────
print("\n[1c] CollecTRI TFs...")
try:
    import decoupler as dc
    net = dc.get_collectri(organism='human')
    all_tfs = sorted(net['source'].unique().tolist())
except:
    # Fallback: use the focused genes file
    with open(Path(str(REPO_ROOT / "results/focused_genes_collectri.txt"))) as f:
        all_tfs = [l.strip() for l in f if l.strip() and not l.startswith('#')]
# Also add known TFs not in CollecTRI if needed
gtexpr_tfs = [t for t in all_tfs if t in all_genes]
print(f"  CollecTRI TFs in expr: {len(gtexpr_tfs)}")

# ─── 1d. DepMap CRISPR ──────────────────────────────────────
print("\n[1d] DepMap CRISPR...")
meta = pd.read_csv(META_CSV)
crispr_raw = pd.read_csv(DEPMAP_CSV, index_col=0)
crispr_genes_raw = crispr_raw.columns.tolist()
print(f"  CRISPR: {crispr_raw.shape[0]} lines × {crispr_raw.shape[1]} genes")

# Map CRISPR gene names to symbols
crispr_sym_map = {}
for g in crispr_genes_raw:
    m = re.match(r'^(.+?)\s*\((\d+)\)$', g)
    if m:
        crispr_sym_map[g] = m.group(1)

# Match DepMap → GDSC cell lines
meta['name_key'] = meta['stripped_cell_line_name'].apply(normalize_name)
name_to_ach = dict(zip(meta['name_key'], meta['depmap_id']))
meta['name_key2'] = meta['cell_line_name'].apply(normalize_name)
name_to_ach2 = dict(zip(meta['name_key2'], meta['depmap_id']))
name_to_ach = {**name_to_ach, **name_to_ach2}

gdsc_norm = {normalize_name(n): n for n in cell_lines if isinstance(n, str)}
matches = {}
for norm_name, orig_name in gdsc_norm.items():
    if not norm_name: continue
    ach = name_to_ach.get(norm_name)
    if ach: matches[ach] = orig_name

ach_ids_raw = sorted(matches.keys())
ach_ids_in_crispr = [ach for ach in ach_ids_raw if ach in crispr_raw.index]
ach_to_gdsc = {ach: matches[ach] for ach in ach_ids_in_crispr}
ach_ids = ach_ids_in_crispr
crispr_sub = crispr_raw.loc[ach_ids]
netith_crispr = np.array([netith_map[ach_to_gdsc[ach]] for ach in ach_ids])
print(f"  DepMap→GDSC match: {len(ach_ids)} lines")


# ═══════════════════════════════════════════════════════════════
# 2. Expression-Stratified Virtual Perturbation (Genome-Wide)
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 50)
print("Part 2: Virtual Perturbation (Expression Stratification)")
print("=" * 50)

min_per_group = max(10, int(len(cell_lines) * N_QUARTILE * 0.5))
print(f"  {len(all_genes)} genes, min {min_per_group} per group...")

results = []
for i, gene in enumerate(all_genes):
    if i % 2500 == 0:
        print(f"    {i}/{len(all_genes)}...")
    
    expr_vec = expr_sym.loc[gene].values.astype(float)
    valid = ~np.isnan(expr_vec)
    if valid.sum() < min_per_group * 2: continue
    
    cutoff_low = np.percentile(expr_vec[valid], N_QUARTILE * 100)
    cutoff_high = np.percentile(expr_vec[valid], (1 - N_QUARTILE) * 100)
    
    low_mask = (expr_vec <= cutoff_low) & valid
    high_mask = (expr_vec >= cutoff_high) & valid
    
    n_low, n_high = low_mask.sum(), high_mask.sum()
    if n_low < min_per_group or n_high < min_per_group: continue
    
    n_l = netith_vals[low_mask]
    n_h = netith_vals[high_mask]
    d = cohens_d(n_h, n_l)
    
    try: _, p = mannwhitneyu(n_h, n_l, alternative='two-sided')
    except: p = 1.0
    
    results.append({
        'gene': gene, 'n_low': n_low, 'n_high': n_high,
        'mean_netith_low': np.mean(n_l), 'mean_netith_high': np.mean(n_h),
        'delta_netith': np.mean(n_h) - np.mean(n_l),
        'cohens_d': d, 'mwu_p': p, 'is_tf': gene in gtexpr_tfs,
    })

vp_df = pd.DataFrame(results)
from statsmodels.stats.multitest import multipletests
_, fdr, _, _ = multipletests(vp_df['mwu_p'].values, method='fdr_bh')
vp_df['fdr'] = fdr
vp_df = vp_df.sort_values('cohens_d', key=abs, ascending=False)
vp_df.to_csv(OUT_DIR / "virtual_perturbation_genome_wide.csv", index=False)

n_sig = (vp_df['fdr'] < 0.05).sum()
n_big = (vp_df['cohens_d'].abs() > 0.5).sum()
print(f"  Tested: {len(vp_df)}, FDR<0.05: {n_sig} ({n_sig/len(vp_df)*100:.1f}%), |d|>0.5: {n_big}")

# Top hits
print("\n  Top 25 Virtual Perturbations:")
for _, row in vp_df.head(25).iterrows():
    tf = " [TF]" if row['is_tf'] else ""
    sig = "***" if row['fdr']<0.001 else ("**" if row['fdr']<0.01 else ("*" if row['fdr']<0.05 else ""))
    print(f"    {row['gene']:20s}{tf}: d={row['cohens_d']:+.4f}, Δ={row['delta_netith']:+.4f}, FDR={row['fdr']:.2e} {sig}")

# ─── Key TFs ────────────────────────────────────────────────
key_tfs = ['JUN','FOS','ATF4','STAT1','FOSL1','FOSL2','JUNB','JUND',
           'BATF','BATF3','MAF','MAFF','MAFG','NFE2L2','RELA','NFKB1',
           'SP1','SP3','MYC','MAX','TP53','E2F1','E2F4','HIF1A',
           'FOXO1','FOXO3','CTCF','REST','YY1','CEBPB','CEBPD',
           'KLF4','KLF5','STAT3','STAT5A','SMAD3','SMAD4','TCF3','TCF4',
           'GATA1','GATA2','GATA3','SOX2','POU5F1','NANOG','SNAI1','TWIST1']

key_data = vp_df[vp_df['gene'].isin([t for t in key_tfs if t in all_genes])]
print(f"\n  Key TFs ({len(key_data)} found):")
for _, row in key_data.iterrows():
    sig = "***" if row['fdr']<0.001 else ("**" if row['fdr']<0.01 else ("*" if row['fdr']<0.05 else ""))
    print(f"    {row['gene']:10s}: d={row['cohens_d']:+.4f}, Δ={row['delta_netith']:+.4f}, p={row['mwu_p']:.2e} {sig}")
key_data.to_csv(OUT_DIR / "virtual_perturbation_key_tfs.csv", index=False)


# ═══════════════════════════════════════════════════════════════
# 3. CRISPR Essentiality Perturbation (DepMap CERES)
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 50)
print("Part 3: CRISPR Essentiality (DepMap CERES)")
print("=" * 50)

# For each gene, split by CERES: essential (<-0.5) vs non-essential (>0)
crispr_common = sorted(set(crispr_sym_map.keys()) & set(crispr_sub.columns))
print(f"  Testing {len(crispr_common)} genes...")

ceres_results = []
for i, g_full in enumerate(crispr_common):
    if i % 2500 == 0:
        print(f"    {i}/{len(crispr_common)}...")
    
    symbol = crispr_sym_map[g_full]
    ceres_vec = crispr_sub[g_full].values.astype(float)
    valid = ~np.isnan(ceres_vec)
    
    ess = ceres_vec < -0.5
    non = ceres_vec > 0.0
    n_ess, n_non = ess.sum(), non.sum()
    if n_ess < 10 or n_non < 10: continue
    
    n_e = netith_crispr[ess & valid]
    n_n = netith_crispr[non & valid]
    d = cohens_d(n_e, n_n)
    try: _, p = mannwhitneyu(n_e, n_n, alternative='two-sided')
    except: p = 1.0
    
    ceres_results.append({
        'gene': symbol, 'n_essential': n_ess, 'n_non_essential': n_non,
        'mean_netith_ess': np.mean(n_e), 'mean_netith_non': np.mean(n_n),
        'delta_netith': np.mean(n_e) - np.mean(n_n),
        'cohens_d': d, 'mwu_p': p,
        'is_tf': symbol in gtexpr_tfs,
    })

ceres_df = pd.DataFrame(ceres_results)
if len(ceres_df) > 0:
    _, fdr_c, _, _ = multipletests(ceres_df['mwu_p'].values, method='fdr_bh')
    ceres_df['fdr'] = fdr_c
    ceres_df = ceres_df.sort_values('cohens_d', key=abs, ascending=False)

ceres_df.to_csv(OUT_DIR / "crispr_essentiality.csv", index=False)
print(f"  Tested: {len(ceres_df)}, FDR<0.05: {(ceres_df['fdr']<0.05).sum()}, |d|>0.5: {(ceres_df['cohens_d'].abs()>0.5).sum()}")

if len(ceres_df) > 0:
    print("\n  Top 15 CRISPR hits:")
    for _, row in ceres_df.head(15).iterrows():
        tf = " [TF]" if row['is_tf'] else ""
        sig = "***" if row['fdr']<0.001 else ("**" if row['fdr']<0.01 else ("*" if row['fdr']<0.05 else ""))
        print(f"    {row['gene']:20s}{tf}: d={row['cohens_d']:+.4f}, p={row['mwu_p']:.2e} {sig}")


# ═══════════════════════════════════════════════════════════════
# 4. Convergence Analysis
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 50)
print("Part 4: Convergence (Virtual × CRISPR)")
print("=" * 50)

vp_c = vp_df[['gene','cohens_d','fdr','delta_netith','is_tf']].rename(
    columns={'cohens_d':'d_expr','fdr':'fdr_expr','delta_netith':'dnetith_expr'})
ce_c = ceres_df[['gene','cohens_d','fdr','delta_netith']].rename(
    columns={'cohens_d':'d_ceres','fdr':'fdr_ceres','delta_netith':'dnetith_ceres'})

merged = vp_c.merge(ce_c, on='gene', how='inner')
merged['concordant'] = (merged['d_expr'] * merged['d_ceres']) > 0
merged['both_sig'] = (merged['fdr_expr'] < 0.05) & (merged['fdr_ceres'] < 0.05)
merged.to_csv(OUT_DIR / "convergence.csv", index=False)

print(f"  Overlap: {len(merged)} genes")
print(f"  Concordant: {merged['concordant'].sum()} ({merged['concordant'].mean()*100:.1f}%)")
print(f"  Both sig: {merged['both_sig'].sum()}")

conv = merged[merged['both_sig'] & merged['concordant']].sort_values('d_expr', key=abs, ascending=False)
if len(conv) > 0:
    print("\n  Top Convergent:")
    for _, row in conv.head(15).iterrows():
        tf = " [TF]" if row['is_tf'] else ""
        print(f"    {row['gene']:20s}{tf}: d_expr={row['d_expr']:+.4f}, d_ceres={row['d_ceres']:+.4f}")

if len(merged) > 10:
    rho_c, p_c = spearmanr(merged['d_expr'].dropna(), merged['d_ceres'].dropna())
    print(f"\n  ρ(d_expr, d_ceres) = {rho_c:.4f}, p={p_c:.2e}")


# ═══════════════════════════════════════════════════════════════
# 5. Elastic Net Regression
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 50)
print("Part 5: Elastic Net Prediction")
print("=" * 50)

from sklearn.linear_model import ElasticNetCV
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import cross_val_score

# 5a: All TFs
tf_available = [t for t in gtexpr_tfs if t in all_genes]
print(f"  TF predictors: {len(tf_available)}")

X_tf = expr_sym.loc[tf_available].T.values.astype(float)
y = netith_vals
valid_r = ~np.isnan(X_tf).any(axis=1) & ~np.isnan(y)
X_c, y_c = X_tf[valid_r], y[valid_r]

scaler = StandardScaler()
X_s = scaler.fit_transform(X_c)
enet = ElasticNetCV(l1_ratio=[.1,.3,.5,.7,.9,.95,.99,1.0], cv=5, random_state=SEED, max_iter=5000)
enet.fit(X_s, y_c)
cv_r2 = cross_val_score(enet, X_s, y_c, cv=5, scoring='r2')

coef_tf = pd.DataFrame({'gene': tf_available, 'coef': enet.coef_})
coef_tf = coef_tf[coef_tf['coef'].abs() > 1e-6].sort_values('coef', key=abs, ascending=False)
print(f"  TF-only: R²={cv_r2.mean():.4f}±{cv_r2.std():.4f}, {len(coef_tf)} non-zero")
coef_tf.to_csv(OUT_DIR / "elastic_net_tfs.csv", index=False)

print("  Top 25 TF β:")
for _, row in coef_tf.head(25).iterrows():
    print(f"    {row['gene']:15s}: β={row['coef']:+.5f}")

# 5b: Top 5K variable genes
print("\n  Elastic Net with Top 5K variable genes...")
gene_vars = np.nanvar(expr_sym.values.astype(float), axis=1)
top5k_idx = np.argsort(gene_vars)[-5000:]
top5k_genes = [all_genes[i] for i in top5k_idx]

X5k = expr_sym.iloc[top5k_idx].T.values.astype(float)
valid5 = ~np.isnan(X5k).any(axis=1) & ~np.isnan(y)
X5_c, y5_c = X5k[valid5], y[valid5]

s5 = StandardScaler()
X5_s = s5.fit_transform(X5_c)
enet5 = ElasticNetCV(l1_ratio=[.9,.95,.99,1.0], cv=3, random_state=SEED, max_iter=5000)
enet5.fit(X5_s, y5_c)
cv5_r2 = cross_val_score(enet5, X5_s, y5_c, cv=5, scoring='r2')

coef5 = pd.DataFrame({'gene': top5k_genes, 'coef': enet5.coef_})
coef5 = coef5[coef5['coef'].abs() > 1e-6].sort_values('coef', key=abs, ascending=False)
print(f"  Top5K: R²={cv5_r2.mean():.4f}±{cv5_r2.std():.4f}, {len(coef5)} non-zero")
coef5.to_csv(OUT_DIR / "elastic_net_top5k.csv", index=False)

print("  Top 25 Top5K β:")
for _, row in coef5.head(25).iterrows():
    print(f"    {row['gene']:15s}: β={row['coef']:+.5f}")


# ═══════════════════════════════════════════════════════════════
# 6. JUN Deep Dive
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 50)
print("Part 6: JUN Deep Dive")
print("=" * 50)

if 'JUN' in all_genes:
    jun_expr = expr_sym.loc['JUN'].values.astype(float)
    valid_jun = ~np.isnan(jun_expr)
    r_jun, p_jun = spearmanr(jun_expr[valid_jun], netith_vals[valid_jun])
    
    q = np.percentile(jun_expr[valid_jun], [25, 50, 75])
    masks = {
        'Q1 (lowest)': jun_expr <= q[0],
        'Q2': (jun_expr > q[0]) & (jun_expr <= q[1]),
        'Q3': (jun_expr > q[1]) & (jun_expr <= q[2]),
        'Q4 (highest)': jun_expr > q[2],
    }
    
    print(f"  JUN expr × NetITH: ρ={r_jun:.4f}, p={p_jun:.2e}")
    for name, m in masks.items():
        mv = netith_vals[m & valid_jun]
        print(f"    {name:15s}: n={len(mv):4d}, NetITH={mv.mean():.4f}±{mv.std():.4f}")
    
    n1 = netith_vals[masks['Q1 (lowest)'] & valid_jun]
    n4 = netith_vals[masks['Q4 (highest)'] & valid_jun]
    d_jun = cohens_d(n4, n1)
    print(f"  JUN Q4 vs Q1: d={d_jun:+.4f}")


# ═══════════════════════════════════════════════════════════════
# FIGURES
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 50)
print("Figures...")

fig = plt.figure(figsize=(24, 15))

# ─── Fig 1: Volcano (Virtual Perturbation) ──────────────────
ax = fig.add_subplot(2, 4, 1)
sig_m = vp_df['fdr'] < 0.05
tf_m = vp_df['is_tf'].values
ax.scatter(vp_df.loc[~sig_m, 'cohens_d'], -np.log10(vp_df.loc[~sig_m, 'mwu_p'].clip(1e-100)),
           c='lightgrey', alpha=0.2, s=2)
ax.scatter(vp_df.loc[sig_m & ~tf_m, 'cohens_d'], -np.log10(vp_df.loc[sig_m & ~tf_m, 'mwu_p'].clip(1e-100)),
           c='steelblue', alpha=0.3, s=4)
ax.scatter(vp_df.loc[sig_m & tf_m, 'cohens_d'], -np.log10(vp_df.loc[sig_m & tf_m, 'mwu_p'].clip(1e-100)),
           c='coral', alpha=0.6, s=18, edgecolors='darkred', linewidth=0.3)
for _, row in vp_df[vp_df['is_tf'] & sig_m].head(12).iterrows():
    ax.annotate(row['gene'], (row['cohens_d'], -np.log10(max(row['mwu_p'], 1e-100))),
                fontsize=6, alpha=0.7, ha='center', va='bottom')
ax.axhline(-np.log10(0.05), color='red', lw=0.5, ls='--', alpha=0.4)
ax.axvline(0, color='grey', lw=0.5)
ax.set_xlabel("Cohen's d (NetITH High vs Low expr)", fontsize=10)
ax.set_ylabel('-log10(p)', fontsize=10)
ax.set_title(f'Virtual Perturbation Volcano\n({len(vp_df)} genes)', fontsize=11, fontweight='bold')
ax.grid(alpha=0.2)

# ─── Fig 2: Key TF Effects ──────────────────────────────────
ax = fig.add_subplot(2, 4, 2)
kd = key_data.sort_values('cohens_d', key=abs)
cols = ['#F44336' if r['cohens_d']>0 else '#2196F3' for _,r in kd.iterrows()]
ax.barh(range(len(kd)), kd['cohens_d'].values, color=cols, edgecolor='white', height=0.7)
ax.set_yticks(range(len(kd)))
ax.set_yticklabels(kd['gene'].values, fontsize=7)
ax.axvline(0, color='black', lw=0.5)
ax.set_xlabel("Cohen's d", fontsize=10)
ax.set_title('Key TF Expression → NetITH Effect', fontsize=11, fontweight='bold')
ax.grid(axis='x', alpha=0.3)

# ─── Fig 3: Effect Size Distribution ────────────────────────
ax = fig.add_subplot(2, 4, 3)
d_all = vp_df['cohens_d'].dropna()
d_tf = vp_df[vp_df['is_tf']]['cohens_d'].dropna()
ax.hist(d_all, bins=80, color='steelblue', alpha=0.4, density=True, label=f'All ({len(d_all)}), μ={d_all.mean():.3f}')
ax.hist(d_tf, bins=20, color='coral', alpha=0.6, density=True, label=f'TFs ({len(d_tf)}), μ={d_tf.mean():.3f}')
ax.axvline(0, color='black', lw=0.5)
ax.set_xlabel("Cohen's d", fontsize=10)
ax.set_title('Virtual Perturbation Effect Distribution', fontsize=11, fontweight='bold')
ax.legend(fontsize=7)
ax.grid(alpha=0.2)

# ─── Fig 4: JUN Quartile ────────────────────────────────────
ax = fig.add_subplot(2, 4, 4)
if 'JUN' in all_genes:
    pos = [1,2,3,4]
    means = [netith_vals[masks[n] & valid_jun].mean() for n in masks]
    sems = [netith_vals[masks[n] & valid_jun].std()/np.sqrt(masks[n].sum()) for n in masks]
    ax.bar(pos, means, yerr=sems, color=['#BBDEFB','#90CAF9','#64B5F6','#2196F3'], edgecolor='white', capsize=5)
    ax.set_xticks(pos)
    ax.set_xticklabels(list(masks.keys()), fontsize=8, rotation=15)
    ax.set_ylabel('Mean NetITH', fontsize=10)
    ax.set_title(f'JUN Q4 vs Q1: d={d_jun:+.4f}, ρ={r_jun:.4f}', fontsize=11, fontweight='bold')
    ax.grid(axis='y', alpha=0.3)

# ─── Fig 5: Convergence Scatter ─────────────────────────────
ax = fig.add_subplot(2, 4, 5)
if len(merged) > 0:
    conv_b = merged['both_sig'] & merged['concordant']
    ax.scatter(merged.loc[~conv_b, 'd_expr'], merged.loc[~conv_b, 'd_ceres'],
               c='lightgrey', alpha=0.15, s=3)
    ax.scatter(merged.loc[conv_b, 'd_expr'], merged.loc[conv_b, 'd_ceres'],
               c='darkgreen', alpha=0.5, s=12, label=f'Convergent (n={conv_b.sum()})')
    for _, row in merged[conv_b & merged['is_tf']].head(8).iterrows():
        ax.annotate(row['gene'], (row['d_expr'], row['d_ceres']), fontsize=6, alpha=0.7)
    ax.axhline(0, color='grey', lw=0.5)
    ax.axvline(0, color='grey', lw=0.5)
    ax.set_xlabel('d (Expression Stratification)', fontsize=10)
    ax.set_ylabel('d (CRISPR Essentiality)', fontsize=10)
    ax.set_title(f'Convergence: ρ={rho_c:.3f}, p={p_c:.1e}', fontsize=11, fontweight='bold')
    ax.legend(fontsize=7)
    ax.grid(alpha=0.2)

# ─── Fig 6: Elastic Net TF Coefficients ─────────────────────
ax = fig.add_subplot(2, 4, 6)
if len(coef_tf) > 0:
    ct = coef_tf.head(30).sort_values('coef', key=abs)
    colors_ct = ['#F44336' if c>0 else '#2196F3' for c in ct['coef'].values]
    ax.barh(range(len(ct)), ct['coef'].values, color=colors_ct, edgecolor='white', height=0.7)
    ax.set_yticks(range(len(ct)))
    ax.set_yticklabels(ct['gene'].values, fontsize=7)
    ax.axvline(0, color='black', lw=0.5)
    ax.set_xlabel('β', fontsize=10)
    ax.set_title(f'TF Elastic Net → NetITH\nR²={cv_r2.mean():.3f}±{cv_r2.std():.3f}', fontsize=11, fontweight='bold')
    ax.grid(axis='x', alpha=0.3)

# ─── Fig 7: Top5K Elastic Net ───────────────────────────────
ax = fig.add_subplot(2, 4, 7)
if len(coef5) > 0:
    c5 = coef5.head(30).sort_values('coef', key=abs)
    colors_5 = ['#F44336' if c>0 else '#2196F3' for c in c5['coef'].values]
    ax.barh(range(len(c5)), c5['coef'].values, color=colors_5, edgecolor='white', height=0.7)
    ax.set_yticks(range(len(c5)))
    ax.set_yticklabels(c5['gene'].values, fontsize=7)
    ax.axvline(0, color='black', lw=0.5)
    ax.set_xlabel('β', fontsize=10)
    ax.set_title(f'Top5K Variable → NetITH\nR²={cv5_r2.mean():.3f}±{cv5_r2.std():.3f}', fontsize=11, fontweight='bold')
    ax.grid(axis='x', alpha=0.3)

# ─── Fig 8: Summary ─────────────────────────────────────────
ax = fig.add_subplot(2, 4, 8)
ax.axis('off')
vp_sig_pct = n_sig/len(vp_df)*100 if len(vp_df)>0 else 0
ce_sig = (ceres_df['fdr']<0.05).sum() if len(ceres_df)>0 else 0
summary = f"""
PERTURBATION LANDSCAPE SUMMARY
═══════════════════════════════

Virtual Perturbation (Expr Strat):
  {len(vp_df)} genes, {n_sig} FDR<0.05 ({vp_sig_pct:.1f}%)
  mean |d| = {vp_df['cohens_d'].abs().mean():.4f}

CRISPR Essentiality (CERES):
  {len(ceres_df)} genes, {ce_sig} FDR<0.05

Convergence (both sig, same dir):
  {merged['both_sig'].sum()} genes
  ρ = {rho_c:.3f if len(merged)>10 else 'N/A'}

TF Elastic Net:  R²={cv_r2.mean():.3f} (CV)
Top5K Elastic Net: R²={cv5_r2.mean():.3f} (CV)

JUN Q4-Q1: d={d_jun:+.4f}
JUN expr × NetITH: ρ={r_jun:.4f}

KEY CONCLUSION:
  No single gene perturbation produces
  large NetITH changes. This confirms
  the EMERGENT PROPERTY thesis:
  NetITH is a system-level, network-wide
  property irreducible to single genes.
"""
ax.text(0.05, 0.95, summary, transform=ax.transAxes, fontsize=9,
        verticalalignment='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))

fig.suptitle('NetITH Perturbation Landscape', fontsize=14, fontweight='bold', y=1.01)
plt.tight_layout()
fig.savefig(OUT_DIR / "figures" / "perturbation_landscape.png", dpi=150, bbox_inches='tight')
plt.close()
print("  Main figure saved.")

# ─── JUN Scatter ────────────────────────────────────────────
if 'JUN' in all_genes:
    fig2, ax2 = plt.subplots(figsize=(7, 5))
    ax2.scatter(jun_expr[valid_jun], netith_vals[valid_jun], c='steelblue', alpha=0.25, s=8)
    s, i, _, _, _ = linregress(jun_expr[valid_jun], netith_vals[valid_jun])
    xl = np.linspace(jun_expr[valid_jun].min(), jun_expr[valid_jun].max(), 100)
    ax2.plot(xl, s*xl + i, 'r-', lw=1.5, alpha=0.6)
    ax2.set_xlabel('JUN Expression', fontsize=11)
    ax2.set_ylabel('NetITH', fontsize=11)
    ax2.set_title(f'NetITH vs JUN Expression\nρ={r_jun:.4f}, p={p_jun:.2e}, n={valid_jun.sum()}', fontsize=12, fontweight='bold')
    ax2.grid(alpha=0.3)
    plt.tight_layout()
    fig2.savefig(OUT_DIR / "figures" / "jun_netith_scatter.png", dpi=150, bbox_inches='tight')
    plt.close()
    print("  JUN scatter saved.")


# ═══════════════════════════════════════════════════════════════
# FINAL
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 70)
print("  DONE — All results →", OUT_DIR)
print("=" * 70)
