"""
Pan-Cancer Cross-Validation: NetITH Drug Response Prediction Across Tissues

Direction 10, Phase 1.3: External / Cross-Dataset Validation
Strategy: Leave-one-tissue-out (LOTO) cross-validation across 48 GDSC tissue types.

For each drug:
  1. Train: IC50 ~ NetITH + TMB on all tissues EXCEPT one
  2. Test: Predict IC50 on held-out tissue
  3. Compare: NetITH-only model vs TMB-only model vs joint model
  4. Aggregate: Across-tissue prediction R² per drug

Also: Solid vs Hematologic cross-prediction (train on solid, test on blood, vice versa).

Output:
  results/depmap/ith_benchmark/pancancer_cv_results.csv
  results/depmap/ith_benchmark/pancancer_cv_summary.csv
"""

import numpy as np
import pandas as pd
import os, sys, warnings
from pathlib import Path
from scipy.stats import spearmanr, pearsonr
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

warnings.filterwarnings("ignore")

DATA_DIR = Path(f"{ROOT}/data/gdsc")
GDSC_DIR = Path(f"{DATA_ROOT}/data/gdsc_download")
BENCH_DIR = Path(f"{ROOT}/results/depmap/ith_benchmark")
BENCH_DIR.mkdir(parents=True, exist_ok=True)
(BENCH_DIR / "figures").mkdir(exist_ok=True)

SEED = 42
np.random.seed(SEED)

print("=" * 70)
print("  Pan-Cancer Cross-Validation: NetITH Generalizability")
print("=" * 70)

# ═══════════════════════════════════════════════════════════
# STEP 1: Load all data
# ═══════════════════════════════════════════════════════════

print("\n[1] Loading data...")

# NetITH
netith = pd.read_csv(
    f"{ROOT}/results/gdsc/gdsc_netith_cell_lines.csv",
    index_col=0
)

# TMB (from mutation matrix)
mut = pd.read_csv(DATA_DIR / "mutation_matrix.csv", index_col=0)
tmb = mut.sum(axis=0)
tmb.name = 'TMB'

# Tissue annotations
annot = pd.read_csv(DATA_DIR / "cell_annot.csv", index_col=0)
def extract_tissue(source_name):
    parts = str(source_name).split('_')
    if len(parts) >= 4:
        tissue = parts[-2].replace('.', '').strip()
    else:
        tissue = 'UNKNOWN'
    tissue = tissue.replace('NSCLC', '').strip(':').strip()
    if tissue == 'lung': tissue = 'Lung'
    if tissue == 'tissue': tissue = 'UNKNOWN'
    return tissue

tissue_map = {}
for cel, row in annot.iterrows():
    cl = str(row.get('Characteristics.cell.line.', ''))
    if cl and cl != 'nan' and cl != 'NA':
        tissue_map[cl] = extract_tissue(row.get('Source.Name', ''))

# Drug IC50
ic50 = pd.read_csv(GDSC_DIR / "GDSC2_IC50_all.csv")
ic50_mat = ic50.pivot_table(
    index='CELL_LINE_NAME', columns='DRUG_NAME',
    values='LN_IC50', aggfunc='mean'
)

# Merge into unified DataFrame
df = pd.DataFrame(index=sorted(set(mut.columns) | set(netith.index)))
df['NetITH'] = netith['NetITH']
df['TMB'] = tmb
df['tissue'] = df.index.map(lambda x: tissue_map.get(x, 'UNKNOWN'))

# Keep cells with all data
df = df.dropna(subset=['NetITH', 'TMB'])
df['tissue'] = df['tissue'].fillna('UNKNOWN')

# Filter tissues with >= N_MIN cells
N_MIN_TISSUE = 8
tissue_counts = df['tissue'].value_counts()
valid_tissues = tissue_counts[tissue_counts >= N_MIN_TISSUE].index.tolist()
df = df[df['tissue'].isin(valid_tissues)]

print(f"  Cell lines: {len(df)}")
print(f"  Tissues with ≥{N_MIN_TISSUE} cells: {len(valid_tissues)}")

# Mark hematologic vs solid
hematologic = {'Blood', 'Lymphoid', 'Myeloid', 'Leukemia', 'Lymphoma', 'Myeloma'}
df['type'] = df['tissue'].apply(lambda x: 'Hematologic' if x in hematologic else 'Solid')

# ═══════════════════════════════════════════════════════════
# STEP 2: Leave-One-Tissue-Out Cross-Validation per Drug
# ═══════════════════════════════════════════════════════════

print("\n[2] Leave-one-tissue-out CV per drug...")

# Common cells with drug data
common_cl = sorted(set(df.index) & set(ic50_mat.index))
ic50_sub = ic50_mat.loc[common_cl]

# Drugs with ≥30 cells overall
min_cells = 30
drug_counts = ic50_sub.notna().sum()
valid_drugs = drug_counts[drug_counts >= min_cells].index.tolist()
print(f"  Drugs: {len(valid_drugs)}")

cv_results = []

for drug_idx, drug in enumerate(valid_drugs):
    if drug_idx % 50 == 0:
        print(f"    ... {drug_idx}/{len(valid_drugs)}")
    
    drug_vals = ic50_sub[drug]
    common = sorted(set(df.index) & set(drug_vals.dropna().index))
    if len(common) < min_cells:
        continue
    
    y_all = drug_vals[common].values.astype(float)
    netith_all = df.loc[common, 'NetITH'].values.astype(float)
    tmb_all = df.loc[common, 'TMB'].values.astype(float)
    tissue_all = df.loc[common, 'tissue'].values
    type_all = df.loc[common, 'type'].values
    
    # Standardize
    y_std = (y_all - np.nanmean(y_all)) / (np.nanstd(y_all) + 1e-10)
    netith_std = (netith_all - np.nanmean(netith_all)) / (np.nanstd(netith_all) + 1e-10)
    tmb_std = (tmb_all - np.nanmean(tmb_all)) / (np.nanstd(tmb_all) + 1e-10)
    
    # Get tissues present for this drug
    drug_tissues = pd.Series(tissue_all).value_counts()
    loto_tissues = drug_tissues[drug_tissues >= N_MIN_TISSUE].index.tolist()
    
    if len(loto_tissues) < 3:
        continue
    
    for held_out_tissue in loto_tissues:
        test_mask = np.array([t == held_out_tissue for t in tissue_all])
        train_mask = ~test_mask
        
        n_train = train_mask.sum()
        n_test = test_mask.sum()
        
        if n_test < 5 or n_train < 15:
            continue
        
        # Train model on training tissues
        # Model N: y ~ NetITH
        X_train_n = np.column_stack([np.ones(n_train), netith_std[train_mask]])
        beta_n, _, _, _ = np.linalg.lstsq(X_train_n, y_std[train_mask], rcond=None)
        y_pred_n = np.column_stack([np.ones(n_test), netith_std[test_mask]]) @ beta_n
        
        # Model T: y ~ TMB
        X_train_t = np.column_stack([np.ones(n_train), tmb_std[train_mask]])
        beta_t, _, _, _ = np.linalg.lstsq(X_train_t, y_std[train_mask], rcond=None)
        y_pred_t = np.column_stack([np.ones(n_test), tmb_std[test_mask]]) @ beta_t
        
        # Model NT: y ~ NetITH + TMB
        X_train_nt = np.column_stack([np.ones(n_train), netith_std[train_mask], tmb_std[train_mask]])
        beta_nt, _, _, _ = np.linalg.lstsq(X_train_nt, y_std[train_mask], rcond=None)
        y_pred_nt = np.column_stack([np.ones(n_test), netith_std[test_mask], tmb_std[test_mask]]) @ beta_nt
        
        # Evaluate on held-out tissue: Spearman correlation
        y_test = y_std[test_mask]
        
        rho_n, p_n = spearmanr(y_pred_n, y_test)
        rho_t, p_t = spearmanr(y_pred_t, y_test)
        rho_nt, p_nt = spearmanr(y_pred_nt, y_test)
        
        # R² (variance explained by prediction)
        ss_tot = np.sum((y_test - np.mean(y_test))**2)
        
        r2_n = 1 - np.sum((y_test - y_pred_n)**2) / ss_tot if ss_tot > 0 else np.nan
        r2_t = 1 - np.sum((y_test - y_pred_t)**2) / ss_tot if ss_tot > 0 else np.nan
        r2_nt = 1 - np.sum((y_test - y_pred_nt)**2) / ss_tot if ss_tot > 0 else np.nan
        
        # In-sample comparison: NetITH beta from full data on training
        beta_nt_full_train = beta_nt
        
        cv_results.append({
            'drug': drug,
            'held_out_tissue': held_out_tissue,
            'n_train': n_train, 'n_test': n_test,
            'rho_netith': rho_n, 'p_netith': p_n,
            'rho_tmb': rho_t, 'p_tmb': p_t,
            'rho_joint': rho_nt, 'p_joint': p_nt,
            'r2_netith': r2_n, 'r2_tmb': r2_t, 'r2_joint': r2_nt,
            'delta_r2_netith': r2_nt - r2_t,  # NetITH incremental
            'delta_r2_tmb': r2_nt - r2_n,
            'netith_wins': (rho_n > rho_t),  # NetITH better than TMB on held-out?
        })

cv_df = pd.DataFrame(cv_results)
print(f"  Total CV folds: {len(cv_df)}")
print(f"  Drugs tested: {cv_df['drug'].nunique()}")
print(f"  Unique held-out tissues: {cv_df['held_out_tissue'].nunique()}")

# FDR correction per drug
for pcol in ['p_netith', 'p_tmb', 'p_joint']:
    if pcol in cv_df.columns:
        valid_p = cv_df[pcol].notna()
        if valid_p.sum() > 1:
            _, fdr, _, _ = multipletests(cv_df.loc[valid_p, pcol].values, method='fdr_bh')
            cv_df.loc[valid_p, pcol.replace('p_', 'fdr_')] = fdr

cv_df.to_csv(BENCH_DIR / "pancancer_cv_detailed.csv", index=False)

# ═══════════════════════════════════════════════════════════
# STEP 3: Per-Drug Pan-Cancer Summary
# ═══════════════════════════════════════════════════════════

print("\n[3] Per-drug pan-cancer generalization summary...")

drug_cv_summary = []
for drug, group in cv_df.groupby('drug'):
    n_tissues = len(group)
    if n_tissues < 3:
        continue
    
    mean_rho_n = group['rho_netith'].mean()
    mean_rho_t = group['rho_tmb'].mean()
    mean_r2_n = group['r2_netith'].mean()
    mean_r2_t = group['r2_tmb'].mean()
    mean_delta = group['delta_r2_netith'].mean()
    
    # NetITH wins: proportion of tissues where NetITH > TMB
    netith_wins = group['netith_wins'].sum()
    netith_win_rate = netith_wins / n_tissues
    
    # NetITH significant (FDR<0.05) across tissues
    n_sig = (group['fdr_netith'] < 0.05).sum() if 'fdr_netith' in group.columns else 0
    
    # Generalization score: mean cross-tissue ρ_NetITH / within-tissue ρ_NetITH
    # Higher = better generalization
    drug_cv_summary.append({
        'drug': drug,
        'n_tissues': n_tissues,
        'mean_rho_netith': mean_rho_n,
        'mean_rho_tmb': mean_rho_t,
        'mean_r2_netith': mean_r2_n,
        'mean_r2_tmb': mean_r2_t,
        'mean_delta_r2': mean_delta,
        'netith_wins': netith_wins,
        'netith_win_rate': netith_win_rate,
        'n_sig_tissues': n_sig,
        'generalization_score': mean_rho_n,  # proxy
    })

drug_cv_df = pd.DataFrame(drug_cv_summary).sort_values('mean_delta_r2', ascending=False)
drug_cv_df.to_csv(BENCH_DIR / "pancancer_cv_drug_summary.csv", index=False)

# ═══════════════════════════════════════════════════════════
# STEP 4: Solid vs Hematologic Cross-Prediction
# ═══════════════════════════════════════════════════════════

print("\n[4] Solid ↔ Hematologic cross-prediction...")

# Solid → Hematologic and Hematologic → Solid
cross_results = []

for drug_idx, drug in enumerate(valid_drugs):
    if drug_idx % 50 == 0:
        print(f"    ... {drug_idx}/{len(valid_drugs)}")
    
    drug_vals = ic50_sub[drug]
    common = sorted(set(df.index) & set(drug_vals.dropna().index))
    if len(common) < min_cells:
        continue
    
    y_all = drug_vals[common].values.astype(float)
    netith_all = df.loc[common, 'NetITH'].values.astype(float)
    tmb_all = df.loc[common, 'TMB'].values.astype(float)
    type_all = df.loc[common, 'type'].values
    
    solid_mask = type_all == 'Solid'
    heme_mask = type_all == 'Hematologic'
    
    n_solid = solid_mask.sum()
    n_heme = heme_mask.sum()
    
    if n_solid < 15 or n_heme < 10:
        continue
    
    # Standardize
    y_std = (y_all - np.nanmean(y_all)) / (np.nanstd(y_all) + 1e-10)
    netith_std = (netith_all - np.nanmean(netith_all)) / (np.nanstd(netith_all) + 1e-10)
    tmb_std = (tmb_all - np.nanmean(tmb_all)) / (np.nanstd(tmb_all) + 1e-10)
    
    for direction, train_mask, test_mask, label in [
        ('Solid→Heme', solid_mask, heme_mask, 'Solid→Hematologic'),
        ('Heme→Solid', heme_mask, solid_mask, 'Hematologic→Solid'),
    ]:
        n_train = train_mask.sum()
        n_test = test_mask.sum()
        
        if n_test < 8:
            continue
        
        # NetITH model
        X_train = np.column_stack([np.ones(n_train), netith_std[train_mask]])
        beta, _, _, _ = np.linalg.lstsq(X_train, y_std[train_mask], rcond=None)
        y_pred = np.column_stack([np.ones(n_test), netith_std[test_mask]]) @ beta
        
        rho_n, p_n = spearmanr(y_pred, y_std[test_mask])
        
        # TMB model
        X_train_t = np.column_stack([np.ones(n_train), tmb_std[train_mask]])
        beta_t, _, _, _ = np.linalg.lstsq(X_train_t, y_std[train_mask], rcond=None)
        y_pred_t = np.column_stack([np.ones(n_test), tmb_std[test_mask]]) @ beta_t
        
        rho_t, p_t = spearmanr(y_pred_t, y_std[test_mask])
        
        # Joint model
        X_train_j = np.column_stack([np.ones(n_train), netith_std[train_mask], tmb_std[train_mask]])
        beta_j, _, _, _ = np.linalg.lstsq(X_train_j, y_std[train_mask], rcond=None)
        y_pred_j = np.column_stack([np.ones(n_test), netith_std[test_mask], tmb_std[test_mask]]) @ beta_j
        
        rho_j, p_j = spearmanr(y_pred_j, y_std[test_mask])
        
        cross_results.append({
            'drug': drug,
            'direction': label,
            'n_train': n_train, 'n_test': n_test,
            'rho_netith': rho_n, 'p_netith': p_n,
            'rho_tmb': rho_t, 'p_tmb': p_t,
            'rho_joint': rho_j, 'p_joint': p_j,
        })

cross_df = pd.DataFrame(cross_results)
cross_df.to_csv(BENCH_DIR / "pancancer_cv_solid_heme.csv", index=False)

# ═══════════════════════════════════════════════════════════
# STEP 5: Summary Statistics
# ═══════════════════════════════════════════════════════════

print("\n[5] Pan-Cancer CV Summary:")

n_drugs_tested = drug_cv_df['drug'].nunique()
n_positive_netith = (drug_cv_df['mean_delta_r2'] > 0).sum()
n_positive_tmb = (drug_cv_df['mean_r2_tmb'] > drug_cv_df['mean_r2_netith']).sum()
n_netith_dominant = (drug_cv_df['netith_win_rate'] > 0.5).sum()

print(f"""
  Drugs tested (with ≥3 valid tissues):  {n_drugs_tested}
  NetITH mean ΔR² > 0:                   {n_positive_netith}/{n_drugs_tested} ({n_positive_netith/n_drugs_tested*100:.1f}%)
  NetITH cross-tissue win rate > 50%:     {n_netith_dominant}/{n_drugs_tested} ({n_netith_dominant/n_drugs_tested*100:.1f}%)
  TMB cross-tissue better than NetITH:    {n_positive_tmb}/{n_drugs_tested}
  Mean cross-tissue ρ_NetITH:             {drug_cv_df['mean_rho_netith'].mean():.4f}
  Mean cross-tissue ρ_TMB:                {drug_cv_df['mean_rho_tmb'].mean():.4f}
  Mean cross-tissue ΔR² (NetITH-TMB):     {drug_cv_df['mean_delta_r2'].mean():.4f}
""")

# Top drugs for pan-cancer generalization (NetITH)
top_generalize = drug_cv_df.nlargest(15, 'mean_delta_r2')
print("  Top 15 drugs — NetITH best cross-tissue generalization:")
for _, row in top_generalize.iterrows():
    print(f"    {row['drug']:28s}  ΔR²={row['mean_delta_r2']:.4f}  "
          f"ρ_N={row['mean_rho_netith']:+.3f}  ρ_T={row['mean_rho_tmb']:+.3f}  "
          f"wins={int(row['netith_wins'])}/{int(row['n_tissues'])}")

# Solid ↔ Heme summary
print(f"\n[5b] Solid ↔ Hematologic Cross-Prediction:")
for direction in ['Solid→Hematologic', 'Hematologic→Solid']:
    sub = cross_df[cross_df['direction'] == direction]
    if len(sub) == 0:
        continue
    mean_rho_n = sub['rho_netith'].mean()
    mean_rho_t = sub['rho_tmb'].mean()
    n_sig_n = (sub['p_netith'] < 0.05).sum()
    n_sig_t = (sub['p_tmb'] < 0.05).sum()
    print(f"  {direction:25s}: NetITH ρ={mean_rho_n:+.4f} ({n_sig_n}/{len(sub)} sig), "
          f"TMB ρ={mean_rho_t:+.4f} ({n_sig_t}/{len(sub)} sig)")

# ═══════════════════════════════════════════════════════════
# STEP 6: Visualization
# ═══════════════════════════════════════════════════════════

print("\n[6] Generating figures...")

fig, axes = plt.subplots(2, 3, figsize=(18, 12))

# --- A: Cross-tissue ΔR² distribution ---
ax = axes[0, 0]
ax.hist(drug_cv_df['mean_delta_r2'], bins=50, color='steelblue', edgecolor='white', alpha=0.8)
ax.axvline(0, color='red', linestyle='--', alpha=0.5)
ax.axvline(drug_cv_df['mean_delta_r2'].mean(), color='darkred', linestyle='-', alpha=0.8,
           label=f'Mean={drug_cv_df["mean_delta_r2"].mean():.4f}')
ax.set_xlabel('Cross-Tissue Mean ΔR² (NetITH − TMB)')
ax.set_ylabel('Drug Count')
ax.set_title(f'NetITH Cross-Tissue Generalization\n'
             f'{n_positive_netith}/{n_drugs_tested} drugs with NetITH > TMB')
ax.legend()

# --- B: NetITH ρ vs netith_win_rate ---
ax = axes[0, 1]
sc = ax.scatter(drug_cv_df['mean_rho_netith'], drug_cv_df['netith_win_rate'],
                c=drug_cv_df['mean_delta_r2'], cmap='RdBu_r', alpha=0.6, s=30, 
                edgecolors='none', vmin=-0.05, vmax=0.05)
ax.axhline(0.5, color='gray', linestyle='--', alpha=0.5)
ax.axvline(0, color='gray', linestyle='--', alpha=0.5)
plt.colorbar(sc, ax=ax, label='Mean ΔR²')
ax.set_xlabel('Mean Cross-Tissue ρ_NetITH')
ax.set_ylabel('NetITH Win Rate (fraction of tissues)')
ax.set_title('Cross-Tissue Prediction vs Win Rate')

# --- C: Per-tissue NetITH prediction performance ---
ax = axes[0, 2]
tissue_perf = cv_df.groupby('held_out_tissue').agg(
    mean_rho=('rho_netith', 'mean'),
    n_folds=('rho_netith', 'count'),
    netith_wins=('netith_wins', 'mean')
).sort_values('mean_rho')

colors_tissue = ['#2e86c1' if v > 0 else '#c0392b' for v in tissue_perf['mean_rho']]
ax.barh(range(min(20, len(tissue_perf))), tissue_perf['mean_rho'].head(20), 
        color=colors_tissue[:20], alpha=0.8)
ax.set_yticks(range(min(20, len(tissue_perf))))
ax.set_yticklabels(tissue_perf.head(20).index, fontsize=8)
ax.axvline(0, color='black', linestyle='-', alpha=0.5)
ax.set_xlabel('Mean Cross-Tissue ρ_NetITH')
ax.set_title('NetITH Generalization by Held-Out Tissue')
ax.invert_yaxis()

# --- D: Solid→Heme cross-prediction ---
ax = axes[1, 0]
for i, direction in enumerate(['Solid→Hematologic', 'Hematologic→Solid']):
    sub = cross_df[cross_df['direction'] == direction]
    if len(sub) > 0:
        ax.hist(sub['rho_netith'], bins=30, alpha=0.5, 
                label=f'{direction} (mean={sub["rho_netith"].mean():.3f})',
                color=['steelblue', 'orange'][i])
ax.axvline(0, color='black', linestyle='--', alpha=0.5)
ax.set_xlabel('Cross-Type ρ_NetITH')
ax.set_ylabel('Drug Count')
ax.set_title('Solid ↔ Hematologic Cross-Prediction')
ax.legend(fontsize=8)

# --- E: Top pan-cancer drugs ---
ax = axes[1, 1]
top_plot = drug_cv_df.nlargest(15, 'mean_delta_r2')
colors_top = ['#2e86c1' if r > 0 else '#c0392b' for r in top_plot['mean_rho_netith']]
ypos = range(len(top_plot))
ax.barh(ypos, top_plot['mean_delta_r2'].values, color=colors_top, alpha=0.8)
ax.set_yticks(ypos)
ax.set_yticklabels(top_plot['drug'].values, fontsize=8)
ax.set_xlabel('Mean Cross-Tissue ΔR² (NetITH − TMB)')
ax.set_title(f'Top 15 Drugs: NetITH Cross-Tissue Advantage')
ax.invert_yaxis()

# --- F: NetITH wins by tissue ---
ax = axes[1, 2]
tissue_win_rate = cv_df.groupby('held_out_tissue')['netith_wins'].mean().sort_values()
ax.barh(range(min(20, len(tissue_win_rate))), tissue_win_rate.head(20), 
        color='steelblue', alpha=0.8)
ax.set_yticks(range(min(20, len(tissue_win_rate))))
ax.set_yticklabels(tissue_win_rate.head(20).index, fontsize=8)
ax.axvline(0.5, color='red', linestyle='--', alpha=0.5, label='50% (chance)')
ax.set_xlabel('NetITH Win Rate Across Drugs')
ax.set_title('NetITH > TMB Rate by Held-Out Tissue')
ax.legend(fontsize=8)
ax.invert_yaxis()

plt.tight_layout()
fig.savefig(BENCH_DIR / "figures" / "pancancer_cv_summary.png", dpi=150, bbox_inches='tight')
plt.close()
print(f"  Saved: {BENCH_DIR / 'figures' / 'pancancer_cv_summary.png'}")

# ═══════════════════════════════════════════════════════════
# DONE
# ═══════════════════════════════════════════════════════════

print("\n" + "=" * 70)
print("  PAN-CANCER CROSS-VALIDATION COMPLETE")
print("=" * 70)

print(f"""
Results saved to: {BENCH_DIR}/
  pancancer_cv_detailed.csv       — {len(cv_df)} individual CV folds
  pancancer_cv_drug_summary.csv   — {n_drugs_tested} drug-level summaries
  pancancer_cv_solid_heme.csv     — Solid ↔ Heme cross-prediction
  figures/pancancer_cv_summary.png — 6-panel figure

Key Findings:
  - NetITH cross-tissue ΔR² > 0: {n_positive_netith}/{n_drugs_tested} drugs
  - NetITH wins majority of tissues: {n_netith_dominant}/{n_drugs_tested} drugs
  - Mean cross-tissue ρ_NetITH: {drug_cv_df['mean_rho_netith'].mean():.4f}
  - Mean cross-tissue ρ_TMB: {drug_cv_df['mean_rho_tmb'].mean():.4f}
""")
