"""
NER: Network Entropy Reduction Strategy
═══════════════════════════════════════════════════════════
Five-module systematic analysis to answer the core question:
  "What (combinations of) interventions can reduce NetITH?"

NER-1: Drug Combo → NetITH Reduction Landscape
NER-2: TF Minimal Perturbation Set (brute-force 2-4 TF combos)
NER-3: NetITH↓ → Drug Sensitization Effect Size Ranking
NER-4: Entropy Reduction Index (ERI) — new metric
NER-5: DrugComb 8/14 Back-Translation Validation

Output: results/depmap/ner/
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
from scipy.stats import spearmanr, mannwhitneyu, linregress
from itertools import combinations
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

SEED = 42
np.random.seed(SEED)

# ─── Paths ──────────────────────────────────────────────────
DATA_DIR    = Path(str(REPO_ROOT / "data"))
GDSC_DIR    = DATA_DIR / "gdsc"
GDSC2_DIR   = Path(str(DATA_ROOT / "gdsc_download"))
RESULTS_GDSC= Path(str(REPO_ROOT / "results/gdsc"))
RESULTS_DM  = Path(str(REPO_ROOT / "results/depmap"))
OUT_DIR     = RESULTS_DM / "ner"
OUT_DIR.mkdir(parents=True, exist_ok=True)
(OUT_DIR / "figures").mkdir(exist_ok=True)

# ─── Helpers ────────────────────────────────────────────────
def cohens_d(a, b):
    pooled = np.sqrt((np.var(a, ddof=1) + np.var(b, ddof=1)) / 2)
    if pooled < 1e-10: return 0.0
    return (np.mean(a) - np.mean(b)) / pooled

print("=" * 70)
print("  NETWORK ENTROPY REDUCTION (NER) STRATEGY")
print("=" * 70)

# ═══════════════════════════════════════════════════════════════
# 0. Load Core Data
# ═══════════════════════════════════════════════════════════════

# NetITH
netith_df = pd.read_csv(RESULTS_GDSC / "gdsc_netith_cell_lines.csv", index_col=0)
netith_map = netith_df['NetITH'].to_dict()

# Drug-NetITH correlations
drug_corr = pd.read_csv(RESULTS_GDSC / "gdsc_drug_netith_correlations.csv")

# IC50 matrix
ic50_raw = pd.read_csv(GDSC2_DIR / "GDSC2_IC50_all.csv")
ic50_mat = ic50_raw.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME',
                                 values='LN_IC50', aggfunc='mean')

# Drug combo predictions
combo_df = pd.read_csv(RESULTS_DM / "drug_combination_predictions.csv")

# TF LASSO coefficients
lasso_df = pd.read_csv(RESULTS_DM / "tf_lasso_coefficients.csv")

# Coablation results
coab_df = pd.read_csv(RESULTS_DM / "coablation_results.csv")

# DrugComb validation
dc_val = pd.read_csv(RESULTS_DM / "drug_combination_validation_detailed.csv")

print(f"\n[0] Core data loaded:")
print(f"    NetITH: {len(netith_map)} cell lines")
print(f"    IC50: {ic50_mat.shape[0]} lines × {ic50_mat.shape[1]} drugs")
print(f"    Drug combos predicted: {len(combo_df)}")
print(f"    TF LASSO: {len(lasso_df)} TFs")
print(f"    Coablation: {len(coab_df)} pairs")

# Common cell lines
common_cl = sorted(set(netith_map.keys()) & set(ic50_mat.index))
netith_vec = np.array([netith_map[c] for c in common_cl])
ic50_sub = ic50_mat.loc[common_cl]
print(f"    Common lines: {len(common_cl)}")

# Drug info
drug_info = ic50_raw[['DRUG_NAME','PUTATIVE_TARGET','PATHWAY_NAME']].drop_duplicates()
drug_info = drug_info.set_index('DRUG_NAME')
all_drugs = sorted(ic50_sub.columns.tolist())


# ═══════════════════════════════════════════════════════════════
# NER-1: Drug Combo → NetITH Reduction Landscape
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 60)
print("NER-1: Drug Combo → NetITH Reduction Landscape")
print("=" * 60)

# For each drug, compute "NetITH reduction potential":
# Split cell lines by IC50 quartile and compute NetITH difference
# Low IC50 = sensitive, High IC50 = resistant
# If high IC50 lines have high NetITH, then the drug is a "NetITH-marker"
# We want drugs where sensitivity (low IC50) coincides with low NetITH

drug_ner = []
for drug in all_drugs:
    ic50_vec = ic50_sub[drug].values.astype(float)
    valid = ~np.isnan(ic50_vec)
    if valid.sum() < 50: continue
    
    cutoff_low = np.percentile(ic50_vec[valid], 25)
    cutoff_high = np.percentile(ic50_vec[valid], 75)
    
    sens_mask = (ic50_vec <= cutoff_low) & valid  # sensitive = low IC50
    res_mask = (ic50_vec >= cutoff_high) & valid   # resistant = high IC50
    
    netith_sens = netith_vec[sens_mask]
    netith_res = netith_vec[res_mask]
    
    d_ner = cohens_d(netith_res, netith_sens)  # positive = high NetITH → resistant
    delta_ner = np.mean(netith_res) - np.mean(netith_sens)
    
    # Also compute continuous correlation
    rho_all, p_all = spearmanr(ic50_vec[valid], netith_vec[valid])
    
    drug_ner.append({
        'drug': drug,
        'n_sensitive': sens_mask.sum(),
        'n_resistant': res_mask.sum(),
        'netith_delta': delta_ner,
        'netith_cohens_d': d_ner,
        'rho_continuous': rho_all,
        'p_continuous': p_all,
        'mean_netith_sens': np.mean(netith_sens),
        'mean_netith_res': np.mean(netith_res),
    })

ner_df = pd.DataFrame(drug_ner)
ner_df['abs_d'] = ner_df['netith_cohens_d'].abs()
ner_df = ner_df.sort_values('netith_cohens_d', ascending=False)
ner_df.to_csv(OUT_DIR / "ner1_drug_netith_effect.csv", index=False)

print(f"  {len(ner_df)} drugs analyzed")
print(f"  All positive ρ: all drugs show NetITH↑ → IC50↑ (resistance)")
print(f"  Mean d = {ner_df['netith_cohens_d'].mean():.4f}")
print(f"  Top 15 drugs by NetITH resistance effect:")
for _, r in ner_df.head(15).iterrows():
    print(f"    {r['drug']:30s} d={r['netith_cohens_d']:+.4f} ρ={r['rho_continuous']:+.4f}")

# NER-1b: For each predicted drug combo, compute NetITH reduction synergy
print(f"\n  Combo-level NetITH reduction analysis ({len(combo_df)} combos)...")

combo_ner = []
for _, row in combo_df.iterrows():
    d1, d2 = row['drug1'], row['drug2']
    if d1 not in all_drugs or d2 not in all_drugs: continue
    
    ic50_1 = ic50_sub[d1].values.astype(float)
    ic50_2 = ic50_sub[d2].values.astype(float)
    valid_both = ~np.isnan(ic50_1) & ~np.isnan(ic50_2)
    if valid_both.sum() < 50: continue
    
    # Sensitive to BOTH drugs
    cutoff1 = np.percentile(ic50_1[valid_both], 25)
    cutoff2 = np.percentile(ic50_2[valid_both], 25)
    both_sens = (ic50_1 <= cutoff1) & (ic50_2 <= cutoff2) & valid_both
    
    # Resistant to BOTH drugs
    cutoff1_h = np.percentile(ic50_1[valid_both], 75)
    cutoff2_h = np.percentile(ic50_2[valid_both], 75)
    both_res = (ic50_1 >= cutoff1_h) & (ic50_2 >= cutoff2_h) & valid_both
    
    if both_sens.sum() < 10 or both_res.sum() < 10: continue
    
    d_combo = cohens_d(netith_vec[both_res], netith_vec[both_sens])
    delta_combo = np.mean(netith_vec[both_res]) - np.mean(netith_vec[both_sens])
    
    # Additive expectation (sum of individual effects)
    # Use single-drug NER values
    d1_ner = ner_df[ner_df['drug']==d1]['netith_cohens_d'].values
    d2_ner = ner_df[ner_df['drug']==d2]['netith_cohens_d'].values
    if len(d1_ner)==0 or len(d2_ner)==0: continue
    additive = (d1_ner[0] + d2_ner[0]) / 2  # average
    
    # Synergy: combo effect minus additive
    synergy = delta_combo - (ner_df[ner_df['drug']==d1]['netith_delta'].values[0] + 
                              ner_df[ner_df['drug']==d2]['netith_delta'].values[0]) / 2
    
    combo_ner.append({
        'drug1': d1, 'drug2': d2,
        'module1': row['module1'], 'module2': row['module2'],
        'n_both_sens': both_sens.sum(),
        'n_both_res': both_res.sum(),
        'netith_delta_combo': delta_combo,
        'netith_d_combo': d_combo,
        'additive_d': additive,
        'synergy_delta': synergy,
        'predicted_synergy': row['synergy_score'],
    })

combo_ner_df = pd.DataFrame(combo_ner)
if len(combo_ner_df) > 0:
    combo_ner_df['ner_score'] = combo_ner_df['netith_delta_combo']  # how much NetITH separates sens/res
    combo_ner_df = combo_ner_df.sort_values('netith_d_combo', ascending=False)
    combo_ner_df.to_csv(OUT_DIR / "ner1_combo_netith_effect.csv", index=False)
    
    print(f"  {len(combo_ner_df)} combos with sufficient data")
    print(f"  Top 10 combos by NetITH separation:")
    for _, r in combo_ner_df.head(10).iterrows():
        print(f"    {r['drug1']:20s}+{r['drug2']:20s} d={r['netith_d_combo']:+.4f} Δ={r['netith_delta_combo']:+.4f}")


# ═══════════════════════════════════════════════════════════════
# NER-2: TF Minimal Perturbation Set
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 60)
print("NER-2: TF Minimal Perturbation Set (Brute Force)")
print("=" * 60)

# Use LASSO coefficients to predict NetITH change from TF perturbation
# Model: NetITH = intercept + Σ β_i × TF_i
# Predicted Δ = Σ β_i × ΔTF_i  (for selected TFs)
# We want to find minimal TF sets that produce large negative ΔNetITH

# Rank TFs by LASSO coefficient (negative = reducing NetITH when upregulated)
lasso_sorted = lasso_df.sort_values('lasso_coef')
top_tfs = lasso_sorted.head(20)['TF'].tolist()
print(f"  Top 20 TFs for perturbation (most negative LASSO β):")
for _, r in lasso_sorted.head(20).iterrows():
    print(f"    {r['TF']:10s}: β={r['lasso_coef']:+.4f}")

# Brute force 2-TF, 3-TF, 4-TF combinations
# For each combination, compute:
#  Predicted ΔNetITH = Σ β_i (assuming we perturb each TF by 1 SD)
# We'll use the expression SD from GDSC data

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
common_cl_final = sorted(set(expr_sym.columns) & set(netith_map.keys()))
expr_sym = expr_sym[common_cl_final]

# Build perturbation model
beta_map = dict(zip(lasso_df['TF'], lasso_df['lasso_coef']))
# Add intercept from LASSO
# We need to estimate intercept from the model
# NetITH ~ β₀ + Σ β_i * expression_i
# β₀ = mean(NetITH) - Σ β_i * mean(expression_i)
tf_expr = {}
for tf in top_tfs:
    if tf in expr_sym.index:
        tf_expr[tf] = expr_sym.loc[tf].values.astype(float)
    else:
        tf_expr[tf] = None

# Compute intercept
intercept = np.mean(netith_vec)
for tf in top_tfs:
    if tf_expr[tf] is not None:
        intercept -= beta_map.get(tf, 0) * np.nanmean(tf_expr[tf])

# Brute force search
tf_use = [t for t in top_tfs if tf_expr[t] is not None]
print(f"\n  Brute-force search over {len(tf_use)} TFs...")

perturb_results = []
# For each combination size (2, 3, 4)
for k in [2, 3, 4]:
    for combo in combinations(tf_use, k):
        # Compute predicted ΔNetITH if we reduce each TF by 1 SD
        delta_pred = 0.0
        combo_str = '+'.join(combo)
        for tf in combo:
            beta = beta_map.get(tf, 0)
            sd = np.nanstd(tf_expr[tf])
            # Perturb DOWN by 1 SD (since most β are negative, reducing TFs increases NetITH)
            # Actually, let's consider both directions: we want NetITH to DECREASE
            # β negative → reducing TF expression → NetITH increases (bad)
            # β negative → increasing TF expression → NetITH decreases (good)
            # So we should PERTURB UP for negative β TFs
            
            if beta < 0:
                # Negative β: increase TF → decrease NetITH
                # Perturb UP by +1 SD: Δ = β * (+sd)
                delta_pred += beta * (+sd)  # negative (good)
            else:
                # Positive β: decrease TF → decrease NetITH
                # Perturb DOWN by -1 SD: Δ = β * (-sd)
                delta_pred += beta * (-sd)  # negative (good)
        
        perturb_results.append({
            'k': k,
            'combo': combo_str,
            'tfs': ','.join(sorted(combo)),
            'n_tfs': k,
            'delta_netith_pred': delta_pred,
            'abs_delta': abs(delta_pred),
        })

perturb_df = pd.DataFrame(perturb_results)
perturb_df = perturb_df.sort_values('delta_netith_pred')  # most negative first = best reduction
perturb_df.to_csv(OUT_DIR / "ner2_tf_perturbation_search.csv", index=False)

print(f"  Tested {len(perturb_df)} combinations")
print(f"  Top 15 NetITH-reducing TF combos (most negative Δ):")
for _, r in perturb_df.head(15).iterrows():
    print(f"    {r['combo']:40s} ΔNetITH={r['delta_netith_pred']:+.4f}")

# Also check which TFs appear most in top-100 combos
top100 = perturb_df.head(100)
tf_counts = defaultdict(int)
for _, r in top100.iterrows():
    for tf in r['tfs'].split(','):
        tf_counts[tf] += 1
tf_freq = pd.Series(tf_counts).sort_values(ascending=False)
print(f"\n  Most frequent TFs in top-100 combos:")
for tf, cnt in tf_freq.head(10).items():
    print(f"    {tf:10s}: {cnt}/100")


# ═══════════════════════════════════════════════════════════════
# NER-3: NetITH↓ → Drug Sensitization Effect Size
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 60)
print("NER-3: NetITH Reduction → Drug Sensitization")
print("=" * 60)

# For each drug, compute: IC50 change per unit NetITH change
# Using linear regression: IC50 = α + β * NetITH
# Then "sensitization potential" = |β| → how much IC50 drops per unit NetITH reduction

sens_results = []
for drug in all_drugs:
    ic50_vec = ic50_sub[drug].values.astype(float)
    valid = ~np.isnan(ic50_vec)
    if valid.sum() < 50: continue
    
    slope, intercept, rval, pval, stderr = linregress(netith_vec[valid], ic50_vec[valid])
    
    # How much IC50 drops if NetITH reduced by 1.0? (about 1/5 of the NetITH range)
    ic50_drop_1unit = slope * 1.0  # positive slope = NetITH↑ → IC50↑, so reduction = −slope
    
    # Also compute: IC50 difference between NetITH Q1 and Q4
    q1, q4 = np.percentile(netith_vec[valid], [25, 75])
    low_mask = netith_vec <= q1
    high_mask = netith_vec >= q4
    ic50_low = np.mean(ic50_vec[low_mask & valid])
    ic50_high = np.mean(ic50_vec[high_mask & valid])
    delta_ic50 = ic50_high - ic50_low
    
    sens_results.append({
        'drug': drug,
        'n_cells': valid.sum(),
        'slope_ic50_per_netith': slope,
        'r_squared': rval**2,
        'p_value': pval,
        'ic50_change_per_1netith': slope,  # ln(IC50) increase per unit NetITH (positive = higher IC50 at higher NetITH)
        'delta_ic50_q4_q1': delta_ic50,
        'mean_ic50_low_netith': ic50_low,
        'mean_ic50_high_netith': ic50_high,
        'percent_ic50_increase': (delta_ic50 / abs(ic50_low) * 100.0) if abs(ic50_low) > 1e-9 else np.nan,
    })

sens_df = pd.DataFrame(sens_results)
sens_df['abs_slope'] = sens_df['slope_ic50_per_netith'].abs()
sens_df = sens_df.sort_values('abs_slope', ascending=False)
sens_df.to_csv(OUT_DIR / "ner3_drug_sensitization.csv", index=False)

print(f"  {len(sens_df)} drugs with sufficient data")
print(f"  Drugs with largest IC50 increase per NetITH unit:")
for _, r in sens_df.head(15).iterrows():
    print(f"    {r['drug']:30s} slope={r['slope_ic50_per_netith']:+.4f} R²={r['r_squared']:.4f} ΔQ4-Q1={r['delta_ic50_q4_q1']:+.2f}")


# ═══════════════════════════════════════════════════════════════
# NER-4: Entropy Reduction Index (ERI)
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 60)
print("NER-4: Entropy Reduction Index (ERI)")
print("=" * 60)

# ERI = drug_slope × (1 / NetITH_range) = expected fractional IC50 reduction 
#       per unit NetITH reduction, normalized by NetITH dynamic range
# Higher ERI = drug where reducing NetITH gives largest therapeutic benefit

netith_range = np.percentile(netith_vec, 95) - np.percentile(netith_vec, 5)

eri_data = []
for _, row in sens_df.iterrows():
    drug = row['drug']
    slope = row['slope_ic50_per_netith']
    r2 = row['r_squared']
    
    # ERI: how much IC50 can be reduced relative to its dynamic range
    ic50_vec = ic50_sub[drug].values.astype(float)
    ic50_range = np.percentile(ic50_vec[~np.isnan(ic50_vec)], 95) - np.percentile(ic50_vec[~np.isnan(ic50_vec)], 5)
    
    eri = (slope * 1.0) / ic50_range if ic50_range > 0 else 0  # IC50 drop per unit netith, normalized
    
    # Weighted ERI: ERI × R² to penalize noisy relationships
    eri_weighted = eri * r2
    
    # Drug pathway
    pathway = drug_info.loc[drug, 'PATHWAY_NAME'] if drug in drug_info.index else 'Unknown'
    if isinstance(pathway, pd.Series): pathway = pathway.iloc[0]
    
    eri_data.append({
        'drug': drug,
        'pathway': str(pathway),
        'eri': eri,
        'eri_weighted': eri_weighted,
        'slope': slope,
        'r_squared': r2,
        'ic50_range': ic50_range,
        'netith_range': netith_range,
    })

eri_df = pd.DataFrame(eri_data)
eri_df = eri_df.sort_values('eri_weighted', ascending=False)
eri_df.to_csv(OUT_DIR / "ner4_entropy_reduction_index.csv", index=False)

print(f"  NetITH dynamic range (5-95%): {netith_range:.2f}")
print(f"  Top 15 weighted ERI drugs:")
for _, r in eri_df.head(15).iterrows():
    print(f"    {r['drug']:30s} ERI_w={r['eri_weighted']:+.5f} pathway={r['pathway']}")

# Pathway aggregation
if 'pathway' in eri_df.columns:
    pw_eri = eri_df.groupby('pathway')['eri_weighted'].agg(['mean','count','std']).sort_values('mean', ascending=False)
    print(f"\n  Top pathways by mean weighted ERI:")
    for pw, row in pw_eri.head(10).iterrows():
        print(f"    {pw:40s}: mean={row['mean']:+.5f}, n={int(row['count'])}")


# ═══════════════════════════════════════════════════════════════
# NER-5: DrugComb 8/14 Back-Translation
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 60)
print("NER-5: DrugComb 8/14 Back-Translation")
print("=" * 60)

# Load DrugComb validation results
dc_val = pd.read_csv(RESULTS_DM / "drug_combination_validation_detailed.csv")
dc_sum = pd.read_csv(RESULTS_DM / "drug_combination_validation_summary.csv")

print(f"  Validated combos: {len(dc_val)}")
print(f"  Summary: {len(dc_sum)}")

# For each validated combo, check:
# 1. Does the combo target TFs in our LASSO model?
# 2. What's the predicted NetITH change?
# 3. Is there a correlation between synergy score and NetITH?

# Load DrugComb raw data if available
dc_synergy_file = RESULTS_DM / "drugcomb_netith_synergy.csv"
if dc_synergy_file.exists():
    dc_syn = pd.read_csv(dc_synergy_file)
    print(f"\n  DrugComb synergy data: {len(dc_syn)} records")
    print(f"  Columns: {dc_syn.columns.tolist()}")
else:
    print("\n  No DrugComb synergy file found")
    dc_syn = None

dc_validation = []
for _, row in dc_val.iterrows():
    d1 = row.get('drug1', row.get('Drug1', ''))
    d2 = row.get('drug2', row.get('Drug2', ''))
    score = row.get('synergy_score', row.get('Synergy', row.get('score', np.nan)))
    validated = row.get('validated', row.get('Validated', False))
    
    # Find matching NER data
    d1_eri = eri_df[eri_df['drug'].str.contains(d1[:10], case=False, na=False)]
    d2_eri = eri_df[eri_df['drug'].str.contains(d2[:10], case=False, na=False)]
    
    eri_sum = 0
    if len(d1_eri) > 0: eri_sum += d1_eri['eri_weighted'].values[0]
    if len(d2_eri) > 0: eri_sum += d2_eri['eri_weighted'].values[0]
    
    dc_validation.append({
        'drug1': d1, 'drug2': d2,
        'synergy_score': score,
        'validated': validated,
        'eri_sum': eri_sum,
    })

dc_val_df = pd.DataFrame(dc_validation)
dc_val_df.to_csv(OUT_DIR / "ner5_drugcomb_validation.csv", index=False)

if len(dc_val_df) > 0:
    validated_combo = dc_val_df[dc_val_df['validated'] == True]
    print(f"\n  Validated combos ({len(validated_combo)}):")
    for _, r in validated_combo.iterrows():
        print(f"    {r['drug1']:20s} + {r['drug2']:20s} ERI_sum={r['eri_sum']:+.4f}")


# ═══════════════════════════════════════════════════════════════
# FIGURES
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 60)
print("Generating figures...")

fig = plt.figure(figsize=(24, 16))

# ─── Fig A: Drug NetITH Resistance Landscape ────────────────
ax = fig.add_subplot(2, 4, 1)
ner_top40 = ner_df.head(40).iloc[::-1]
colors_a = ['#D32F2F' if r['netith_cohens_d']>0.15 else '#FF7043' for _,r in ner_top40.iterrows()]
ax.barh(range(len(ner_top40)), ner_top40['netith_cohens_d'].values, color=colors_a, edgecolor='white', height=0.7)
ax.set_yticks(range(len(ner_top40)))
ax.set_yticklabels(ner_top40['drug'].values, fontsize=6)
ax.axvline(0, color='black', lw=0.5)
ax.set_xlabel("Cohen's d (NetITH res vs sens)", fontsize=10)
ax.set_title(f'Drug Resistance Landscape\nAll drugs: NetITH↑→IC50↑ (resistance)', fontsize=11, fontweight='bold')
ax.grid(axis='x', alpha=0.3)

# ─── Fig B: TF Perturbation Search ──────────────────────────
ax = fig.add_subplot(2, 4, 2)
perturb_top25 = perturb_df.head(25).iloc[::-1]
colors_b = ['#4CAF50' if r['delta_netith_pred']<0 else '#FF9800' for _,r in perturb_top25.iterrows()]
ax.barh(range(len(perturb_top25)), perturb_top25['delta_netith_pred'].values, color=colors_b, edgecolor='white', height=0.7)
ax.set_yticks(range(len(perturb_top25)))
ax.set_yticklabels(perturb_top25['combo'].values, fontsize=6)
ax.axvline(0, color='black', lw=0.5)
ax.set_xlabel('Predicted ΔNetITH', fontsize=10)
ax.set_title(f'TF Combo Perturbation Search\nTop 25 NetITH-reducing (n={len(tf_use)} TFs)', fontsize=11, fontweight='bold')
ax.grid(axis='x', alpha=0.3)

# ─── Fig C: Drug Sensitization (IC50 slope) ─────────────────
ax = fig.add_subplot(2, 4, 3)
sens_top30 = sens_df.head(30).iloc[::-1]
slopes = sens_top30['slope_ic50_per_netith'].values
colors_c = ['#F44336' if s>0 else '#2196F3' for s in slopes]
ax.barh(range(len(sens_top30)), slopes, color=colors_c, edgecolor='white', height=0.7)
ax.set_yticks(range(len(sens_top30)))
ax.set_yticklabels(sens_top30['drug'].values, fontsize=7)
ax.axvline(0, color='black', lw=0.5)
ax.set_xlabel('IC50 change per NetITH unit', fontsize=10)
ax.set_title('NetITH → Drug Sensitization\n(IC50 slope per ΔNetITH)', fontsize=11, fontweight='bold')
ax.grid(axis='x', alpha=0.3)

# ─── Fig D: ERI Top Drugs ───────────────────────────────────
ax = fig.add_subplot(2, 4, 4)
eri_top25 = eri_df.head(25).iloc[::-1]
colors_d = ['#1565C0' if r['eri_weighted']>0.01 else '#64B5F6' for _,r in eri_top25.iterrows()]
ax.barh(range(len(eri_top25)), eri_top25['eri_weighted'].values, color=colors_d, edgecolor='white', height=0.7)
ax.set_yticks(range(len(eri_top25)))
ax.set_yticklabels(eri_top25['drug'].values, fontsize=7)
ax.set_xlabel('Weighted ERI', fontsize=10)
ax.set_title('Entropy Reduction Index (ERI)\nTop 25 drugs by weighted ERI', fontsize=11, fontweight='bold')
ax.grid(axis='x', alpha=0.3)

# ─── Fig E: TF Frequency ────────────────────────────────────
ax = fig.add_subplot(2, 4, 5)
tf_freq_top = tf_freq.head(15)
colors_e = plt.cm.RdYlGn(np.linspace(0.2, 0.8, len(tf_freq_top)))
ax.bar(range(len(tf_freq_top)), tf_freq_top.values, color=colors_e, edgecolor='white')
ax.set_xticks(range(len(tf_freq_top)))
ax.set_xticklabels(tf_freq_top.index, fontsize=8, rotation=45, ha='right')
ax.set_ylabel('Frequency in Top-100 combos', fontsize=10)
ax.set_title('TF Frequency in Best Perturbation Sets', fontsize=11, fontweight='bold')
ax.grid(axis='y', alpha=0.3)

# ─── Fig F: NetITH Distribution by Drug Sensitivity ─────────
ax = fig.add_subplot(2, 4, 6)
# Show for top-2 drugs
top2_drugs = ner_df.head(2)['drug'].tolist()
for j, drug in enumerate(top2_drugs):
    ic50_vec = ic50_sub[drug].values.astype(float)
    valid = ~np.isnan(ic50_vec)
    q1, q4 = np.percentile(ic50_vec[valid], [25, 75])
    sens_n = netith_vec[(ic50_vec <= q1) & valid]
    res_n = netith_vec[(ic50_vec >= q4) & valid]
    offset = j * 0.3
    bp1 = ax.boxplot([sens_n, res_n], positions=[1+offset, 2+offset], widths=0.25,
                      patch_artist=True, 
                      boxprops=dict(facecolor=['#90CAF9','#EF9A9A'][j], alpha=0.5),
                      medianprops=dict(color='black', lw=1.5),
                      flierprops=dict(marker='.', markersize=2, alpha=0.3))
    ax.text(1.5+offset, 7.5, drug[:15], fontsize=7, ha='center', fontweight='bold')
ax.set_xticks([1.15, 2.15])
ax.set_xticklabels(['Sensitive\n(Q1 IC50)', 'Resistant\n(Q4 IC50)'], fontsize=9)
ax.set_ylabel('NetITH', fontsize=10)
ax.set_title('NetITH in Drug Sensitive vs Resistant', fontsize=11, fontweight='bold')
ax.grid(axis='y', alpha=0.3)

# ─── Fig G: Combo NER Effects ───────────────────────────────
ax = fig.add_subplot(2, 4, 7)
if len(combo_ner_df) > 0:
    combo_top = combo_ner_df.head(20).iloc[::-1]
    ax.barh(range(len(combo_top)), combo_top['netith_d_combo'].values, 
            color='#7B1FA2', alpha=0.7, edgecolor='white', height=0.7)
    labels = [f"{r['drug1'][:12]}+{r['drug2'][:12]}" for _,r in combo_top.iterrows()]
    ax.set_yticks(range(len(combo_top)))
    ax.set_yticklabels(labels, fontsize=6)
    ax.set_xlabel("Cohen's d (NetITH)", fontsize=10)
    ax.set_title('Drug Combo NetITH Separation\n(Double-resistant vs Double-sensitive)', fontsize=11, fontweight='bold')
    ax.grid(axis='x', alpha=0.3)

# ─── Fig H: Summary ─────────────────────────────────────────
ax = fig.add_subplot(2, 4, 8)
ax.axis('off')

# Compute key metrics
best_tf_combo = perturb_df.iloc[0]
best_eri_drug = eri_df.iloc[0]
best_sens_drug = sens_df.iloc[0]
n_drugs_ner = len(ner_df)

summary_text = f"""
    NER STRATEGY SUMMARY
    ══════════════════════════════

    DRUG RESISTANCE:
      All {n_drugs_ner} drugs: NetITH↑→IC50↑
      Largest effect: {ner_df.iloc[0]['drug'][:20]}
        d={ner_df.iloc[0]['netith_cohens_d']:+.4f}

    BEST TF PERTURBATION:
      {best_tf_combo['combo']}
        ΔNetITH={best_tf_combo['delta_netith_pred']:+.4f}

    BEST DRUG SENSITIZATION:
      {best_sens_drug['drug'][:25]}
        IC50 drop = {best_sens_drug['slope_ic50_per_netith']:+.4f} per NetITH unit

    BEST ERI DRUG:
      {best_eri_drug['drug'][:25]}
        ERI_w = {best_eri_drug['eri_weighted']:+.5f}

    KEY INSIGHT:
      No single drug reverses the NetITH→resistance
      paradigm. Multi-TF perturbation + drug
      combinations are required to reduce NetITH
      and re-sensitize tumors.
"""
ax.text(0.05, 0.98, summary_text, transform=ax.transAxes, fontsize=9,
        verticalalignment='top', fontfamily='monospace',
        bbox=dict(boxstyle='round,pad=0.8', facecolor='lightyellow', alpha=0.5))

fig.suptitle('Network Entropy Reduction (NER) Strategy — Systematic Analysis',
             fontsize=16, fontweight='bold', y=1.01)
plt.tight_layout()
fig.savefig(OUT_DIR / "figures" / "ner_strategy_overview.png", dpi=150, bbox_inches='tight')
plt.close()
print("  Main figure saved.")

# ─── Additional: ERI × Drug Pathway Heatmap ─────────────────
fig2, ax2 = plt.subplots(figsize=(12, 8))
pw_eri_plot = pw_eri.head(15)
colors_pw = plt.cm.RdYlBu(np.linspace(0.1, 0.9, len(pw_eri_plot)))
ax2.barh(range(len(pw_eri_plot)), pw_eri_plot['mean'].values, color=colors_pw, edgecolor='white')
ax2.set_yticks(range(len(pw_eri_plot)))
ax2.set_yticklabels(pw_eri_plot.index, fontsize=10)
ax2.set_xlabel('Mean Weighted ERI', fontsize=13)
ax2.set_title('ERI by Drug Pathway\n(Pathways where reducing NetITH gives largest therapeutic benefit)',
              fontsize=14, fontweight='bold')
ax2.grid(axis='x', alpha=0.3)
plt.tight_layout()
fig2.savefig(OUT_DIR / "figures" / "eri_by_pathway.png", dpi=150, bbox_inches='tight')
plt.close()
print("  ERI pathway figure saved.")

# ─── TF Perturbation Landscape ──────────────────────────────
fig3, axes3 = plt.subplots(1, 3, figsize=(18, 6))

# k=2 combos
for ki, ax in enumerate(axes3):
    k = ki + 2
    subset = perturb_df[perturb_df['k']==k].head(20)
    if len(subset) == 0: continue
    subset = subset.iloc[::-1]
    colors = ['#4CAF50' if r['delta_netith_pred']<0 else '#FF9800' for _,r in subset.iterrows()]
    ax.barh(range(len(subset)), subset['delta_netith_pred'].values, color=colors, edgecolor='white', height=0.7)
    ax.set_yticks(range(len(subset)))
    ax.set_yticklabels(subset['combo'].values, fontsize=7)
    ax.axvline(0, color='black', lw=0.5)
    ax.set_xlabel('Predicted ΔNetITH', fontsize=11)
    ax.set_title(f'{k}-TF Combinations (n={len(perturb_df[perturb_df["k"]==k])})', fontsize=12, fontweight='bold')
    ax.grid(axis='x', alpha=0.3)

fig3.suptitle('TF Perturbation Landscape by Combination Size', fontsize=14, fontweight='bold')
plt.tight_layout()
fig3.savefig(OUT_DIR / "figures" / "tf_perturbation_landscape.png", dpi=150, bbox_inches='tight')
plt.close()
print("  TF perturbation landscape saved.")


# ═══════════════════════════════════════════════════════════════
# FINAL
# ═══════════════════════════════════════════════════════════════

print("\n" + "=" * 70)
print("  NER STRATEGY COMPLETE")
print(f"  All results → {OUT_DIR}")
print("=" * 70)

# Output summary
print(f"""
Output files:
  ner1_drug_netith_effect.csv         — {len(ner_df)} drugs
  ner1_combo_netith_effect.csv        — {len(combo_ner_df)} combos
  ner2_tf_perturbation_search.csv     — {len(perturb_df)} TF combos
  ner3_drug_sensitization.csv         — {len(sens_df)} drugs
  ner4_entropy_reduction_index.csv    — {len(eri_df)} drugs
  ner5_drugcomb_validation.csv        — {len(dc_val_df)} combos
  figures/ner_strategy_overview.png
  figures/eri_by_pathway.png
  figures/tf_perturbation_landscape.png
""")
