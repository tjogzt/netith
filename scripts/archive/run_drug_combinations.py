"""
H: GDSC Drug Combination Prediction
— Match drug targets to TF modules (§3.14)
— Predict synergistic combinations for high-NetITH tumors
— "AP-1 inhibitor + epigenetic drug" hypothesis testing
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import numpy as np
import pandas as pd
import os, sys, warnings, json
from pathlib import Path
from scipy.stats import spearmanr, mannwhitneyu
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

GDSC_OUTPUT = Path(str(REPO_ROOT / "results/gdsc"))
OUTPUT_DIR = Path(str(REPO_ROOT / "results/depmap"))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "figures").mkdir(exist_ok=True)

SEED = 42
np.random.seed(SEED)

# ═══════════════════════════════════════════════════════════
# 1. Build TF module → Drug target mapping
# ═══════════════════════════════════════════════════════════
print("[1/4] Building TF module → drug target mapping...")

# Define TF modules from §3.14
tf_modules = {
    'C1_AP1_Stress': ['JUN', 'FOS', 'STAT1', 'ATF4', 'TRIM22', 'REL', 'SFPQ'],
    'C2_Epigenetic_Dev': ['HEY2', 'FOXP3', 'DNMT3B', 'SMAD7', 'HEYL', 'HAND2', 'PAX3', 'HOXC13'],
    'C3_Differentiation': ['PAX5', 'ESR2', 'RARG', 'NR1I3', 'ZBTB16', 'CEBPD', 'TEAD2', 'MAFK'],
}

# Drug target annotation (manually curated from GDSC drug metadata)
# Format: drug_name → [list of primary targets/pathways]
drug_targets = {
    # AP-1/Stress pathway drugs
    'Trametinib': ['MEK', 'MAPK'],
    'Selumetinib': ['MEK', 'MAPK'],
    'Cobimetinib': ['MEK'],
    'Ulixertinib': ['ERK'],
    'SCH772984': ['ERK'],
    'Doramapimod': ['p38', 'MAPK'],
    'SB202190': ['p38', 'MAPK'],
    'JNK-IN-8': ['JNK'],
    'SP600125': ['JNK'],
    'Ruxolitinib': ['JAK', 'STAT'],
    'Fedratinib': ['JAK'],
    'TG101348': ['JAK', 'FLT3'],
    'Momelotinib': ['JAK'],
    'AZD1480': ['JAK'],
    'Bortezomib': ['NF-κB', 'Proteasome'],
    'Carfilzomib': ['NF-κB', 'Proteasome'],
    
    # Epigenetic drugs
    'Vorinostat': ['HDAC'],
    'Panobinostat': ['HDAC'],
    'Belinostat': ['HDAC'],
    'Entinostat': ['HDAC'],
    'Romidepsin': ['HDAC'],
    'Quisinostat': ['HDAC'],
    'Pracinostat': ['HDAC'],
    'Decitabine': ['DNMT'],
    'Azacitidine': ['DNMT'],
    'SGI-1027': ['DNMT'],
    'UNC0638': ['G9A', 'HMT'],
    'UNC0642': ['G9A', 'HMT'],
    'A-366': ['G9A', 'HMT'],
    'EPZ5676': ['DOT1L'],
    'EPZ004777': ['DOT1L'],
    'CPI-637': ['EP300', 'HAT'],
    'I-BET762': ['BRD4', 'BET'],
    'JQ1': ['BRD4', 'BET'],
    'OTX015': ['BRD4', 'BET'],
    'PFI-1': ['BRD4', 'BET'],
    'I-BRD9': ['BRD9'],
    
    # Differentiation / nuclear receptor drugs
    'Tamoxifen': ['ESR1', 'ESR2'],
    'Fulvestrant': ['ESR1'],
    'Bexarotene': ['RXR', 'RAR'],
    'Tretinoin': ['RAR'],
    'Bicalutamide': ['AR'],
    'Enzalutamide': ['AR'],
    
    # DNA damage (chemotherapy agents)
    'Cisplatin': ['DNA', 'Platinum'],
    'Carboplatin': ['DNA', 'Platinum'],
    'Oxaliplatin': ['DNA', 'Platinum'],
    'Temozolomide': ['DNA', 'Alkylating'],
    'Doxorubicin': ['DNA', 'Topoisomerase'],
    'Etoposide': ['DNA', 'Topoisomerase'],
    'Gemcitabine': ['DNA', 'Antimetabolite'],
    '5-Fluorouracil': ['DNA', 'Antimetabolite'],
    'Methotrexate': ['DNA', 'Antimetabolite'],
    'Camptothecin': ['DNA', 'Topoisomerase'],
    
    # Kinase inhibitors (broad)
    'Dasatinib': ['SRC', 'ABL', 'Multi-kinase'],
    'Bosutinib': ['SRC', 'ABL'],
    'Imatinib': ['ABL', 'KIT', 'PDGFR'],
    'Sunitinib': ['VEGFR', 'PDGFR', 'Multi-kinase'],
    'Sorafenib': ['RAF', 'VEGFR', 'Multi-kinase'],
    'Pazopanib': ['VEGFR', 'PDGFR', 'Multi-kinase'],
    'Erlotinib': ['EGFR'],
    'Gefitinib': ['EGFR'],
    'Lapatinib': ['EGFR', 'HER2'],
    
    # Cell cycle
    'Palbociclib': ['CDK4', 'CDK6'],
    'Abemaciclib': ['CDK4', 'CDK6'],
    'Ribociclib': ['CDK4', 'CDK6'],
    'Alisertib': ['AURKA'],
    'Tozasertib': ['AURKA', 'AURKB'],
    'BI-2536': ['PLK1'],
    'Volasertib': ['PLK1'],
    'MK-1775': ['WEE1'],
}

# ═══════════════════════════════════════════════════════════
# 2. Classify drugs by module targeting
# ═══════════════════════════════════════════════════════════
print("\n[2/4] Classifying GDSC drugs by TF module...")

# Load drug sensitivity data
GDSC_DIR_IC50 = str(DATA_ROOT / "gdsc_download")
ic50_raw = pd.read_csv(f"{GDSC_DIR_IC50}/GDSC2_IC50_all.csv")
all_drugs = sorted(ic50_raw['DRUG_NAME'].unique())
print(f"  GDSC drugs: {len(all_drugs)}")

# Load NetITH
netith_df = pd.read_csv(GDSC_OUTPUT / "gdsc_netith_cell_lines.csv", index_col=0)

# Match drugs to modules
module_drugs = defaultdict(list)
for drug in all_drugs:
    if drug in drug_targets:
        targets = drug_targets[drug]
        
        # Match against modules
        for mod_name, mod_tfs in tf_modules.items():
            matched = False
            for target in targets:
                # Direct TF match
                if target in mod_tfs:
                    module_drugs[mod_name].append(drug)
                    matched = True
                    break
                # Pathway match
                if mod_name == 'C1_AP1_Stress' and target in ['MEK', 'MAPK', 'ERK', 'JNK', 'p38', 'JAK', 'STAT', 'NF-κB']:
                    module_drugs[mod_name].append(drug)
                    matched = True
                    break
                if mod_name == 'C2_Epigenetic_Dev' and target in ['HDAC', 'DNMT', 'HMT', 'HAT', 'BRD4', 'BET', 'BRD9', 'G9A', 'DOT1L']:
                    module_drugs[mod_name].append(drug)
                    matched = True
                    break
                if mod_name == 'C3_Differentiation' and target in ['ESR1', 'ESR2', 'RAR', 'RXR', 'AR', 'VDR']:
                    module_drugs[mod_name].append(drug)
                    matched = True
                    break
            if matched:
                break

for mod_name, drugs in module_drugs.items():
    print(f"  {mod_name}: {len(drugs)} drugs — {', '.join(drugs[:8])}{'...' if len(drugs)>8 else ''}")

# ═══════════════════════════════════════════════════════════
# 3. Per-module drug sensitivity analysis
# ═══════════════════════════════════════════════════════════
print("\n[3/4] Per-module drug sensitivity × NetITH...")

ic50_mat = ic50_raw.pivot_table(
    index='CELL_LINE_NAME', columns='DRUG_NAME',
    values='LN_IC50', aggfunc='mean'
)

common_cells = sorted(set(netith_df.index) & set(ic50_mat.index))
netith_aligned = netith_df.loc[common_cells, 'NetITH']
ic50_aligned = ic50_mat.loc[common_cells]

module_drug_sensitivity = []
for mod_name, drugs in module_drugs.items():
    for drug in drugs:
        if drug not in ic50_aligned.columns:
            continue
        
        ic50_vals = ic50_aligned[drug].dropna()
        common_idx = ic50_vals.index.intersection(common_cells)
        if len(common_idx) < 30:
            continue
        
        rho, p = spearmanr(netith_aligned.loc[common_idx], ic50_vals.loc[common_idx])
        
        module_drug_sensitivity.append({
            'module': mod_name,
            'drug': drug,
            'rho': rho,
            'p_value': p,
            'n': len(common_idx),
        })

mod_drug_df = pd.DataFrame(module_drug_sensitivity)

# Module-level summary
print("\n  Module-level drug sensitivity summary:")
for mod_name in tf_modules.keys():
    mod_sub = mod_drug_df[mod_drug_df['module'] == mod_name]
    if len(mod_sub) == 0:
        continue
    print(f"    {mod_name}:")
    print(f"      n_drugs={len(mod_sub)}, mean ρ={mod_sub['rho'].mean():.3f}, "
          f"mean |ρ|={mod_sub['rho'].abs().mean():.3f}")
    print(f"      ρ>0 (resistance): {(mod_sub['rho']>0).sum()}, ρ<0 (sensitivity): {(mod_sub['rho']<0).sum()}")

# ═══════════════════════════════════════════════════════════
# 4. Drug combination synergy prediction
# ═══════════════════════════════════════════════════════════
print("\n[4/4] Predicting drug combination synergy...")

# Strategy: drugs from DIFFERENT modules that both show strong NetITH signal
# but in opposite directions (one is more effective at high NetITH, one at low)
# actually: given high NetITH = pan-drug resistance, focus on:
# - Module C1 drug (AP-1 inhibitor) + Module C2 drug (epigenetic) 
#   — rationale: AP-1 drives low-NetITH state, epigenetics can "lock" it

combinations = []
for mod1, drugs1 in module_drugs.items():
    for mod2, drugs2 in module_drugs.items():
        if mod1 >= mod2:  # avoid duplicates
            continue
        
        for d1 in drugs1:
            for d2 in drugs2:
                if d1 == d2:
                    continue
                
                # Get sensitivity profiles
                if d1 not in ic50_aligned.columns or d2 not in ic50_aligned.columns:
                    continue
                
                ic50_d1 = ic50_aligned[d1].dropna()
                ic50_d2 = ic50_aligned[d2].dropna()
                common_idx = ic50_d1.index.intersection(ic50_d2.index).intersection(common_cells)
                
                if len(common_idx) < 30:
                    continue
                
                # Individual drug effects
                rho1, p1 = spearmanr(netith_aligned.loc[common_idx], ic50_d1.loc[common_idx])
                rho2, p2 = spearmanr(netith_aligned.loc[common_idx], ic50_d2.loc[common_idx])
                
                # Drug-drug correlation (do they target different mechanisms?)
                drug_corr, drug_corr_p = spearmanr(ic50_d1.loc[common_idx], ic50_d2.loc[common_idx])
                
                # Synergy score: drugs from different modules with 
                # - low between-drug correlation (target different mechanisms)
                # - both have strong NetITH association
                # - high drug correlation = redundancy, low = complementarity
                
                synergy_score = (abs(rho1) + abs(rho2)) * (1 - abs(drug_corr))
                
                combinations.append({
                    'module1': mod1,
                    'module2': mod2,
                    'drug1': d1,
                    'drug2': d2,
                    'rho1': rho1,
                    'rho2': rho2,
                    'drug_corr': drug_corr,
                    'synergy_score': synergy_score,
                    'n_common': len(common_idx),
                })

combo_df = pd.DataFrame(combinations).sort_values('synergy_score', ascending=False)
print(f"  Total combinations: {len(combo_df)}")

# Top combinations
print(f"\n  Top 15 predicted synergistic combinations:")
for i, (_, row) in enumerate(combo_df.head(15).iterrows()):
    mod_pair = f"{row['module1'][:10]} + {row['module2'][:10]}"
    print(f"  {i+1:2d}. {row['drug1']:25s} + {row['drug2']:25s} "
          f"| ρ₁={row['rho1']:+.3f}, ρ₂={row['rho2']:+.3f}, "
          f"r_drug={row['drug_corr']:.3f}, score={row['synergy_score']:.3f}")

# Focus on C1_AP1 × C2_Epigenetic (the core hypothesis)
c1_c2 = combo_df[
    ((combo_df['module1'] == 'C1_AP1_Stress') & (combo_df['module2'] == 'C2_Epigenetic_Dev')) |
    ((combo_df['module1'] == 'C2_Epigenetic_Dev') & (combo_df['module2'] == 'C1_AP1_Stress'))
].sort_values('synergy_score', ascending=False)

print(f"\n  AP-1 × Epigenetic combinations: {len(c1_c2)}")
print(f"  Top 5 AP-1 × Epigenetic:")
for _, row in c1_c2.head(5).iterrows():
    print(f"    {row['drug1']:25s} + {row['drug2']:25s} score={row['synergy_score']:.3f}")

# ═══════════════════════════════════════════════════════════
# VISUALIZATION
# ═══════════════════════════════════════════════════════════
print("\nCreating visualizations...")

fig, axes = plt.subplots(2, 3, figsize=(22, 13))
fig.suptitle('GDSC Drug Combination Prediction: TF Module-Targeted Synergy',
             fontsize=14, fontweight='bold', y=0.99)

# Panel A: Module-level drug sensitivity
ax = axes[0, 0]
module_colors = {'C1_AP1_Stress': '#d62728', 'C2_Epigenetic_Dev': '#2ca02c',
                 'C3_Differentiation': '#1f77b4'}
for mod_name in tf_modules.keys():
    mod_sub = mod_drug_df[mod_drug_df['module'] == mod_name]
    if len(mod_sub) == 0:
        continue
    ax.scatter(np.random.normal(0, 0.05, len(mod_sub)), mod_sub['rho'],
               c=module_colors[mod_name], alpha=0.5, s=20, label=f'{mod_name} (n={len(mod_sub)})')
    ax.axhline(y=mod_sub['rho'].mean(), color=module_colors[mod_name],
               linestyle='-', linewidth=2, alpha=0.7)

ax.axhline(y=0, color='gray', linestyle=':', alpha=0.5)
ax.set_xticks([])
ax.set_ylabel('ρ (NetITH × Drug IC50)', fontsize=11)
ax.set_title('A: Module-Level Drug Sensitivity', fontsize=10)
ax.legend(fontsize=7)

# Panel B: Drug-drug correlation matrix (top drugs)
ax = axes[0, 1]
top_drugs_all = mod_drug_df.nlargest(20, 'rho').drop_duplicates('drug')['drug'].values
if len(top_drugs_all) > 12:
    top_drugs_all = top_drugs_all[:12]

drug_corr_mat = np.zeros((len(top_drugs_all), len(top_drugs_all)))
for i, d1 in enumerate(top_drugs_all):
    for j, d2 in enumerate(top_drugs_all):
        if d1 in ic50_aligned.columns and d2 in ic50_aligned.columns:
            common = ic50_aligned[d1].dropna().index.intersection(ic50_aligned[d2].dropna().index)
            if len(common) >= 30:
                drug_corr_mat[i, j] = spearmanr(
                    ic50_aligned.loc[common, d1], ic50_aligned.loc[common, d2]
                )[0]

im = ax.imshow(drug_corr_mat, cmap='RdBu_r', vmin=-0.5, vmax=1, aspect='auto')
ax.set_xticks(range(len(top_drugs_all)))
ax.set_xticklabels([d[:12] for d in top_drugs_all], rotation=90, fontsize=5)
ax.set_yticks(range(len(top_drugs_all)))
ax.set_yticklabels([d[:12] for d in top_drugs_all], fontsize=5)
ax.set_title('B: Drug-Drug Sensitivity Correlation', fontsize=10)
plt.colorbar(im, ax=ax, shrink=0.8)

# Panel C: Combination synergy by module pair
ax = axes[0, 2]
module_pairs = combo_df.groupby(['module1', 'module2'])['synergy_score'].agg(['mean', 'count']).reset_index()
module_pairs['pair'] = module_pairs['module1'] + ' × ' + module_pairs['module2']
module_pairs = module_pairs.sort_values('mean', ascending=False)

ax.barh(range(len(module_pairs)), module_pairs['mean'].values,
        color=plt.cm.viridis(np.linspace(0.2, 0.9, len(module_pairs))),
        edgecolor='gray', linewidth=0.5)
ax.set_yticks(range(len(module_pairs)))
ax.set_yticklabels(module_pairs['pair'].values, fontsize=7)
ax.set_xlabel('Mean Synergy Score', fontsize=11)
ax.set_title('C: Module-Pair Synergy Scores', fontsize=10)

# Panel D: Synergy score components scatter
ax = axes[1, 0]
top_combos = combo_df.head(100)
ax.scatter(top_combos['rho1'].abs() + top_combos['rho2'].abs(),
           1 - top_combos['drug_corr'].abs(),
           c=top_combos['synergy_score'], cmap='plasma', s=30, alpha=0.7,
           edgecolors='black', linewidth=0.2)
ax.set_xlabel('|ρ₁| + |ρ₂| (NetITH signal)', fontsize=11)
ax.set_ylabel('1 − |r_drug| (Complementarity)', fontsize=11)
ax.set_title('D: Synergy Components', fontsize=10)
plt.colorbar(ax.collections[0], ax=ax, label='Synergy Score', shrink=0.8)

# Panel E: AP-1 × Epigenetic — specific combinations
ax = axes[1, 1]
c1_c2_top = c1_c2.head(15)
ax.barh(range(len(c1_c2_top)), c1_c2_top['synergy_score'].values[::-1],
        color='#8c564b', alpha=0.8, edgecolor='gray', linewidth=0.5)
labels_e = [f"{row['drug1'][:15]} + {row['drug2'][:15]}" for _, row in c1_c2_top.iloc[::-1].iterrows()]
ax.set_yticks(range(len(c1_c2_top)))
ax.set_yticklabels(labels_e, fontsize=6)
ax.set_xlabel('Synergy Score', fontsize=11)
ax.set_title('E: AP-1 × Epigenetic Combinations', fontsize=10)

# Panel F: Summary
ax = axes[1, 2]
ax.axis('off')

summary_text = f"""
Drug Combination Prediction
TF Module-Targeted Synergy

━━━━━━━━━━━━━━━━━━━━━━━━━━━
TF Modules:
  C1 (AP-1/Stress): {len(module_drugs['C1_AP1_Stress'])} drugs
  C2 (Epigenetic): {len(module_drugs['C2_Epigenetic_Dev'])} drugs
  C3 (Differentiation): {len(module_drugs['C3_Differentiation'])} drugs

Total combinations: {len(combo_df)}

Top Strategy: AP-1 × Epigenetic
  Rationale: C1 drugs block the
  "low-NetITH stress-locked" state,
  C2 drugs prevent adaptive
  reprogramming via epigenetic
  plasticity.

Top 3 AP-1 × Epigenetic Pairs:
"""
for _, row in c1_c2.head(3).iterrows():
    summary_text += f"  {row['drug1'][:20]} + {row['drug2'][:20]}\n"
    summary_text += f"    score={row['synergy_score']:.3f}\n"

summary_text += f"""
Module-Level Drug Effects:
"""
for mod_name in tf_modules.keys():
    mod_sub = mod_drug_df[mod_drug_df['module'] == mod_name]
    if len(mod_sub) > 0:
        summary_text += f"  {mod_name[:15]}: {len(mod_sub)} drugs, mean ρ={mod_sub['rho'].mean():+.3f}\n"

ax.text(0.02, 0.98, summary_text, transform=ax.transAxes,
        fontsize=7, va='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='lavender', alpha=0.4))

plt.tight_layout(rect=[0, 0, 1, 0.96])
fig_path = OUTPUT_DIR / "figures" / "drug_combination_synergy.png"
fig.savefig(fig_path, dpi=150, bbox_inches='tight')
print(f"Figure saved: {fig_path}")

# ═══════════════════════════════════════════════════════════
# SAVE
# ═══════════════════════════════════════════════════════════
mod_drug_df.to_csv(OUTPUT_DIR / "drug_module_sensitivity.csv", index=False)
combo_df.to_csv(OUTPUT_DIR / "drug_combination_predictions.csv", index=False)

print("\n" + "=" * 70)
print("DRUG COMBINATION PREDICTION — COMPLETE")
print("=" * 70)
print(f"""
  TF modules: {len(tf_modules)}
  Module drugs: {sum(len(v) for v in module_drugs.values())}
  Combinations: {len(combo_df)}
  Top pair: {c1_c2.iloc[0]['drug1']} + {c1_c2.iloc[0]['drug2']} (score={c1_c2.iloc[0]['synergy_score']:.3f})
  
Output:
  {OUTPUT_DIR}/drug_module_sensitivity.csv
  {OUTPUT_DIR}/drug_combination_predictions.csv
  {OUTPUT_DIR}/figures/drug_combination_synergy.png
""")
