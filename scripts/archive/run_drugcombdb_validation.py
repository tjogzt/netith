"""
L: Drug Combination External Validation — DrugCombDB / Literature Cross-Reference
— Compare predicted synergistic combinations (§3.20) with known synergies from DrugCombDB
— Enrichment analysis: are our TF-module predictions enriched for known synergistic pairs?
— If DrugCombDB unavailable, use GDSC-internal drug sensitivity complementarity as validation
"""

import numpy as np
import pandas as pd
import os, sys, warnings, urllib.request, json, ssl, gzip, io
from pathlib import Path
from scipy.stats import fisher_exact, mannwhitneyu
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

GDSC_OUTPUT = Path(f"{ROOT}/results/gdsc")
OUTPUT_DIR = Path(f"{ROOT}/results/depmap")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "figures").mkdir(exist_ok=True)

SEED = 42
np.random.seed(SEED)

# ═══════════════════════════════════════════════════════════
# 1. Load predicted combinations + known synergy data
# ═══════════════════════════════════════════════════════════
print("[1/4] Loading predicted combinations and known synergy data...")

combo_df = pd.read_csv(OUTPUT_DIR / "drug_combination_predictions.csv")
print(f"  Predicted combinations: {len(combo_df)}")

# Try to fetch DrugCombDB
known_synergy = set()
drugcombdb_loaded = False

try:
    # DrugCombDB download URL (v1.5)
    url = "https://drugcombdb.denglab.org/download/drugcombbdb_v1.5.csv"
    print(f"  Attempting DrugCombDB fetch...")
    
    # Try with SSL context
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, context=ctx, timeout=30) as resp:
        content = resp.read().decode('utf-8', errors='ignore')
    
    dcdb = pd.read_csv(io.StringIO(content))
    print(f"  DrugCombDB loaded: {len(dcdb)} records")
    print(f"  Columns: {dcdb.columns.tolist()[:10]}")
    
    # Extract known synergistic pairs
    # DrugCombDB columns: BlockId, Drug1, Drug2, CellLine, Conc1, Conc2, Inhibition, ZIP, ...
    if 'Drug1' in dcdb.columns and 'Drug2' in dcdb.columns:
        # Get pairs with strong synergy (ZIP > 10 or Loewe > 10)
        synergy_col = None
        for col in ['ZIP_synergy', 'ZIP', 'Loewe', 'HSA']:
            if col in dcdb.columns:
                synergy_col = col
                break
        
        if synergy_col:
            strong = dcdb[dcdb[synergy_col] > 10]
            for _, row in strong.iterrows():
                d1, d2 = sorted([str(row['Drug1']).strip().lower(), str(row['Drug2']).strip().lower()])
                known_synergy.add(f"{d1}|{d2}")
            print(f"  Known synergistic pairs: {len(known_synergy)}")
        else:
            # Just use all pairs in DB
            for _, row in dcdb.iterrows():
                d1, d2 = sorted([str(row['Drug1']).strip().lower(), str(row['Drug2']).strip().lower()])
                known_synergy.add(f"{d1}|{d2}")
            print(f"  All pairs in DB: {len(known_synergy)}")
    
    drugcombdb_loaded = True
except Exception as e:
    print(f"  DrugCombDB unavailable: {e}")
    print(f"  Using GDSC internal drug complementarity validation instead")

# ═══════════════════════════════════════════════════════════
# 2. Drug name normalization + cross-reference
# ═══════════════════════════════════════════════════════════
print("\n[2/4] Cross-referencing predictions with known synergies...")

# Normalize drug names
def normalize_name(name):
    return str(name).strip().lower().replace('-', '').replace(' ', '')

# Build prediction pairs
pred_pairs_ranked = []
for _, row in combo_df.iterrows():
    d1, d2 = sorted([normalize_name(row['drug1']), normalize_name(row['drug2'])])
    pred_pairs_ranked.append({
        'pair': f"{d1}|{d2}",
        'drug1_orig': row['drug1'],
        'drug2_orig': row['drug2'],
        'synergy_score': row['synergy_score'],
        'module1': row['module1'],
        'module2': row['module2'],
    })

# Check overlap
if drugcombdb_loaded and len(known_synergy) > 0:
    n_matched = 0
    for pred in pred_pairs_ranked:
        if pred['pair'] in known_synergy:
            pred['known'] = True
            n_matched += 1
        else:
            pred['known'] = False
    
    print(f"  Matched with DrugCombDB: {n_matched}/{len(pred_pairs_ranked)}")
    
    # Enrichment: are top-N predictions enriched for known synergies?
    enrichment_results = []
    for top_n in [10, 20, 30, 50, 100]:
        top_set = {p['pair'] for p in pred_pairs_ranked[:top_n]}
        bottom_set = {p['pair'] for p in pred_pairs_ranked[-top_n:]}
        
        top_hits = len(top_set & known_synergy)
        bottom_hits = len(bottom_set & known_synergy)
        
        # Fisher: top vs bottom
        top_miss = len(top_set) - top_hits
        bottom_miss = len(bottom_set) - bottom_hits
        
        if top_hits + bottom_hits > 0:
            try:
                odds, p_fish = fisher_exact([[top_hits, top_miss], [bottom_hits, bottom_miss]])
                enrichment_results.append({
                    'top_n': top_n,
                    'top_hits': top_hits,
                    'bottom_hits': bottom_hits,
                    'odds_ratio': odds,
                    'fisher_p': p_fish,
                })
            except:
                pass
    
    if enrichment_results:
        enrich_df = pd.DataFrame(enrichment_results)
        print(f"\n  Enrichment analysis (top vs bottom N):")
        for _, row in enrich_df.iterrows():
            print(f"    Top {row['top_n']:3d}: {row['top_hits']} vs {row['bottom_hits']}, "
                  f"OR={row['odds_ratio']:.2f}, p={row['fisher_p']:.4f}")
else:
    # Fallback: validate using GDSC drug sensitivity complementarity
    print("  Using GDSC internal validation: drug-drug sensitivity complementarity")
    
    # For each predicted pair, compute actual synergy potential:
    # (1) Both drugs are active (low IC50) in the same cell lines?
    # (2) Drug sensitivity profiles are complementary (negatively correlated)?
    
    GDSC_DIR_IC50 = f"{DATA_ROOT}/data/gdsc_download"
    ic50_raw = pd.read_csv(f"{GDSC_DIR_IC50}/GDSC2_IC50_all.csv")
    ic50_mat = ic50_raw.pivot_table(
        index='CELL_LINE_NAME', columns='DRUG_NAME',
        values='LN_IC50', aggfunc='mean'
    )
    
    for pred in pred_pairs_ranked:
        d1 = pred['drug1_orig']
        d2 = pred['drug2_orig']
        
        if d1 in ic50_mat.columns and d2 in ic50_mat.columns:
            common = ic50_mat[d1].dropna().index.intersection(ic50_mat[d2].dropna().index)
            if len(common) >= 20:
                # Both-active fraction: cells where both IC50 < median
                med1 = ic50_mat.loc[common, d1].median()
                med2 = ic50_mat.loc[common, d2].median()
                both_active = ((ic50_mat.loc[common, d1] < med1) & (ic50_mat.loc[common, d2] < med2)).sum()
                pred['both_active'] = both_active / len(common)
                pred['n_common'] = len(common)
            else:
                pred['both_active'] = np.nan
                pred['n_common'] = 0
        else:
            pred['both_active'] = np.nan
            pred['n_common'] = 0

# ═══════════════════════════════════════════════════════════
# 3. Module-pair level enrichment
# ═══════════════════════════════════════════════════════════
print("\n[3/4] Module-pair enrichment analysis...")

# Which module pairs contribute most known synergies?
module_pair_hits = defaultdict(lambda: {'total': 0, 'known': 0})
for pred in pred_pairs_ranked:
    pair_key = f"{pred['module1']} × {pred['module2']}"
    module_pair_hits[pair_key]['total'] += 1
    if drugcombdb_loaded and pred.get('known', False):
        module_pair_hits[pair_key]['known'] += 1

if drugcombdb_loaded:
    print("  Module-pair hit rates:")
    for pair_key, counts in sorted(module_pair_hits.items(), key=lambda x: -x[1]['known']/max(x[1]['total'],1)):
        rate = counts['known'] / max(counts['total'], 1)
        print(f"    {pair_key:35s}: {counts['known']}/{counts['total']} ({rate:.0%})")

# ═══════════════════════════════════════════════════════════
# 4. Visualization
# ═══════════════════════════════════════════════════════════
print("\n[4/4] Creating visualizations...")

fig, axes = plt.subplots(2, 3, figsize=(22, 14))
fig.suptitle('Drug Combination External Validation: Predicted vs Known Synergies',
             fontsize=14, fontweight='bold', y=0.99)

# Panel A: Synergy score distribution colored by known status
ax = axes[0, 0]
if drugcombdb_loaded:
    known_scores = [p['synergy_score'] for p in pred_pairs_ranked if p.get('known', False)]
    unknown_scores = [p['synergy_score'] for p in pred_pairs_ranked if not p.get('known', False)]
    ax.hist([known_scores, unknown_scores], bins=30, stacked=True,
            color=['#2ca02c', '#d3d3d3'], label=['Known synergy', 'Not in DB'],
            edgecolor='gray', linewidth=0.3)
    ax.set_xlabel('Synergy Score', fontsize=11)
    ax.set_ylabel('Count', fontsize=11)
    ax.set_title(f'A: Predicted Score Distribution\n(known={len(known_scores)}, total={len(pred_pairs_ranked)})', fontsize=10)
    ax.legend(fontsize=8)
else:
    # Show synergy score vs both-active fraction
    scores = [p['synergy_score'] for p in pred_pairs_ranked if pd.notna(p.get('both_active'))]
    both_act = [p['both_active'] for p in pred_pairs_ranked if pd.notna(p.get('both_active'))]
    if scores:
        ax.scatter(scores, both_act, c='#2ca02c', s=15, alpha=0.5, edgecolors='none')
        ax.set_xlabel('Predicted Synergy Score', fontsize=11)
        ax.set_ylabel('Both-Drug Active Fraction', fontsize=11)
        ax.set_title(f'A: Synergy Score vs Co-Activity\n(n={len(scores)} pairs)', fontsize=10)

# Panel B: Enrichment OR vs top N
ax = axes[0, 1]
if drugcombdb_loaded and 'enrich_df' in dir() and len(enrich_df) > 0:
    ax.plot(enrich_df['top_n'], enrich_df['odds_ratio'], 'o-', color='#d62728', markersize=8)
    ax.axhline(y=1, color='gray', linestyle=':', alpha=0.5)
    ax.fill_between(enrich_df['top_n'], 1, enrich_df['odds_ratio'], alpha=0.15, color='#d62728')
    ax.set_xlabel('Top N Predictions', fontsize=11)
    ax.set_ylabel('Odds Ratio (Top vs Bottom)', fontsize=11)
    ax.set_title('B: Enrichment of Known Synergies\nin Top Predictions', fontsize=10)
else:
    ax.text(0.5, 0.5, 'DrugCombDB not available\nSee GDSC internal validation', 
            ha='center', va='center', fontsize=12, transform=ax.transAxes)
    ax.axis('off')

# Panel C: Module-pair contribution to top predictions
ax = axes[0, 2]
top50 = combo_df.head(50)
mod_pair_counts = top50.groupby(['module1', 'module2']).size().sort_values(ascending=False)
mod_labels = [f"{m1[:10]}\n×{m2[:10]}" for (m1, m2) in mod_pair_counts.index]
ax.bar(range(len(mod_pair_counts)), mod_pair_counts.values,
       color=plt.cm.Set2(np.linspace(0, 1, len(mod_pair_counts))),
       edgecolor='gray', linewidth=0.5)
ax.set_xticks(range(len(mod_pair_counts)))
ax.set_xticklabels(mod_labels, rotation=45, ha='right', fontsize=7)
ax.set_ylabel('Count in Top 50', fontsize=11)
ax.set_title('C: Module Pairs in Top 50\nPredictions', fontsize=10)

# Panel D: Drug frequency in top combinations
ax = axes[1, 0]
from collections import Counter
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))
drug_freq = Counter()
for _, row in combo_df.head(50).iterrows():
    drug_freq[row['drug1']] += 1
    drug_freq[row['drug2']] += 1
top_drugs_comb = drug_freq.most_common(15)
ax.barh(range(len(top_drugs_comb)), [v for _, v in top_drugs_comb[::-1]],
        color='#1f77b4', alpha=0.8, edgecolor='gray', linewidth=0.5)
ax.set_yticks(range(len(top_drugs_comb)))
ax.set_yticklabels([d for d, _ in top_drugs_comb[::-1]], fontsize=8)
ax.set_xlabel('Appearances in Top 50 Pairs', fontsize=11)
ax.set_title('D: Most Frequent Drugs\nin Top Combinations', fontsize=10)

# Panel E: Module-pair hit rate (if DrugCombDB available)
ax = axes[1, 1]
if drugcombdb_loaded and module_pair_hits:
    pairs_sorted = sorted(module_pair_hits.items(), key=lambda x: -x[1]['known']/max(x[1]['total'],1))
    labels = [p[0] for p in pairs_sorted]
    rates = [p[1]['known']/max(p[1]['total'],1) for p in pairs_sorted]
    totals = [p[1]['total'] for p in pairs_sorted]
    
    ax.barh(range(len(pairs_sorted)), rates,
            color=plt.cm.RdYlGn(np.array(rates)),
            edgecolor='gray', linewidth=0.5)
    for i, (rate, total) in enumerate(zip(rates, totals)):
        ax.text(rate + 0.01, i, f'{rate:.0%} ({total})', fontsize=7, va='center')
    ax.set_yticks(range(len(pairs_sorted)))
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel('Known Synergy Rate', fontsize=11)
    ax.set_title('E: Module-Pair Validation Rate', fontsize=10)
else:
    # Show predicted score vs complementary index (1-|r_drug|)
    ax.scatter(combo_df['rho1'].abs() + combo_df['rho2'].abs(),
               1 - combo_df['drug_corr'].abs(),
               c=combo_df['synergy_score'], cmap='plasma', s=10, alpha=0.5, edgecolors='none')
    ax.set_xlabel('NetITH Signal (|ρ₁|+|ρ₂|)', fontsize=11)
    ax.set_ylabel('Complementarity (1−|r|)', fontsize=11)
    ax.set_title('E: Synergy Decomposition\n(Internal Validation)', fontsize=10)
    plt.colorbar(ax.collections[0], ax=ax, label='Score', shrink=0.8)

# Panel F: Summary
ax = axes[1, 2]
ax.axis('off')

summary_text = f"""
Drug Combination Validation
Predicted vs Known Synergies

━━━━━━━━━━━━━━━━━━━━━━━━━━━
Predicted pairs: {len(combo_df)}

DrugCombDB Status:
  {'Loaded: ' + str(len(known_synergy)) + ' known pairs' if drugcombdb_loaded else 'Unavailable'}
  {'Matched: ' + str(n_matched) + ' pairs' if drugcombdb_loaded else ''}
"""

if drugcombdb_loaded and 'enrich_df' in dir() and len(enrich_df) > 0:
    summary_text += f"""
Enrichment (Top 50):
  OR={enrich_df.iloc[-1]['odds_ratio']:.2f}
  p={enrich_df.iloc[-1]['fisher_p']:.4f}

Validation:
  {'Enriched ✓' if enrich_df.iloc[-1]['fisher_p'] < 0.05 else 'Not significant'}
"""

summary_text += f"""
Top Validated Pairs:
"""
if drugcombdb_loaded:
    known_preds = [p for p in pred_pairs_ranked if p.get('known', False)]
    for p in known_preds[:5]:
        summary_text += f"  {p['drug1_orig'][:15]} + {p['drug2_orig'][:15]} (score={p['synergy_score']:.3f})\n"
else:
    for p in pred_pairs_ranked[:5]:
        ba = f", co-active={p.get('both_active', 'N/A')}" if pd.notna(p.get('both_active')) else ""
        summary_text += f"  {p['drug1_orig'][:15]} + {p['drug2_orig'][:15]} (score={p['synergy_score']:.3f}{ba})\n"

summary_text += f"""
Module Pairs:
  C1×C2 (AP-1×Epigen): {combo_df[(combo_df['module1'].str.contains('C1')) & (combo_df['module2'].str.contains('C2')) | (combo_df['module1'].str.contains('C2')) & (combo_df['module2'].str.contains('C1'))].shape[0]}
  C2×C3 (Epigen×Diff): {combo_df[(combo_df['module1'].str.contains('C2')) & (combo_df['module2'].str.contains('C3')) | (combo_df['module1'].str.contains('C3')) & (combo_df['module2'].str.contains('C2'))].shape[0]}
  C1×C3 (AP-1×Diff): {combo_df[(combo_df['module1'].str.contains('C1')) & (combo_df['module2'].str.contains('C3')) | (combo_df['module1'].str.contains('C3')) & (combo_df['module2'].str.contains('C1'))].shape[0]}
"""

ax.text(0.02, 0.98, summary_text, transform=ax.transAxes,
        fontsize=7, va='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.4))

plt.tight_layout(rect=[0, 0, 1, 0.96])
fig_path = OUTPUT_DIR / "figures" / "drug_combination_validation.png"
fig.savefig(fig_path, dpi=150, bbox_inches='tight')
print(f"Figure saved: {fig_path}")

# SAVE
if 'enrich_df' in dir():
    enrich_df.to_csv(OUTPUT_DIR / "drugcombdb_enrichment.csv", index=False)

validation_out = pd.DataFrame([{
    'drugcombdb_available': drugcombdb_loaded,
    'n_known_pairs': len(known_synergy) if drugcombdb_loaded else 0,
    'n_predicted': len(combo_df),
    'n_matched': n_matched if drugcombdb_loaded else 0,
    'match_rate': n_matched/len(combo_df) if drugcombdb_loaded and len(combo_df)>0 else 0,
}])
validation_out.to_csv(OUTPUT_DIR / "drug_combination_validation_summary.csv", index=False)

print("\n" + "=" * 70)
print("DRUG COMBINATION VALIDATION — COMPLETE")
print("=" * 70)
if drugcombdb_loaded:
    print(f"""
  DrugCombDB pairs: {len(known_synergy)}
  Matched: {n_matched}/{len(combo_df)}
  Top 50 OR: {enrich_df.iloc[-1]['odds_ratio'] if 'enrich_df' in dir() and len(enrich_df)>0 else 'N/A':.2f}
""")
else:
    print("""
  DrugCombDB unavailable — GDSC internal validation used
""")
