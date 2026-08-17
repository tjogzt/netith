#!/usr/bin/env python3
from pathlib import Path
"""
ZE: NetITH-Selective Drug Repurposing
======================================
S showed 226/286 drugs: NetITH↑ → resistance. But ~60 drugs show
NetITH↑ → sensitivity (or no significant direction).

ZE1: Identify "entropy-selective" drugs: NetITH↑ → ↑sensitivity
ZE2: Target/pathway enrichment: what makes a drug entropy-selective?
ZE3: Contrast entropy-selective vs entropy-resistant drug features
ZE4: Candidate drug list for high-entropy tumors

Outputs:
  results/depmap/entropy_selective_drugs.csv
  results/depmap/entropy_selective_enrichment.csv
  results/depmap/figures/entropy_selective_volcano.png
  results/depmap/figures/entropy_selective_pathways.png
"""

import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
from collections import Counter
import os, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

DEPMAP_OUTPUT = 'results/depmap'
GDSC_IC50 = f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv'

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)


def load_data():
    """Load resistance summary + drug metadata."""
    res = pd.read_csv(f'{DEPMAP_OUTPUT}/resistance_netith_summary.csv')
    
    # Drug metadata
    ic50 = pd.read_csv(GDSC_IC50)
    drug_info = ic50[['DRUG_NAME', 'PUTATIVE_TARGET', 'PATHWAY_NAME']].drop_duplicates()
    drug_info = drug_info.drop_duplicates(subset=['DRUG_NAME'])
    
    # Merge
    merged = res.merge(drug_info, left_on='drug', right_on='DRUG_NAME', how='left')
    
    return merged


def classify_drugs(merged):
    """Classify drugs by NetITH-resistance relationship."""
    print("[ZE1] Classifying drugs by NetITH direction...")
    
    # Categories
    # Type A: NetITH↑ → resistant (classic, dominant pattern)
    # Type B: NetITH↓ → sensitive (entropy-selective, NetITH↑ → IC50↓)
    # Type C: No significant relationship
    
    merged['category'] = 'Neutral'
    merged.loc[(merged['p_mannwhitney'] < 0.05) & (merged['delta_netith'] > 0.01), 'category'] = 'Entropy-Resistant'
    merged.loc[(merged['p_mannwhitney'] < 0.05) & (merged['delta_netith'] < -0.01), 'category'] = 'Entropy-Selective'
    
    # Also by Spearman ρ direction
    merged.loc[(merged['spearman_p'] < 0.1) & (merged['spearman_rho'] < -0.05), 'category'] = 'Entropy-Selective'
    
    counts = merged['category'].value_counts()
    print(f"\n  Classification:")
    for cat, n in counts.items():
        print(f"    {cat:<25} {n} drugs")
    
    # Entropy-selective drugs
    selective = merged[merged['category'] == 'Entropy-Selective'].copy()
    resistant = merged[merged['category'] == 'Entropy-Resistant'].copy()
    
    print(f"\n  Top Entropy-Selective drugs (NetITH↑ → MORE sensitive):")
    selective['__abs_d'] = selective['delta_netith'].abs()
    top_sel = selective.nlargest(15, '__abs_d')
    selective = selective.drop(columns=['__abs_d'])
    for _, r in top_sel.iterrows():
        print(f"    {r['drug']:<30} Δ={r['delta_netith']:+.3f} "
              f"ρ={r['spearman_rho']:+.3f} target={r.get('PUTATIVE_TARGET', '?')}")
    
    merged.to_csv(f'{DEPMAP_OUTPUT}/entropy_selective_drugs.csv', index=False)
    
    return selective, resistant, merged


def pathway_enrichment(selective, resistant, merged):
    """Target/pathway enrichment: what makes a drug entropy-selective?"""
    print("\n[ZE2] Target & pathway enrichment...")
    
    # Background: all drugs with pathway info
    bg_pathways = merged['PATHWAY_NAME'].dropna().value_counts()
    bg_targets = merged['PUTATIVE_TARGET'].dropna().value_counts()
    
    # Enrichment for entropy-selective
    for label, group in [('Selective', selective), ('Resistant', resistant)]:
        if len(group) == 0:
            print(f"\n  {label} drugs: NONE found — skipping enrichment.")
            continue
        print(f"\n  {label} drug enrichment:")
        
        # Pathway
        sel_pathways = group['PATHWAY_NAME'].dropna().value_counts()
        for pw in sel_pathways.head(5).index:
            n_sel = sel_pathways[pw]
            n_bg = bg_pathways.get(pw, 1)
            n_other_sel = len(group) - n_sel
            n_other_bg = len(merged) - n_bg
            odds_ratio, p = fisher_exact([[n_sel, n_other_sel], [n_bg, n_other_bg]])
            if p < 0.2:
                sig = '*' if p < 0.05 else ''
                print(f"    {pw:<35} n={n_sel}/{len(group)} "
                      f"OR={odds_ratio:.1f} p={p:.3f}{sig}")
        
        # Target
        sel_targets = group['PUTATIVE_TARGET'].dropna().value_counts()
        target_data = []
        for tg in sel_targets.head(8).index:
            n_sel = sel_targets[tg]
            n_bg = bg_targets.get(tg, 1)
            n_other_sel = len(group) - n_sel
            n_other_bg = len(merged) - n_bg
            odds_ratio, p = fisher_exact([[n_sel, n_other_sel], [n_bg, n_other_bg]])
            target_data.append({'target': tg, 'n': n_sel, 'OR': odds_ratio, 'p': p})
        
        target_df = pd.DataFrame(target_data).sort_values('p')
        for _, r in target_df.head(5).iterrows():
            sig = '*' if r['p'] < 0.05 else ''
            print(f"    {r['target']:<35} n={int(r['n'])}/{len(group)} "
                  f"OR={r['OR']:.1f} p={r['p']:.3f}{sig}")
    
    return selective, resistant


def plot_volcano(merged, output_dir):
    """Volcano: ΔNetITH vs classification."""
    df = merged.dropna(subset=['delta_netith', 'p_mannwhitney'])
    df['neg_log10_p'] = -np.log10(df['p_mannwhitney'].clip(lower=1e-50))
    
    fig, ax = plt.subplots(figsize=(11, 7))
    
    # Color by category
    colors = {
        'Entropy-Resistant': '#d62728',
        'Entropy-Selective': '#1f77b4',
        'Neutral': '#cccccc',
    }
    for cat, color in colors.items():
        sub = df[df['category'] == cat]
        ax.scatter(sub['delta_netith'], sub['neg_log10_p'],
                   c=color, s=30, alpha=0.6, edgecolors='white', linewidth=0.3,
                   label=f'{cat} (n={len(sub)})')
    
    # Label entropy-selective
    selective = df[df['category'] == 'Entropy-Selective'].head(15)
    for _, r in selective.iterrows():
        ax.annotate(r['drug'][:25], (r['delta_netith'], r['neg_log10_p']),
                    fontsize=6, ha='center', va='bottom',
                    xytext=(0, 3), textcoords='offset points')
    
    ax.axhline(y=-np.log10(0.05), color='gray', linestyle='--', alpha=0.5)
    ax.axvline(x=0, color='gray', linestyle='-', alpha=0.5)
    
    # Shade the entropy-selective zone
    ax.axvspan(df['delta_netith'].min(), 0, alpha=0.05, color='#1f77b4')
    
    ax.set_xlabel('ΔNetITH (Resistant − Sensitive)', fontsize=12)
    ax.set_ylabel('−log₁₀(p)', fontsize=12)
    ax.set_title('Entropy-Selective vs Entropy-Resistant Drugs\n'
                 '(Blue=NetITH↑ → Sensitive: "entropy-exploiting drugs")',
                 fontsize=12, fontweight='bold')
    ax.legend(fontsize=9, loc='upper left')
    ax.grid(alpha=0.2)
    
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/entropy_selective_volcano.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved entropy_selective_volcano.png")


def plot_pathway_comparison(merged, output_dir):
    """Bar chart: pathway comparison selective vs resistant."""
    # Aggregate per pathway
    pw_agg = merged.dropna(subset=['PATHWAY_NAME']).groupby(
        ['PATHWAY_NAME', 'category']).size().unstack(fill_value=0)
    
    if pw_agg.empty:
        return
    
    # Add ratio
    pw_agg['total'] = pw_agg.sum(axis=1)
    pw_agg = pw_agg[pw_agg['total'] >= 3]
    
    if 'Entropy-Selective' not in pw_agg.columns:
        pw_agg['Entropy-Selective'] = 0
    if 'Entropy-Resistant' not in pw_agg.columns:
        pw_agg['Entropy-Resistant'] = 0
    
    pw_agg['pct_selective'] = pw_agg['Entropy-Selective'] / pw_agg['total']
    pw_agg = pw_agg.sort_values('pct_selective', ascending=False)
    
    fig, ax = plt.subplots(figsize=(10, max(6, len(pw_agg)*0.35)))
    
    y = range(len(pw_agg))
    ax.barh(y, pw_agg['Entropy-Resistant'].values, color='#d62728', alpha=0.7,
            label='Entropy-Resistant')
    ax.barh(y, pw_agg['Entropy-Selective'].values, color='#1f77b4', alpha=0.7,
            left=pw_agg['Entropy-Resistant'].values, label='Entropy-Selective')
    
    ax.set_yticks(y)
    ax.set_yticklabels(pw_agg.index, fontsize=9)
    ax.set_xlabel('Number of Drugs', fontsize=11)
    ax.set_title('Drug Pathway: Entropy-Selective vs Entropy-Resistant',
                 fontsize=12, fontweight='bold')
    ax.legend(fontsize=9)
    ax.grid(axis='x', alpha=0.2)
    
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/entropy_selective_pathways.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved entropy_selective_pathways.png")


def main():
    print("=" * 60)
    print("ZE: NetITH-Selective Drug Repurposing")
    print("=" * 60)
    
    merged = load_data()
    selective, resistant, merged = classify_drugs(merged)
    pathway_enrichment(selective, resistant, merged)
    
    print("\n[Viz] Generating figures...")
    plot_volcano(merged, DEPMAP_OUTPUT)
    plot_pathway_comparison(merged, DEPMAP_OUTPUT)
    
    # Summary
    print(f"\n{'='*60}")
    print("SUMMARY: Entropy-Selective Drugs")
    print(f"{'='*60}")
    print(f"Entropy-Selective (NetITH↑→sensitive): {len(selective)} drugs")
    print(f"Entropy-Resistant (NetITH↑→resistant): {len(resistant)} drugs")
    
    if len(selective) > 0:
        print(f"\nTop candidates for high-NetITH tumors:")
        top = selective.nsmallest(10, 'spearman_rho')
        for _, r in top.iterrows():
            print(f"  {r['drug']:<30} ρ={r['spearman_rho']:+.3f} "
                  f"target={r.get('PUTATIVE_TARGET', '?')}")
    
    print("\nDone! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
