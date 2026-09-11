#!/usr/bin/env python3
from pathlib import Path
"""
Z-1: NetITH-Guided Drug Combination Discovery
==============================================
DrugComb v1.4 has 1.2M combination records with synergy scores (ZIP, Loewe, HSA).
Z-1 asks: Do drug pairs show different synergy patterns in high-NetITH vs low-NetITH
cell lines? Which combinations are specifically effective in high-entropy tumors?

Z-1a: Stratify DrugComb synergy by NetITH (high vs low tertile)
Z-1b: Find pairs where synergy ↑ in high-NetITH (entropy-dependent synergy)
Z-1c: Enrichment: do GDSC-predicted resistance-bypass pairs appear in DrugComb?
Z-1d: Rank combinations by NetITH-specific synergy score

Outputs:
  results/depmap/drugcomb_netith_synergy.csv
  results/depmap/drugcomb_netith_enrichment.csv
  results/depmap/figures/drugcomb_netith_volcano.png
"""

import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr, fisher_exact
import os, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

DEPMAP_OUTPUT = 'results/depmap'
DRUGCOMB_CSV = '/tmp/drugcomb_v14_summary.csv'
DRUGCOMB_KNOWN = '/tmp/drugcomb_known_synergy.txt'
DRUGCOMB_ALL = '/tmp/drugcomb_all_pairs.txt'
GDSC_IC50 = f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv'

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)


def load_data():
    """Load DrugComb summary + GDSC NetITH + drug mapping."""
    print("[Z-1a] Loading DrugComb data...")

    # DrugComb summary (sample for speed)
    dc = pd.read_csv(DRUGCOMB_CSV, nrows=500000, low_memory=False)
    print(f"  DrugComb records (sampled): {len(dc):,}")
    print(f"  Columns: {dc.columns.tolist()[:15]}")

    # Key columns expected: drug_row, drug_col, cell_line_name, synergy_zip, synergy_loewe, ...
    # Find synergy columns
    zip_cols = [c for c in dc.columns if 'zip' in c.lower()]
    loewe_cols = [c for c in dc.columns if 'loewe' in c.lower()]
    cell_cols = [c for c in dc.columns if 'cell' in c.lower()]
    drug_cols_a = [c for c in dc.columns if 'drug' in c.lower() and 'row' in c.lower()]
    drug_cols_b = [c for c in dc.columns if 'drug' in c.lower() and 'col' in c.lower()]

    print(f"  ZIP cols: {zip_cols}")
    print(f"  Loewe cols: {loewe_cols}")
    print(f"  Cell cols: {cell_cols}")
    print(f"  Drug row/col: {drug_cols_a}, {drug_cols_b}")

    # Use detected columns
    zip_key = zip_cols[0] if zip_cols else 'synergy_zip'
    cell_key = cell_cols[0] if cell_cols else 'cell_line_name'
    drug_a_key = drug_cols_a[0] if drug_cols_a else 'drug_row'
    drug_b_key = drug_cols_b[0] if drug_cols_b else 'drug_col'

    # Filter to rows with synergy scores
    dc_valid = dc.dropna(subset=[zip_key]).copy()
    dc_valid['pair_id'] = dc_valid[drug_a_key].astype(str) + ' + ' + dc_valid[drug_b_key].astype(str)
    dc_valid['cell_clean'] = dc_valid[cell_key].astype(str).str.strip().str.upper()
    print(f"  Valid synergy records: {len(dc_valid):,}")

    # Load NetITH
    netith = pd.read_csv('results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)
    netith.index = netith.index.str.strip().str.upper()
    print(f"  GDSC NetITH cell lines: {len(netith)}")

    # Map DrugComb cells to NetITH
    dc_valid['netith'] = dc_valid['cell_clean'].map(dict(zip(netith.index, netith['NetITH'])))
    dc_with_netith = dc_valid.dropna(subset=['netith'])
    print(f"  DrugComb records with NetITH: {len(dc_with_netith):,}")

    # Known synergies
    known_set = set()
    with open(DRUGCOMB_KNOWN) as f:
        for line in f:
            known_set.add(line.strip().lower())
    print(f"  Known synergistic pairs: {len(known_set):,}")

    return dc_with_netith, zip_key, known_set, netith


def stratify_by_netith(dc_df, zip_key):
    """Z-1a: Stratify synergy by NetITH tertile."""
    print("\n[Z-1b] Stratifying DrugComb synergy by NetITH tertile...")

    if len(dc_df) < 100:
        print("  Too few records for analysis")
        return pd.DataFrame()

    q33, q67 = dc_df['netith'].quantile([0.33, 0.67])
    print(f"  NetITH tertiles: Low<{q33:.3f}, Mid, High>{q67:.3f}")

    low = dc_df[dc_df['netith'] <= q33]
    mid = dc_df[(dc_df['netith'] > q33) & (dc_df['netith'] <= q67)]
    high = dc_df[dc_df['netith'] > q67]

    for label, group in [('Low NetITH', low), ('Mid NetITH', mid), ('High NetITH', high)]:
        print(f"  {label}: n={len(group):,}, ZIP={group[zip_key].mean():.3f}±{group[zip_key].std():.3f}")

    # Per-pair: compute NetITH-synergy correlation
    pair_counts = dc_df['pair_id'].value_counts()
    common_pairs = pair_counts[pair_counts >= 10].index.tolist()[:200]

    pair_results = []
    for pair in common_pairs:
        sub = dc_df[dc_df['pair_id'] == pair]
        if len(sub) < 10:
            continue
        rho, p = spearmanr(sub['netith'], sub[zip_key])
        pair_results.append({
            'pair_id': pair,
            'n': len(sub),
            'rho_netith_zip': rho,
            'p_netith_zip': p,
            'mean_zip': sub[zip_key].mean(),
            'zip_high': sub[sub['netith'] > q67][zip_key].mean() if len(sub[sub['netith'] > q67]) >= 3 else np.nan,
            'zip_low': sub[sub['netith'] <= q33][zip_key].mean() if len(sub[sub['netith'] <= q33]) >= 3 else np.nan,
        })

    pair_df = pd.DataFrame(pair_results).dropna(subset=['zip_high', 'zip_low'])
    pair_df['delta_zip'] = pair_df['zip_high'] - pair_df['zip_low']
    pair_df = pair_df.sort_values('delta_zip', ascending=False)
    pair_df.to_csv(f'{DEPMAP_OUTPUT}/drugcomb_netith_synergy.csv', index=False)

    # Top pairs where high NetITH → more synergy
    print(f"\n  Top entropy-dependent synergistic pairs:")
    for _, r in pair_df.head(10).iterrows():
        sig = '*' if r['p_netith_zip'] < 0.05 else ''
        print(f"    {r['pair_id']:<45} ΔZIP={r['delta_zip']:+.3f} ρ={r['rho_netith_zip']:+.3f}{sig}")

    return pair_df


def enrichment_analysis(pair_df, known_set):
    """Z-1c: Are entropy-synergistic pairs enriched in known DrugComb synergies?"""
    print("\n[Z-1c] Enrichment analysis...")

    if len(pair_df) < 5:
        return

    # Top 10% entropy-dependent pairs
    top_n = max(5, len(pair_df) // 10)
    top_pairs = pair_df.head(top_n)['pair_id'].str.lower().tolist()

    n_top_known = sum(1 for p in top_pairs if p in known_set)
    n_other = len(pair_df) - top_n

    # Count known among the rest
    rest_pairs = pair_df.iloc[top_n:]['pair_id'].str.lower().tolist()
    n_rest_known = sum(1 for p in rest_pairs if p in known_set)

    if n_other > 0:
        odds_ratio, p = fisher_exact([
            [n_top_known, top_n - n_top_known],
            [n_rest_known, n_other - n_rest_known]
        ])
        print(f"  Top entropy-dep pairs vs known synergies:")
        print(f"    Known among top: {n_top_known}/{top_n} ({100*n_top_known/top_n:.1f}%)")
        print(f"    Known among rest: {n_rest_known}/{n_other} ({100*n_rest_known/n_other:.1f}%)")
        print(f"    OR={odds_ratio:.2f}, Fisher p={p:.4f}")

    enrichment = pd.DataFrame([{
        'top_n': top_n, 'top_known': n_top_known,
        'rest_n': n_other, 'rest_known': n_rest_known,
        'OR': odds_ratio if n_other > 0 else np.nan,
        'p': p if n_other > 0 else np.nan,
    }])
    enrichment.to_csv(f'{DEPMAP_OUTPUT}/drugcomb_netith_enrichment.csv', index=False)


def plot_volcano(pair_df):
    """Volcano: ΔZIP vs -log10(p)."""
    if len(pair_df) < 5:
        return

    df = pair_df.dropna(subset=['delta_zip', 'p_netith_zip']).copy()
    df['neg_log10_p'] = -np.log10(df['p_netith_zip'].clip(lower=1e-30))

    fig, ax = plt.subplots(figsize=(10, 7))
    colors = ['#d62728' if d > 0 else '#1f77b4' for d in df['delta_zip']]
    ax.scatter(df['delta_zip'], df['neg_log10_p'], c=colors, s=20, alpha=0.5, edgecolors='white')

    # Label top pairs
    for _, r in df.nlargest(8, 'delta_zip').iterrows():
        ax.annotate(r['pair_id'][:35], (r['delta_zip'], r['neg_log10_p']),
                    fontsize=6, ha='center', va='bottom',
                    xytext=(0, 3), textcoords='offset points')

    ax.axhline(y=-np.log10(0.05), color='gray', linestyle='--', alpha=0.5)
    ax.axvline(x=0, color='gray', alpha=0.5)

    ax.set_xlabel('ΔZIP (High NetITH − Low NetITH)', fontsize=12)
    ax.set_ylabel('−log₁₀(p)', fontsize=12)
    ax.set_title('DrugComb: NetITH-Dependent Synergy\n(Red = more synergy in high-entropy cell lines)',
                 fontsize=12, fontweight='bold')
    ax.grid(alpha=0.2)

    plt.tight_layout()
    fig.savefig(f'{DEPMAP_OUTPUT}/figures/drugcomb_netith_volcano.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved drugcomb_netith_volcano.png")


def main():
    print("=" * 60)
    print("Z-1: NetITH-Guided Drug Combination Discovery")
    print("=" * 60)

    dc_df, zip_key, known_set, netith = load_data()
    pair_df = stratify_by_netith(dc_df, zip_key)
    enrichment_analysis(pair_df, known_set)
    plot_volcano(pair_df)

    print(f"\n{'='*60}")
    print("SUMMARY: NetITH × Drug Synergy")
    print(f"{'='*60}")
    if len(pair_df) > 0:
        high_entropy_pairs = pair_df[pair_df['delta_zip'] > 0]
        print(f"  Pairs with enhanced synergy in high-NetITH: {len(high_entropy_pairs)}")
        print(f"  Top recommendation: {pair_df.iloc[0]['pair_id']} "
              f"(ΔZIP={pair_df.iloc[0]['delta_zip']:+.3f})")
    print("\nDone! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
