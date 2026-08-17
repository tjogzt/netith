#!/usr/bin/env python3
from pathlib import Path
"""
T: JUN/AP-1 Therapeutic Intervention Prediction
=================================================
Logic chain:
  Q: JUN ablation → NetITH↑ (JUN is "NetITH suppressor")
  S: Drug resistance → JUN activity↓ + NetITH↑
  T: Drugs that ↑JUN activity → ↓NetITH → may reverse resistance

Analysis:
  T1: Screen GDSC for "JUN agonists" (drugs where JUN↑ → IC50↓)
  T2: JUN agonists vs NetITH-resistance: do they show unique patterns?
  T3: "JUN restoration therapy" — identify drugs that simultaneously
      correlate with JUN↑ AND NetITH↓ AND lower resistance

Outputs:
  results/depmap/jun_agonist_screen.csv
  results/depmap/jun_therapy_candidates.csv
  results/depmap/figures/jun_agonist_waterfall.png
"""

import pandas as pd
import numpy as np
from scipy.stats import spearmanr
import os, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

GDSC_DATA = 'data/gdsc'
DEPMAP_OUTPUT = 'results/depmap'
GDSC_IC50 = f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv'

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)


def load_data():
    print("[1] Loading...")
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map['ensg'] = ensg_map['ensg'].str.strip('"')
    ensg_map['symbol'] = ensg_map['symbol'].str.strip('"')
    symbol_to_ensg = dict(zip(ensg_map['symbol'], ensg_map['ensg']))
    ensg_to_symbol = dict(zip(ensg_map['ensg'], ensg_map['symbol']))

    # Expression
    expr = pd.read_csv(f'{GDSC_DATA}/rna_expr.csv', index_col=0)
    expr.index = expr.index.str.strip('"')

    # Cell line mapping
    cell_annot = pd.read_csv(f'{GDSC_DATA}/cell_annot.csv', index_col=0)
    cel_to_cell_line = cell_annot['Factor.Value.cell_line.'].to_dict()
    cel_names = expr.columns.tolist()
    cell_line_names = [cel_to_cell_line.get(c, c) for c in cel_names]

    # Map JUN expression
    jun_ensg = symbol_to_ensg.get('JUN')
    if jun_ensg and jun_ensg in expr.index:
        jun_expr_raw = expr.loc[jun_ensg].values
        jun_expr = (jun_expr_raw - jun_expr_raw.mean()) / (jun_expr_raw.std() + 1e-10)
    else:
        print("  JUN not found!")
        return None

    # IC50
    ic50_raw = pd.read_csv(GDSC_IC50)
    ic50_mat = ic50_raw.pivot_table(
        values='LN_IC50', index='CELL_LINE_NAME',
        columns='DRUG_NAME', aggfunc='mean')
    print(f"  IC50: {ic50_mat.shape[1]} drugs × {ic50_mat.shape[0]} cells")

    # NetITH
    netith = pd.read_csv(f'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)
    netith.index = netith.index.str.strip()

    # Build unified dataframe
    records = []
    for i, cel in enumerate(cel_names):
        cl = cel_to_cell_line.get(cel, cel)
        if cl in ic50_mat.index:
            records.append({
                'cel_line': cl,
                'jun_z': jun_expr[i],
                'netith': netith.loc[cl, 'NetITH'] if cl in netith.index else np.nan
            })

    df = pd.DataFrame(records).dropna(subset=['netith'])
    print(f"  Unified: {len(df)} cells with JUN + NetITH")

    return df, ic50_mat, cel_names, cel_to_cell_line, netith


def screen_jun_agonists(df, ic50_mat):
    print("\n[T1] Screening JUN agonists across drugs...")

    results = []
    common_cells = set(df['cel_line'])

    # Build merged DF: drug IC50 + JUN + NetITH
    df_idx = df.set_index('cel_line')

    for drug in ic50_mat.columns:
        drug_vals = ic50_mat[drug].dropna()
        valid = sorted(common_cells & set(drug_vals.index))
        if len(valid) < 30:
            continue

        # Build clean sub dataframe (handle duplicates by mean)
        jun_z = df_idx.loc[df_idx.index.isin(valid), 'jun_z'].groupby(level=0).mean()
        netith_z = df_idx.loc[df_idx.index.isin(valid), 'netith'].groupby(level=0).mean()
        ic50_z = drug_vals.reindex(jun_z.index).dropna()
        common_idx = jun_z.index.intersection(ic50_z.index)

        if len(common_idx) < 30:
            continue

        jz = jun_z.reindex(common_idx).values
        iz = ic50_z.reindex(common_idx).values
        nz = netith_z.reindex(common_idx).values

        # JUN × IC50
        rho_jun, p_jun = spearmanr(jz, iz)

        # NetITH × IC50
        rho_netith, p_netith = spearmanr(nz, iz)

        # JUN × NetITH
        rho_jn, p_jn = spearmanr(jz, nz)

        results.append({
            'drug': drug,
            'n': len(common_idx),
            'rho_jun_ic50': rho_jun, 'p_jun_ic50': p_jun,
            'rho_netith_ic50': rho_netith, 'p_netith_ic50': p_netith,
            'rho_jun_netith': rho_jn, 'p_jun_netith': p_jn,
        })

    res = pd.DataFrame(results).sort_values('rho_jun_ic50')
    res.to_csv(f'{DEPMAP_OUTPUT}/jun_agonist_screen.csv', index=False)

    # Classification
    jun_ag = res[(res['p_jun_ic50'] < 0.05) & (res['rho_jun_ic50'] < -0.1)]
    jun_antag = res[(res['p_jun_ic50'] < 0.05) & (res['rho_jun_ic50'] > 0.1)]

    print(f"\n  JUN agonists (JUN↑ → more sensitive, ρ<−0.1, p<0.05): {len(jun_ag)}")
    print(f"  JUN antagonists (JUN↑ → more resistant, ρ>+0.1, p<0.05): {len(jun_antag)}")

    # JUN agonists: NetITH correlation pattern
    if len(jun_ag) > 0:
        print(f"\n  JUN agonists: mean ρ(NetITH,IC50) = {jun_ag['rho_netith_ic50'].mean():+.3f}")
        print(f"  JUN antagonists: mean ρ(NetITH,IC50) = {jun_antag['rho_netith_ic50'].mean():+.3f}")

    # Top JUN agonists
    print(f"\n  Top 15 JUN agonists:")
    for _, r in jun_ag.head(15).iterrows():
        print(f"    {r['drug']:<30} ρ(JUN,IC50)={r['rho_jun_ic50']:+.3f} "
              f"ρ(NetITH,IC50)={r['rho_netith_ic50']:+.3f} n={r['n']}")

    return res, jun_ag, jun_antag


def identify_therapy_candidates(res, df, ic50_mat):
    print("\n[T3] JUN Restoration Therapy Candidates...")

    # Ideal candidate: simultaneously
    # 1. ρ(JUN, IC50) < 0 (JUN↑ → sensitive — JUN agonist)
    # 2. ρ(NetITH, IC50) < 0 (NetITH↓ → sensitive — opposite of resistance pattern)
    # 3. Low p-value for both

    candidates = res[
        (res['p_jun_ic50'] < 0.05) &
        (res['rho_jun_ic50'] < 0) &   # JUN agonist
        (res['p_netith_ic50'] < 0.10)  # Some NetITH signal
    ].copy()

    # Score: more negative JUN ρ + lower NetITH ρ = better candidate
    # Actually, if NetITH↑ → resistant is the dominant pattern (from S),
    # then candidates with ρ(NetITH,IC50) closest to 0 or negative are interesting
    candidates['therapy_score'] = -candidates['rho_jun_ic50'] - candidates['rho_netith_ic50']
    candidates = candidates.sort_values('therapy_score', ascending=False)

    candidates.to_csv(f'{DEPMAP_OUTPUT}/jun_therapy_candidates.csv', index=False)

    print(f"  Candidates (JUN agonist + some NetITH signal): {len(candidates)}")
    print(f"\n  Top 15 therapy candidates:")
    for _, r in candidates.head(15).iterrows():
        netith_dir = 'normal' if r['rho_netith_ic50'] < res['rho_netith_ic50'].median() else 'resistance-like'
        print(f"    {r['drug']:<30} score={r['therapy_score']:.3f} "
              f"ρ_JUN={r['rho_jun_ic50']:+.3f} ρ_NI={r['rho_netith_ic50']:+.3f} [{netith_dir}]")

    # Contrast: drugs where ρ(NetITH,IC50) is most positive (classic resistance)
    most_resistance = res.nlargest(15, 'rho_netith_ic50')
    print(f"\n  Contrast: Most resistance-pattern drugs (NetITH↑ → resistant):")
    for _, r in most_resistance.iterrows():
        print(f"    {r['drug']:<30} ρ_JUN={r['rho_jun_ic50']:+.3f} "
              f"ρ_NI={r['rho_netith_ic50']:+.3f}")

    return candidates


def plot_jun_agonist_waterfall(res, output_dir):
    df = res.dropna(subset=['rho_jun_ic50']).sort_values('rho_jun_ic50')
    sig = df['p_jun_ic50'] < 0.05

    fig, ax = plt.subplots(figsize=(10, max(6, len(df)*0.18)))

    colors = ['#d62728' if x < 0 else '#1f77b4' for x in df['rho_jun_ic50']]
    bars = ax.barh(range(len(df)), df['rho_jun_ic50'].values,
                   color=colors, alpha=0.8, edgecolor='none')
    # Highlight significant ones
    for i, s in enumerate(sig):
        if s:
            bars[i].set_edgecolor('black')
            bars[i].set_linewidth(0.5)

    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df['drug'].values, fontsize=5)
    ax.axvline(x=0, color='black', linewidth=1)
    ax.set_xlabel('ρ (JUN expression, LN_IC50)', fontsize=12)
    ax.set_title('GDSC Drug Screen: JUN Agonists & Antagonists\n'
                 '(Red=JUN agonist: JUN↑ → sensitive; Blue=JUN antagonist)',
                 fontsize=13, fontweight='bold')
    ax.grid(axis='x', alpha=0.3)

    from matplotlib.patches import Patch
    ax.legend(handles=[
        Patch(color='#d62728', label='JUN agonist (p<0.05)'),
        Patch(color='#1f77b4', label='JUN antagonist (p<0.05)'),
    ], fontsize=9, loc='lower right')

    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/jun_agonist_waterfall.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved jun_agonist_waterfall.png")


def plot_jun_netith_quadrant(res, output_dir):
    """Quadrant: ρ(JUN,IC50) vs ρ(NetITH,IC50) — identify therapy window."""
    df = res.dropna(subset=['rho_jun_ic50', 'rho_netith_ic50'])

    fig, ax = plt.subplots(figsize=(9, 8))

    # Color by therapy potential
    colors = []
    for _, r in df.iterrows():
        if r['rho_jun_ic50'] < -0.1 and r['p_jun_ic50'] < 0.05:
            colors.append('#d62728')  # JUN agonist
        elif r['rho_netith_ic50'] > 0.1 and r['p_netith_ic50'] < 0.05:
            colors.append('#ff7f0e')  # Resistance pattern
        else:
            colors.append('#cccccc')  # Neutral

    ax.scatter(df['rho_jun_ic50'], df['rho_netith_ic50'],
               c=colors, s=40, alpha=0.7, edgecolors='white', linewidth=0.3)

    # Label top candidates
    top = df.nsmallest(8, 'rho_jun_ic50')
    for _, r in top.iterrows():
        ax.annotate(r['drug'][:20], (r['rho_jun_ic50'], r['rho_netith_ic50']),
                    fontsize=6, ha='center', va='bottom',
                    xytext=(0, 4), textcoords='offset points')

    ax.axhline(y=0, color='black', linewidth=0.8)
    ax.axvline(x=0, color='black', linewidth=0.8)

    # Quadrant labels
    ax.text(0.25, 0.25, 'JUN↑ → Resistant\n(antagonist)', transform=ax.transAxes,
            ha='center', fontsize=9, color='#666666', alpha=0.7)
    ax.text(0.75, 0.25, 'JUN↓ → Sensitive\n(reversed)', transform=ax.transAxes,
            ha='center', fontsize=9, color='#666666', alpha=0.7)
    ax.text(0.75, 0.75, 'JUN↓ → Resistant\n(paradox)', transform=ax.transAxes,
            ha='center', fontsize=9, color='#666666', alpha=0.7)
    ax.text(0.25, 0.75, '★ JUN↑ → Sensitive\n(THERAPY WINDOW)', transform=ax.transAxes,
            ha='center', fontsize=10, color='#d62728', fontweight='bold')

    ax.set_xlabel('ρ (JUN expression, LN_IC50)', fontsize=12)
    ax.set_ylabel('ρ (NetITH, LN_IC50)', fontsize=12)
    ax.set_title('JUN-NetITH-Drug Quadrant Analysis\n'
                 '(Therapy window: JUN↑ → sensitive + NetITH not resistance-linked)',
                 fontsize=12, fontweight='bold')

    from matplotlib.patches import Patch
    ax.legend(handles=[
        Patch(color='#d62728', label='JUN agonist (ρ<−0.1, p<0.05)'),
        Patch(color='#ff7f0e', label='Resistance pattern (ρ>+0.1)'),
        Patch(color='#cccccc', label='Other'),
    ], fontsize=8)

    ax.grid(alpha=0.2)
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/jun_netith_quadrant.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved jun_netith_quadrant.png")


def main():
    print("=" * 60)
    print("T: JUN/AP-1 Therapeutic Intervention Prediction")
    print("=" * 60)

    data = load_data()
    if data is None:
        return
    df, ic50_mat, cel_names, cel_to_cell_line, netith = data

    # T1: JUN agonist screen
    res, jun_ag, jun_antag = screen_jun_agonists(df, ic50_mat)

    # T3: Therapy candidates
    candidates = identify_therapy_candidates(res, df, ic50_mat)

    # Viz
    print("\n[Viz] Generating figures...")
    plot_jun_agonist_waterfall(res, DEPMAP_OUTPUT)
    plot_jun_netith_quadrant(res, DEPMAP_OUTPUT)

    print("\nDone! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
