#!/usr/bin/env python3
from pathlib import Path
"""
S: Resistance Time Dynamics — NetITH as a Drug Resistance Biomarker
=====================================================================
S1: GDSC drug sensitivity stratification — sensitive vs resistant by IC50 tertiles
S2: ΔNetITH between sensitive and resistant states + TF module shifts
S3: ROC analysis — can NetITH classify sensitive vs resistant?

Key question: Does NetITH change systematically between drug-sensitive and
drug-resistant states? Is it a resistance monitoring biomarker?

Outputs:
  results/depmap/resistance_netith_summary.csv
  results/depmap/resistance_tf_shift.csv
  results/depmap/resistance_roc_metrics.csv
  results/depmap/figures/resistance_volcano.png
  results/depmap/figures/resistance_heatmap.png
  results/depmap/figures/resistance_roc.png
"""

import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr
from scipy.linalg import eigvalsh
from sklearn.metrics import roc_auc_score, roc_curve
import os, pickle, time, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

# ============================================================
# CONFIG
# ============================================================
GDSC_DATA = 'data/gdsc'
DEPMAP_OUTPUT = 'results/depmap'
GDSC_IC50 = f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv'
N_TERTILE_MIN = 15  # Minimum cell lines per tertile for a drug to be analyzed

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)


# ============================================================
# 1. LOAD DATA
# ============================================================

def load_data():
    """Load expression, NetITH, and IC50 data."""
    print("[1] Loading data...")

    # ENSG→Symbol
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map['ensg'] = ensg_map['ensg'].str.strip('"')
    ensg_map['symbol'] = ensg_map['symbol'].str.strip('"')
    symbol_to_ensg = dict(zip(ensg_map['symbol'], ensg_map['ensg']))
    ensg_to_symbol = dict(zip(ensg_map['ensg'], ensg_map['symbol']))

    # Expression
    expr_ensg = pd.read_csv(f'{GDSC_DATA}/rna_expr.csv', index_col=0)
    expr_ensg.index = expr_ensg.index.str.strip('"')

    # Cell line mapping
    cell_annot = pd.read_csv(f'{GDSC_DATA}/cell_annot.csv', index_col=0)
    cel_to_cell_line = cell_annot['Factor.Value.cell_line.'].to_dict()
    # Also get cancer type
    tissue_col = None
    for col in ['Characteristics.cell.line.', 'Source.Name']:
        if col in cell_annot.columns:
            tissue_col = col
            break
    if 'Characteristics.organism.' in cell_annot.columns:
        pass  # not cancer type

    # Map CEL columns → cell line names
    cel_names = expr_ensg.columns.tolist()
    cell_line_names = [cel_to_cell_line.get(c, c) for c in cel_names]
    cel_to_cl = dict(zip(cel_names, cell_line_names))

    # Focused gene set
    with open('results/focused_genes_collectri.txt') as f:
        focused_symbols = set(line.strip() for line in f if line.strip())
    focused_ensg = set()
    for sym in focused_symbols:
        if sym in symbol_to_ensg:
            focused_ensg.add(symbol_to_ensg[sym])

    common_ensg = sorted(focused_ensg & set(expr_ensg.index))
    common_symbols = [ensg_to_symbol.get(e, e) for e in common_ensg]
    print(f"  Focused genes in expr: {len(common_ensg)}/{len(focused_ensg)}")

    # Build expression matrix (genes × cells)
    expr = expr_ensg.loc[common_ensg]
    n_genes = len(common_ensg)
    ensg_list = list(common_ensg)

    # Z-score
    vals = expr.values.T
    mean = vals.mean(axis=0)
    std = vals.std(axis=0) + 1e-10
    expr_z = np.clip((vals - mean) / std, -3, 3)
    n_cells = len(cel_names)

    # CollecTRI edges
    with open('/tmp/collectri_net.pkl', 'rb') as f:
        net = pickle.load(f)

    ensg_to_idx = {e: i for i, e in enumerate(ensg_list)}
    symbol_to_idx = {}
    for e, s in zip(common_ensg, common_symbols):
        symbol_to_idx[s] = ensg_to_idx[e]

    edges = []
    for _, row in net.iterrows():
        tf = row['source']; target = row['target']
        if tf in symbol_to_idx and target in symbol_to_idx:
            edges.append({
                'tf_idx': symbol_to_idx[tf],
                'target_idx': symbol_to_idx[target],
                'weight': float(row.get('weight', 1.0)),
                'tf_name': tf,
                'target_name': target
            })

    print(f"  Edges: {len(edges)}")

    # NetITH baseline (all cells)
    netith_df = pd.read_csv(f'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)
    netith_df.index = netith_df.index.str.strip()
    print(f"  NetITH: {len(netith_df)} cells")

    # IC50 data
    ic50_raw = pd.read_csv(GDSC_IC50)
    ic50_mat = ic50_raw.pivot_table(
        values='LN_IC50', index='CELL_LINE_NAME',
        columns='DRUG_NAME', aggfunc='mean')
    print(f"  IC50: {ic50_mat.shape[1]} drugs × {ic50_mat.shape[0]} cell lines")

    # Map expression cell lines to IC50 cell lines
    # expression uses cel_to_cl for mapping, NetITH uses cleaned names
    # Build unified mapping
    netith_cells = set(netith_df.index)
    ic50_cells = set(ic50_mat.index)

    # Direct match and fuzzy
    cel_idx_to_ic50 = {}
    for i, cel in enumerate(cel_names):
        cl = cel_to_cl.get(cel, cel)
        if cl in ic50_cells:
            cel_idx_to_ic50[i] = cl
        elif cl.strip() in ic50_cells:
            cel_idx_to_ic50[i] = cl.strip()

    print(f"  Mapped {len(cel_idx_to_ic50)} CEL columns to IC50 cell lines")

    return (expr_z, n_genes, n_cells, cel_names, cel_to_cl,
            cel_idx_to_ic50, edges, netith_df, ic50_mat,
            symbol_to_idx, common_symbols, ensg_list)


# ============================================================
# 2. NETITH COMPUTATION
# ============================================================

def compute_netith_cell(expr_z, ci, edges, n_genes):
    """Compute NetITH for a single cell."""
    A = np.zeros((n_genes, n_genes))
    for e in edges:
        tf_a = abs(expr_z[ci, e['tf_idx']])
        tgt_a = abs(expr_z[ci, e['target_idx']])
        A[e['tf_idx'], e['target_idx']] = e['weight'] * tf_a * tgt_a

    A = A + A.T  # FIX(eigvalsh-audit 2026-08-16): symmetrize directed TF->target adjacency before Laplacian (eigvalsh silently used one triangle)
    deg = A.sum(axis=1)
    trace = deg.sum()
    if trace < 1e-10:
        return 0.0

    try:
        L = np.diag(deg) - A
        eigs = eigvalsh(L)
        eigs = np.clip(eigs, 0, None)
        rho = eigs / trace
        rho = np.clip(rho, 1e-12, 1.0)
        return float(-np.sum(rho * np.log2(rho)))
    except:
        return np.nan


def compute_tf_contribution(expr_z, ci, edges, n_genes):
    """Compute per-TF contribution to A matrix for a single cell."""
    tf_contrib = {}
    for e in edges:
        tf_a = abs(expr_z[ci, e['tf_idx']])
        tgt_a = abs(expr_z[ci, e['target_idx']])
        val = e['weight'] * tf_a * tgt_a
        tf = e['tf_name']
        tf_contrib[tf] = tf_contrib.get(tf, 0.0) + abs(val)
    return tf_contrib


# ============================================================
# 3. S1: DRUG STRATIFICATION
# ============================================================

def run_drug_stratification(expr_z, n_genes, n_cells, cel_idx_to_ic50,
                             edges, ic50_mat):
    """For each drug, split cells into sensitive/resistant tertiles, compare NetITH."""
    print("\n" + "=" * 60)
    print("[S1] Drug Sensitivity Stratification: NetITH in Sensitive vs Resistant")
    print("=" * 60)

    # Pre-compute NetITH for all cells that map to IC50
    mapped_cells = []  # (cel_idx, ic50_name, netith_val)
    for cel_idx, ic50_name in cel_idx_to_ic50.items():
        # Compute NetITH
        netith_val = compute_netith_cell(expr_z, cel_idx, edges, n_genes)
        if not np.isnan(netith_val):
            mapped_cells.append({
                'cel_idx': cel_idx,
                'ic50_name': ic50_name,
                'netith': netith_val
            })

    df = pd.DataFrame(mapped_cells)
    print(f"  Computed NetITH for {len(df)} cells mapped to IC50")
    print(f"  NetITH range: [{df['netith'].min():.3f}, {df['netith'].max():.3f}]")

    # For each drug, stratify
    results = []
    for drug in ic50_mat.columns:
        # Get IC50 values for mapped cells
        drug_ic50 = ic50_mat[drug].dropna()
        mapped_for_drug = df[df['ic50_name'].isin(drug_ic50.index)].copy()
        if len(mapped_for_drug) < N_TERTILE_MIN * 3:
            continue

        # Map IC50 values
        mapped_for_drug['ic50'] = mapped_for_drug['ic50_name'].map(drug_ic50)

        # Tertile split
        lo_thresh = mapped_for_drug['ic50'].quantile(1/3)
        hi_thresh = mapped_for_drug['ic50'].quantile(2/3)

        sensitive = mapped_for_drug[mapped_for_drug['ic50'] <= lo_thresh]
        resistant = mapped_for_drug[mapped_for_drug['ic50'] >= hi_thresh]

        if len(sensitive) < N_TERTILE_MIN or len(resistant) < N_TERTILE_MIN:
            continue

        # Compare NetITH
        netith_s = sensitive['netith'].values
        netith_r = resistant['netith'].values

        mean_s = np.mean(netith_s)
        mean_r = np.mean(netith_r)
        delta = mean_r - mean_s

        # Mann-Whitney U test
        stat, p = mannwhitneyu(netith_s, netith_r, alternative='two-sided')

        # Cohen's d
        pooled_std = np.sqrt((np.var(netith_s) + np.var(netith_r)) / 2)
        cohens_d = delta / (pooled_std + 1e-10)

        # Spearman correlation (continuous)
        all_rho, all_p = spearmanr(mapped_for_drug['ic50'], mapped_for_drug['netith'])

        # Direction and magnitude
        direction = '↑' if delta > 0 else '↓'
        pct_change = 100 * delta / (mean_s + 1e-10)

        results.append({
            'drug': drug,
            'n_sensitive': len(sensitive),
            'n_resistant': len(resistant),
            'n_total': len(mapped_for_drug),
            'mean_netith_sensitive': mean_s,
            'mean_netith_resistant': mean_r,
            'delta_netith': delta,
            'pct_change': pct_change,
            'direction': direction,
            'p_mannwhitney': p,
            'cohens_d': cohens_d,
            'spearman_rho': all_rho,
            'spearman_p': all_p,
            'ic50_range_sensitive': f"[{sensitive['ic50'].min():.2f},{lo_thresh:.2f}]",
            'ic50_range_resistant': f"[{hi_thresh:.2f},{resistant['ic50'].max():.2f}]",
        })

    results_df = pd.DataFrame(results)
    results_df.to_csv(f'{DEPMAP_OUTPUT}/resistance_netith_summary.csv', index=False)
    print(f"  -> Saved resistance_netith_summary.csv ({len(results_df)} drugs)")

    # Summary statistics
    sig_up = results_df[(results_df['p_mannwhitney'] < 0.05) & (results_df['delta_netith'] > 0)]
    sig_down = results_df[(results_df['p_mannwhitney'] < 0.05) & (results_df['delta_netith'] < 0)]
    print(f"\n  Significant (p<0.05): {len(sig_up)} ↑ (higher NetITH in resistant)")
    print(f"                       {len(sig_down)} ↓ (lower NetITH in resistant)")
    print(f"  Mean ΔNetITH: {results_df['delta_netith'].mean():+.4f}")
    print(f"  Mean Cohen's d: {results_df['cohens_d'].mean():+.3f}")
    print(f"  Mean |Spearman ρ|: {results_df['spearman_rho'].abs().mean():.3f}")

    # Top drugs
    top_up = sig_up.nlargest(10, 'cohens_d')
    top_down = sig_down.nsmallest(10, 'cohens_d')
    print(f"\n  Top 10 drugs: NetITH ↑ in resistance:")
    for _, r in top_up.iterrows():
        print(f"    {r['drug']:<30} Δ={r['delta_netith']:+.3f} d={r['cohens_d']:+.3f} p={r['p_mannwhitney']:.4f}")
    print(f"\n  Top 10 drugs: NetITH ↓ in resistance:")
    for _, r in top_down.iterrows():
        print(f"    {r['drug']:<30} Δ={r['delta_netith']:+.3f} d={r['cohens_d']:+.3f} p={r['p_mannwhitney']:.4f}")

    return results_df, df


# ============================================================
# 4. S2: TF MODULE SHIFT
# ============================================================

def run_tf_module_shift(expr_z, n_genes, n_cells, cel_idx_to_ic50,
                          edges, ic50_mat, top_drugs, n_drugs=15):
    """For top drugs, compute TF contribution shift between sensitive and resistant."""
    print("\n" + "=" * 60)
    print("[S2] TF Module Shift: Sensitive → Resistant")
    print("=" * 60)

    # Pre-compute all TF contributions
    print("  Computing TF contributions for all mapped cells...")
    mapped_cells = []
    tf_data = {}
    for cel_idx, ic50_name in cel_idx_to_ic50.items():
        tf_contrib = compute_tf_contribution(expr_z, cel_idx, edges, n_genes)
        mapped_cells.append({'ic50_name': ic50_name, 'cel_idx': cel_idx})
        tf_data[cel_idx] = tf_contrib

    df_cells = pd.DataFrame(mapped_cells)

    # Get top drugs (most significant by abs(cohens_d))
    if top_drugs is not None:
        drug_list = top_drugs.head(n_drugs)['drug'].tolist()
    else:
        drug_list = ic50_mat.columns[:n_drugs].tolist()

    # All TFs
    all_tfs = sorted(set(e['tf_name'] for e in edges))

    results = []
    for drug in drug_list:
        drug_ic50 = ic50_mat[drug].dropna()
        mapped = df_cells[df_cells['ic50_name'].isin(drug_ic50.index)].copy()
        if len(mapped) < N_TERTILE_MIN * 3:
            continue

        mapped['ic50'] = mapped['ic50_name'].map(drug_ic50)
        lo_thresh = mapped['ic50'].quantile(1/3)
        hi_thresh = mapped['ic50'].quantile(2/3)

        sensitive_idx = mapped[mapped['ic50'] <= lo_thresh]['cel_idx'].tolist()
        resistant_idx = mapped[mapped['ic50'] >= hi_thresh]['cel_idx'].tolist()

        if len(sensitive_idx) < N_TERTILE_MIN or len(resistant_idx) < N_TERTILE_MIN:
            continue

        # Average TF contribution per group
        for tf in all_tfs:
            s_vals = [tf_data[idx].get(tf, 0.0) for idx in sensitive_idx]
            r_vals = [tf_data[idx].get(tf, 0.0) for idx in resistant_idx]
            mean_s = np.mean(s_vals)
            mean_r = np.mean(r_vals)
            delta = mean_r - mean_s
            stat, p = mannwhitneyu(s_vals, r_vals, alternative='two-sided')

            results.append({
                'drug': drug,
                'tf': tf,
                'mean_sensitive': mean_s,
                'mean_resistant': mean_r,
                'delta': delta,
                'p_mannwhitney': p,
                'n_s': len(sensitive_idx),
                'n_r': len(resistant_idx),
            })

    tf_results = pd.DataFrame(results)
    tf_results.to_csv(f'{DEPMAP_OUTPUT}/resistance_tf_shift.csv', index=False)
    print(f"  -> Saved resistance_tf_shift.csv ({len(tf_results)} rows)")

    # Summary: which TFs show the most consistent shift?
    tf_summary = tf_results.groupby('tf').agg(
        mean_delta=('delta', 'mean'),
        n_sig=('p_mannwhitney', lambda x: (x < 0.05).sum()),
        n_drugs=('drug', 'nunique'),
        mean_p=('p_mannwhitney', 'mean'),
    ).sort_values('mean_delta', key=abs, ascending=False)

    print(f"\n  Top TFs by mean Δ contribution (sensitive→resistant):")
    for tf, row in tf_summary.head(10).iterrows():
        direction = '↑' if row['mean_delta'] > 0 else '↓'
        print(f"    {tf:<12} Δ={row['mean_delta']:+.4f} {direction} "
              f"sig_in_{row['n_sig']}/{row['n_drugs']} drugs")

    return tf_results, tf_summary


# ============================================================
# 5. S3: ROC ANALYSIS
# ============================================================

def run_roc_analysis(results_df, df_netith, ic50_mat):
    """Can NetITH alone classify sensitive vs resistant for each drug?"""
    print("\n" + "=" * 60)
    print("[S3] ROC Analysis: NetITH as Resistance Classifier")
    print("=" * 60)

    roc_results = []
    for _, row in results_df.iterrows():
        drug = row['drug']
        drug_ic50 = ic50_mat[drug].dropna()
        mapped = df_netith[df_netith['ic50_name'].isin(drug_ic50.index)].copy()
        if len(mapped) < N_TERTILE_MIN * 3:
            continue

        mapped['ic50'] = mapped['ic50_name'].map(drug_ic50)
        lo_thresh = mapped['ic50'].quantile(1/3)
        hi_thresh = mapped['ic50'].quantile(2/3)

        # Binary: 0 = sensitive (bottom tertile), 1 = resistant (top tertile)
        mask = (mapped['ic50'] <= lo_thresh) | (mapped['ic50'] >= hi_thresh)
        binary_df = mapped[mask].copy()
        binary_df['label'] = (binary_df['ic50'] >= hi_thresh).astype(int)

        if len(binary_df) < N_TERTILE_MIN * 2:
            continue
        if binary_df['label'].nunique() < 2:
            continue

        try:
            auc = roc_auc_score(binary_df['label'], binary_df['netith'])
            # Also try inverted (some drugs: low NetITH → resistant)
            auc_inv = roc_auc_score(binary_df['label'], -binary_df['netith'])
            best_auc = max(auc, auc_inv)
            direction = 'netith_high' if auc >= auc_inv else 'netith_low'

            roc_results.append({
                'drug': drug,
                'auc': best_auc,
                'direction': direction,
                'n_samples': len(binary_df),
                'auc_original': auc,
                'auc_inverted': auc_inv,
            })
        except Exception:
            pass

    roc_df = pd.DataFrame(roc_results)
    roc_df.to_csv(f'{DEPMAP_OUTPUT}/resistance_roc_metrics.csv', index=False)
    print(f"  -> Saved resistance_roc_metrics.csv ({len(roc_df)} drugs)")

    auc_05 = (roc_df['auc'] > 0.5).sum()
    auc_06 = (roc_df['auc'] > 0.6).sum()
    auc_07 = (roc_df['auc'] > 0.7).sum()
    print(f"\n  AUC > 0.5: {auc_05}/{len(roc_df)} ({100*auc_05/len(roc_df):.1f}%)")
    print(f"  AUC > 0.6: {auc_06}/{len(roc_df)} ({100*auc_06/len(roc_df):.1f}%)")
    print(f"  AUC > 0.7: {auc_07}/{len(roc_df)} ({100*auc_07/len(roc_df):.1f}%)")
    print(f"  Mean AUC: {roc_df['auc'].mean():.3f}")
    print(f"  Best AUC: {roc_df['auc'].max():.3f} ({roc_df.loc[roc_df['auc'].idxmax(), 'drug']})")

    return roc_df


# ============================================================
# 6. VISUALIZATION
# ============================================================

def plot_volcano(results_df, output_dir):
    """Volcano plot: ΔNetITH vs -log10(p) for all drugs."""
    df = results_df.dropna(subset=['delta_netith', 'p_mannwhitney'])
    df['neg_log10_p'] = -np.log10(df['p_mannwhitney'].clip(lower=1e-50))

    fig, ax = plt.subplots(figsize=(10, 7))

    # Color by significance and direction
    colors = []
    for _, r in df.iterrows():
        if r['p_mannwhitney'] < 0.05 and r['delta_netith'] > 0:
            colors.append('#d62728')  # red: resistant ↑
        elif r['p_mannwhitney'] < 0.05 and r['delta_netith'] < 0:
            colors.append('#1f77b4')  # blue: resistant ↓
        else:
            colors.append('#cccccc')  # gray: ns

    ax.scatter(df['delta_netith'], df['neg_log10_p'], c=colors,
               s=30, alpha=0.7, edgecolors='white', linewidth=0.3)

    # Label top hits
    top_hits = df.nlargest(10, 'neg_log10_p')
    for _, r in top_hits.iterrows():
        ax.annotate(r['drug'][:25],
                    (r['delta_netith'], r['neg_log10_p']),
                    fontsize=6, ha='center', va='bottom',
                    xytext=(0, 3), textcoords='offset points')

    ax.axhline(y=-np.log10(0.05), color='gray', linestyle='--', alpha=0.5, label='p=0.05')
    ax.axvline(x=0, color='gray', linestyle='-', alpha=0.3)

    ax.set_xlabel('ΔNetITH (Resistant − Sensitive)', fontsize=12)
    ax.set_ylabel('−log₁₀(p)', fontsize=12)
    ax.set_title('Drug Resistance NetITH Landscape\n'
                 f'({len(df)} drugs, {len(df[df.p_mannwhitney<0.05])} significant)',
                 fontsize=13, fontweight='bold')

    from matplotlib.patches import Patch
    ax.legend(handles=[
        Patch(color='#d62728', label='Resistant ↑ (higher entropy, p<0.05)'),
        Patch(color='#1f77b4', label='Resistant ↓ (lower entropy, p<0.05)'),
        Patch(color='#cccccc', label='Not significant'),
        plt.Line2D([0], [0], color='gray', linestyle='--', label='p=0.05')
    ], fontsize=8, loc='upper right')

    ax.grid(alpha=0.2)
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/resistance_volcano.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved resistance_volcano.png")


def plot_heatmap(tf_results, output_dir, n_top_tfs=30):
    """Heatmap: TF contribution shift across top drugs."""
    # Pivot: drugs × TFs, value = delta
    pivot = tf_results.pivot_table(
        values='delta', index='drug', columns='tf', aggfunc='mean')

    if pivot.empty:
        return

    # Select top TFs by variance
    tf_var = pivot.var().nlargest(n_top_tfs)
    top_tfs = tf_var.index.tolist()

    # Select top drugs by significance
    drug_sig = tf_results.groupby('drug')['p_mannwhitney'].apply(
        lambda x: (x < 0.05).sum())
    top_drugs = drug_sig.nlargest(min(30, len(drug_sig))).index.tolist()

    heat_data = pivot.loc[top_drugs, top_tfs]

    fig, ax = plt.subplots(figsize=(max(14, len(top_tfs)*0.35),
                                    max(8, len(top_drugs)*0.3)))

    cmap = LinearSegmentedColormap.from_list('delta',
        ['#2166ac', '#f7f7f7', '#b2182b'])
    vmax = max(abs(heat_data.min().min()), abs(heat_data.max().max()))

    im = ax.imshow(heat_data.values, aspect='auto', cmap=cmap,
                   vmin=-vmax, vmax=vmax)

    ax.set_xticks(range(len(top_tfs)))
    ax.set_xticklabels(top_tfs, rotation=90, fontsize=8)
    ax.set_yticks(range(len(top_drugs)))
    ax.set_yticklabels([d[:30] for d in top_drugs], fontsize=7)
    ax.set_title('TF Module Shift: Sensitive → Resistant\n'
                 '(Δ TF contribution, Red=↑ in resistant, Blue=↓)',
                 fontsize=13, fontweight='bold')

    plt.colorbar(im, ax=ax, shrink=0.8, label='Δ TF Contribution')
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/resistance_heatmap.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved resistance_heatmap.png")


def plot_roc_curves(roc_df, results_df, df_netith, ic50_mat, output_dir):
    """ROC curves for top drugs."""
    top_drugs = roc_df.nlargest(9, 'auc')

    fig, axes = plt.subplots(3, 3, figsize=(12, 12))
    axes = axes.flatten()

    for i, (_, row) in enumerate(top_drugs.iterrows()):
        if i >= 9:
            break
        ax = axes[i]
        drug = row['drug']

        drug_ic50 = ic50_mat[drug].dropna()
        mapped = df_netith[df_netith['ic50_name'].isin(drug_ic50.index)].copy()
        mapped['ic50'] = mapped['ic50_name'].map(drug_ic50)
        lo_thresh = mapped['ic50'].quantile(1/3)
        hi_thresh = mapped['ic50'].quantile(2/3)
        mask = (mapped['ic50'] <= lo_thresh) | (mapped['ic50'] >= hi_thresh)
        binary_df = mapped[mask].copy()
        binary_df['label'] = (binary_df['ic50'] >= hi_thresh).astype(int)

        # Use best direction
        if row['direction'] == 'netith_high':
            scores = binary_df['netith']
        else:
            scores = -binary_df['netith']

        fpr, tpr, _ = roc_curve(binary_df['label'], scores)
        ax.plot(fpr, tpr, 'b-', linewidth=2, label=f'AUC={row["auc"]:.3f}')
        ax.plot([0, 1], [0, 1], 'k--', alpha=0.3)
        ax.set_xlabel('FPR', fontsize=9)
        ax.set_ylabel('TPR', fontsize=9)
        ax.set_title(f'{drug[:25]}\nAUC={row["auc"]:.3f}', fontsize=9)
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.grid(alpha=0.3)

    # Hide unused axes
    for j in range(i+1, 9):
        axes[j].set_visible(False)

    fig.suptitle('NetITH as Resistance Classifier: ROC Curves',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/resistance_roc.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved resistance_roc.png")


def plot_delta_distribution(results_df, output_dir):
    """Histogram of ΔNetITH across all drugs."""
    fig, ax = plt.subplots(figsize=(8, 5))
    df = results_df.dropna(subset=['delta_netith'])
    colors = ['#d62728' if x > 0 else '#1f77b4' for x in df['delta_netith']]
    ax.hist(df['delta_netith'], bins=40, edgecolor='black', alpha=0.7,
            color='#888888')
    ax.axvline(x=0, color='black', linewidth=1.5)
    ax.axvline(x=df['delta_netith'].mean(), color='red', linestyle='--',
               label=f'Mean Δ = {df["delta_netith"].mean():+.4f}')
    ax.set_xlabel('ΔNetITH (Resistant − Sensitive)', fontsize=12)
    ax.set_ylabel('Number of Drugs', fontsize=12)
    ax.set_title('Distribution of NetITH Shift upon Drug Resistance\n'
                 f'(N={len(df)} drugs)',
                 fontsize=13, fontweight='bold')
    ax.legend(fontsize=10)
    ax.grid(axis='y', alpha=0.3)
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/resistance_delta_hist.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved resistance_delta_hist.png")


# ============================================================
# 7. MAIN
# ============================================================

def main():
    print("=" * 60)
    print("S: Resistance Time Dynamics — NetITH as Resistance Biomarker")
    print("=" * 60)

    # Load
    (expr_z, n_genes, n_cells, cel_names, cel_to_cl,
     cel_idx_to_ic50, edges, netith_df, ic50_mat,
     symbol_to_idx, common_symbols, ensg_list) = load_data()

    # S1: Drug stratification
    results_df, df_netith = run_drug_stratification(
        expr_z, n_genes, n_cells, cel_idx_to_ic50, edges, ic50_mat)

    # S2: TF module shift
    tf_results, tf_summary = run_tf_module_shift(
        expr_z, n_genes, n_cells, cel_idx_to_ic50,
        edges, ic50_mat, results_df, n_drugs=15)

    # S3: ROC analysis
    roc_df = run_roc_analysis(results_df, df_netith, ic50_mat)

    # Visualization
    print("\n" + "=" * 60)
    print("[Viz] Generating figures...")
    plot_volcano(results_df, DEPMAP_OUTPUT)
    if not tf_results.empty:
        plot_heatmap(tf_results, DEPMAP_OUTPUT)
    if roc_df is not None and len(roc_df) > 0:
        plot_roc_curves(roc_df, results_df, df_netith, ic50_mat, DEPMAP_OUTPUT)
    plot_delta_distribution(results_df, DEPMAP_OUTPUT)

    # Summary
    print("\n" + "=" * 60)
    print("SUMMARY: Resistance Dynamics")
    print("=" * 60)
    sig = results_df[results_df['p_mannwhitney'] < 0.05]
    print(f"Drugs with significant NetITH shift (p<0.05): {len(sig)}/{len(results_df)}")
    print(f"  ↑ in resistant: {(sig['delta_netith']>0).sum()}")
    print(f"  ↓ in resistant: {(sig['delta_netith']<0).sum()}")
    print(f"Mean |ΔNetITH|: {results_df['delta_netith'].abs().mean():.4f}")
    print(f"Mean Cohen's d: {results_df['cohens_d'].abs().mean():.3f}")

    if roc_df is not None and len(roc_df) > 0:
        print(f"\nROC: {roc_df['auc'].max():.3f} max AUC ({roc_df.loc[roc_df['auc'].idxmax(), 'drug']})")
        print(f"     {roc_df['auc'].mean():.3f} mean AUC")

    print("\nDone! All outputs in results/depmap/")


if __name__ == '__main__':
    main()
