#!/usr/bin/env python3
"""
U: Paired TF Co-ablation — Emergent NetITH Vulnerability
=========================================================
Q showed: single-TF ablation effects <2% → NetITH is robust
Hypothesis: Some TF PAIRS may produce synergistic collapse (nonlinear > additive)

Method:
  For each of C(57,2)=1596 TF pairs + top 200 cell pairs:
    Compute NetITH with BOTH TFs' edges removed
    Synergy = Δ(pair) − [Δ(TF1) + Δ(TF2)]
    If synergy >> 0 → "co-ablation cascade" → vulnerable pair

Outputs:
  results/depmap/coablation_results.csv
  results/depmap/figures/coablation_synergy_heatmap.png
"""

import pandas as pd
import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import spearmanr
from itertools import combinations
import pickle, time, os, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

GDSC_DATA = 'data/gdsc'
DEPMAP_OUTPUT = 'results/depmap'

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)


def load_data():
    print("[1] Loading...")
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map['ensg'] = ensg_map['ensg'].str.strip('"')
    ensg_map['symbol'] = ensg_map['symbol'].str.strip('"')
    symbol_to_ensg = dict(zip(ensg_map['symbol'], ensg_map['ensg']))
    ensg_to_symbol = dict(zip(ensg_map['ensg'], ensg_map['symbol']))

    expr_ensg = pd.read_csv(f'{GDSC_DATA}/rna_expr.csv', index_col=0)
    expr_ensg.index = expr_ensg.index.str.strip('"')

    with open('results/focused_genes_collectri.txt') as f:
        focused_symbols = set(line.strip() for line in f if line.strip())
    focused_ensg = set()
    for sym in focused_symbols:
        if sym in symbol_to_ensg:
            focused_ensg.add(symbol_to_ensg[sym])

    common_ensg = sorted(focused_ensg & set(expr_ensg.index))
    common_symbols = [ensg_to_symbol.get(e, e) for e in common_ensg]
    n_genes = len(common_ensg)

    expr = expr_ensg.loc[common_ensg]
    vals = expr.values.T
    mean = vals.mean(axis=0)
    std = vals.std(axis=0) + 1e-10
    expr_z = np.clip((vals - mean) / std, -3, 3)
    cell_names = expr.columns.tolist()
    n_cells = len(cell_names)

    symbol_to_idx = {}
    for e, s in zip(common_ensg, common_symbols):
        symbol_to_idx[s] = list(common_ensg).index(e)

    with open('/tmp/collectri_net.pkl', 'rb') as f:
        net = pickle.load(f)

    edges = []
    tf_to_edge_indices = {}
    for _, row in net.iterrows():
        tf = row['source']; target = row['target']
        if tf in symbol_to_idx and target in symbol_to_idx:
            e = {'tf_idx': symbol_to_idx[tf],
                 'target_idx': symbol_to_idx[target],
                 'weight': float(row.get('weight', 1.0)),
                 'tf_name': tf}
            idx = len(edges)
            edges.append(e)
            if tf not in tf_to_edge_indices:
                tf_to_edge_indices[tf] = []
            tf_to_edge_indices[tf].append(idx)

    print(f"  Genes: {n_genes}, Edges: {len(edges)}, TFs with edges: {len(tf_to_edge_indices)}")

    # LASSO TFs
    lasso = pd.read_csv(f'{DEPMAP_OUTPUT}/tf_lasso_coefficients.csv')
    tf_list = [t for t in lasso['TF'].tolist() if t in tf_to_edge_indices][:30]  # top 30
    print(f"  Testing top {len(tf_list)} TFs")

    return expr_z, n_genes, n_cells, edges, tf_to_edge_indices, tf_list


def compute_netith_fast(expr_z, ci, active_edge_mask, n_genes):
    """Compute NetITH with edge mask (True = include edge)."""
    A = np.zeros((n_genes, n_genes))
    for e, use in zip(edges_all, active_edge_mask):
        if not use:
            continue
        tf_a = abs(expr_z[ci, e['tf_idx']])
        tgt_a = abs(expr_z[ci, e['target_idx']])
        A[e['tf_idx'], e['target_idx']] = e['weight'] * tf_a * tgt_a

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


def precompute_single_ablations(expr_z, cell_indices, edges_all, tf_to_edge_indices, tf_list, n_genes):
    """Pre-compute single-TF ablation effects for all TFs."""
    print("\n  Pre-computing single-TF ablation baselines...")
    n_cells_sample = len(cell_indices)

    # Baseline (all edges)
    baseline = np.full(n_cells_sample, np.nan)
    mask_full = np.ones(len(edges_all), dtype=bool)
    for i, ci in enumerate(cell_indices):
        baseline[i] = compute_netith_fast(expr_z, ci, mask_full, n_genes)

    # Single TF ablations
    single_deltas = {}
    for tf in tf_list:
        if tf not in tf_to_edge_indices:
            continue
        mask = np.ones(len(edges_all), dtype=bool)
        mask[tf_to_edge_indices[tf]] = False
        ablated = np.full(n_cells_sample, np.nan)
        for i, ci in enumerate(cell_indices):
            ablated[i] = compute_netith_fast(expr_z, ci, mask, n_genes)
        single_deltas[tf] = ablated - baseline

    print(f"  Pre-computed {len(single_deltas)} single-TF ablation effects")
    return baseline, single_deltas


def main():
    global edges_all
    print("=" * 60)
    print("U: Paired TF Co-ablation — Emergent Vulnerability")
    print("=" * 60)

    expr_z, n_genes, n_cells, edges_all_raw, tf_to_edge_indices, tf_list = load_data()

    # Sample cells
    np.random.seed(42)
    n_sample = min(100, n_cells)
    cell_indices = np.random.choice(n_cells, n_sample, replace=False)

    # Convert edges to global list for mask-based access
    global edges_all
    edges_all = edges_all_raw

    # Precompute single ablations
    baseline, single_deltas = precompute_single_ablations(
        expr_z, cell_indices, edges_all, tf_to_edge_indices, tf_list, n_genes)

    # Build edge masks for all TFs
    tf_masks = {}
    for tf in tf_list:
        if tf in tf_to_edge_indices:
            mask = np.ones(len(edges_all), dtype=bool)
            mask[tf_to_edge_indices[tf]] = False
            tf_masks[tf] = mask

    # Paired ablation
    print(f"\n  Computing paired ablations ({len(tf_list)} TFs, C({len(tf_list)},2) pairs)...")
    t0_all = time.time()
    results = []

    for i, (tf1, tf2) in enumerate(combinations(tf_list, 2)):
        if tf1 not in tf_masks or tf2 not in tf_masks:
            continue

        # Combined mask
        pair_mask = tf_masks[tf1] & tf_masks[tf2]

        pair_entropy = np.full(n_sample, np.nan)
        for j, ci in enumerate(cell_indices):
            pair_entropy[j] = compute_netith_fast(expr_z, ci, pair_mask, n_genes)

        pair_delta = pair_entropy - baseline

        # Additive expectation
        add_delta = single_deltas[tf1] + single_deltas[tf2]

        # Synergy: pair delta - additive delta (positive = more than additive)
        valid = ~np.isnan(pair_delta) & ~np.isnan(add_delta)
        if valid.sum() < 10:
            continue

        synergy = pair_delta[valid] - add_delta[valid]
        mean_synergy = np.mean(synergy)
        mean_pair = np.mean(pair_delta[valid])
        mean_add = np.mean(add_delta[valid])

        # Statistical test
        from scipy.stats import wilcoxon
        try:
            stat, p = wilcoxon(synergy) if len(synergy) > 20 else (np.nan, np.nan)
        except:
            p = np.nan

        results.append({
            'tf1': tf1, 'tf2': tf2,
            'mean_delta_pair': mean_pair,
            'mean_delta_additive': mean_add,
            'mean_synergy': mean_synergy,
            'p_synergy': p,
            'n_valid': valid.sum(),
        })

        if (i + 1) % 100 == 0:
            elapsed = time.time() - t0_all
            rate = (i + 1) / elapsed
            remaining = (len(list(combinations(tf_list, 2))) - (i + 1)) / rate
            print(f"    {i+1} pairs done ({elapsed:.0f}s, ~{remaining:.0f}s remaining)")

    elapsed = time.time() - t0_all
    print(f"  Completed {len(results)} pairs in {elapsed:.0f}s")

    # Save
    res_df = pd.DataFrame(results)
    res_df.to_csv(f'{DEPMAP_OUTPUT}/coablation_results.csv', index=False)

    # Analysis
    print(f"\n  === RESULTS ===")
    sig_synergy = res_df.dropna(subset=['p_synergy'])
    sig_pos = sig_synergy[(sig_synergy['p_synergy'] < 0.05) & (sig_synergy['mean_synergy'] > 0)]
    sig_neg = sig_synergy[(sig_synergy['p_synergy'] < 0.05) & (sig_synergy['mean_synergy'] < 0)]

    print(f"  Significant positive synergy (p<0.05): {len(sig_pos)} pairs")
    print(f"  Significant negative synergy (p<0.05): {len(sig_neg)} pairs")
    print(f"  Mean synergy: {sig_synergy['mean_synergy'].mean():+.5f}")
    print(f"  Max synergy: {sig_synergy['mean_synergy'].max():+.5f}")
    print(f"  Min synergy: {sig_synergy['mean_synergy'].min():+.5f}")

    # Top synergistic pairs
    if len(sig_pos) > 0:
        print(f"\n  Top 10 synergistic pairs (collapse > additive):")
        top = sig_pos.nlargest(10, 'mean_synergy')
        for _, r in top.iterrows():
            print(f"    {r['tf1']}+{r['tf2']:<25} "
                  f"pair={r['mean_delta_pair']:+.4f} "
                  f"add={r['mean_delta_additive']:+.4f} "
                  f"syn={r['mean_synergy']:+.4f} p={r['p_synergy']:.4f}")

    # Heatmap
    if len(res_df) > 4:
        plot_synergy_heatmap(res_df, tf_list, DEPMAP_OUTPUT)

    print("\nDone! Outputs in results/depmap/")


def plot_synergy_heatmap(res_df, tf_list, output_dir):
    """Heatmap of pairwise synergy."""
    # Pivot
    pivot = res_df.pivot_table(values='mean_synergy', index='tf1', columns='tf2', aggfunc='mean')

    # Fill symmetric
    all_tfs = sorted(set(list(pivot.index) + list(pivot.columns)))
    full = pd.DataFrame(index=all_tfs, columns=all_tfs, dtype=float)
    for i in all_tfs:
        for j in all_tfs:
            if i in pivot.index and j in pivot.columns:
                full.loc[i, j] = pivot.loc[i, j] if not pd.isna(pivot.loc[i, j]) else 0
            elif j in pivot.index and i in pivot.columns:
                full.loc[i, j] = pivot.loc[j, i] if not pd.isna(pivot.loc[j, i]) else 0
            else:
                full.loc[i, j] = 0

    # Clip to top 25 TFs
    top_tfs = full.abs().sum().nlargest(25).index.tolist()
    heat = full.loc[top_tfs, top_tfs]

    fig, ax = plt.subplots(figsize=(12, 10))
    vmax = max(abs(heat.values.min()), abs(heat.values.max()), 0.001)
    im = ax.imshow(heat.values, aspect='auto', cmap='RdBu_r',
                   vmin=-vmax, vmax=vmax)

    ax.set_xticks(range(len(top_tfs)))
    ax.set_xticklabels(top_tfs, rotation=90, fontsize=7)
    ax.set_yticks(range(len(top_tfs)))
    ax.set_yticklabels(top_tfs, fontsize=7)
    ax.set_title('TF Co-ablation Synergy Matrix\n'
                 '(Red=synergistic collapse, Blue=sub-additive buffering)',
                 fontsize=13, fontweight='bold')

    plt.colorbar(im, ax=ax, shrink=0.8, label='Synergy (Δpair − Δadditive)')
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/coablation_synergy_heatmap.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved coablation_synergy_heatmap.png")


if __name__ == '__main__':
    main()
