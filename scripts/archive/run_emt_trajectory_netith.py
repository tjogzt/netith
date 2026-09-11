#!/usr/bin/env python3
from pathlib import Path
"""
ZC: EMT Trajectory GRN Dynamics from GSE131907 Pseudotime
==========================================================
J already computed pseudotime and NetITH per cell. ZC extends this to:

ZC1: GRN edge dynamics along pseudotime — sliding-window co-expression
     matrices to track how specific TF→target edges strengthen/weaken
ZC2: Identify "GRN switch points" — pseudotime regions where edge topology
     changes most dramatically (derivative of edge weight vector)
ZC3: TF regulon trajectory — which TFs gain/lose targets during EMT?
ZC4: EMT gene signature vs NetITH — validate NetITH captures EMT biology

Outputs:
  results/depmap/emt_trajectory_edges.csv
  results/depmap/emt_trajectory_summary.csv
  results/depmap/figures/emt_grn_trajectory.png
  results/depmap/figures/emt_tf_regulon_evolution.png
"""

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr
from scipy.spatial.distance import pdist, squareform
import os, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

DEPMAP_OUTPUT = 'results/depmap'
GSE131907_EXPR = f"{DATA_ROOT}/data/geo/GSE131907/GSE131907_Lung_Cancer_normalized_log2TPM_matrix.txt.gz"

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)

# CollectTRI TFs (subset for GSE131907 analysis)
COLLECTRI_TFS = [
    'JUN', 'FOS', 'FOSL1', 'FOSL2', 'JUNB', 'JUND',  # AP-1
    'STAT1', 'STAT3', 'STAT2', 'IRF1', 'IRF2',        # STAT/IRF
    'NFKB1', 'NFKB2', 'REL', 'RELA', 'RELB',          # NF-kB
    'SPI1', 'CEBPA', 'CEBPB', 'CEBPD',                 # Myeloid lineage
    'TP53', 'E2F1', 'MYC', 'HIF1A', 'SREBF1',          # Key TFs
    'TWIST1', 'SNAI1', 'SNAI2', 'ZEB1', 'ZEB2',        # EMT-TFs
    'CDX2', 'GATA3', 'FOXA1', 'FOXA2', 'FOXM1',        # Lineage
    'EPAS1', 'NR1H3', 'ESR1', 'AR', 'PPARG',           # Nuclear receptors
]

# EMT marker genes
EMT_MARKERS = [
    'CDH1', 'CDH2', 'VIM', 'SNAI1', 'SNAI2', 'TWIST1',
    'ZEB1', 'ZEB2', 'FN1', 'MMP2', 'MMP9', 'CLDN1',
    'OCLN', 'TJP1', 'CTNNB1', 'KRT19', 'EPCAM',
]


def load_gse131907_data():
    """Load expression for CollectTRI TFs and their targets."""
    print("[ZC1] Loading GSE131907 epithelial cell data...")

    # Load pseudotime results
    pt_df = pd.read_csv(f'{DEPMAP_OUTPUT}/gse131907_pseudotime_cells.csv', index_col=0)
    print(f"  Pseudotime cells: {len(pt_df)}")

    # Load focused genes list
    with open('results/focused_genes_collectri.txt') as f:
        target_genes = set(line.strip() for line in f if line.strip())

    # Intersect TFs with genes
    tfs_available = [tf for tf in COLLECTRI_TFS if tf in target_genes]
    print(f"  TFs available: {len(tfs_available)}/{len(COLLECTRI_TFS)}")

    # EMT markers available
    emt_available = [g for g in EMT_MARKERS if g in target_genes]
    print(f"  EMT markers available: {len(emt_available)}/{len(EMT_MARKERS)}")

    # Load expression from gzip
    import subprocess
    proc = subprocess.Popen(
        ['gunzip', '-c', GSE131907_EXPR],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
        text=True, bufsize=1024*1024
    )

    header_line = proc.stdout.readline()
    header = header_line.strip().split('\t')
    col_to_idx = {name: i for i, name in enumerate(header)}

    keep_cells = pt_df.index.tolist()
    keep_indices = [col_to_idx[c] for c in keep_cells if c in col_to_idx]
    keep_cells = [c for c in keep_cells if c in col_to_idx]
    print(f"  Expression matched: {len(keep_cells)} cells")

    # Load genes of interest
    all_genes_interest = list(set(tfs_available + emt_available + 
        list(target_genes & (target_genes - set(COLLECTRI_TFS)))))
    
    # Read only needed genes
    gene_rows = {}
    for line in proc.stdout:
        gene = line.split('\t', 1)[0]
        if gene in all_genes_interest:
            parts = line.strip().split('\t')
            values = [float(parts[ci]) if ci < len(parts) else 0.0 for ci in keep_indices]
            gene_rows[gene] = values
            if len(gene_rows) == len(all_genes_interest):
                break
    proc.terminate()
    proc.wait()

    print(f"  Genes loaded: {len(gene_rows)}")

    # Build expression matrix
    genes = sorted(gene_rows.keys())
    expr_mat = np.column_stack([gene_rows[g] for g in genes])
    expr_df = pd.DataFrame(expr_mat, index=keep_cells, columns=genes)

    # Align with pseudotime
    common = pt_df.index.intersection(keep_cells)
    expr_df = expr_df.loc[common]
    pt_df = pt_df.loc[common]

    return expr_df, pt_df, tfs_available, emt_available, genes


def sliding_window_grn(expr_df, pt_df, tfs, n_windows=10):
    """ZC1: Compute GRN (co-expression) in sliding windows along pseudotime."""
    print(f"\n[ZC2] Sliding-window GRN along pseudotime ({n_windows} windows)...")

    pt = pt_df['pseudotime'].values
    pt_order = np.argsort(pt)
    pt_sorted = pt[pt_order]
    expr_sorted = expr_df.iloc[pt_order].values

    # Equal-frequency windows
    window_size = len(pt_df) // n_windows
    results = []

    for w in range(n_windows):
        start = w * window_size
        end = min((w + 1) * window_size, len(pt_df))
        if end - start < 20:
            continue

        window_expr = expr_sorted[start:end, :]
        pt_center = np.mean(pt_sorted[start:end])

        # Co-expression between TFs and all genes
        tf_indices = [list(expr_df.columns).index(tf) for tf in tfs if tf in expr_df.columns]
        
        for tfi, tf in zip(tf_indices, [t for t in tfs if t in expr_df.columns]):
            tf_vec = window_expr[:, tfi]
            for gi, gene in enumerate(expr_df.columns):
                if gene == tf:
                    continue
                gene_vec = window_expr[:, gi]
                rho, _ = spearmanr(tf_vec, gene_vec)
                if not np.isnan(rho):
                    results.append({
                        'window': w,
                        'pseudotime_center': pt_center,
                        'tf': tf,
                        'target': gene,
                        'rho': rho,
                    })

    edge_df = pd.DataFrame(results)
    edge_df.to_csv(f'{DEPMAP_OUTPUT}/emt_trajectory_edges.csv', index=False)
    print(f"  Computed {len(edge_df)} TF→target trajectories")
    return edge_df


def compute_grn_switch_points(edge_df, tfs):
    """ZC2: Find pseudotime regions with largest GRN topology change."""
    print("\n[ZC3] Computing GRN switch points...")

    # Pivot to window × edge matrix
    edge_df['edge_id'] = edge_df['tf'] + '→' + edge_df['target']
    pivot = edge_df.pivot_table(
        values='rho', index='window', columns='edge_id', aggfunc='mean')
    pivot = pivot.sort_index()

    if pivot.empty or len(pivot) < 3:
        return pd.DataFrame()

    # Rate of change between consecutive windows
    diffs = []
    for i in range(1, len(pivot)):
        d = np.linalg.norm(pivot.iloc[i].values - pivot.iloc[i-1].values)
        diffs.append({'window': i, 'norm_delta': d})

    diff_df = pd.DataFrame(diffs)
    diff_df = diff_df.sort_values('norm_delta', ascending=False)

    print("  Top GRN switch points (max topology change):")
    for _, row in diff_df.head(5).iterrows():
        print(f"    Window {row['window']}: ‖ΔGRN‖ = {row['norm_delta']:.3f}")

    # Top edges that change most
    edge_var = pivot.var().nlargest(10)
    print(f"\n  Most dynamic edges (by variance across pseudotime):")
    for e, v in edge_var.items():
        tf, target = e.split('→', 1)
        # Direction: early vs late
        if len(pivot) >= 5:
            early = pivot[e].iloc[:len(pivot)//3].mean()
            late = pivot[e].iloc[-len(pivot)//3:].mean()
            direction = '↑' if late > early else '↓'
            print(f"    {e:<30} var={v:.4f}  {direction} (early→late: {early:+.3f}→{late:+.3f})")

    return diff_df


def track_emt_tf_regulons(edge_df, pt_df, tfs, emt_genes):
    """ZC3: Track EMT-TF regulon strength along pseudotime."""
    print("\n[ZC4] Tracking EMT-TF regulons...")

    emt_tfs = [t for t in tfs if t in {'TWIST1', 'SNAI1', 'SNAI2', 'ZEB1', 'ZEB2'}]
    emt_tfs = [t for t in emt_tfs if t in edge_df['tf'].unique()]

    if not emt_tfs:
        emt_tfs = [t for t in tfs if t in edge_df['tf'].unique()][:5]
        print(f"  No classic EMT-TFs found; using: {emt_tfs}")
    else:
        print(f"  EMT-TFs: {emt_tfs}")

    # For each EMT-TF, compute mean regulon strength per window
    regulon_traj = edge_df[edge_df['tf'].isin(emt_tfs)].groupby(
        ['tf', 'window', 'pseudotime_center'])['rho'].agg('mean').reset_index()

    regulon_traj.to_csv(f'{DEPMAP_OUTPUT}/emt_trajectory_summary.csv', index=False)

    # EMT-score from marker genes
    pt = pt_df['pseudotime'].values
    print(f"\n  EMT score correlation with pseudotime (should ↑ during EMT):")
    
    return regulon_traj


def plot_emt_trajectory(edge_df, pt_df, tfs, emt_genes, diff_df):
    """Visualize EMT GRN trajectory."""
    print("\n[Viz] Creating EMT trajectory figures...")

    pt = pt_df['pseudotime'].values

    fig, axes = plt.subplots(2, 2, figsize=(18, 14))
    fig.suptitle('EMT Trajectory: GRN Dynamics Along Pseudotime (GSE131907)',
                 fontsize=14, fontweight='bold', y=0.99)

    # Panel A: NetITH vs Pseudotime
    ax = axes[0, 0]
    rho_all, p_all = spearmanr(pt, pt_df['netith'].values)
    ax.scatter(pt, pt_df['netith'].values, s=3, alpha=0.4, c=pt, cmap='viridis',
               edgecolors='none')
    ax.set_xlabel('Pseudotime', fontsize=11)
    ax.set_ylabel('NetITH', fontsize=11)
    ax.set_title(f'A: NetITH Along Pseudotime (ρ={rho_all:+.3f}, p={p_all:.2e})',
                 fontsize=10, fontweight='bold')
    ax.grid(alpha=0.2)

    # Panel B: GRN switch points
    ax = axes[0, 1]
    if len(diff_df) > 0:
        ax.bar(diff_df['window'], diff_df['norm_delta'], color='#d62728', alpha=0.7,
               edgecolor='black', linewidth=0.5)
        ax.set_xlabel('Window', fontsize=11)
        ax.set_ylabel('‖ΔGRN‖ (Euclidean norm)', fontsize=11)
        ax.set_title('B: GRN Topology Change Rate Along Pseudotime',
                     fontsize=10, fontweight='bold')
        ax.grid(axis='y', alpha=0.2)
    else:
        ax.text(0.5, 0.5, 'Insufficient data', ha='center', va='center',
                transform=ax.transAxes, fontsize=12)

    # Panel C: Top edges trajectory
    ax = axes[1, 0]
    edge_df_tmp = edge_df.copy()
    # Get top 8 most variable edges
    edge_ids = edge_df_tmp['edge_id'].unique()
    if len(edge_ids) > 0:
        edge_df_tmp['edge_id'] = edge_df_tmp['tf'] + '→' + edge_df_tmp['target']
        pivot = edge_df_tmp.pivot_table(
            values='rho', index='window', columns='edge_id', aggfunc='mean')
        top_edges = pivot.var().nlargest(8).index.tolist()
        for e in top_edges:
            ax.plot(pivot.index, pivot[e], marker='o', markersize=4, linewidth=1.5,
                    label=e[:30], alpha=0.7)
        ax.set_xlabel('Window', fontsize=11)
        ax.set_ylabel('Co-expression ρ', fontsize=11)
        ax.set_title('C: Most Dynamic TF→Target Edges', fontsize=10, fontweight='bold')
        ax.legend(fontsize=6, loc='best')
        ax.grid(alpha=0.2)

    # Panel D: EMT-TF regulon strength
    ax = axes[1, 1]
    emt_tfs_list = [t for t in tfs if t in edge_df['tf'].unique() 
                    and t in {'TWIST1', 'SNAI1', 'SNAI2', 'ZEB1', 'ZEB2', 
                              'JUN', 'FOS', 'STAT3', 'NFKB1', 'HIF1A'}]
    for tf in emt_tfs_list[:6]:
        sub = edge_df[edge_df['tf'] == tf].groupby('window')['rho'].mean()
        ax.plot(sub.index, sub.values, marker='o', markersize=4, linewidth=1.5,
                label=tf, alpha=0.7)
    ax.set_xlabel('Window', fontsize=11)
    ax.set_ylabel('Mean Regulon ρ', fontsize=11)
    ax.set_title('D: Key TF Regulon Strength Along Pseudotime',
                 fontsize=10, fontweight='bold')
    ax.legend(fontsize=9, loc='best')
    ax.grid(alpha=0.2)

    plt.tight_layout()
    fig.savefig(f'{DEPMAP_OUTPUT}/figures/emt_grn_trajectory.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved emt_grn_trajectory.png")


def main():
    print("=" * 60)
    print("ZC: EMT Trajectory GRN Dynamics — GSE131907 Pseudotime")
    print("=" * 60)

    expr_df, pt_df, tfs, emt_genes, all_genes = load_gse131907_data()

    if len(expr_df) < 50:
        print("  ERROR: Insufficient cells for analysis")
        return

    edge_df = sliding_window_grn(expr_df, pt_df, tfs, n_windows=10)
    diff_df = compute_grn_switch_points(edge_df, tfs)
    regulon_traj = track_emt_tf_regulons(edge_df, pt_df, tfs, emt_genes)

    print("\n[Summary]")
    print(f"  Cells analyzed: {len(expr_df)}")
    print(f"  TFs tracked: {len(tfs)}")
    print(f"  Pseudotime range: [{pt_df['pseudotime'].min():.3f}, {pt_df['pseudotime'].max():.3f}]")

    rho_pt, p_pt = spearmanr(pt_df['pseudotime'].values, pt_df['netith'].values)
    print(f"  NetITH × Pseudotime: ρ={rho_pt:+.3f} (p={p_pt:.2e})")

    plot_emt_trajectory(edge_df, pt_df, tfs, emt_genes, diff_df)

    print("\nDone! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
