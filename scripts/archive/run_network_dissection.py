"""
Network Dissection: Decompose NetITH into TF contributions and identify
differential GRN edges between high-entropy and low-entropy cell lines.

Three analyses:
1. TF Contribution: which TFs' activity most strongly correlates with NetITH
2. Differential Edges: which TF→target connections differ most by NetITH
3. TF Family/Pathway: functional categories enriched among top TFs
"""

import numpy as np
import pandas as pd
import os, sys, pickle, warnings
from pathlib import Path
from scipy.stats import spearmanr, mannwhitneyu, false_discovery_control
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

DATA_DIR = f"{ROOT}/data/gdsc"
OUTPUT_DIR = Path(f"{ROOT}/results/gdsc")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "figures").mkdir(exist_ok=True)

SEED = 42
N_TOP = 30  # number of top TFs/edges to report


# ─── 1. Load Data ──────────────────────────────────────────
def load_data():
    """Load expression, NetITH, and CollecTRI edges."""
    print("[1/5] Loading data...")
    
    # Expression
    expr_raw = pd.read_csv(f"{DATA_DIR}/rna_expr.csv", index_col=0)
    annot = pd.read_csv(f"{DATA_DIR}/cell_annot.csv", index_col=0)
    cell_line_map = {}
    for cel, row in annot.iterrows():
        cl = str(row.get('Characteristics.cell.line.', ''))
        if cl and cl != 'nan' and cl != 'NA':
            cell_line_map[cel] = cl
    
    common_cels = [c for c in expr_raw.columns if c in cell_line_map]
    expr_named = expr_raw[common_cels].copy()
    expr_named.columns = [cell_line_map[c] for c in common_cels]
    dup_cols = expr_named.columns.duplicated()
    if dup_cols.any():
        expr_named = expr_named.loc[:, ~dup_cols]
    
    # Gene mapping
    gene_map = pd.read_csv(f"{DATA_DIR}/ensg_symbol_map.csv")
    ensg_to_sym = dict(zip(gene_map['ensg'], gene_map['symbol']))
    expr_named.index = expr_named.index.astype(str)
    matched = expr_named.index.isin(ensg_to_sym.keys())
    expr_sym = expr_named.loc[matched].copy()
    expr_sym.index = [ensg_to_sym[g] for g in expr_sym.index]
    expr_sym = expr_sym[~expr_sym.index.duplicated(keep='first')]
    
    # Focused genes
    focused_file = f"{ROOT}/results/focused_genes_collectri.txt"
    with open(focused_file) as f:
        focused = set(line.strip() for line in f if line.strip())
    
    common_genes = sorted(focused & set(expr_sym.index))
    print(f"  Focused genes: {len(common_genes)}")
    
    expr_sub = expr_sym.loc[common_genes]
    gene_to_idx = {g: i for i, g in enumerate(common_genes)}
    n_genes = len(common_genes)
    n_cells = expr_sub.shape[1]
    print(f"  Matrix: {n_genes} genes × {n_cells} cell lines")
    
    # NetITH
    netith_df = pd.read_csv(f"{OUTPUT_DIR}/gdsc_netith_cell_lines.csv", index_col=0)
    netith = netith_df['NetITH']
    print(f"  NetITH: {len(netith)} cell lines")
    
    # CollecTRI edges
    with open('/tmp/collectri_net.pkl', 'rb') as f:
        net = pickle.load(f)
    
    edges = []
    tf_set = set()
    for _, row in net.iterrows():
        tf = row['source']; target = row['target']
        if tf in gene_to_idx and target in gene_to_idx:
            edges.append({
                'tf': tf,
                'target': target,
                'tf_idx': gene_to_idx[tf],
                'target_idx': gene_to_idx[target],
                'weight': float(row.get('weight', 1.0)),
            })
            tf_set.add(tf)
    
    print(f"  CollecTRI edges: {len(edges)}")
    print(f"  Unique TFs: {len(tf_set)}")
    
    # Z-score expression
    expr_vals = expr_sub.values.T
    expr_mean = expr_vals.mean(axis=0)
    expr_std = expr_vals.std(axis=0) + 1e-10
    expr_z = np.clip((expr_vals - expr_mean) / expr_std, -3, 3)
    
    # Common cell lines
    cell_names = expr_sub.columns.tolist()
    common_cells = sorted(set(cell_names) & set(netith.index))
    cell_idx_map = {c: i for i, c in enumerate(cell_names) if c in common_cells}
    common_indices = [cell_idx_map[c] for c in common_cells]
    
    print(f"  Common cell lines: {len(common_cells)}")
    
    return (expr_z, cell_names, gene_to_idx, n_genes, edges, tf_set,
            netith, common_cells, common_indices)


# ─── 2. Compute Edge Weights per Cell Line ─────────────────
def compute_edge_weights(expr_z, common_indices, edges, n_genes, cell_names):
    """Compute per-cell-line edge weight matrix for all CollecTRI edges."""
    print("[2/5] Computing per-cell-line edge weights...")
    
    n_cells_common = len(common_indices)
    n_edges = len(edges)
    
    # Edge weight matrix: n_cells × n_edges
    edge_weights = np.zeros((n_cells_common, n_edges))
    
    for e_idx, e in enumerate(edges):
        tf_idx = e['tf_idx']
        tgt_idx = e['target_idx']
        bw = e['weight']
        
        for j, cell_i in enumerate(common_indices):
            edge_weights[j, e_idx] = bw * abs(expr_z[cell_i, tf_idx]) * abs(expr_z[cell_i, tgt_idx])
    
    print(f"  Edge weight matrix: {edge_weights.shape}")
    print(f"  Nonzero edges per cell line: mean={(edge_weights > 0).sum(axis=1).mean():.1f}")
    
    return edge_weights


# ─── 3. TF Contribution Analysis ───────────────────────────
def tf_contribution(edge_weights, edges, tf_set, netith, common_cells):
    """For each TF: sum outgoing edge weights × correlation with NetITH."""
    print("[3/5] TF contribution analysis...")
    
    netith_vals = netith.loc[common_cells].values
    
    # Aggregate edge weights per TF
    tf_to_edge_indices = defaultdict(list)
    for e_idx, e in enumerate(edges):
        tf_to_edge_indices[e['tf']].append(e_idx)
    
    tf_results = []
    for tf in sorted(tf_set):
        e_indices = tf_to_edge_indices[tf]
        n_targets = len(e_indices)
        
        # Mean outgoing weight per cell line
        tf_total = edge_weights[:, e_indices].sum(axis=1)
        tf_mean = edge_weights[:, e_indices].mean(axis=1)
        
        # Correlation with NetITH
        rho_total, p_total = spearmanr(tf_total, netith_vals)
        rho_mean, p_mean = spearmanr(tf_mean, netith_vals)
        
        # Also: mean expression of TF
        # We need expr_z for this TF - we'll compute separately
        
        tf_results.append({
            'TF': tf,
            'n_targets': n_targets,
            'sum_edge_mean': float(tf_total.mean()),
            'sum_edge_std': float(tf_total.std()),
            'rho_total_vs_NetITH': rho_total,
            'p_total_vs_NetITH': p_total,
            'rho_mean_vs_NetITH': rho_mean,
            'p_mean_vs_NetITH': p_mean,
        })
    
    results = pd.DataFrame(tf_results)
    
    # FDR correction
    pvals = results['p_total_vs_NetITH'].values
    results['fdr_total'] = false_discovery_control(pvals, method='bh')
    
    n_sig = (results['fdr_total'] < 0.05).sum()
    print(f"  TFs with FDR<0.05: {n_sig}/{len(results)}")
    
    # Top TFs
    top_pos = results.nlargest(10, 'rho_total_vs_NetITH')
    top_neg = results.nsmallest(10, 'rho_total_vs_NetITH')
    
    print(f"\n  Top 10 TFs ↑NetITH:")
    for _, r in top_pos.iterrows():
        sig = '***' if r['fdr_total'] < 0.001 else '**' if r['fdr_total'] < 0.01 else '*' if r['fdr_total'] < 0.05 else ''
        print(f"    {r['TF']:15s}  n_targets={r['n_targets']:3d}  rho={r['rho_total_vs_NetITH']:+.4f}  FDR={r['fdr_total']:.4f} {sig}")
    
    print(f"\n  Top 10 TFs ↓NetITH:")
    for _, r in top_neg.iterrows():
        sig = '***' if r['fdr_total'] < 0.001 else '**' if r['fdr_total'] < 0.01 else '*' if r['fdr_total'] < 0.05 else ''
        print(f"    {r['TF']:15s}  n_targets={r['n_targets']:3d}  rho={r['rho_total_vs_NetITH']:+.4f}  FDR={r['fdr_total']:.4f} {sig}")
    
    return results


# ─── 4. Differential Edge Analysis ─────────────────────────
def differential_edges(edge_weights, edges, netith, common_cells):
    """Identify edges with largest weight difference between high vs low NetITH."""
    print("[4/5] Differential edge analysis...")
    
    netith_vals = netith.loc[common_cells].values
    
    # Split into high (top 25%) and low (bottom 25%) NetITH
    n = len(netith_vals)
    cutoff_high = np.percentile(netith_vals, 75)
    cutoff_low = np.percentile(netith_vals, 25)
    
    high_mask = netith_vals >= cutoff_high
    low_mask = netith_vals <= cutoff_low
    
    n_high = high_mask.sum()
    n_low = low_mask.sum()
    print(f"  High NetITH (>Q3={cutoff_high:.2f}): {n_high} cell lines")
    print(f"  Low NetITH (<Q1={cutoff_low:.2f}): {n_low} cell lines")
    
    high_weights = edge_weights[high_mask].mean(axis=0)
    low_weights = edge_weights[low_mask].mean(axis=0)
    
    # For each edge: compute delta and test
    edge_results = []
    for e_idx, e in enumerate(edges):
        w_high = edge_weights[high_mask, e_idx]
        w_low = edge_weights[low_mask, e_idx]
        
        delta = w_high.mean() - w_low.mean()
        # Effect size: Cohen's d
        pooled_std = np.sqrt((w_high.var() + w_low.var()) / 2)
        d = delta / (pooled_std + 1e-10)
        
        stat, p = mannwhitneyu(w_high, w_low, alternative='two-sided')
        
        # Also: correlation with NetITH across ALL cell lines
        rho_all, p_all = spearmanr(edge_weights[:, e_idx], netith_vals)
        
        edge_results.append({
            'tf': e['tf'],
            'target': e['target'],
            'edge': f"{e['tf']}→{e['target']}",
            'weight_high': float(w_high.mean()),
            'weight_low': float(w_low.mean()),
            'delta': float(delta),
            'cohens_d': float(d),
            'p_mw': p,
            'rho_all': rho_all,
            'p_all': p_all,
        })
    
    results = pd.DataFrame(edge_results)
    n_edges = len(results)
    
    # FDR correction
    results['fdr_mw'] = false_discovery_control(results['p_mw'].values, method='bh')
    results['fdr_all'] = false_discovery_control(results['p_all'].values, method='bh')
    
    n_sig_mw = (results['fdr_mw'] < 0.05).sum()
    n_sig_all = (results['fdr_all'] < 0.05).sum()
    print(f"  Edges FDR<0.05 (MW): {n_sig_mw}/{n_edges}")
    print(f"  Edges FDR<0.05 (rho): {n_sig_all}/{n_edges}")
    
    # Top edges by |delta|
    top_up = results.nlargest(15, 'delta')
    top_down = results.nsmallest(15, 'delta')
    
    print(f"\n  Top 15 ↑NetITH edges (higher weight in high-entropy):")
    for _, r in top_up.iterrows():
        sig = '***' if r['fdr_mw'] < 0.001 else '**' if r['fdr_mw'] < 0.01 else '*' if r['fdr_mw'] < 0.05 else ''
        print(f"    {r['edge']:35s}  Δ={r['delta']:+.4f}  d={r['cohens_d']:+.3f}  FDR={r['fdr_mw']:.4f} {sig}")
    
    print(f"\n  Top 15 ↓NetITH edges (lower weight in high-entropy):")
    for _, r in top_down.iterrows():
        sig = '***' if r['fdr_mw'] < 0.001 else '**' if r['fdr_mw'] < 0.01 else '*' if r['fdr_mw'] < 0.05 else ''
        print(f"    {r['edge']:35s}  Δ={r['delta']:+.4f}  d={r['cohens_d']:+.3f}  FDR={r['fdr_mw']:.4f} {sig}")
    
    return results


# ─── 5. TF Category Annotation ─────────────────────────────
def annotate_tf_categories(tf_results):
    """Annotate TFs with functional categories for enrichment analysis."""
    
    # Known TF families and functions
    tf_categories = {
        'Chromatin Remodeling': ['ARID1A', 'ARID1B', 'ARID2', 'SMARCA4', 'SMARCB1', 'PBRM1',
                                  'SMARCC1', 'SMARCC2', 'SMARCD1', 'CHD4', 'HDAC2'],
        'Cell Cycle': ['E2F1', 'E2F2', 'E2F3', 'E2F4', 'RB1', 'RBL1', 'RBL2', 'MYC', 'MAX',
                       'FOXM1', 'TFDP1', 'TFDP2'],
        'p53/Stress': ['TP53', 'TP63', 'TP73', 'NFKB1', 'NFKB2', 'RELA', 'RELB',
                       'STAT1', 'STAT3', 'JUN', 'FOS'],
        'Development/Differentiation': ['SOX2', 'SOX9', 'SOX10', 'POU5F1', 'NANOG',
                                         'GATA3', 'GATA4', 'GATA6', 'FOXA1', 'FOXA2',
                                         'RUNX1', 'RUNX2', 'RUNX3', 'TWIST1', 'SNAI1', 'SNAI2',
                                         'ZEB1', 'ZEB2'],
        'Nuclear Receptor': ['ESR1', 'ESR2', 'AR', 'PGR', 'NR3C1', 'PPARG', 'PPARA',
                             'RXRA', 'VDR', 'RARA', 'RARB', 'RARG'],
        'Immune/Inflammatory': ['IRF1', 'IRF2', 'IRF3', 'IRF4', 'IRF7', 'IRF8',
                                 'STAT1', 'STAT2', 'STAT3', 'STAT4', 'STAT5A', 'STAT5B', 'STAT6',
                                 'NFATC1', 'NFATC2', 'NFATC3'],
        'Wnt/Notch': ['TCF7', 'TCF7L1', 'TCF7L2', 'LEF1', 'CTNNB1',
                      'RBPJ', 'NOTCH1', 'NOTCH2', 'NOTCH3', 'HES1'],
        'Hippo/TEAD': ['YAP1', 'WWTR1', 'TEAD1', 'TEAD2', 'TEAD3', 'TEAD4'],
        'TGFβ/BMP': ['SMAD1', 'SMAD2', 'SMAD3', 'SMAD4', 'SMAD5', 'SMAD9'],
        'Metabolism': ['HIF1A', 'EPAS1', 'MYC', 'SREBF1', 'SREBF2', 'NRF1',
                       'PPARGC1A', 'FOXO1', 'FOXO3'],
    }
    
    def classify(tf):
        for cat, genes in tf_categories.items():
            if tf in genes:
                return cat
        return 'Other/Unclassified'
    
    tf_results['category'] = tf_results['TF'].apply(classify)
    
    # Category-level statistics
    cat_stats = tf_results.groupby('category').agg(
        n_tfs=('TF', 'count'),
        mean_rho=('rho_total_vs_NetITH', 'mean'),
        std_rho=('rho_total_vs_NetITH', 'std'),
        n_sig=('fdr_total', lambda x: (x < 0.05).sum()),
    ).sort_values('mean_rho', ascending=False)
    
    print("\n  TF Category summary:")
    for cat, row in cat_stats.iterrows():
        print(f"    {cat:25s}  n={int(row['n_tfs']):2d}  sig={int(row['n_sig']):2d}  mean_rho={row['mean_rho']:+.4f}")
    
    return tf_results, cat_stats


# ─── 6. Visualization ──────────────────────────────────────
def plot_network_dissection(tf_results, edge_results, cat_stats):
    """Multi-panel figure for network dissection."""
    print("[5/5] Plotting...")
    
    sns.set_style("whitegrid")
    fig, axes = plt.subplots(2, 3, figsize=(24, 15))
    
    # A: TF Contribution volcano (rho vs -log10 FDR)
    ax = axes[0, 0]
    tf_valid = tf_results.dropna(subset=['rho_total_vs_NetITH', 'fdr_total'])
    tf_valid['neg_log_fdr'] = -np.log10(tf_valid['fdr_total'].clip(1e-30))
    
    sig_mask = tf_valid['fdr_total'] < 0.05
    pos_mask = (tf_valid['rho_total_vs_NetITH'] > 0) & sig_mask
    neg_mask = (tf_valid['rho_total_vs_NetITH'] < 0) & sig_mask
    
    ax.scatter(tf_valid.loc[~sig_mask, 'rho_total_vs_NetITH'],
              tf_valid.loc[~sig_mask, 'neg_log_fdr'],
              alpha=0.3, s=10, c='gray')
    ax.scatter(tf_valid.loc[pos_mask, 'rho_total_vs_NetITH'],
              tf_valid.loc[pos_mask, 'neg_log_fdr'],
              alpha=0.7, s=40, c='#e74c3c', edgecolors='black', linewidth=0.3,
              label=f'↑NetITH ({pos_mask.sum()})')
    ax.scatter(tf_valid.loc[neg_mask, 'rho_total_vs_NetITH'],
              tf_valid.loc[neg_mask, 'neg_log_fdr'],
              alpha=0.7, s=40, c='#3498db', edgecolors='black', linewidth=0.3,
              label=f'↓NetITH ({neg_mask.sum()})')
    
    # Label top TFs
    top15 = pd.concat([tf_valid.nlargest(8, 'rho_total_vs_NetITH'),
                       tf_valid.nsmallest(8, 'rho_total_vs_NetITH')])
    for _, r in top15.iterrows():
        ax.annotate(r['TF'], (r['rho_total_vs_NetITH'], r['neg_log_fdr']),
                   fontsize=6, alpha=0.8, xytext=(3, 3), textcoords='offset points')
    
    ax.axhline(-np.log10(0.05), color='red', linestyle='--', alpha=0.3)
    ax.axvline(0, color='gray', alpha=0.2)
    ax.set_xlabel('Spearman ρ (TF activity × NetITH)')
    ax.set_ylabel('−log₁₀(FDR)')
    ax.set_title('TF Contribution to NetITH')
    ax.legend(fontsize=7)
    
    # B: Top 25 TFs horizontal bar
    ax = axes[0, 1]
    top_tfs = pd.concat([tf_valid.nlargest(12, 'rho_total_vs_NetITH'),
                         tf_valid.nsmallest(13, 'rho_total_vs_NetITH')])
    top_tfs = top_tfs.sort_values('rho_total_vs_NetITH')
    
    colors = ['#e74c3c' if r > 0 else '#3498db' for r in top_tfs['rho_total_vs_NetITH']]
    ax.barh(range(len(top_tfs)), top_tfs['rho_total_vs_NetITH'], color=colors, alpha=0.8, height=0.7)
    ax.set_yticks(range(len(top_tfs)))
    ax.set_yticklabels(top_tfs['TF'], fontsize=6)
    ax.axvline(0, color='black', alpha=0.3)
    ax.set_xlabel('ρ (TF → NetITH)')
    ax.set_title('Top TFs Driving NetITH')
    
    # C: Category summary
    ax = axes[0, 2]
    cat_plot = cat_stats.sort_values('mean_rho')
    colors_cat = ['#e74c3c' if r > 0 else '#3498db' for r in cat_plot['mean_rho']]
    ax.barh(range(len(cat_plot)), cat_plot['mean_rho'], color=colors_cat, alpha=0.8, height=0.6)
    ax.set_yticks(range(len(cat_plot)))
    ax.set_yticklabels(cat_plot.index, fontsize=7)
    ax.axvline(0, color='black', alpha=0.3)
    ax.set_xlabel('Mean ρ (TF → NetITH)')
    ax.set_title('TF Category × NetITH')
    
    # D: Edge volcano (Δ vs -log10 FDR)
    ax = axes[1, 0]
    edge_valid = edge_results.dropna(subset=['delta', 'fdr_mw'])
    edge_valid['neg_log_fdr'] = -np.log10(edge_valid['fdr_mw'].clip(1e-30))
    
    e_sig = edge_valid['fdr_mw'] < 0.05
    e_up = (edge_valid['delta'] > 0) & e_sig
    e_down = (edge_valid['delta'] < 0) & e_sig
    
    ax.scatter(edge_valid.loc[~e_sig, 'delta'],
              edge_valid.loc[~e_sig, 'neg_log_fdr'],
              alpha=0.2, s=5, c='gray')
    ax.scatter(edge_valid.loc[e_up, 'delta'],
              edge_valid.loc[e_up, 'neg_log_fdr'],
              alpha=0.6, s=20, c='#e74c3c', edgecolors='black', linewidth=0.2,
              label=f'↑ in High-NetITH ({e_up.sum()})')
    ax.scatter(edge_valid.loc[e_down, 'delta'],
              edge_valid.loc[e_down, 'neg_log_fdr'],
              alpha=0.6, s=20, c='#3498db', edgecolors='black', linewidth=0.2,
              label=f'↓ in High-NetITH ({e_down.sum()})')
    
    top_edges = pd.concat([edge_valid.nlargest(5, 'delta'),
                           edge_valid.nsmallest(5, 'delta')])
    for _, r in top_edges.iterrows():
        label = f"{r['tf']}→{r['target']}"[:25]
        ax.annotate(label, (r['delta'], r['neg_log_fdr']),
                   fontsize=5, alpha=0.7, xytext=(3, 3), textcoords='offset points')
    
    ax.axhline(-np.log10(0.05), color='red', linestyle='--', alpha=0.3)
    ax.axvline(0, color='gray', alpha=0.2)
    ax.set_xlabel('Δ Edge Weight (High − Low NetITH)')
    ax.set_ylabel('−log₁₀(FDR)')
    ax.set_title('Differential GRN Edges')
    ax.legend(fontsize=6)
    
    # E: Top 30 differential edges bar
    ax = axes[1, 1]
    top30_edges = pd.concat([edge_valid.nlargest(15, 'delta'),
                             edge_valid.nsmallest(15, 'delta')])
    top30_edges = top30_edges.sort_values('delta')
    
    colors_e = ['#e74c3c' if d > 0 else '#3498db' for d in top30_edges['delta']]
    ax.barh(range(len(top30_edges)), top30_edges['delta'], color=colors_e, alpha=0.8, height=0.7)
    ax.set_yticks(range(len(top30_edges)))
    labels = [f"{r['tf']}→{r['target']}"[:30] for _, r in top30_edges.iterrows()]
    ax.set_yticklabels(labels, fontsize=5)
    ax.axvline(0, color='black', alpha=0.3)
    ax.set_xlabel('Δ Edge Weight')
    ax.set_title('Top 30 Differential GRN Edges')
    
    # F: TF Outdegree vs NetITH correlation
    ax = axes[1, 2]
    ax.scatter(tf_results['n_targets'], tf_results['rho_total_vs_NetITH'],
              alpha=0.3, s=15, c='#9b59b6', edgecolors='none')
    # Highlight top TFs
    top_highlight = tf_results.nlargest(5, 'rho_total_vs_NetITH')
    ax.scatter(top_highlight['n_targets'], top_highlight['rho_total_vs_NetITH'],
              alpha=0.9, s=50, c='#e74c3c', edgecolors='black', linewidth=0.5)
    for _, r in top_highlight.iterrows():
        ax.annotate(r['TF'], (r['n_targets'], r['rho_total_vs_NetITH']),
                   fontsize=7, xytext=(5, 5), textcoords='offset points')
    
    rho_n, p_n = spearmanr(tf_results['n_targets'], tf_results['rho_total_vs_NetITH'])
    ax.set_xlabel('Number of Targets (outdegree)')
    ax.set_ylabel('ρ (TF → NetITH)')
    ax.set_title(f'TF Outdegree vs NetITH Contribution\nρ={rho_n:.3f}, p={p_n:.2e}')
    ax.axhline(0, color='gray', alpha=0.3)
    
    plt.tight_layout()
    figpath = f"{OUTPUT_DIR}/figures/gdsc_network_dissection.png"
    fig.savefig(figpath, dpi=150, bbox_inches='tight')
    print(f"  Saved: {figpath}")
    plt.close()


def main():
    # Load
    (expr_z, cell_names, gene_to_idx, n_genes, edges, tf_set,
     netith, common_cells, common_indices) = load_data()
    
    # Edge weights
    edge_weights = compute_edge_weights(expr_z, common_indices, edges, n_genes, cell_names)
    
    # TF contribution
    tf_results = tf_contribution(edge_weights, edges, tf_set, netith, common_cells)
    tf_results, cat_stats = annotate_tf_categories(tf_results)
    tf_results.to_csv(f"{OUTPUT_DIR}/gdsc_tf_contribution.csv", index=False)
    
    # Differential edges
    edge_results = differential_edges(edge_weights, edges, netith, common_cells)
    edge_results.to_csv(f"{OUTPUT_DIR}/gdsc_differential_edges.csv", index=False)
    
    # Plot
    plot_network_dissection(tf_results, edge_results, cat_stats)
    
    # Summary
    n_tf_sig = (tf_results['fdr_total'] < 0.05).sum()
    n_edge_sig = (edge_results['fdr_mw'] < 0.05).sum()
    
    print("\n" + "=" * 60)
    print("SUMMARY: Network Dissection")
    print("=" * 60)
    print(f"  Significant TFs (FDR<0.05): {n_tf_sig}/{len(tf_results)}")
    print(f"  Significant edges (FDR<0.05): {n_edge_sig}/{len(edge_results)}")
    
    if n_tf_sig > 0:
        top_3 = tf_results.nlargest(3, 'rho_total_vs_NetITH')
        top_3_neg = tf_results.nsmallest(3, 'rho_total_vs_NetITH')
        print(f"  Top ↑NetITH TFs: {', '.join(top_3['TF'].values)}")
        print(f"  Top ↓NetITH TFs: {', '.join(top_3_neg['TF'].values)}")
    
    # Key insight: is NetITH driven by a few TFs or distributed?
    top_rho = tf_results['rho_total_vs_NetITH'].abs().max()
    mean_abs_rho = tf_results['rho_total_vs_NetITH'].abs().mean()
    print(f"  Max |ρ|: {top_rho:.4f}")
    print(f"  Mean |ρ|: {mean_abs_rho:.4f}")
    print(f"  Interpretation: NetITH is {'driven by a few dominant TFs' if top_rho > 0.5 else 'a distributed property of the entire network'}")
    print("=" * 60)


if __name__ == "__main__":
    main()
