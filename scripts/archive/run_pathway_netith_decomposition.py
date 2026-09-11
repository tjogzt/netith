#!/usr/bin/env python3
from pathlib import Path
import os
"""
Z-7: Pathway-Level NetITH Decomposition
=========================================
Decomposes the global NetITH into pathway-specific contributions using
MSigDB Hallmark gene sets. Identifies which biological pathways drive
the entropy→drug resistance link.

Z-7a: Parse Hallmark gene sets; filter CollectTRI edges per pathway
Z-7b: Compute pathway-specific NetITH from sub-GRN correlation matrices
Z-7c: Correlate pathway NetITH with drug IC50 across cell lines
Z-7d: Rank pathways by contribution to drug resistance

Outputs:
  results/depmap/pathway_netith.csv
  results/depmap/pathway_drug_resistance.csv
  results/depmap/figures/pathway_netith_heatmap.png
  results/depmap/figures/pathway_drug_contribution.png
"""

import pandas as pd
import numpy as np
from scipy.stats import spearmanr
from scipy.linalg import eigvalsh
import pickle, os, warnings, time
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

GDSC_DATA = 'data/gdsc'
DEPMAP_OUTPUT = 'results/depmap'
HALLMARK_GMT = '/tmp/h.all.v2023.1.Hs.symbols.gmt'
COLLECTRI_PKL = '/tmp/collectri_net.pkl'

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)

MIN_EDGES_PER_PATHWAY = 8
MIN_CELLS_PER_DRUG = 50
MAX_DRUGS = 60


def load_hallmark_genes():
    """Parse MSigDB Hallmark GMT file."""
    print("[Z-7a] Loading Hallmark gene sets...")
    pathways = {}
    with open(HALLMARK_GMT) as f:
        for line in f:
            parts = line.strip().split('\t')
            name = parts[0]
            genes = parts[2:]
            pathways[name] = set(genes)
    print(f"  Hallmark pathways: {len(pathways)}")
    for k, v in list(pathways.items())[:5]:
        print(f"    {k}: {len(v)} genes")
    return pathways


def build_pathway_grns(pathways):
    """Filter CollectTRI edges for each pathway."""
    print("\n  Filtering CollectTRI per pathway...")
    
    with open(COLLECTRI_PKL, 'rb') as f:
        collectri = pickle.load(f)
    
    # CollectTRI format: DataFrame with source, target, weight
    edges = collectri[['source', 'target']].drop_duplicates()
    print(f"  Total CollectTRI edges: {len(edges)}")
    
    pathway_grns = {}
    for pw_name, pw_genes in pathways.items():
        pw_edges = edges[edges['source'].isin(pw_genes) & edges['target'].isin(pw_genes)]
        if len(pw_edges) >= MIN_EDGES_PER_PATHWAY:
            pathway_grns[pw_name] = pw_edges
            print(f"    {pw_name}: {len(pw_edges)} edges")
    
    print(f"  Pathways with sufficient edges: {len(pathway_grns)}")
    return pathway_grns


def compute_pathway_netith(expr, pathway_grns):
    """Compute pathway-specific von Neumann entropy."""
    print(f"\n[Z-7b] Computing pathway-specific NetITH...")
    
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map.columns = [c.strip('"') for c in ensg_map.columns]
    ensg_to_symbol = dict(zip(ensg_map['ensg'], ensg_map['symbol']))
    symbol_to_ensg = {v: k for k, v in ensg_to_symbol.items() if pd.notna(v)}
    
    # Map expression index (ENSG IDs) to gene symbols
    expr_ensg = expr.index.tolist()
    expr_symbols = [ensg_to_symbol.get(g, g) for g in expr_ensg]
    expr_mapped = expr.copy()
    expr_mapped.index = expr_symbols
    
    results = []
    
    for pw_name, pw_edges in pathway_grns.items():
        # Get unique genes in this pathway's GRN
        pw_genes = list(set(pw_edges['source'].tolist() + pw_edges['target'].tolist()))
        pw_genes_expr = [g for g in pw_genes if g in expr_mapped.index]
        
        if len(pw_genes_expr) < 10:
            continue
        
        # Subset expression: get rows (genes), transpose to (cells × genes)
        pw_expr = expr_mapped.loc[pw_genes_expr].values.T.astype(float)
        
        # Compute correlation matrix
        corr = np.corrcoef(pw_expr.T)
        corr = np.nan_to_num(corr, nan=0.0)
        
        # Von Neumann entropy on normalized Laplacian
        n = corr.shape[0]
        if n < 2:
            continue
        
        # Degree matrix
        A = np.abs(corr)
        np.fill_diagonal(A, 0)
        deg = A.sum(axis=1)
        
        # Normalized Laplacian: L = I - D^(-1/2) A D^(-1/2)
        deg_sqrt = np.where(deg > 0, 1.0 / np.sqrt(deg), 0.0)
        D_inv_sqrt = np.diag(deg_sqrt)
        L = np.eye(n) - D_inv_sqrt @ A @ D_inv_sqrt
        
        # Eigenvalues of Laplacian
        eigvals = eigvalsh(L)
        eigvals = np.clip(eigvals, 1e-12, 2.0)
        
        # von Neumann entropy
        entropy = -np.sum(eigvals * np.log2(eigvals))
        max_entropy = np.log2(n)
        netith = entropy / max_entropy if max_entropy > 0 else 0
        
        results.append({
            'pathway': pw_name,
            'n_genes': len(pw_genes_expr),
            'n_edges': len(pw_edges),
            'netith': netith,
            'raw_entropy': entropy,
        })
        
        print(f"    {pw_name}: {len(pw_genes_expr)} genes, {len(pw_edges)} edges, NetITH={netith:.4f}")
    
    pw_df = pd.DataFrame(results)
    pw_df.to_csv(f'{DEPMAP_OUTPUT}/pathway_netith.csv', index=False)
    
    return pw_df, ensg_to_symbol, symbol_to_ensg


def compute_per_cell_pathway_netith(expr, pathway_grns, symbol_to_ensg):
    """Compute pathway NetITH per cell line (using leave-one-cell-out correlation delta)."""
    print(f"\n  Computing per-cell pathway NetITH...")
    
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map.columns = [c.strip('"') for c in ensg_map.columns]
    ensg_to_symbol = dict(zip(ensg_map['ensg'], ensg_map['symbol']))
    
    # Map expression index (ENSG IDs) to gene symbols
    expr_ensg = expr.index.tolist()
    expr_symbols = [ensg_to_symbol.get(g, g) for g in expr_ensg]
    expr_mapped = expr.copy()
    expr_mapped.index = expr_symbols
    
    # Cell lines = columns
    cell_names = expr_mapped.columns.tolist()
    n_cells = len(cell_names)
    
    # For efficiency, subsample to pathways with most edges
    top_pathways = sorted(pathway_grns.items(), key=lambda x: len(x[1]), reverse=True)[:15]
    
    per_cell_results = {cell: {} for cell in cell_names}
    
    for pw_name, pw_edges in top_pathways:
        pw_genes = list(set(pw_edges['source'].tolist() + pw_edges['target'].tolist()))
        pw_genes_expr = [g for g in pw_genes if g in expr_mapped.index]
        
        if len(pw_genes_expr) < 10:
            continue
        
        # Subset: genes × cells → transpose to cells × genes
        pw_expr = expr_mapped.loc[pw_genes_expr]  # (genes, cells)
        pw_expr_vals = pw_expr.values.T.astype(float)  # (cells, genes)
        n_genes = len(pw_genes_expr)
        
        # Global correlation and entropy (correlation across genes, i.e. columns after transpose)
        global_corr = np.corrcoef(pw_expr_vals.T)  # genes × genes correlation
        global_corr = np.nan_to_num(global_corr, nan=0.0)
        
        A_global = np.abs(global_corr)
        np.fill_diagonal(A_global, 0)
        deg_global = A_global.sum(axis=1)
        deg_sqrt = np.where(deg_global > 0, 1.0 / np.sqrt(deg_global), 0.0)
        L_global = np.eye(n_genes) - np.diag(deg_sqrt) @ A_global @ np.diag(deg_sqrt)
        eigvals_global = eigvalsh(L_global)
        eigvals_global = np.clip(eigvals_global, 1e-12, 2.0)
        entropy_global = -np.sum(eigvals_global * np.log2(eigvals_global))
        
        # Per-cell: leave-one-out entropy difference
        for i, cell in enumerate(cell_names):
            # Leave one out
            mask = np.ones(n_cells, dtype=bool)
            mask[i] = False
            pw_expr_loo = pw_expr_vals[mask]  # (n_cells-1, n_genes)
            
            corr_loo = np.corrcoef(pw_expr_loo.T)  # (n_genes, n_genes)
            corr_loo = np.nan_to_num(corr_loo, nan=0.0)
            
            A_loo = np.abs(corr_loo)
            np.fill_diagonal(A_loo, 0)
            deg_loo = A_loo.sum(axis=1)
            deg_sqrt_loo = np.where(deg_loo > 0, 1.0 / np.sqrt(deg_loo), 0.0)
            L_loo = np.eye(n_genes) - np.diag(deg_sqrt_loo) @ A_loo @ np.diag(deg_sqrt_loo)
            eigvals_loo = eigvalsh(L_loo)
            eigvals_loo = np.clip(eigvals_loo, 1e-12, 2.0)
            entropy_loo = -np.sum(eigvals_loo * np.log2(eigvals_loo))
            
            # Per-cell "contribution" = how much this cell changes the entropy
            delta_entropy = entropy_global - entropy_loo
            per_cell_results[cell][pw_name] = delta_entropy
        
        print(f"    {pw_name}: done ({n_cells} cells)")
    
    # Convert to DataFrame
    rows = []
    for cell, pw_dict in per_cell_results.items():
        row = {'cell_line': cell}
        row.update(pw_dict)
        rows.append(row)
    
    per_cell_df = pd.DataFrame(rows).set_index('cell_line')
    return per_cell_df


def correlate_with_drugs(per_cell_df):
    """Correlate pathway-specific entropy with drug IC50."""
    print(f"\n[Z-7c] Correlating pathway NetITH with drug response...")
    
    ic50 = pd.read_csv('{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv')
    ic50_pivot = ic50.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME',
                                   values='LN_IC50', aggfunc='mean')
    
    # Common cells
    common_cells = list(set(per_cell_df.index) & set(ic50_pivot.index))
    print(f"  Common cells: {len(common_cells)}")
    
    results = []
    pathways = [c for c in per_cell_df.columns if c != 'cell_line']
    
    for drug in ic50_pivot.columns[:MAX_DRUGS]:
        drug_data = ic50_pivot[drug].dropna()
        valid_cells = [c for c in common_cells if c in drug_data.index]
        
        if len(valid_cells) < MIN_CELLS_PER_DRUG:
            continue
        
        for pw in pathways:
            pw_data = per_cell_df.loc[valid_cells, pw].dropna()
            if len(pw_data) < MIN_CELLS_PER_DRUG:
                continue
            
            common = list(set(pw_data.index) & set(drug_data.loc[valid_cells].index))
            if len(common) < MIN_CELLS_PER_DRUG:
                continue
            
            rho, pval = spearmanr(pw_data.loc[common], drug_data.loc[common])
            
            results.append({
                'drug': drug,
                'pathway': pw,
                'spearman_r': rho,
                'spearman_p': pval,
                'n': len(common),
            })
    
    res_df = pd.DataFrame(results)
    res_df.to_csv(f'{DEPMAP_OUTPUT}/pathway_drug_resistance.csv', index=False)
    
    # Aggregate by pathway: mean |ρ| across drugs
    pathway_contrib = res_df.groupby('pathway').agg(
        mean_abs_r=('spearman_r', lambda x: np.abs(x).mean()),
        n_sig=('spearman_p', lambda x: (x < 0.05).sum()),
        n_drugs=('drug', 'nunique'),
    ).sort_values('mean_abs_r', ascending=False)
    
    print(f"\n  Top pathways by mean |ρ| with drug response:")
    for pw, row in pathway_contrib.head(10).iterrows():
        print(f"    {pw}: mean|ρ|={row['mean_abs_r']:.4f}, sig_drugs={int(row['n_sig'])}/{int(row['n_drugs'])}")
    
    return res_df, pathway_contrib


def plot_pathway_results(pw_df, pathway_contrib):
    """Generate pathway decomposition figures."""
    print(f"\n[Z-7d] Plotting...")
    
    fig, axes = plt.subplots(1, 2, figsize=(18, 7))
    
    # Pathway NetITH distribution
    ax = axes[0]
    pw_sorted = pw_df.sort_values('netith')
    colors = plt.cm.RdYlGn(pw_sorted['netith'].values / max(pw_sorted['netith'].max(), 0.01))
    ax.barh(range(len(pw_sorted)), pw_sorted['netith'], color=colors, height=0.7)
    ax.set_yticks(range(len(pw_sorted)))
    ax.set_yticklabels([p.replace('HALLMARK_', '').replace('_', ' ')[:35] for p in pw_sorted['pathway']],
                       fontsize=6)
    ax.set_xlabel('NetITH (pathway-specific)')
    ax.set_title(f'Pathway-Specific NetITH ({len(pw_sorted)} Hallmark pathways)')
    
    # Drug contribution
    ax = axes[1]
    top10 = pathway_contrib.head(15)
    ax.barh(range(len(top10)), top10['mean_abs_r'],
            color=['#d73027' if v > 0.1 else '#fc8d59' if v > 0.05 else '#91bfdb' for v in top10['mean_abs_r']],
            height=0.7)
    ax.set_yticks(range(len(top10)))
    ax.set_yticklabels([p.replace('HALLMARK_', '').replace('_', ' ')[:35] for p in top10.index],
                       fontsize=7)
    ax.set_xlabel('Mean |Spearman ρ| with Drug IC50')
    ax.set_title('Pathway Contribution to Drug Resistance')
    
    plt.tight_layout()
    plt.savefig(f'{DEPMAP_OUTPUT}/figures/pathway_netith_heatmap.png', dpi=150, bbox_inches='tight')
    plt.close()
    
    print("  Saved pathway_netith_heatmap.png")


def main():
    t0 = time.time()
    print("=" * 60)
    print("Z-7: Pathway-Level NetITH Decomposition")
    print("=" * 60)
    
    pathways = load_hallmark_genes()
    pathway_grns = build_pathway_grns(pathways)
    
    # Load expression
    print("\n  Loading GDSC expression...")
    expr = pd.read_csv(f'{GDSC_DATA}/rna_expr.csv', index_col=0)
    
    # Map CEL filenames to cell line names
    annot = pd.read_csv(f'{GDSC_DATA}/cell_annot.csv', index_col=0)
    cell_map = {}
    for cel, row in annot.iterrows():
        cl = str(row.get('Characteristics.cell.line.', ''))
        if cl and cl != 'nan' and cl != 'NA':
            cell_map[cel] = cl
    common_cels = [c for c in expr.columns if c in cell_map]
    expr = expr[common_cels]
    expr.columns = [cell_map[c] for c in common_cels]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    print(f"  Expression (mapped): {expr.shape[0]} genes × {expr.shape[1]} cell lines")
    
    pw_df, ensg_to_symbol, symbol_to_ensg = compute_pathway_netith(expr, pathway_grns)
    
    # Per-cell pathway NetITH
    per_cell_df = compute_per_cell_pathway_netith(expr, pathway_grns, symbol_to_ensg)
    
    # Drug correlation
    res_df, pathway_contrib = correlate_with_drugs(per_cell_df)
    
    # Plot
    plot_pathway_results(pw_df, pathway_contrib)
    
    elapsed = time.time() - t0
    print(f"\nTotal time: {elapsed:.0f}s")
    print("Done! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
