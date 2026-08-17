#!/usr/bin/env python3
from pathlib import Path
import os
"""
Z-8: PPI Network NetITH
=========================
Uses STRING protein-protein interaction (PPI) network as an alternative
adjacency for NetITH computation. Compares PPI-based entropy with the
original TF-target GRN-based entropy.

Z-8a: Parse STRING PPI (combined_score ≥ 700), build adjacency matrix
Z-8b: Compute PPI-NetITH (von Neumann entropy on PPI × co-expression Laplacian)
Z-8c: Compare PPI-NetITH vs GRN-NetITH across cell lines
Z-8d: Correlate PPI-NetITH with drug sensitivity

Outputs:
  results/depmap/ppi_netith.csv
  results/depmap/ppi_vs_grn_netith.csv
  results/depmap/figures/ppi_netith_comparison.png
"""

import pandas as pd
import numpy as np
from scipy.stats import spearmanr, pearsonr
from scipy.linalg import eigvalsh
import pickle, os, warnings, time, gzip
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

GDSC_DATA = 'data/gdsc'
DEPMAP_OUTPUT = 'results/depmap'
STRING_GZ = '/tmp/9606.protein.links.v12.0.txt.gz'
COLLECTRI_PKL = '/tmp/collectri_net.pkl'

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)

STRING_MIN_SCORE = 700
MIN_GENES_FOR_NETITH = 30
MAX_PPI_GENES = 3000


def load_string_ppi():
    """Parse STRING PPI file, filter by confidence."""
    print("[Z-8a] Loading STRING PPI network...")
    
    # Map STRING IDs (9606.ENSP...) to gene symbols
    # First pass: collect all unique protein IDs
    proteins = set()
    edges_raw = []
    
    with gzip.open(STRING_GZ, 'rt') as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split()
            p1, p2, score = parts[0], parts[1], int(parts[2])
            if score >= STRING_MIN_SCORE:
                proteins.add(p1)
                proteins.add(p2)
                edges_raw.append((p1, p2, score))
    
    print(f"  STRING edges (score≥{STRING_MIN_SCORE}): {len(edges_raw)}")
    print(f"  Unique proteins: {len(proteins)}")
    
    # Map STRING IDs to gene symbols using the alias file
    # STRING format: 9606.ENSP00000000233
    # We need the mapping file: https://stringdb-downloads.org/download/protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz
    
    return edges_raw, proteins


def download_string_aliases():
    """Download STRING protein aliases to map ENSEMBL protein IDs to gene symbols."""
    import subprocess
    alias_gz = '/tmp/9606.protein.aliases.v12.0.txt.gz'
    
    if not os.path.exists(alias_gz):
        print("  Downloading STRING aliases...")
        subprocess.run([
            'curl', '-sL', '--max-time', '120', '-o', alias_gz,
            'https://stringdb-downloads.org/download/protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz'
        ], check=False)
    
    if os.path.exists(alias_gz):
        # Parse: get gene symbol from 'Ensembl_HGNC_symbol' or similar
        protein_to_symbol = {}
        with gzip.open(alias_gz, 'rt') as f:
            f.readline()  # header
            for line in f:
                parts = line.strip().split('\t')
                string_id = parts[0]
                alias = parts[1] if len(parts) > 1 else ''
                source = parts[2] if len(parts) > 2 else ''
                # Prefer BLAST_UniProt_AC or Ensembl_HGNC_symbol
                if source in ('Ensembl_HGNC_symbol', 'BLAST_UniProt_AC', 'Ensembl_GN'):
                    if ';' not in alias and len(alias) > 1:
                        protein_to_symbol[string_id] = alias
        
        print(f"  Protein→Symbol mappings: {len(protein_to_symbol)}")
        return protein_to_symbol
    else:
        # Fallback: extract from string ID itself
        print("  No alias file; using direct ID mapping")
        return {}


def build_ppi_adjacency(edges_raw, proteins, protein_to_symbol, expr_genes):
    """Build PPI adjacency matrix for genes in GDSC expression."""
    print("\n  Building PPI adjacency matrix...")
    
    # Map STRING proteins to gene symbols
    symbol_to_proteins = {}
    for prot, sym in protein_to_symbol.items():
        if sym not in symbol_to_proteins:
            symbol_to_proteins[sym] = []
        symbol_to_proteins[sym].append(prot)
    
    # Also try direct mapping: 9606.ENSPXXXXXXXXX → remove prefix
    for prot in proteins:
        if prot not in protein_to_symbol:
            ensp = prot.replace('9606.', '')
            protein_to_symbol[prot] = ensp
    
    # Build gene-level edges
    gene_edges = {}
    for p1, p2, score in edges_raw:
        g1 = protein_to_symbol.get(p1, p1.replace('9606.', ''))
        g2 = protein_to_symbol.get(p2, p2.replace('9606.', ''))
        
        # Skip non-gene-symbol IDs
        if len(g1) > 15 or len(g2) > 15:
            continue
        
        key = tuple(sorted([g1, g2]))
        if key not in gene_edges or score > gene_edges[key]:
            gene_edges[key] = score
    
    print(f"  Gene-level PPI edges: {len(gene_edges)}")
    
    # Find genes that are in both PPI and GDSC expression
    ppi_genes = set()
    for g1, g2 in gene_edges:
        ppi_genes.add(g1)
        ppi_genes.add(g2)
    
    common_genes = list(ppi_genes & set(expr_genes))
    
    # Limit to top MAX_PPI_GENES by degree
    if len(common_genes) > MAX_PPI_GENES:
        degree = {}
        for g1, g2 in gene_edges:
            if g1 in common_genes:
                degree[g1] = degree.get(g1, 0) + 1
            if g2 in common_genes:
                degree[g2] = degree.get(g2, 0) + 1
        common_genes = sorted(common_genes, key=lambda g: degree.get(g, 0), reverse=True)[:MAX_PPI_GENES]
    
    print(f"  Common PPI∩GDSC genes: {len(common_genes)}")
    
    # Build adjacency matrix
    gene_to_idx = {g: i for i, g in enumerate(common_genes)}
    n = len(common_genes)
    adj = np.zeros((n, n))
    
    for (g1, g2), score in gene_edges.items():
        if g1 in gene_to_idx and g2 in gene_to_idx:
            i, j = gene_to_idx[g1], gene_to_idx[g2]
            adj[i, j] = score / 1000.0  # normalize to [0,1]
            adj[j, i] = score / 1000.0
    
    print(f"  Adjacency density: {np.count_nonzero(adj) / (n * n):.4f}")
    
    return common_genes, adj


def compute_ppi_netith(expr, common_genes, adj):
    """Compute NetITH using PPI-informed Laplacian."""
    print(f"\n[Z-8b] Computing PPI-NetITH...")
    
    # Map expression index (ENSG IDs → gene symbols)
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map.columns = [c.strip('"') for c in ensg_map.columns]
    ensg_to_symbol = dict(zip(ensg_map['ensg'], ensg_map['symbol']))
    expr_ensg = expr.index.tolist()
    expr_symbols = [ensg_to_symbol.get(g, g) for g in expr_ensg]
    expr_mapped = expr.copy()
    expr_mapped.index = expr_symbols
    
    # Subset expression to common genes (check index, not columns)
    expr_genes = [g for g in common_genes if g in expr_mapped.index]
    
    # Rebuild adjacency for the subset
    gene_to_idx_full = {g: i for i, g in enumerate(common_genes)}
    keep_indices = [gene_to_idx_full[g] for g in expr_genes]
    adj_sub = adj[np.ix_(keep_indices, keep_indices)]
    
    n = len(expr_genes)
    print(f"  PPI genes with expression: {n}")
    
    # Compute co-expression (transpose: genes×cells → cells×genes for correlation)
    expr_sub = expr_mapped.loc[expr_genes].values.T.astype(float)
    corr = np.corrcoef(expr_sub.T)
    corr = np.nan_to_num(corr, nan=0.0)
    
    # Combined adjacency: PPI × |correlation|
    A_ppi = adj_sub * np.abs(corr)
    np.fill_diagonal(A_ppi, 0)
    
    # Normalized Laplacian
    deg = A_ppi.sum(axis=1)
    deg_sqrt = np.where(deg > 0, 1.0 / np.sqrt(deg), 0.0)
    D_inv_sqrt = np.diag(deg_sqrt)
    L = np.eye(n) - D_inv_sqrt @ A_ppi @ D_inv_sqrt
    
    eigvals = eigvalsh(L)
    eigvals = np.clip(eigvals, 1e-12, 2.0)
    
    entropy = -np.sum(eigvals * np.log2(eigvals))
    max_entropy = np.log2(n)
    ppi_netith = entropy / max_entropy if max_entropy > 0 else 0
    
    print(f"  PPI-NetITH (global): {ppi_netith:.4f}")
    
    # Per-cell PPI-NetITH: use top 100 PPI genes by degree for computational feasibility
    cell_names = expr_mapped.columns.tolist()
    n_cells = len(cell_names)
    
    # Select top 100 genes by PPI degree
    ppi_degree = adj_sub.sum(axis=1)
    top_gene_indices = np.argsort(ppi_degree)[-100:]
    
    adj_top = adj_sub[np.ix_(top_gene_indices, top_gene_indices)]
    expr_top = expr_sub[:, top_gene_indices]
    n_small = 100
    
    max_entropy_small = np.log2(n_small)
    
    per_cell_ppi = {}
    for i, cell in enumerate(cell_names):
        mask = np.ones(n_cells, dtype=bool)
        mask[i] = False
        expr_loo = expr_top[mask]
        
        corr_loo = np.corrcoef(expr_loo.T)
        corr_loo = np.nan_to_num(corr_loo, nan=0.0)
        
        A_loo = adj_top * np.abs(corr_loo)
        np.fill_diagonal(A_loo, 0)
        
        deg_loo = A_loo.sum(axis=1)
        deg_sqrt_loo = np.where(deg_loo > 0, 1.0 / np.sqrt(deg_loo), 0.0)
        L_loo = np.eye(n_small) - np.diag(deg_sqrt_loo) @ A_loo @ np.diag(deg_sqrt_loo)
        
        eigvals_loo = eigvalsh(L_loo)
        eigvals_loo = np.clip(eigvals_loo, 1e-12, 2.0)
        entropy_loo = -np.sum(eigvals_loo * np.log2(eigvals_loo))
        ppi_netith_cell = entropy_loo / max_entropy_small if max_entropy_small > 0 else 0
        
        per_cell_ppi[cell] = ppi_netith_cell
    
    ppi_df = pd.DataFrame(list(per_cell_ppi.items()), columns=['cell_line', 'ppi_netith'])
    ppi_df = ppi_df.set_index('cell_line')
    ppi_df.to_csv(f'{DEPMAP_OUTPUT}/ppi_netith.csv')
    
    return ppi_df, ppi_netith


def compare_ppi_vs_grn(ppi_df):
    """Compare PPI-NetITH with GRN-NetITH."""
    print(f"\n[Z-8c] Comparing PPI-NetITH vs GRN-NetITH...")
    
    grn_netith = pd.read_csv('results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)
    
    # Align
    common = list(set(ppi_df.index) & set(grn_netith.index))
    print(f"  Common cell lines: {len(common)}")
    
    ppi_vals = ppi_df.loc[common, 'ppi_netith']
    grn_vals = grn_netith.loc[common].values.flatten()
    
    rho, pval = spearmanr(ppi_vals, grn_vals)
    r, rp = pearsonr(ppi_vals, grn_vals)
    
    print(f"  PPI vs GRN NetITH: Spearman ρ={rho:.4f} (p={pval:.2e}), Pearson r={r:.4f}")
    
    # Build comparison dataframe
    comp = pd.DataFrame({
        'cell_line': common,
        'ppi_netith': ppi_vals.values,
        'grn_netith': grn_vals,
    })
    comp.to_csv(f'{DEPMAP_OUTPUT}/ppi_vs_grn_netith.csv', index=False)
    
    return comp, rho, pval, r


def correlate_with_drugs(ppi_df):
    """Correlate PPI-NetITH with drug IC50."""
    print(f"\n[Z-8d] PPI-NetITH × Drug Response...")
    
    ic50 = pd.read_csv(f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv')
    ic50_pivot = ic50.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME',
                                   values='LN_IC50', aggfunc='mean')
    
    common_cells = list(set(ppi_df.index) & set(ic50_pivot.index))
    print(f"  Common cells: {len(common_cells)}")
    
    results = []
    for drug in ic50_pivot.columns[:80]:
        drug_data = ic50_pivot[drug].dropna()
        valid = [c for c in common_cells if c in drug_data.index]
        if len(valid) < 50:
            continue
        
        ppi_vals = ppi_df.loc[valid, 'ppi_netith']
        drug_vals = drug_data.loc[valid]
        
        rho, pval = spearmanr(ppi_vals, drug_vals)
        results.append({
            'drug': drug,
            'spearman_r': rho,
            'spearman_p': pval,
            'n': len(valid),
        })
    
    res_df = pd.DataFrame(results).sort_values('spearman_p')
    
    print(f"  Drugs tested: {len(res_df)}")
    n_sig = (res_df['spearman_p'] < 0.05).sum()
    print(f"  Significant (p<0.05): {n_sig}")
    print(f"  Top PPI-NetITH associated drug: {res_df.iloc[0]['drug']} (ρ={res_df.iloc[0]['spearman_r']:.4f})")
    
    return res_df


def plot_ppi_results(comp, ppi_global, grn_netith_vals, drug_res):
    """Generate PPI comparison figures."""
    print(f"\n  Plotting...")
    
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))
    
    # Scatter: PPI vs GRN
    ax = axes[0]
    ax.scatter(comp['grn_netith'], comp['ppi_netith'], alpha=0.3, s=8, c='steelblue', edgecolors='none')
    rho, _ = spearmanr(comp['grn_netith'], comp['ppi_netith'])
    ax.set_xlabel('GRN-NetITH (TF-target)')
    ax.set_ylabel('PPI-NetITH (STRING)')
    ax.set_title(f'PPI vs GRN NetITH (ρ={rho:.3f})')
    ax.axhline(y=comp['ppi_netith'].median(), color='red', linestyle='--', alpha=0.5)
    ax.axvline(x=comp['grn_netith'].median(), color='red', linestyle='--', alpha=0.5)
    
    # Distribution comparison
    ax = axes[1]
    ax.hist(comp['grn_netith'], bins=40, alpha=0.6, label='GRN-NetITH', color='#2196f3', density=True)
    ax.hist(comp['ppi_netith'], bins=40, alpha=0.6, label='PPI-NetITH', color='#ff9800', density=True)
    ax.set_xlabel('NetITH')
    ax.set_ylabel('Density')
    ax.set_title('NetITH Distribution Comparison')
    ax.legend(fontsize=8)
    
    # Drug correlation comparison
    ax = axes[2]
    if len(drug_res) > 0:
        top_drugs = drug_res.head(15)
        ax.barh(range(len(top_drugs)), top_drugs['spearman_r'],
                color=['#d73027' if v > 0 else '#1a9850' for v in top_drugs['spearman_r']],
                height=0.7)
        ax.set_yticks(range(len(top_drugs)))
        ax.set_yticklabels([d[:25] for d in top_drugs['drug']], fontsize=7)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.set_xlabel('Spearman ρ (PPI-NetITH vs IC50)')
        ax.set_title(f'PPI-NetITH Drug Response (Top 15)')
    
    plt.tight_layout()
    plt.savefig(f'{DEPMAP_OUTPUT}/figures/ppi_netith_comparison.png', dpi=150, bbox_inches='tight')
    plt.close()
    
    print("  Saved ppi_netith_comparison.png")


def main():
    t0 = time.time()
    print("=" * 60)
    print("Z-8: PPI Network NetITH")
    print("=" * 60)
    
    # Load GDSC expression for gene list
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
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map.columns = [c.strip('"') for c in ensg_map.columns]
    ensg_to_symbol = dict(zip(ensg_map['ensg'], ensg_map['symbol']))
    # Map expression index (ENSG IDs → gene symbols)
    expr_ensg = expr.index.tolist()
    expr_genes = [ensg_to_symbol.get(g, g) for g in expr_ensg]
    expr_genes = [g for g in expr_genes if pd.notna(g)]
    
    # Load STRING
    edges_raw, proteins = load_string_ppi()
    protein_to_symbol = download_string_aliases()
    
    common_genes, adj = build_ppi_adjacency(edges_raw, proteins, protein_to_symbol, expr_genes)
    
    if len(common_genes) < MIN_GENES_FOR_NETITH:
        print(f"ERROR: Only {len(common_genes)} common genes, need {MIN_GENES_FOR_NETITH}")
        return
    
    # Compute PPI-NetITH
    ppi_df, ppi_global = compute_ppi_netith(expr, common_genes, adj)
    
    # Compare with GRN
    comp, rho, pval, r = compare_ppi_vs_grn(ppi_df)
    
    # Drug correlation
    drug_res = correlate_with_drugs(ppi_df)
    
    # Plot
    grn_netith = pd.read_csv('results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)
    plot_ppi_results(comp, ppi_global, grn_netith, drug_res)
    
    elapsed = time.time() - t0
    print(f"\nTotal time: {elapsed:.0f}s")
    print("Done! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
