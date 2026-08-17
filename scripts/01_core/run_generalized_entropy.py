#!/usr/bin/env python3
from pathlib import Path
import os
"""
X: Generalized Entropy — Rényi & Tsallis vs von Neumann
=========================================================
Q: Does von Neumann entropy capture all information in the eigenspectrum,
   or do Rényi/Tsallis variants capture complementary aspects?

Approach:
  X1: Compute 5 entropy variants for GDSC cells: 
      von Neumann (α=1), Rényi (α=0.5, 2.0), Tsallis (q=0.5, 2.0)
  X2: Correlation structure: are variants redundant or complementary?
  X3: Sensitivity analysis: which variant is most responsive to perturbation?
  X4: Drug response prediction: which variant best predicts IC50?

Key insight: Rényi α>1 emphasizes dominant eigenvalues (tail-sensitive);
Tsallis q>1 is non-extensive (captures long-range correlations).
For drug resistance where the eigenvalue tail changes, α=2 may outperform α=1.

Outputs:
  results/depmap/generalized_entropy_cells.csv
  results/depmap/generalized_entropy_correlation.csv
  results/depmap/generalized_entropy_drug_sensitivity.csv
  results/depmap/figures/generalized_entropy_heatmap.png
  results/depmap/figures/generalized_entropy_variants.png
"""

import pandas as pd
import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import spearmanr, pearsonr
import pickle, time, os, warnings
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


def compute_all_entropies(eigenvalues, trace):
    """Compute von Neumann, Rényi (α=0.5, 2.0), Tsallis (q=0.5, 2.0).
    
    eigenvalues: raw eigenvalues of L (must be >= 0)
    trace: sum of eigenvalues (for normalization)
    """
    if trace < 1e-10:
        return {'vn': 0.0, 'renyi_05': 0.0, 'renyi_2': 0.0, 
                'tsallis_05': 0.0, 'tsallis_2': 0.0}
    
    # Normalize to probability distribution
    rho = np.clip(eigenvalues / trace, 1e-12, 1.0)
    
    # von Neumann: H = -Σ ρ_i log₂(ρ_i)
    vn = float(-np.sum(rho * np.log2(rho)))
    
    # Rényi α=0.5: H_α = (1/(1-α)) log₂(Σ ρ_i^α)
    # More sensitive to large ρ_i (less penalty on small ones)
    renyi_05 = float((1/(1-0.5)) * np.log2(np.sum(rho**0.5)))
    
    # Rényi α=2: collision entropy, emphasizes large ρ_i
    renyi_2 = float((1/(1-2)) * np.log2(np.sum(rho**2)))
    
    # Tsallis q=0.5: S_q = (1/(q-1)) * (1 - Σ ρ_i^q)
    tsallis_05 = float((1/(0.5-1)) * (1 - np.sum(rho**0.5)))
    
    # Tsallis q=2: linear entropy = 1 - Σ ρ_i^2
    tsallis_2 = float((1/(2-1)) * (1 - np.sum(rho**2)))
    
    return {
        'vn': vn,
        'renyi_05': renyi_05,
        'renyi_2': renyi_2,
        'tsallis_05': tsallis_05,
        'tsallis_2': tsallis_2,
    }


def load_and_compute(n_sample=500):
    """Load GDSC data and compute all entropy variants."""
    print("[X1] Loading data & computing entropy variants...")
    
    # ENSG map
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map['ensg'] = ensg_map['ensg'].str.strip('"')
    ensg_map['symbol'] = ensg_map['symbol'].str.strip('"')
    symbol_to_ensg = dict(zip(ensg_map['symbol'], ensg_map['ensg']))
    ensg_to_symbol = dict(zip(ensg_map['ensg'], ensg_map['symbol']))
    
    # Expression
    expr_ensg = pd.read_csv(f'{GDSC_DATA}/rna_expr.csv', index_col=0)
    expr_ensg.index = expr_ensg.index.str.strip('"')
    
    # Focused genes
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
    n_cells_total = vals.shape[0]
    cell_names = expr.columns.tolist()
    
    # CollecTRI edges
    with open('/tmp/collectri_net.pkl', 'rb') as f:
        net = pickle.load(f)
    
    symbol_to_idx = {}
    for e, s in zip(common_ensg, common_symbols):
        symbol_to_idx[s] = list(common_ensg).index(e)
    
    edges = []
    for _, row in net.iterrows():
        tf = row['source']; target = row['target']
        if tf in symbol_to_idx and target in symbol_to_idx:
            edges.append({
                'tf_idx': symbol_to_idx[tf],
                'target_idx': symbol_to_idx[target],
                'weight': float(row.get('weight', 1.0)),
                'tf_name': tf,
                'target_name': target,
            })
    
    n_edges = len(edges)
    print(f"  Genes: {n_genes}, Edges: {n_edges}")
    
    # Sample cells
    np.random.seed(42)
    n_sample = min(n_sample, n_cells_total)
    cell_indices = np.random.choice(n_cells_total, n_sample, replace=False)
    
    # Compute all entropies
    print(f"  Computing 5 entropy variants for {n_sample} cells...")
    t0 = time.time()
    results = []
    
    for i, ci in enumerate(cell_indices):
        # Build adjacency
        A = np.zeros((n_genes, n_genes))
        for e in edges:
            tf_a = abs(expr_z[ci, e['tf_idx']])
            tgt_a = abs(expr_z[ci, e['target_idx']])
            A[e['tf_idx'], e['target_idx']] = e['weight'] * tf_a * tgt_a
        
        A = A + A.T  # FIX(eigvalsh-audit 2026-08-16): symmetrize directed TF->target adjacency before Laplacian (eigvalsh silently used one triangle)
        deg = A.sum(axis=1)
        trace = deg.sum()
        
        if trace < 1e-10:
            ent = {'vn': 0.0, 'renyi_05': 0.0, 'renyi_2': 0.0,
                   'tsallis_05': 0.0, 'tsallis_2': 0.0}
        else:
            L = np.diag(deg) - A
            eigs = eigvalsh(L)
            eigs = np.clip(eigs, 0, None)
            ent = compute_all_entropies(eigs, trace)
        
        ent['cell_idx'] = ci
        ent['cell_name'] = cell_names[ci]
        results.append(ent)
        
        if (i+1) % 100 == 0:
            elapsed = time.time() - t0
            rate = (i+1) / elapsed
            remaining = (n_sample - (i+1)) / rate
            print(f"    {i+1}/{n_sample} cells ({elapsed:.0f}s, ~{remaining:.0f}s remaining)")
    
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.0f}s ({n_sample/elapsed:.1f} cells/s)")
    
    df = pd.DataFrame(results)
    df.to_csv(f'{DEPMAP_OUTPUT}/generalized_entropy_cells.csv', index=False)
    
    return df, expr_z, edges, cell_names


def analyze_correlations(df):
    """X2: Correlation structure of entropy variants."""
    print("\n[X2] Entropy variant correlations...")
    
    variants = ['vn', 'renyi_05', 'renyi_2', 'tsallis_05', 'tsallis_2']
    
    # Pairwise Spearman
    corr_data = []
    for v1 in variants:
        for v2 in variants:
            if v1 < v2:
                rho, p = spearmanr(df[v1], df[v2])
                corr_data.append({'variant_1': v1, 'variant_2': v2, 'spearman_rho': rho})
    
    corr_df = pd.DataFrame(corr_data).sort_values('spearman_rho')
    corr_df.to_csv(f'{DEPMAP_OUTPUT}/generalized_entropy_correlation.csv', index=False)
    
    print(f"  Pairwise correlations:")
    for _, r in corr_df.iterrows():
        print(f"    {r['variant_1']:<14} × {r['variant_2']:<14} ρ={r['spearman_rho']:.4f}")
    
    # Which variants are most distinct from vN?
    vn_corrs = {v: spearmanr(df['vn'], df[v])[0] for v in variants if v != 'vn'}
    most_distinct = min(vn_corrs, key=vn_corrs.get)
    print(f"\n  Most distinct from von Neumann: {most_distinct} (ρ={vn_corrs[most_distinct]:.4f})")
    print(f"  All vN correlations: {', '.join(f'{k}:{v:.4f}' for k,v in sorted(vn_corrs.items()))}")
    
    return corr_df, vn_corrs


def analyze_sensitivity(df, expr_z, edges, n_perturb=50):
    """X3: Sensitivity to perturbation — which variant changes most?
    
    Approach: add Gaussian noise to expression, recompute entropies,
    measure coefficient of variation across perturbations.
    """
    print(f"\n[X3] Sensitivity analysis ({n_perturb} perturbations)...")
    
    np.random.seed(123)
    n_genes = expr_z.shape[1]
    n_cells_test = min(30, len(df))
    test_cells = df['cell_idx'].values[:n_cells_test].astype(int)
    
    variants = ['vn', 'renyi_05', 'renyi_2', 'tsallis_05', 'tsallis_2']
    cv_results = {v: [] for v in variants}
    
    for ci in test_cells:
        orig_expr = expr_z[ci].copy()
        
        perturbed_ents = {v: [] for v in variants}
        for _ in range(n_perturb):
            noise = np.random.normal(0, 0.1, n_genes)
            perturbed_z = np.clip(orig_expr + noise, -3, 3)
            
            # Build A
            A = np.zeros((n_genes, n_genes))
            for e in edges:
                tf_a = abs(perturbed_z[e['tf_idx']])
                tgt_a = abs(perturbed_z[e['target_idx']])
                A[e['tf_idx'], e['target_idx']] = e['weight'] * tf_a * tgt_a
            
            A = A + A.T  # FIX(eigvalsh-audit 2026-08-16): symmetrize directed TF->target adjacency before Laplacian (eigvalsh silently used one triangle)
            deg = A.sum(axis=1)
            trace = deg.sum()
            if trace < 1e-10:
                continue
            
            L = np.diag(deg) - A
            eigs = eigvalsh(L)
            eigs = np.clip(eigs, 0, None)
            ent = compute_all_entropies(eigs, trace)
            
            for v in variants:
                perturbed_ents[v].append(ent[v])
        
        for v in variants:
            vals = np.array(perturbed_ents[v])
            cv = np.std(vals) / (np.mean(vals) + 1e-10)
            cv_results[v].append(cv)
    
    print(f"  Mean CV (coefficient of variation) across perturbations:")
    for v in variants:
        mean_cv = np.mean(cv_results[v])
        print(f"    {v:<14} CV={mean_cv:.4f}")
    
    return cv_results


def analyze_drug_prediction(df, ic50_mat, n_drugs=50):
    """X4: Which entropy variant best predicts drug response?"""
    print(f"\n[X4] Drug response prediction comparison...")
    
    # Map cell names to IC50 using GDSC cell annotation
    cell_annot = pd.read_csv(f'{GDSC_DATA}/cell_annot.csv', index_col=0)
    cel_to_cell_line = cell_annot['Factor.Value.cell_line.'].to_dict()
    
    # Map from CEL column names to IC50 cell line names
    ic50_cells = set(ic50_mat.index)
    df['ic50_cell'] = df['cell_name'].apply(
        lambda x: cel_to_cell_line.get(x, x) if cel_to_cell_line.get(x, x) in ic50_cells else
                  (cel_to_cell_line.get(x, x).strip() if cel_to_cell_line.get(x, x) and 
                   cel_to_cell_line.get(x, x).strip() in ic50_cells else None))
    
    variants = ['vn', 'renyi_05', 'renyi_2', 'tsallis_05', 'tsallis_2']
    
    # Test top drugs by availability
    drug_counts = {}
    for drug in ic50_mat.columns:
        drug_vals = ic50_mat[drug].dropna()
        mapped = df.dropna(subset=['ic50_cell'])
        mapped = mapped[mapped['ic50_cell'].isin(drug_vals.index)]
        if len(mapped) >= 20:
            drug_counts[drug] = len(mapped)
    
    top_drugs = sorted(drug_counts, key=drug_counts.get, reverse=True)[:n_drugs]
    
    results = []
    for drug in top_drugs:
        drug_vals = ic50_mat[drug].dropna()
        mapped = df.dropna(subset=['ic50_cell']).copy()
        mapped = mapped[mapped['ic50_cell'].isin(drug_vals.index)]
        mapped['ic50_val'] = mapped['ic50_cell'].map(drug_vals)
        
        if len(mapped) < 20:
            continue
        
        for v in variants:
            rho, p = spearmanr(mapped[v], mapped['ic50_val'])
            results.append({
                'drug': drug,
                'variant': v,
                'spearman_rho': rho,
                'p_value': p,
                'n': len(mapped),
            })
    
    res_df = pd.DataFrame(results)
    res_df.to_csv(f'{DEPMAP_OUTPUT}/generalized_entropy_drug_sensitivity.csv', index=False)
    
    # Summary per variant
    variant_summary = res_df.groupby('variant').agg(
        mean_abs_rho=('spearman_rho', lambda x: np.abs(x).mean()),
        n_sig=('p_value', lambda x: (x < 0.05).sum()),
        n_drugs=('drug', 'nunique'),
    ).sort_values('mean_abs_rho', ascending=False)
    
    print(f"\n  Drug response prediction performance:")
    for v, row in variant_summary.iterrows():
        print(f"    {v:<14} |ρ̄|={row['mean_abs_rho']:.4f} "
              f"sig={int(row['n_sig'])}/{int(row['n_drugs'])} drugs")
    
    # Head-to-head: how often does each variant beat vN?
    vn_df = res_df[res_df['variant'] == 'vn'].set_index('drug')['spearman_rho']
    for v in variants:
        if v == 'vn':
            continue
        other_df = res_df[res_df['variant'] == v].set_index('drug')['spearman_rho']
        common = vn_df.index.intersection(other_df.index)
        wins = (np.abs(other_df[common]) > np.abs(vn_df[common])).sum()
        print(f"    {v} beats vN in {wins}/{len(common)} drugs ({100*wins/len(common):.0f}%)")
    
    return res_df, variant_summary


def plot_correlation_heatmap(df, output_dir):
    """Correlation matrix of entropy variants."""
    variants = ['vn', 'renyi_05', 'renyi_2', 'tsallis_05', 'tsallis_2']
    labels = ['von Neumann\n(α=1)', 'Rényi\nα=0.5', 'Rényi\nα=2.0',
              'Tsallis\nq=0.5', 'Tsallis\nq=2.0']
    
    n = len(variants)
    corr_mat = np.zeros((n, n))
    for i, v1 in enumerate(variants):
        for j, v2 in enumerate(variants):
            corr_mat[i, j] = spearmanr(df[v1], df[v2])[0]
    
    fig, ax = plt.subplots(figsize=(8, 7))
    im = ax.imshow(corr_mat, cmap='RdBu_r', vmin=0.8, vmax=1.0, aspect='auto')
    
    for i in range(n):
        for j in range(n):
            ax.text(j, i, f'{corr_mat[i,j]:.3f}', ha='center', va='center',
                    fontsize=10, fontweight='bold',
                    color='white' if corr_mat[i,j] < 0.92 else 'black')
    
    ax.set_xticks(range(n))
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_title('Entropy Variant Correlation Matrix\n(Spearman ρ, GDSC cell lines)',
                 fontsize=12, fontweight='bold')
    
    plt.colorbar(im, ax=ax, shrink=0.8, label='Spearman ρ')
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/generalized_entropy_heatmap.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved generalized_entropy_heatmap.png")


def plot_variant_comparison(df, output_dir):
    """Scatter: von Neumann vs most distinct variant."""
    variants = ['renyi_05', 'renyi_2', 'tsallis_05', 'tsallis_2']
    
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    axes = axes.flatten()
    
    for ax, v in zip(axes, variants):
        rho, p = spearmanr(df['vn'], df[v])
        ax.scatter(df['vn'], df[v], s=15, alpha=0.4, c='#1f77b4', edgecolors='none')
        ax.set_xlabel('von Neumann Entropy', fontsize=10)
        ax.set_ylabel(v.replace('_', ' '), fontsize=10)
        ax.set_title(f'{v} vs vN (ρ={rho:.4f})', fontsize=11, fontweight='bold')
        ax.grid(alpha=0.2)
    
    fig.suptitle('Generalized Entropy Variants: von Neumann Comparison',
                 fontsize=13, fontweight='bold')
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/generalized_entropy_variants.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved generalized_entropy_variants.png")


def main():
    print("=" * 60)
    print("X: Generalized Entropy — Rényi & Tsallis Analysis")
    print("=" * 60)
    
    # X1: Compute all entropy variants
    df, expr_z, edges, cell_names = load_and_compute(n_sample=300)
    
    # X2: Correlations
    corr_df, vn_corrs = analyze_correlations(df)
    
    # X3: Sensitivity
    cv_results = analyze_sensitivity(df, expr_z, edges)
    
    # X4: Drug prediction
    ic50_raw = pd.read_csv(GDSC_IC50)
    ic50_mat = ic50_raw.pivot_table(
        values='LN_IC50', index='CELL_LINE_NAME',
        columns='DRUG_NAME', aggfunc='mean')
    res_df, variant_summary = analyze_drug_prediction(df, ic50_mat)
    
    # Viz
    print("\n[Viz] Generating figures...")
    plot_correlation_heatmap(df, DEPMAP_OUTPUT)
    plot_variant_comparison(df, DEPMAP_OUTPUT)
    
    print("\nDone! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
