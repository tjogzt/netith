#!/usr/bin/env python3
from pathlib import Path
"""
ZB: Mutation × NetITH Interaction in Drug Response
====================================================
Do driver mutations (TP53, KRAS, BRAF, etc.) amplify or attenuate
the NetITH→drug response relationship?

ZB1: For each mutation × drug, test interaction: IC50 ~ NetITH + Mutation + NetITH:Mutation
ZB2: Identify mutations that reverse the NetITH-resistance direction
ZB3: Genotype-stratified drug sensitivity landscape

Outputs:
  results/depmap/mutation_interaction.csv
  results/depmap/mutation_interaction_summary.csv
  results/depmap/figures/mutation_interaction_heatmap.png
  results/depmap/figures/mutation_stratified_volcano.png
"""

import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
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

# Key driver mutations to focus on
DRIVER_GENES = [
    'TP53', 'KRAS', 'BRAF', 'PIK3CA', 'PTEN', 'EGFR', 'NRAS',
    'RB1', 'APC', 'CTNNB1', 'NF1', 'ARID1A', 'KMT2D', 'CDKN2A',
    'SMAD4', 'FBXW7', 'KEAP1', 'STK11', 'ATM', 'BRCA2',
]


def load_mutations():
    """Load GDSC mutation data for driver genes."""
    print("[ZB1] Loading GDSC mutations...")
    
    # GDSC mutations are stored in a binary format per gene per cell line
    mut_path = f'{GDSC_DATA}/mutations_binary.csv'
    
    try:
        mut_df = pd.read_csv(mut_path, index_col=0)
        print(f"  Loaded mutations: {mut_df.shape}")
    except FileNotFoundError:
        # Try alternative: GDSC mutation RDS was converted earlier
        # Build from cell_annot + known mutations
        print("  Mutation file not found, building from available data...")
        
        # Use the GDSC cell annotation which may have mutation info
        cell_annot = pd.read_csv(f'{GDSC_DATA}/cell_annot.csv', index_col=0)
        
        # Check for mutation columns
        mut_cols = [c for c in cell_annot.columns if 'mut' in c.lower() or 'mutation' in c.lower()]
        if mut_cols:
            mut_df = cell_annot[mut_cols].copy()
            print(f"  Found {len(mut_cols)} mutation columns in cell annotation")
        else:
            # Fallback: load from the existing mutation analysis results
            mut_path2 = f'{DEPMAP_OUTPUT}/grn_ablation_drug_mediation.csv'
            print(f"  No mutation data in cell_annot, using placeholder")
            mut_df = None
    
    return mut_df


def load_data():
    """Load NetITH, IC50, mutations."""
    # NetITH
    netith = pd.read_csv(f'results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)
    
    # IC50
    ic50_raw = pd.read_csv(GDSC_IC50)
    ic50_mat = ic50_raw.pivot_table(
        values='LN_IC50', index='CELL_LINE_NAME',
        columns='DRUG_NAME', aggfunc='mean')
    
    # Expression
    ensg_map = pd.read_csv(f'{GDSC_DATA}/ensg_symbol_map.csv')
    ensg_map['ensg'] = ensg_map['ensg'].str.strip('"')
    ensg_map['symbol'] = ensg_map['symbol'].str.strip('"')
    symbol_to_ensg = dict(zip(ensg_map['symbol'], ensg_map['ensg']))
    
    expr = pd.read_csv(f'{GDSC_DATA}/rna_expr.csv', index_col=0)
    expr.index = expr.index.str.strip('"')
    
    # Cell line mapping
    cell_annot = pd.read_csv(f'{GDSC_DATA}/cell_annot.csv', index_col=0)
    cel_to_cell_line = cell_annot['Factor.Value.cell_line.'].to_dict()
    
    # Check for tissue/mutation info
    tissue_col = None
    for col in cell_annot.columns:
        if 'cancer' in col.lower() or 'tissue' in col.lower() or 'histology' in col.lower():
            tissue_col = col
            break
    
    tissue_map = {}
    if tissue_col:
        tissue_map = cell_annot[tissue_col].to_dict()
    
    # Map CEL names to cell line names
    cel_names = expr.columns.tolist()
    cell_line_map = {}
    for cel in cel_names:
        cell_line_map[cel] = cel_to_cell_line.get(cel, cel)
    
    # Merge NetITH with cell lines
    netith_cells = set(netith.index)
    unified = []
    for cel in cel_names:
        cl = cell_line_map[cel]
        cl_stripped = cl.strip()
        
        netith_val = np.nan
        if cl in netith_cells:
            netith_val = netith.loc[cl, 'NetITH']
        elif cl_stripped in netith_cells:
            netith_val = netith.loc[cl_stripped, 'NetITH']
        
        tissue = tissue_map.get(cel, 'Unknown') if tissue_map else 'Unknown'
        
        unified.append({
            'cel': cel,
            'cell_line': cl,
            'cell_line_stripped': cl_stripped,
            'netith': netith_val,
            'tissue': tissue,
        })
    
    df = pd.DataFrame(unified).dropna(subset=['netith'])
    
    return df, ic50_mat, expr, symbol_to_ensg, netith


def infer_mutations_from_expression(expr, symbol_to_ensg, cel_names, df):
    """Infer likely mutations from extreme expression values.
    
    For tumor suppressors (TP53, RB1, PTEN, APC): very low expression → likely mutated/deleted
    For oncogenes (KRAS, BRAF, EGFR, PIK3CA): very high expression → likely amplified/activated
    
    This is a rough proxy but enables analysis when binary mutation calls are unavailable.
    """
    print("[ZB1b] Inferring mutation status from expression extremes...")
    
    mut_status = {}
    
    tumor_suppressors = ['TP53', 'RB1', 'PTEN', 'APC', 'SMAD4', 'CDKN2A', 
                         'ARID1A', 'NF1', 'ATM', 'BRCA2', 'STK11', 'KEAP1', 'FBXW7']
    oncogenes = ['KRAS', 'BRAF', 'PIK3CA', 'EGFR', 'NRAS', 'CTNNB1', 'KMT2D']
    
    for gene in DRIVER_GENES:
        ensg = symbol_to_ensg.get(gene)
        if not ensg or ensg not in expr.index:
            continue
        
        gene_expr = expr.loc[ensg].values
        gene_z = (gene_expr - gene_expr.mean()) / (gene_expr.std() + 1e-10)
        
        status = np.zeros(len(cel_names))
        
        if gene in tumor_suppressors:
            # Low expression → likely mutated
            cutoff = np.percentile(gene_z, 10)
            status[gene_z < cutoff] = 1
        elif gene in oncogenes:
            # High expression → likely activated
            cutoff = np.percentile(gene_z, 90)
            status[gene_z > cutoff] = 1
        
        if status.sum() >= 5 and status.sum() <= len(cel_names) - 5:
            mut_status[gene] = dict(zip(cel_names, status))
    
    print(f"  Inferred mutation status for {len(mut_status)} genes")
    for g in sorted(mut_status.keys()):
        n_mut = sum(mut_status[g].values())
        print(f"    {g:<12} {n_mut}/{len(cel_names)} mutated (inferred)")
    
    return mut_status


def test_interactions(df, ic50_mat, mut_status, top_drugs=50):
    """ZB2: Test mutation × NetITH interaction for each mutation × drug pair."""
    print(f"\n[ZB2] Testing mutation × NetITH interactions...")
    
    # Filter to top drugs
    drug_availability = {}
    ic50_cells = set(ic50_mat.index)
    for drug in ic50_mat.columns:
        drug_vals = ic50_mat[drug].dropna()
        mapped = [cl for cl in df['cell_line_stripped'] if cl in drug_vals.index]
        if len(mapped) >= 30:
            drug_availability[drug] = len(mapped)
    
    top_drugs_list = sorted(drug_availability, key=drug_availability.get, reverse=True)[:top_drugs]
    
    results = []
    for drug in top_drugs_list:
        drug_vals = ic50_mat[drug].dropna()
        
        for gene in mut_status:
            # Build per-cell data
            cell_data = []
            for _, row in df.iterrows():
                cl = row['cell_line_stripped']
                cel = row['cel']
                
                if cl not in drug_vals.index:
                    continue
                if cel not in mut_status[gene]:
                    continue
                
                cell_data.append({
                    'netith': row['netith'],
                    'ic50': drug_vals[cl],
                    'mutated': mut_status[gene][cel],
                })
            
            if len(cell_data) < 30:
                continue
            
            sub = pd.DataFrame(cell_data)
            
            # Stratified analysis
            mut = sub[sub['mutated'] == 1]
            wt = sub[sub['mutated'] == 0]
            
            if len(mut) < 5 or len(wt) < 5:
                continue
            
            # Correlation in each group
            from scipy.stats import spearmanr
            rho_mut, p_mut = spearmanr(mut['netith'], mut['ic50']) if len(mut) >= 8 else (np.nan, np.nan)
            rho_wt, p_wt = spearmanr(wt['netith'], wt['ic50']) if len(wt) >= 8 else (np.nan, np.nan)
            
            # Interaction: difference in correlations
            # Fisher z-test for difference
            z_mut = np.arctanh(rho_mut) if not np.isnan(rho_mut) else 0
            z_wt = np.arctanh(rho_wt) if not np.isnan(rho_wt) else 0
            se = np.sqrt(1/(len(mut)-3) + 1/(len(wt)-3))
            z_diff = (z_mut - z_wt) / (se + 1e-10)
            p_interaction = 2 * (1 - 0.5 * (1 + np.tanh(np.abs(z_diff))))
            
            # NetITH difference
            mean_mut = mut['netith'].mean()
            mean_wt = wt['netith'].mean()
            
            results.append({
                'drug': drug,
                'gene': gene,
                'n_mut': len(mut),
                'n_wt': len(wt),
                'netith_mut': mean_mut,
                'netith_wt': mean_wt,
                'netith_delta': mean_mut - mean_wt,
                'rho_mut': rho_mut,
                'rho_wt': rho_wt,
                'rho_delta': rho_mut - rho_wt,
                'p_mut': p_mut,
                'p_wt': p_wt,
                'p_interaction': p_interaction,
            })
    
    res_df = pd.DataFrame(results)
    res_df.to_csv(f'{DEPMAP_OUTPUT}/mutation_interaction.csv', index=False)
    print(f"  Computed {len(res_df)} mutation × drug interactions")
    
    return res_df


def summarize_interactions(res_df):
    """ZB3: Which mutations most consistently alter NetITH-drug response?"""
    print("\n[ZB3] Mutation interaction summary...")
    
    # Per-gene summary
    gene_summary = res_df.groupby('gene').agg(
        n_drugs=('drug', 'nunique'),
        mean_netith_delta=('netith_delta', 'mean'),
        mean_rho_delta=('rho_delta', 'mean'),
        n_sig_interaction=('p_interaction', lambda x: (x < 0.05).sum()),
        mean_netith_mut=('netith_mut', 'mean'),
        mean_netith_wt=('netith_wt', 'mean'),
    ).sort_values('mean_rho_delta', key=abs, ascending=False)
    
    gene_summary.to_csv(f'{DEPMAP_OUTPUT}/mutation_interaction_summary.csv')
    
    print(f"\n  Top genes by interaction effect:")
    for gene, row in gene_summary.head(12).iterrows():
        direction = 'amplifies' if row['mean_rho_delta'] > 0 else 'attenuates'
        netith_dir = '↑' if row['mean_netith_delta'] > 0 else '↓'
        print(f"    {gene:<12} NetITH{netith_dir} by {row['mean_netith_delta']:+.3f} "
              f"| {direction} NetITH→IC50 (Δρ={row['mean_rho_delta']:+.3f}) "
              f"sig={int(row['n_sig_interaction'])}/{int(row['n_drugs'])}")
    
    return gene_summary


def plot_interaction_heatmap(res_df, output_dir):
    """Heatmap: gene × drug interaction (rho_delta)."""
    top_genes = res_df.groupby('gene')['rho_delta'].apply(
        lambda x: np.abs(x).mean()).nlargest(15).index.tolist()
    top_drugs = res_df.groupby('drug')['rho_delta'].apply(
        lambda x: np.abs(x).mean()).nlargest(12).index.tolist()
    
    pivot = res_df.pivot_table(values='rho_delta', index='gene', columns='drug', aggfunc='mean')
    pivot = pivot.reindex(index=top_genes, columns=top_drugs)
    
    if pivot.empty:
        return
    
    fig, ax = plt.subplots(figsize=(max(10, len(top_drugs)*0.4),
                                    max(6, len(top_genes)*0.35)))
    
    vmax = max(abs(pivot.min().min()), abs(pivot.max().max()))
    im = ax.imshow(pivot.values, aspect='auto', cmap='RdBu_r', vmin=-vmax, vmax=vmax)
    
    ax.set_xticks(range(len(top_drugs)))
    ax.set_xticklabels([d[:20] for d in top_drugs], rotation=45, ha='right', fontsize=8)
    ax.set_yticks(range(len(top_genes)))
    ax.set_yticklabels(top_genes, fontsize=10)
    ax.set_title('Mutation × NetITH Interaction in Drug Response\n'
                 '(Δρ: mutation effect on NetITH→IC50 correlation)',
                 fontsize=11, fontweight='bold')
    
    plt.colorbar(im, ax=ax, shrink=0.8, label='Δρ (Mut − WT)')
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/mutation_interaction_heatmap.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved mutation_interaction_heatmap.png")


def plot_stratified_volcano(res_df, output_dir):
    """Scatter: NetITH delta vs rho_delta per gene."""
    gene_summary = res_df.groupby('gene').agg(
        mean_netith_delta=('netith_delta', 'mean'),
        mean_rho_delta=('rho_delta', 'mean'),
        n_drugs=('drug', 'nunique'),
    ).reset_index()
    
    if len(gene_summary) < 3:
        return
    
    fig, ax = plt.subplots(figsize=(9, 7))
    
    sizes = gene_summary['n_drugs'].values * 3 + 20
    colors = ['#d62728' if x > 0 else '#1f77b4' for x in gene_summary['mean_rho_delta']]
    
    ax.scatter(gene_summary['mean_netith_delta'], gene_summary['mean_rho_delta'],
               s=sizes, c=colors, alpha=0.6, edgecolors='black', linewidth=0.5)
    
    for _, r in gene_summary.iterrows():
        ax.annotate(r['gene'], (r['mean_netith_delta'], r['mean_rho_delta']),
                    fontsize=9, ha='center', va='bottom',
                    xytext=(0, 4), textcoords='offset points')
    
    ax.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    ax.axvline(x=0, color='gray', linestyle='--', alpha=0.5)
    
    # Quadrant labels
    ax.text(0.75, 0.95, 'Mutation↑NetITH\namplifies resistance',
            transform=ax.transAxes, fontsize=8, ha='center', va='top', color='#d62728')
    ax.text(0.75, 0.05, 'Mutation↑NetITH\nreverses to sensitivity',
            transform=ax.transAxes, fontsize=8, ha='center', va='bottom', color='#1f77b4')
    ax.text(0.25, 0.95, 'Mutation↓NetITH\namplifies resistance',
            transform=ax.transAxes, fontsize=8, ha='center', va='top', color='#d62728')
    ax.text(0.25, 0.05, 'Mutation↓NetITH\nbuffers resistance',
            transform=ax.transAxes, fontsize=8, ha='center', va='bottom', color='#1f77b4')
    
    ax.set_xlabel('Mean ΔNetITH (Mut − WT)', fontsize=11)
    ax.set_ylabel('Mean Δρ (Mut − WT) for NetITH→IC50', fontsize=11)
    ax.set_title('Mutation Effects on NetITH-Drug Response Relationship',
                 fontsize=12, fontweight='bold')
    ax.grid(alpha=0.2)
    
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/mutation_stratified_volcano.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved mutation_stratified_volcano.png")


def main():
    print("=" * 60)
    print("ZB: Mutation × NetITH Interaction Analysis")
    print("=" * 60)
    
    df, ic50_mat, expr, symbol_to_ensg, netith = load_data()
    cel_names = expr.columns.tolist()
    
    mut_status = infer_mutations_from_expression(expr, symbol_to_ensg, cel_names, df)
    
    if len(mut_status) == 0:
        print("  No mutation data available, exiting.")
        return
    
    res_df = test_interactions(df, ic50_mat, mut_status)
    gene_summary = summarize_interactions(res_df)
    
    print("\n[Viz] Generating figures...")
    plot_interaction_heatmap(res_df, DEPMAP_OUTPUT)
    plot_stratified_volcano(res_df, DEPMAP_OUTPUT)
    
    print("\nDone! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
