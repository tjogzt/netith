"""
GSE131907 External Validation: NetITH in Lung Cancer (v2 - streaming)

Streaming approach: two-pass through gzip file, no intermediate files.
- Pass 1: read header, subsample cells
- Pass 2: extract only CollecTRI genes × sampled cells
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import numpy as np
import pandas as pd
import gzip
import os
import sys
import warnings
from pathlib import Path
from typing import Set, List, Dict, Tuple
import scipy.linalg

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

DATA_DIR = str(DATA_ROOT / "geo/GSE131907")
EXPR_PATH = f"{DATA_DIR}/GSE131907_Lung_Cancer_normalized_log2TPM_matrix.txt.gz"
ANNO_PATH = f"{DATA_DIR}/GSE131907_Lung_Cancer_cell_annotation.txt.gz"
OUTPUT_DIR = Path(str(REPO_ROOT / "results/gse131907"))
N_CELLS_STRATUM = 150
SEED = 42

os.makedirs(OUTPUT_DIR, exist_ok=True)


def load_collectri_genes() -> Set[str]:
    """Get CollecTRI gene set, with fallback to cached focused genes."""
    try:
        import decoupler as dc
        net = dc.op.collectri(organism='human')
        if 'sign_decision' in net.columns:
            net = net[~net['sign_decision'].str.startswith('default')]
        genes = set(net['source']) | set(net['target'])
        print(f"CollecTRI: {len(genes)} genes from {len(net)} edges")
        return genes, net
    except Exception as e:
        print(f"CollecTRI download failed: {e}")
        print("Using focused genes from previous pipeline run")
        with open(str(REPO_ROOT / "results/focused_genes_collectri.txt")) as f:
            genes = set(line.strip() for line in f if line.strip())
        print(f"  {len(genes)} focused genes")
        return genes, None


def stratified_cell_sample(anno: pd.DataFrame, n_per_stratum: int) -> Set[str]:
    """Sample cells stratified by Sample_Origin × Cell_type."""
    rng = np.random.RandomState(SEED)
    sampled = set()
    for (origin, ct), group in anno.groupby(['Sample_Origin', 'Cell_type']):
        n = min(len(group), n_per_stratum)
        if n > 0:
            idx = rng.choice(group.index, size=n, replace=False)
            sampled.update(idx.tolist())
    print(f"Sampled {len(sampled)} cells from {len(anno)} (strata: origin×celltype)")
    return sampled


def streaming_load_expression(
    expr_path: str,
    target_genes: Set[str],
    sampled_cells: Set[str],
) -> pd.DataFrame:
    """Two-pass streaming: header→columns, then gene rows→matrix.

    Pass 1: read header, find column indices for sampled cells.
    Pass 2: for each gene row, if CollecTRI gene, extract sampled columns.
    """
    print("Pass 1: reading header for column mapping...")
    with gzip.open(expr_path, 'rt') as f:
        header = f.readline().strip().split('\t')
    
    # Map cell barcodes to column indices
    col_to_idx = {name: i for i, name in enumerate(header)}
    
    # Which columns to keep (cell barcodes that are in our sample)
    keep_cells = [c for c in sampled_cells if c in col_to_idx]
    keep_indices = [col_to_idx[c] for c in keep_cells]
    print(f"  Matched {len(keep_cells)}/{len(sampled_cells)} cells in expression matrix")
    
    # Pass 2: extract gene rows
    print("Pass 2: extracting CollecTRI gene rows...")
    gene_rows = {}  # gene_name -> list of values for sampled cells
    
    with gzip.open(expr_path, 'rt') as f:
        f.readline()  # skip header
        for line in f:
            gene = line.split('\t', 1)[0]
            if gene in target_genes:
                parts = line.strip().split('\t')
                values = []
                for ci in keep_indices:
                    if ci < len(parts):
                        try:
                            values.append(float(parts[ci]))
                        except ValueError:
                            values.append(0.0)
                    else:
                        values.append(0.0)
                gene_rows[gene] = values
    
    print(f"  Extracted {len(gene_rows)} genes for {len(keep_cells)} cells")
    
    # Build DataFrame: cells × genes
    gene_list = sorted(gene_rows.keys())
    expr_arr = np.column_stack([gene_rows[g] for g in gene_list])
    expr_df = pd.DataFrame(expr_arr, index=keep_cells, columns=gene_list)
    
    # Log-transform if needed (TPM is already log2)
    print(f"  Expression matrix: {expr_df.shape}")
    print(f"  Range: [{expr_df.values.min():.2f}, {expr_df.values.max():.2f}]")
    
    return expr_df


def compute_entropy(expr_df: pd.DataFrame, net: pd.DataFrame) -> np.ndarray:
    """Per-cell von Neumann entropy via CollecTRI GRN."""
    print(f"\nComputing entropy for {len(expr_df)} cells...")
    
    genes = list(expr_df.columns)
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    
    # Build edge list
    edges = []
    if net is not None:
        for _, row in net.iterrows():
            tf = row['source']; target = row['target']
            if tf in gene_to_idx and target in gene_to_idx:
                edges.append({
                    'tf_idx': gene_to_idx[tf],
                    'target_idx': gene_to_idx[target],
                    'weight': float(row.get('weight', 1.0)),
                })
    
    n_genes = len(genes)
    n_cells = len(expr_df)
    print(f"  Genes: {n_genes}, Edges: {len(edges)}")
    
    if len(edges) == 0:
        print("  WARNING: No CollecTRI edges — using correlation-based GRN")
        # Fallback: top gene-gene correlations
        corr = np.corrcoef(expr_df.values.T)
        np.fill_diagonal(corr, 0)
        # Top 500 edges by |correlation|
        corr_abs = np.abs(corr)
        top_n = min(500, n_genes * 5)
        triu_idx = np.triu_indices(n_genes, k=1)
        top_edges = np.argsort(corr_abs[triu_idx])[::-1][:top_n]
        for ei in top_edges:
            i, j = triu_idx[0][ei], triu_idx[1][ei]
            edges.append({'tf_idx': i, 'target_idx': j, 'weight': abs(corr[i, j])})
        print(f"  Fallback: {len(edges)} correlation edges")
    
    # Z-score normalize
    expr_vals = expr_df.values
    expr_mean = expr_vals.mean(axis=0)
    expr_std = expr_vals.std(axis=0) + 1e-10
    expr_z = np.clip((expr_vals - expr_mean) / expr_std, -3, 3)
    
    entropies = np.full(n_cells, np.nan)
    
    for i in range(n_cells):
        if (i + 1) % 2000 == 0:
            print(f"    Cell {i+1}/{n_cells}")
        
        A = np.zeros((n_genes, n_genes))
        for e in edges:
            tf_act = abs(expr_z[i, e['tf_idx']])
            tgt_act = abs(expr_z[i, e['target_idx']])
            A[e['tf_idx'], e['target_idx']] = e['weight'] * tf_act * tgt_act
        
        degrees = A.sum(axis=1)
        L = np.diag(degrees) - A
        trace = degrees.sum()
        
        if trace < 1e-10:
            entropies[i] = 0.0; continue
        
        try:
            eigs = scipy.linalg.eigvalsh(L)
            eigs = np.clip(eigs, 0, None)
            rho = eigs / (trace + 1e-10)
            rho = np.clip(rho, 1e-12, 1.0)
            entropies[i] = -np.sum(rho * np.log2(rho))
        except Exception:
            entropies[i] = np.nan
    
    valid = ~np.isnan(entropies)
    print(f"  Valid: {valid.sum()}/{n_cells}")
    print(f"  Entropy range: [{entropies[valid].min():.3f}, {entropies[valid].max():.3f}]")
    return entropies


def analyze_and_plot(
    entropies: np.ndarray,
    expr_df: pd.DataFrame,
    anno_full: pd.DataFrame,
    output_dir: str,
):
    """Analyze entropy by tissue origin, cell type; generate figures."""
    from scipy.stats import mannwhitneyu, kruskal
    
    # Match annotation
    valid = ~np.isnan(entropies)
    cells = expr_df.index[valid]
    ent_valid = entropies[valid]
    
    anno = anno_full.loc[anno_full.index.isin(cells)].copy()
    anno['vn_entropy'] = [ent_valid[list(cells).index(c)] for c in anno.index]
    
    print(f"\n{'='*60}")
    print("[Analysis]")
    print(f"{'='*60}")
    print(f"  Cells: {len(anno)}")
    
    # ── Tumor vs Normal ──
    tumor_mask = anno['Sample_Origin'].isin(['tLung', 'tL/B'])
    normal_mask = anno['Sample_Origin'].isin(['nLung'])
    if tumor_mask.sum() > 10 and normal_mask.sum() > 10:
        t = anno.loc[tumor_mask, 'vn_entropy']
        n = anno.loc[normal_mask, 'vn_entropy']
        stat, p = mannwhitneyu(t, n)
        d = (t.mean() - n.mean()) / anno['vn_entropy'].std()
        print(f"\n  Tumor vs Normal: d={d:.3f}, p={p:.4f}")
        print(f"    Tumor: {t.mean():.3f}±{t.std():.3f}")
        print(f"    Normal: {n.mean():.3f}±{n.std():.3f}")
    
    # ── All origins ──
    print(f"\n  By Sample_Origin:")
    for origin in sorted(anno['Sample_Origin'].unique()):
        v = anno[anno['Sample_Origin'] == origin]['vn_entropy']
        print(f"    {origin}: {v.mean():.3f}±{v.std():.3f} (n={len(v)})")
    
    # ── Epithelial: tumor vs normal vs metastasis ──
    epi = anno[anno['Cell_type'] == 'Epithelial cells']
    for label, origins in [('Normal', ['nLung']), ('Tumor', ['tLung','tL/B']), 
                            ('Met', ['mLN','mBrain'])]:
        v = epi[epi['Sample_Origin'].isin(origins)]['vn_entropy']
        if len(v) > 0:
            print(f"    Epi-{label}: {v.mean():.3f}±{v.std():.3f} (n={len(v)})")
    
    # ── Cell types ──
    print(f"\n  By Cell_type (top 8):")
    for ct in anno['Cell_type'].value_counts().head(8).index:
        v = anno[anno['Cell_type'] == ct]['vn_entropy']
        print(f"    {ct}: {v.mean():.3f}±{v.std():.3f} (n={len(v)})")
    
    # ── Plot ──
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import seaborn as sns
    sns.set_style("whitegrid")
    
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    
    # A: By origin
    ax = axes[0,0]
    order = [o for o in ['nLung','tLung','tL/B','nLN','mLN','mBrain','PE'] if o in anno['Sample_Origin'].unique()]
    colors = ['#2ecc71' if 'n' in o else '#e74c3c' if 't' in o else '#f39c12' for o in order]
    for i, (o,c) in enumerate(zip(order, colors)):
        v = anno[anno['Sample_Origin']==o]['vn_entropy']
        bp = ax.boxplot([v], positions=[i], patch_artist=True, widths=0.5, showfliers=False)
        bp['boxes'][0].set_facecolor(c); bp['boxes'][0].set_alpha(0.6)
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=30)
    ax.set_ylabel('von Neumann Entropy (bits)')
    ax.set_title('Per-Cell Entropy by Tissue Origin')
    
    # B: By cell type
    ax = axes[0,1]
    ct_order = anno.groupby('Cell_type')['vn_entropy'].median().sort_values().index.tolist()
    for i, ct in enumerate(ct_order[:8]):
        v = anno[anno['Cell_type']==ct]['vn_entropy']
        bp = ax.boxplot([v], positions=[i], patch_artist=True, widths=0.5, showfliers=False)
        bp['boxes'][0].set_facecolor(sns.color_palette("Set2")[i%8])
    ax.set_xticks(range(min(8, len(ct_order))))
    ax.set_xticklabels(ct_order[:8], rotation=30, ha='right', fontsize=8)
    ax.set_ylabel('von Neumann Entropy'); ax.set_title('Per-Cell Entropy by Cell Type')
    
    # C: Epithelial density
    ax = axes[1,0]
    for label, origins, c in [('Normal',['nLung'],'#2ecc71'),
                                ('Tumor',['tLung','tL/B'],'#e74c3c'),
                                ('Metastasis',['mLN','mBrain'],'#f39c12')]:
        v = epi[epi['Sample_Origin'].isin(origins)]['vn_entropy']
        if len(v)>5: ax.hist(v, bins=25, alpha=0.4, color=c, label=f'{label} (n={len(v)})', density=True)
    ax.set_xlabel('von Neumann Entropy'); ax.set_ylabel('Density')
    ax.set_title('Epithelial Cells: Entropy Distribution'); ax.legend(fontsize=8)
    
    # D: Patient NetITH
    ax = axes[1,1]
    p_stats = []
    for patient in anno['Sample'].unique():
        p_data = anno[anno['Sample']==patient]
        if len(p_data)<10: continue
        hist,_ = np.histogram(p_data['vn_entropy'], bins=min(12,len(p_data)//3), density=True)
        hist=hist[hist>0]; hist/=hist.sum()
        p_stats.append({'patient':patient, 'origin':p_data['Sample_Origin'].mode().iloc[0],
                        'netith':-np.sum(hist*np.log2(hist+1e-10)), 'n':len(p_data)})
    p_df = pd.DataFrame(p_stats)
    for i, o in enumerate(p_df['origin'].unique()):
        v = p_df[p_df['origin']==o]['netith']
        if len(v)>0:
            bp=ax.boxplot([v], positions=[i], patch_artist=True, widths=0.5, showfliers=False)
            c='#2ecc71' if 'n' in o else '#e74c3c'
            bp['boxes'][0].set_facecolor(c); bp['boxes'][0].set_alpha(0.6)
    ax.set_xticks(range(len(p_df['origin'].unique())))
    ax.set_xticklabels(p_df['origin'].unique(), rotation=30)
    ax.set_ylabel('NetITH'); ax.set_title('Patient NetITH')
    
    plt.suptitle('GSE131907: NetEntropy External Validation', fontsize=14, fontweight='bold')
    plt.tight_layout()
    fig_dir = Path(output_dir)/'figures'; fig_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_dir/'gse131907_validation.png', dpi=150, bbox_inches='tight')
    print(f"\nSaved: gse131907_validation.png")
    
    # Save data
    anno.to_csv(os.path.join(output_dir, 'cell_entropy_results.csv'))
    p_df.to_csv(os.path.join(output_dir, 'patient_netith.csv'), index=False)
    np.save(os.path.join(output_dir, 'cell_entropies.npy'), entropies)
    
    return anno, p_df


# ─── Main ─────────────────────────────────────────────────────
def main():
    print("╔══════════════════════════════════════════════════════════╗")
    print("║   GSE131907 Lung Cancer Validation (v2 streaming)       ║")
    print("╚══════════════════════════════════════════════════════════╝")
    
    # Load annotation
    print("\nLoading annotation...")
    with gzip.open(ANNO_PATH, 'rt') as f:
        anno = pd.read_csv(f, sep='\t', index_col=0)
    print(f"  {len(anno)} cells, {anno['Sample'].nunique()} samples")
    
    # Sample cells
    sampled = stratified_cell_sample(anno, N_CELLS_STRATUM)
    
    # Load CollecTRI
    collectri_genes, net = load_collectri_genes()
    
    # Load expression (streaming)
    expr_df = streaming_load_expression(EXPR_PATH, collectri_genes, sampled)
    
    if len(expr_df) == 0 or expr_df.shape[1] < 10:
        print("ERROR: Too few genes loaded. Aborting.")
        return
    
    # Compute entropy
    entropies = compute_entropy(expr_df, net)
    
    # Analyze & plot
    analyze_and_plot(entropies, expr_df, anno, str(OUTPUT_DIR))
    
    print(f"\nDone! Results in {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
