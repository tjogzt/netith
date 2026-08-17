#!/usr/bin/env python3
from pathlib import Path
"""
Z: Drug Class GRN Rewiring Signatures
======================================
V showed 286 drugs' edge-level rewiring. Z asks:
Do different drug classes (kinase inhibitors, DNA damage, etc.)
show distinct GRN rewiring patterns in resistance?

Z1: Map 286 drugs to pathway/target classes from GDSC annotation
Z2: Per-class consensus rewiring: which edges are class-specific?
Z3: Class-level TF regulon collapse patterns
Z4: Drug class dendrogram by rewiring similarity

Outputs:
  results/depmap/drugclass_rewiring.csv
  results/depmap/drugclass_tf_summary.csv
  results/depmap/figures/drugclass_heatmap.png
  results/depmap/figures/drugclass_dendrogram.png
"""

import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from scipy.spatial.distance import pdist
import os, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

DEPMAP_OUTPUT = 'results/depmap'
GDSC_IC50 = f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv'
GDSC_DATA = 'data/gdsc'

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)


def load_drug_metadata():
    """Extract drug→pathway, drug→target mappings."""
    ic50 = pd.read_csv(GDSC_IC50)
    drug_info = ic50[['DRUG_NAME', 'PUTATIVE_TARGET', 'PATHWAY_NAME']].drop_duplicates()
    drug_info = drug_info.drop_duplicates(subset=['DRUG_NAME'])
    
    pathway_map = dict(zip(drug_info['DRUG_NAME'], drug_info['PATHWAY_NAME']))
    target_map = dict(zip(drug_info['DRUG_NAME'], drug_info['PUTATIVE_TARGET']))
    
    # Count drugs per pathway
    pathway_counts = drug_info['PATHWAY_NAME'].value_counts()
    print(f"  Drug pathways (top 15):")
    for pw, n in pathway_counts.head(15).items():
        print(f"    {pw:<35} {n} drugs")
    
    return pathway_map, target_map, drug_info


def analyze_class_rewiring(pathway_map, min_drugs_per_class=5):
    """Group drugs by pathway class, compute per-class consensus rewiring."""
    print("\n[Z1] Class-level consensus rewiring...")
    
    delta_df = pd.read_csv(f'{DEPMAP_OUTPUT}/rewiring_edge_delta.csv', index_col=0)
    edge_ids = delta_df.columns.tolist()
    
    # Map drugs to classes
    drug_to_class = {}
    for drug in delta_df.index:
        drug_to_class[drug] = pathway_map.get(drug, 'Other')
    
    class_counts = pd.Series(drug_to_class).value_counts()
    valid_classes = class_counts[class_counts >= min_drugs_per_class].index.tolist()
    print(f"  Classes with ≥{min_drugs_per_class} drugs: {len(valid_classes)}")
    
    # Per-class per-edge: mean Δ and consistency
    class_results = []
    for cls in valid_classes:
        cls_drugs = [d for d in delta_df.index if drug_to_class.get(d) == cls]
        cls_mat = delta_df.loc[cls_drugs]
        
        for edge in edge_ids:
            vals = cls_mat[edge].dropna().values
            if len(vals) < 3:
                continue
            mean_d = np.mean(vals)
            pct_up = (vals > 0).mean()
            
            # Compare to all other drugs (class-specificity test)
            other_mat = delta_df.loc[~delta_df.index.isin(cls_drugs), edge].dropna()
            if len(other_mat) > 5:
                stat, p = mannwhitneyu(vals, other_mat.values)
            else:
                p = np.nan
            
            class_results.append({
                'pathway': cls,
                'edge_id': edge,
                'mean_delta': mean_d,
                'pct_up': pct_up,
                'n_drugs': len(vals),
                'p_class_specific': p,
            })
    
    class_df = pd.DataFrame(class_results)
    class_df.to_csv(f'{DEPMAP_OUTPUT}/drugclass_rewiring.csv', index=False)
    
    # Find class-specific edges (p<0.05 per class)
    for cls in valid_classes:
        cls_specific = class_df[(class_df['pathway'] == cls) & 
                                (class_df['p_class_specific'] < 0.05)]
        cls_specific['__abs_d'] = cls_specific['mean_delta'].abs()
        cls_specific = cls_specific.nlargest(5, '__abs_d')
        cls_specific = cls_specific.drop(columns=['__abs_d'])
        if len(cls_specific) > 0:
            print(f"\n  {cls}:")
            for _, r in cls_specific.iterrows():
                direction = '↑' if r['mean_delta'] > 0 else '↓'
                print(f"    {r['edge_id']:<30} Δ={r['mean_delta']:+.3f} {direction} "
                      f"p={r['p_class_specific']:.4f}")
    
    return class_df, valid_classes, delta_df, drug_to_class


def tf_class_summary(class_df):
    """Which TFs are most rewired per drug class?"""
    print("\n[Z3] TF regulon class-specific collapse...")
    
    # Extract TF from edge_id
    class_df['tf'] = class_df['edge_id'].apply(lambda x: x.split('→')[0])
    
    tf_class = class_df.groupby(['pathway', 'tf']).agg(
        mean_delta=('mean_delta', 'mean'),
        n_edges=('edge_id', 'nunique'),
        n_sig=('p_class_specific', lambda x: (x < 0.05).sum()),
    ).reset_index()
    
    # Per class: top collapsed TFs
    for cls in tf_class['pathway'].unique()[:8]:
        sub = tf_class[tf_class['pathway'] == cls]
        sub['__abs_d'] = sub['mean_delta'].abs()
        sub = sub.nlargest(5, '__abs_d')
        sub = sub.drop(columns=['__abs_d'])
        if len(sub) > 0:
            print(f"  {cls}:")
            for _, r in sub.iterrows():
                direction = 'GAINED' if r['mean_delta'] > 0 else 'LOST'
                print(f"    {r['tf']:<12} Δ̅={r['mean_delta']:+.3f} ({direction}) "
                      f"edges={int(r['n_edges'])} sig={int(r['n_sig'])}")
    
    tf_class.to_csv(f'{DEPMAP_OUTPUT}/drugclass_tf_summary.csv', index=False)
    return tf_class


def plot_class_heatmap(class_df, valid_classes, output_dir):
    """Heatmap: class × edge rewiring."""
    # Top edges by cross-class variance
    edge_var = class_df.groupby('edge_id')['mean_delta'].var().nlargest(30)
    top_edges = edge_var.index.tolist()
    
    # Pivot
    pivot = class_df[class_df['edge_id'].isin(top_edges)].pivot_table(
        values='mean_delta', index='pathway', columns='edge_id', aggfunc='mean')
    pivot = pivot.reindex(valid_classes)
    
    if pivot.empty:
        return
    
    fig, ax = plt.subplots(figsize=(max(14, len(top_edges)*0.35), 
                                    max(6, len(pivot)*0.4)))
    
    vmax = max(abs(pivot.min().min()), abs(pivot.max().max()))
    cmap = LinearSegmentedColormap.from_list('dr', ['#2166ac', '#f7f7f7', '#b2182b'])
    im = ax.imshow(pivot.values, aspect='auto', cmap=cmap, vmin=-vmax, vmax=vmax)
    
    ax.set_xticks(range(len(top_edges)))
    ax.set_xticklabels(top_edges, rotation=90, fontsize=6)
    ax.set_yticks(range(len(pivot)))
    ax.set_yticklabels(pivot.index, fontsize=9)
    ax.set_title('Drug Class × GRN Edge Rewiring\n(Mean Δ in Resistance)',
                 fontsize=12, fontweight='bold')
    
    plt.colorbar(im, ax=ax, shrink=0.8, label='Mean Δ Edge Weight')
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/drugclass_heatmap.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved drugclass_heatmap.png")


def plot_class_dendrogram(delta_df, drug_to_class, valid_classes, output_dir):
    """Dendrogram: drug classes clustered by rewiring similarity."""
    # Per-class mean profile
    class_profiles = {}
    for cls in valid_classes:
        cls_drugs = [d for d in delta_df.index if drug_to_class.get(d) == cls]
        if len(cls_drugs) >= 2:
            class_profiles[cls] = delta_df.loc[cls_drugs].mean(axis=0).values
    
    if len(class_profiles) < 3:
        return
    
    mat = np.array(list(class_profiles.values()))
    names = list(class_profiles.keys())
    
    # Hierarchical clustering
    dist = pdist(mat, metric='euclidean')
    Z = linkage(dist, method='ward')
    
    fig, ax = plt.subplots(figsize=(10, max(5, len(names)*0.35)))
    dendrogram(Z, labels=names, ax=ax, orientation='right',
               leaf_font_size=9)
    ax.set_title('Drug Class Dendrogram by GRN Rewiring Pattern',
                 fontsize=12, fontweight='bold')
    ax.set_xlabel('Ward Distance', fontsize=11)
    ax.grid(axis='x', alpha=0.2)
    
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/drugclass_dendrogram.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved drugclass_dendrogram.png")


def main():
    print("=" * 60)
    print("Z: Drug Class GRN Rewiring Signatures")
    print("=" * 60)
    
    pathway_map, target_map, drug_info = load_drug_metadata()
    class_df, valid_classes, delta_df, drug_to_class = analyze_class_rewiring(pathway_map)
    tf_class = tf_class_summary(class_df)
    
    print("\n[Viz] Generating figures...")
    plot_class_heatmap(class_df, valid_classes, DEPMAP_OUTPUT)
    plot_class_dendrogram(delta_df, drug_to_class, valid_classes, DEPMAP_OUTPUT)
    
    print("\nDone! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
