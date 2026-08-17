#!/usr/bin/env python3
"""
Y: NetITH × Immune Microenvironment — TCGA + IMvigor210
=========================================================
Hypothesis: High NetITH (regulatory instability) may correlate with
immune evasion or immune activation, depending on context.

Y1: TCGA — NetITH × immune-relevant cancer types (SKCM, LUAD, etc.)
Y2: IMvigor210 — NetITH vs anti-PD-1 response, immune phenotype
Y3: Combined NetITH+TMB model for immunotherapy response prediction

Outputs:
  results/depmap/immune_netith_tcga.csv
  results/depmap/immune_netith_imvigor210.csv
  results/depmap/immune_netith_combined_auc.csv
  results/depmap/figures/immune_imvigor210_response.png
  results/depmap/figures/immune_phenotype_box.png
  results/depmap/figures/immune_tcga_cancer_types.png
"""

import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu, kruskal, spearmanr, chi2_contingency
from sklearn.metrics import roc_auc_score, roc_curve
import os, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DEPMAP_OUTPUT = 'results/depmap'
TCGA_OUTPUT = 'results/tcga'
IMVIGOR_DIR = 'results/imvigor210'

os.makedirs(f'{DEPMAP_OUTPUT}/figures', exist_ok=True)


def analyze_tcga_cancer_immune():
    """Y1: NetITH across cancer types with known immune variation.
    
    TCGA cancer types with strong immune component:
    - SKCM (melanoma): high immunogenicity
    - LUAD/LUSC (lung): variable immune infiltration
    - KIRC (kidney): immune-responsive
    - BRCA (breast): moderate
    - COAD/READ (colorectal): MSI-H immune-hot vs MSS immune-cold
    """
    print("=" * 60)
    print("[Y1] TCGA: NetITH × Cancer Immune Context")
    print("=" * 60)
    
    df = pd.read_csv(f'{TCGA_OUTPUT}/tcga_netith.csv', index_col=0)
    df = df.rename(columns={'netith_bulk': 'NetITH'})
    
    # Get cancer types from tri-modal data (has pre-parsed 'cancer' column)
    # Normalize: tcga_netith uses dashes, tri_modal uses dots
    tri = pd.read_csv(f'{TCGA_OUTPUT}/tcga_tri_modal_merged.csv')
    tri = tri.rename(columns={'netith_bulk': 'NetITH'})
    tri['sample_normalized'] = tri['sample'].str.replace('.', '-', regex=False)
    cancer_map = dict(zip(tri['sample_normalized'], tri['cancer']))
    df['cancer'] = df['sample'].map(cancer_map).fillna('Unknown')
    
    # Cancer types sorted by NetITH
    cancer_stats = df.groupby('cancer').agg(
        n=('NetITH', 'count'),
        mean=('NetITH', 'mean'),
        median=('NetITH', 'median'),
        std=('NetITH', 'std'),
    ).sort_values('mean')
    
    # Known immune-active cancers
    immune_hot = ['SKCM', 'LUAD', 'LUSC', 'KIRC', 'HNSC', 'BLCA']
    immune_cold = ['GBM', 'LGG', 'PRAD', 'THCA', 'PCPG', 'UVM']
    
    hot_vals = df[df['cancer'].isin(immune_hot)]['NetITH']
    cold_vals = df[df['cancer'].isin(immune_cold)]['NetITH']
    
    if len(hot_vals) > 10 and len(cold_vals) > 10:
        stat, p = mannwhitneyu(hot_vals, cold_vals)
        print(f"\n  Immune-hot cancers (n={len(hot_vals)}): NetITH = {hot_vals.mean():.3f} ± {hot_vals.std():.3f}")
        print(f"  Immune-cold cancers (n={len(cold_vals)}): NetITH = {cold_vals.mean():.3f} ± {cold_vals.std():.3f}")
        print(f"  Mann-Whitney p = {p:.4f}")
        if p < 0.05:
            direction = 'HIGHER' if hot_vals.mean() > cold_vals.mean() else 'LOWER'
            print(f"  → NetITH is {direction} in immune-hot tumors")
    
    # Individual cancer type comparison
    cancer_stats.to_csv(f'{DEPMAP_OUTPUT}/immune_netith_tcga.csv')
    
    print(f"\n  NetITH by cancer type (top/bottom 10):")
    print(f"{'Cancer':<8} {'N':<8} {'Mean NetITH':<12}")
    print("-" * 30)
    for ct, row in pd.concat([cancer_stats.head(10), cancer_stats.tail(10)]).iterrows():
        print(f"  {ct:<8} {int(row['n']):<8} {row['mean']:.3f}")
    
    return df, cancer_stats, hot_vals, cold_vals


def analyze_imvigor210():
    """Y2: IMvigor210 — NetITH × anti-PD-1 response & immune phenotype."""
    print("\n" + "=" * 60)
    print("[Y2] IMvigor210: NetITH × Anti-PD-1 Response")
    print("=" * 60)
    
    df = pd.read_csv(f'{IMVIGOR_DIR}/imvigor210_netith_results.csv')
    
    # Clean
    df['NetITH'] = pd.to_numeric(df['NetITH'], errors='coerce')
    df = df.dropna(subset=['NetITH'])
    
    print(f"  Samples: {len(df)}")
    
    # Y2a: Response (CR/PR vs SD/PD)
    responders = df[df['binaryResponse'] == 'CR/PR']['NetITH']
    nonresponders = df[df['binaryResponse'] == 'SD/PD']['NetITH']
    
    print(f"\n  [Y2a] NetITH × Response:")
    print(f"    Responders (CR/PR, n={len(responders)}): {responders.mean():.3f} ± {responders.std():.3f}")
    print(f"    Non-responders (SD/PD, n={len(nonresponders)}): {nonresponders.mean():.3f} ± {nonresponders.std():.3f}")
    stat, p = mannwhitneyu(responders, nonresponders)
    print(f"    Mann-Whitney p = {p:.4f}")
    
    # ROC for response prediction
    labels = (df['binaryResponse'] == 'CR/PR').astype(int)
    try:
        auc = roc_auc_score(labels, df['NetITH'])
        auc_inv = roc_auc_score(labels, -df['NetITH'])
        best_auc = max(auc, auc_inv)
        print(f"    AUC (NetITH → response) = {best_auc:.3f} "
              f"(direction: {'NetITH↑' if auc >= auc_inv else 'NetITH↓'} → response)")
    except:
        best_auc = np.nan
    
    # Y2b: Immune phenotype (Inflamed / Excluded / Desert)
    phenotypes = df['Immune_Group'].dropna().unique()
    phenotype_data = {}
    for pheno in phenotypes:
        vals = df[df['Immune_Group'] == pheno]['NetITH']
        phenotype_data[pheno] = vals
    
    if len(phenotype_data) >= 2:
        groups = list(phenotype_data.values())
        stat, p_kw = kruskal(*groups)
        print(f"\n  [Y2b] NetITH × Immune Phenotype:")
        for pheno, vals in sorted(phenotype_data.items(), key=lambda x: np.mean(x[1])):
            print(f"    {pheno:<12} n={len(vals):<5} mean={np.mean(vals):.3f} ± {np.std(vals):.3f}")
        print(f"    Kruskal-Wallis p = {p_kw:.4f}")
    
    # Y2c: NetITH + TMB combined
    if 'FMOne mutation burden per MB' in df.columns:
        tmb = pd.to_numeric(df['FMOne mutation burden per MB'], errors='coerce')
        valid = df['NetITH'].notna() & tmb.notna() & labels.notna()
        
        if valid.sum() > 20:
            netith_valid = df.loc[valid, 'NetITH']
            tmb_valid = tmb[valid]
            labels_valid = labels[valid]
            
            # Individual AUCs
            auc_netith = roc_auc_score(labels_valid, netith_valid)
            auc_tmb = roc_auc_score(labels_valid, tmb_valid)
            
            # Combined (simple average of ranks)
            combined = netith_valid.rank() + tmb_valid.rank()
            auc_combined = roc_auc_score(labels_valid, combined)
            
            print(f"\n  [Y2c] NetITH + TMB Combined Model:")
            print(f"    AUC(NetITH)  = {auc_netith:.3f}")
            print(f"    AUC(TMB)     = {auc_tmb:.3f}")
            print(f"    AUC(Combined) = {auc_combined:.3f}")
            
            # NetITH × TMB correlation
            rho, p_corr = spearmanr(netith_valid, tmb_valid)
            print(f"    NetITH × TMB: ρ = {rho:+.3f} (p={p_corr:.4f})")
    
    # Y2d: IC/TC Level analysis
    if 'IC Level' in df.columns and 'TC Level' in df.columns:
        print(f"\n  [Y2d] NetITH × IC/TC Levels:")
        for level_col in ['IC Level', 'TC Level']:
            levels = df[level_col].dropna().unique()
            level_means = {}
            for lv in sorted(levels):
                vals = df[df[level_col] == lv]['NetITH']
                level_means[lv] = np.mean(vals)
            print(f"    {level_col}: " + " | ".join(f"{lv}={level_means.get(lv, 0):.3f}" for lv in sorted(levels)))
    
    # Save
    summary = {
        'n_total': len(df),
        'n_responders': len(responders),
        'n_nonresponders': len(nonresponders),
        'mean_netith_responders': responders.mean(),
        'mean_netith_nonresponders': nonresponders.mean(),
        'p_mannwhitney': p,
        'auc_response': best_auc,
    }
    pd.DataFrame([summary]).to_csv(f'{DEPMAP_OUTPUT}/immune_netith_imvigor210.csv', index=False)
    
    return df, best_auc, phenotype_data


def analyze_tcga_survival_by_netith_tertile(df_tcga):
    """Y3: NetITH tertile survival in immune-relevant cancers."""
    print("\n[Y3] NetITH survival stratification in immune contexts...")
    
    # Load survival
    surv = pd.read_csv(f'{TCGA_OUTPUT}/tcga_tri_modal_merged.csv')
    surv = surv.rename(columns={'netith_bulk': 'NetITH'})
    
    immune_cancers = ['SKCM', 'LUAD', 'LUSC', 'KIRC', 'HNSC', 'BLCA', 'COAD', 'READ']
    
    results = []
    for cancer in immune_cancers:
        sub = surv[surv['cancer'] == cancer].dropna(subset=['NetITH', 'OS', 'OS.time'])
        if len(sub) < 30:
            continue
        
        # Tertile split
        lo = sub['NetITH'].quantile(1/3)
        hi = sub['NetITH'].quantile(2/3)
        
        # Compare survival in high vs low NetITH
        try:
            from scipy.stats import mannwhitneyu
            hi_surv = sub[sub['NetITH'] >= hi]['OS.time']
            lo_surv = sub[sub['NetITH'] <= lo]['OS.time']
            
            if len(hi_surv) > 5 and len(lo_surv) > 5:
                stat, p = mannwhitneyu(hi_surv, lo_surv)
                results.append({
                    'cancer': cancer,
                    'n': len(sub),
                    'mean_os_lo': lo_surv.mean(),
                    'mean_os_hi': hi_surv.mean(),
                    'ratio': hi_surv.mean() / (lo_surv.mean() + 1e-10),
                    'p': p,
                })
        except:
            pass
    
    if results:
        res_df = pd.DataFrame(results)
        print(f"  OS time comparison (High vs Low NetITH):")
        for _, r in res_df.sort_values('p').iterrows():
            direction = 'LONGER' if r['ratio'] > 1 else 'SHORTER'
            print(f"    {r['cancer']:<8} n={int(r['n']):<5} "
                  f"High/Low={r['ratio']:.2f} ({direction} survival in high NetITH) "
                  f"p={r['p']:.4f}")
    
    return results


def plot_imvigor210_response(df, output_dir):
    """NetITH by response + ROC curve."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    
    # Left: Boxplot
    ax = axes[0]
    responders = df[df['binaryResponse'] == 'CR/PR']['NetITH'].dropna()
    nonresponders = df[df['binaryResponse'] == 'SD/PD']['NetITH'].dropna()
    
    data = [responders.values, nonresponders.values]
    bp = ax.boxplot(data, patch_artist=True)
    ax.set_xticklabels(['Responder\n(CR/PR)', 'Non-responder\n(SD/PD)'])
    bp['boxes'][0].set_facecolor('#2ca02c')
    bp['boxes'][1].set_facecolor('#d62728')
    for box in bp['boxes']:
        box.set_alpha(0.6)
    
    # Add individual points
    for i, (vals, color) in enumerate(zip(data, ['#2ca02c', '#d62728'])):
        jitter = np.random.normal(0, 0.05, len(vals))
        ax.scatter(np.full(len(vals), i+1) + jitter, vals, alpha=0.3, s=10, c=color)
    
    stat, p = mannwhitneyu(responders, nonresponders)
    ax.set_ylabel('NetITH', fontsize=12)
    ax.set_title(f'NetITH × Anti-PD-1 Response\n(IMvigor210, p={p:.4f})',
                 fontsize=12, fontweight='bold')
    ax.grid(axis='y', alpha=0.2)
    
    # Right: ROC
    ax = axes[1]
    labels = (df['binaryResponse'] == 'CR/PR').astype(int)
    valid = labels.notna() & df['NetITH'].notna()
    
    if valid.sum() > 10:
        # Try both directions
        for direction, color, label_prefix in [
            (1, '#1f77b4', 'NetITH'),
            (-1, '#ff7f0e', '-NetITH'),
        ]:
            scores = direction * df.loc[valid, 'NetITH']
            try:
                auc = roc_auc_score(labels[valid], scores)
                fpr, tpr, _ = roc_curve(labels[valid], scores)
                ax.plot(fpr, tpr, color=color, linewidth=2,
                        label=f'{label_prefix} (AUC={auc:.3f})')
            except:
                pass
    
    ax.plot([0, 1], [0, 1], 'k--', alpha=0.3)
    ax.set_xlabel('False Positive Rate', fontsize=11)
    ax.set_ylabel('True Positive Rate', fontsize=11)
    ax.set_title('ROC: NetITH → Anti-PD-1 Response', fontsize=12, fontweight='bold')
    ax.legend(fontsize=9)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    ax.grid(alpha=0.2)
    
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/immune_imvigor210_response.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved immune_imvigor210_response.png")


def plot_immune_phenotype(phenotype_data, output_dir):
    """Boxplot: NetITH by immune phenotype (Inflamed/Excluded/Desert)."""
    if len(phenotype_data) < 2:
        return
    
    fig, ax = plt.subplots(figsize=(8, 5))
    
    # Order: Desert → Excluded → Inflamed (typical immune gradient)
    order = ['desert', 'excluded', 'inflamed']
    colors_map = {'inflamed': '#d62728', 'excluded': '#1f77b4', 'desert': '#7f7f7f'}
    
    data_ordered = []
    labels_ordered = []
    colors_ordered = []
    for key in order:
        if key in phenotype_data:
            data_ordered.append(phenotype_data[key].values)
            labels_ordered.append(key.capitalize())
            colors_ordered.append(colors_map.get(key, '#cccccc'))
    
    bp = ax.boxplot(data_ordered, patch_artist=True)
    ax.set_xticklabels(labels_ordered)
    for patch, color in zip(bp['boxes'], colors_ordered):
        patch.set_facecolor(color)
        patch.set_alpha(0.6)
    
    # Add jittered points
    for i, vals in enumerate(data_ordered):
        jitter = np.random.normal(0, 0.05, len(vals))
        ax.scatter(np.full(len(vals), i+1) + jitter, vals, alpha=0.3, s=8,
                   c=colors_ordered[i])
    
    if len(data_ordered) >= 2:
        stat, p = kruskal(*data_ordered)
        ax.set_title(f'NetITH × Immune Phenotype\n(IMvigor210, Kruskal-Wallis p={p:.4f})',
                     fontsize=12, fontweight='bold')
    
    ax.set_ylabel('NetITH', fontsize=12)
    ax.grid(axis='y', alpha=0.2)
    
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/immune_phenotype_box.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved immune_phenotype_box.png")


def plot_tcga_cancer_types(cancer_stats, hot_vals, cold_vals, output_dir):
    """Bar chart: NetITH by cancer type, colored by immune context."""
    # Top 30 cancer types by sample count
    top = cancer_stats[cancer_stats['n'] >= 30].head(30)
    
    immune_hot = ['SKCM', 'LUAD', 'LUSC', 'KIRC', 'HNSC', 'BLCA']
    immune_cold = ['GBM', 'LGG', 'PRAD', 'THCA', 'PCPG', 'UVM']
    
    fig, ax = plt.subplots(figsize=(12, 6))
    
    colors = []
    for ct in top.index:
        if ct in immune_hot:
            colors.append('#d62728')
        elif ct in immune_cold:
            colors.append('#1f77b4')
        else:
            colors.append('#888888')
    
    x = range(len(top))
    bars = ax.bar(x, top['mean'].values, color=colors, alpha=0.7, edgecolor='black', linewidth=0.3)
    
    # Error bars
    ax.errorbar(x, top['mean'].values, yerr=top['std'].values,
                fmt='none', ecolor='black', capsize=2, alpha=0.5)
    
    ax.set_xticks(x)
    ax.set_xticklabels(top.index, rotation=45, ha='right', fontsize=8)
    ax.set_ylabel('Mean NetITH', fontsize=12)
    ax.set_title('NetITH Across TCGA Cancer Types\n'
                 '(Red=Immune-hot, Blue=Immune-cold)',
                 fontsize=12, fontweight='bold')
    
    from matplotlib.patches import Patch
    ax.legend(handles=[
        Patch(color='#d62728', label=f'Immune-hot (mean={hot_vals.mean():.3f})'),
        Patch(color='#1f77b4', label=f'Immune-cold (mean={cold_vals.mean():.3f})'),
        Patch(color='#888888', label='Other'),
    ], fontsize=9)
    ax.grid(axis='y', alpha=0.2)
    
    plt.tight_layout()
    fig.savefig(f'{output_dir}/figures/immune_tcga_cancer_types.png',
                dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print("  -> Saved immune_tcga_cancer_types.png")


def main():
    print("=" * 60)
    print("Y: NetITH × Immune Microenvironment Analysis")
    print("=" * 60)
    
    # Y1: TCGA cancer type analysis
    df_tcga, cancer_stats, hot_vals, cold_vals = analyze_tcga_cancer_immune()
    
    # Y2: IMvigor210 response + phenotype
    df_imvigor, auc_response, phenotype_data = analyze_imvigor210()
    
    # Y3: Survival in immune contexts
    surv_results = analyze_tcga_survival_by_netith_tertile(df_tcga)
    
    # Viz
    print("\n[Viz] Generating figures...")
    plot_imvigor210_response(df_imvigor, DEPMAP_OUTPUT)
    plot_immune_phenotype(phenotype_data, DEPMAP_OUTPUT)
    plot_tcga_cancer_types(cancer_stats, hot_vals, cold_vals, DEPMAP_OUTPUT)
    
    # Summary
    print("\n" + "=" * 60)
    print("SUMMARY: NetITH × Immune Microenvironment")
    print("=" * 60)
    if len(hot_vals) > 10 and len(cold_vals) > 10:
        print(f"TCGA: Immune-hot = {hot_vals.mean():.3f}, Immune-cold = {cold_vals.mean():.3f}")
    print(f"IMvigor210: AUC(NetITH→response) = {auc_response:.3f}")
    
    print("\nDone! Outputs in results/depmap/")


if __name__ == '__main__':
    main()
