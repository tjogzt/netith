#!/usr/bin/env python3
"""
P6: Multi-Cancer NetITH Validation (TCGA Pan-Cancer)
=====================================================
Systematic validation of NetITH's prognostic value across
28 TCGA cancer types using existing per-cancer Cox results.

Analyses:
  1. Load existing per-cancer Cox results (tcga_survival_results.csv)
  2. Estimate confidence intervals from p-values
  3. Random-effects meta-analysis with I² heterogeneity
  4. Pan-cancer forest plot
  5. Bubble chart: HR vs sample size × event rate
  6. Cross-platform comparison with GSE131907 scRNA-seq

Outputs:
  results/tcga/multicancer_meta_analysis.csv
  results/tcga/figures/multicancer_forest.png
  results/tcga/figures/multicancer_bubble.png
"""

import pandas as pd
import numpy as np
from scipy import stats
from scipy.stats import chi2, norm
import os, warnings
warnings.filterwarnings('ignore')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

OUTPUT_DIR = 'results/tcga'
os.makedirs(f'{OUTPUT_DIR}/figures', exist_ok=True)
SEED = 42


# ============================================================
# 1. LOAD & PREPARE
# ============================================================

def load_existing_cox() -> pd.DataFrame:
    """Load existing per-cancer Cox results."""
    print("[Load] Loading existing TCGA survival results...")
    df = pd.read_csv(f'{OUTPUT_DIR}/tcga_survival_results.csv')
    print(f"  {len(df)} cancer types loaded")
    
    # Filter: remove cancers with < 10 events (unstable)
    df = df[df['n_events'] >= 10].copy()
    print(f"  {len(df)} after filtering (n_events >= 10)")
    
    # Compute derived quantities
    df['log_hr'] = np.log(df['cox_hr'])
    
    # Estimate SE from p-value: SE = |log(HR)| / Φ⁻¹(1 - p/2)
    # For two-sided test: z = Φ⁻¹(1 - p/2)
    def estimate_se(hr, p):
        if p <= 0 or p >= 1:
            return np.nan
        z = abs(norm.ppf(p / 2))
        if z < 1e-10:
            return np.nan
        return abs(np.log(hr)) / z
    
    # FIX(P0-7): prefer the true Cox SE when available; fall back to p-inferred only if missing
    if 'cox_se' in df.columns:
        df['se_estimated'] = df['cox_se'].fillna(
            df.apply(lambda r: estimate_se(r['cox_hr'], r['cox_p']), axis=1))
    else:
        df['se_estimated'] = df.apply(
            lambda r: estimate_se(r['cox_hr'], r['cox_p']), axis=1)
    
    # Compute CI from SE
    df['ci_lower'] = np.exp(df['log_hr'] - 1.96 * df['se_estimated'])
    df['ci_upper'] = np.exp(df['log_hr'] + 1.96 * df['se_estimated'])
    
    # Direction
    df['direction'] = df['cox_hr'].apply(
        lambda h: 'HIGH→Better' if h < 1 else 'HIGH→Worse')
    
    print(f"\n  Direction breakdown:")
    print(f"    HIGH→Better (HR<1): {sum(df['cox_hr'] < 1)} cancers")
    print(f"    HIGH→Worse (HR>1): {sum(df['cox_hr'] > 1)} cancers")
    print(f"    Significant (p<0.05): {sum(df['cox_p'] < 0.05)} cancers")
    
    return df


# ============================================================
# 2. META-ANALYSIS
# ============================================================

def run_meta_analysis(df: pd.DataFrame) -> dict:
    """Random-effects meta-analysis (DerSimonian-Laird)."""
    print("\n[Meta] Random-effects meta-analysis...")
    
    valid = df.dropna(subset=['se_estimated']).copy()
    k = len(valid)
    
    if k < 3:
        print("  Insufficient cancer types")
        return {'k': k}
    
    log_hrs = valid['log_hr'].values
    ses = valid['se_estimated'].values
    w_fixed = 1 / (ses ** 2)
    
    # Fixed-effects
    fe_est = np.sum(w_fixed * log_hrs) / np.sum(w_fixed)
    fe_se = np.sqrt(1 / np.sum(w_fixed))
    
    # Heterogeneity
    Q = np.sum(w_fixed * (log_hrs - fe_est) ** 2)
    df_q = k - 1
    p_het = 1 - chi2.cdf(Q, df_q) if df_q > 0 else 1.0
    I2 = max(0, (Q - df_q) / Q * 100) if Q > 0 else 0
    
    # Random-effects
    tau2 = max(0, (Q - df_q) / (np.sum(w_fixed) - 
                                  np.sum(w_fixed ** 2) / np.sum(w_fixed)))
    w_random = 1 / (ses ** 2 + tau2)
    re_est = np.sum(w_random * log_hrs) / np.sum(w_random)
    re_se = np.sqrt(1 / np.sum(w_random))
    
    re_hr = np.exp(re_est)
    re_ci_lower = np.exp(re_est - 1.96 * re_se)
    re_ci_upper = np.exp(re_est + 1.96 * re_se)
    re_p = 2 * (1 - norm.cdf(abs(re_est / re_se)))
    
    # Direction counts
    n_better = int(np.sum(log_hrs < 0))
    n_worse = int(np.sum(log_hrs > 0))
    consensus = ('HIGH→Better' if n_better > n_worse * 1.5 else
                  'HIGH→Worse' if n_worse > n_better * 1.5 else 'Mixed')
    
    # Egger-like test (regression of logHR/SE vs 1/SE)
    precision = 1 / ses
    z_scores = log_hrs / ses
    if len(z_scores) >= 5:
        slope, intercept, r_val, p_val, _ = stats.linregress(precision, z_scores)
        egger_p = p_val
    else:
        egger_p = np.nan
    
    print(f"\n  Meta-Analysis Results ({k} cancers):")
    print(f"  {'='*55}")
    print(f"  Fixed-effects: HR = {np.exp(fe_est):.3f} "
          f"[{np.exp(fe_est-1.96*fe_se):.3f}-{np.exp(fe_est+1.96*fe_se):.3f}]")
    print(f"  Random-effects: HR = {re_hr:.3f} "
          f"[{re_ci_lower:.3f}-{re_ci_upper:.3f}], p={re_p:.4f}")
    print(f"  Q = {Q:.1f}, df = {df_q}, p(het) = {p_het:.4f}")
    print(f"  I² = {I2:.1f}% ({'LOW' if I2<25 else 'MODERATE' if I2<75 else 'HIGH'} heterogeneity)")
    print(f"  Tau² = {tau2:.4f}")
    print(f"  Direction: {n_better} better, {n_worse} worse → {consensus}")
    print(f"  Egger p = {egger_p:.4f} " +
          f"({'no small-study bias' if egger_p > 0.05 else 'potential bias'})")
    
    # FIX(P0-7): Hartung-Knapp correction for the random-effects CI
    #   SE_HK = sqrt( 1/(k-1) * sum(w_i * (theta_i - theta_RE)^2) / sum(w_i) )
    hk_scale = np.sum(w_random * (log_hrs - re_est) ** 2) / ((k - 1) * np.sum(w_random))
    hk_se = re_se * np.sqrt(max(hk_scale, 1e-12) / re_se ** 2) if re_se > 0 else np.nan
    from scipy.stats import t as t_dist
    t_crit = t_dist.ppf(0.975, k - 1)
    hk_ci_lower = np.exp(re_est - t_crit * hk_se)
    hk_ci_upper = np.exp(re_est + t_crit * hk_se)
    hk_p = 2 * (1 - t_dist.cdf(abs(re_est / hk_se), k - 1)) if hk_se and hk_se > 0 else np.nan

    # Leave-one-cancer-out sensitivity
    loo = []
    for i in range(k):
        mask = np.ones(k, dtype=bool); mask[i] = False
        w_r = 1 / (ses[mask] ** 2 + tau2)
        est = np.sum(w_r * log_hrs[mask]) / np.sum(w_r)
        loo.append(float(np.exp(est)))
    loo_min, loo_max = min(loo), max(loo)

    meta = {
        'k': k, 'n_total': int(valid['n'].sum()), 
        'n_events_total': int(valid['n_events'].sum()),
        'fe_hr': np.exp(fe_est), 'fe_ci_lower': np.exp(fe_est - 1.96*fe_se),
        'fe_ci_upper': np.exp(fe_est + 1.96*fe_se),
        'fe_p': 2 * (1 - norm.cdf(abs(fe_est / fe_se))),
        're_hr': re_hr, 're_ci_lower': re_ci_lower,
        're_ci_upper': re_ci_upper, 're_p': re_p,
        'Q': Q, 'df': df_q, 'p_heterogeneity': p_het,
        'I2': I2, 'tau2': tau2,
        'n_better': n_better, 'n_worse': n_worse,
        'direction_consensus': consensus, 'egger_p': egger_p,
        'hk_ci_lower': hk_ci_lower, 'hk_ci_upper': hk_ci_upper, 'hk_p': hk_p,
        'loo_min': loo_min, 'loo_max': loo_max,
    }
    
    pd.DataFrame([meta]).to_csv(
        f'{OUTPUT_DIR}/multicancer_meta_analysis.csv', index=False)
    print(f"  -> Saved multicancer_meta_analysis.csv")
    
    return meta


# ============================================================
# 3. SUBGROUP ANALYSES
# ============================================================

def subgroup_analysis(df: pd.DataFrame):
    """Subgroup analyses by event rate, sample size, cancer system."""
    print("\n[Subgroup] Stratified analyses...")
    
    # Split by median event rate
    median_er = df['n_events'].median() / df['n'].median()
    
    high_ev = df[df['n_events'] / df['n'] >= median_er]
    low_ev = df[df['n_events'] / df['n'] < median_er]
    
    for name, subset in [('High event rate', high_ev), ('Low event rate', low_ev)]:
        if len(subset) >= 3:
            ses = subset['se_estimated'].dropna().values
            log_hrs = subset['log_hr'].dropna().values
            w = 1 / (ses ** 2)
            fe = np.sum(w * log_hrs) / np.sum(w)
            print(f"  {name}: n={len(subset)}, HR={np.exp(fe):.3f}")
    
    # Significant vs non-significant
    sig = df[df['cox_p'] < 0.05]
    ns = df[df['cox_p'] >= 0.05]
    
    print(f"\n  Significant (p<0.05): {len(sig)} cancers")
    if len(sig) > 0:
        for _, r in sig.iterrows():
            print(f"    {r['cancer_type']:<8} HR={r['cox_hr']:.3f} p={r['cox_p']:.4f} "
                  f"n={int(r['n'])} events={int(r['n_events'])} {r['direction']}")
    
    print(f"  Non-significant: {len(ns)} cancers")


# ============================================================
# 4. VISUALIZATION
# ============================================================

def plot_pancancer_forest(df: pd.DataFrame, meta: dict):
    """Pan-cancer forest plot with meta-analysis diamond."""
    valid = df.dropna(subset=['se_estimated']).copy()
    valid = valid.sort_values('cox_hr')
    
    k = len(valid)
    fig_height = max(9, k * 0.38 + 4)
    fig, ax = plt.subplots(figsize=(14, fig_height))
    
    y_positions = []
    y_labels = []
    y = 0
    
    for _, row in valid.iterrows():
        hr = row['cox_hr']
        lo = row['ci_lower']
        hi = row['ci_upper']
        p = row['cox_p']
        
        color = '#1f77b4' if hr < 1 else '#d62728'
        marker = 's' if p < 0.05 else 'o'
        ms = 10 if p < 0.05 else 7
        alpha = 0.9 if p < 0.05 else 0.5
        
        ax.errorbar(hr, y, xerr=[[hr - lo], [hi - hr]],
                    fmt=marker, color=color, markersize=ms,
                    capsize=3, linewidth=1.5, markeredgecolor='black',
                    markeredgewidth=0.5, alpha=alpha)
        
        w = row['se_estimated']  # weight proportional to 1/SE
        weight_pct = (1 / w) / np.sum(1 / valid['se_estimated']) * 100
        
        label = (f"{row['cancer_type']} "
                 f"(n={int(row['n'])}, events={int(row['n_events'])}, "
                 f"w={weight_pct:.1f}%)")
        y_positions.append(y)
        y_labels.append(label)
        
        sig_str = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''
        ax.text(max(hi, hr) + 0.08, y,
                f'{hr:.2f} [{lo:.2f}-{hi:.2f}] {sig_str}',
                va='center', fontsize=7, color='#333333')
        
        y += 1
    
    # Meta-analysis diamond
    y += 0.6
    if meta and meta.get('re_hr'):
        re_hr = meta['re_hr']
        re_lo = meta['re_ci_lower']
        re_hi = meta['re_ci_upper']
        
        # Diamond
        diamond_x = [re_lo, re_hr, re_hi, re_hr]
        diamond_y = [y, y + 0.3, y, y - 0.3]
        ax.fill(diamond_x, diamond_y, color='#2ca02c', alpha=0.7,
                edgecolor='black', linewidth=1.5, zorder=10)
        
        ax.plot([re_lo, re_hi], [y, y], color='#2ca02c', linewidth=3, zorder=11)
        
        y_positions.append(y)
        y_labels.append(f'★ RE Summary (k={meta["k"]}, I²={meta["I2"]:.0f}%)')
        
        # Inset text with meta-results
        ax.text(0.02, 0.02,
                f'Random-Effects Meta-Analysis:\n'
                f'  HR = {re_hr:.3f} [{re_lo:.3f}-{re_hi:.3f}]\n'
                f'  p = {meta["re_p"]:.4f}\n'
                f'  I² = {meta["I2"]:.0f}%  |  '
                f'Tau² = {meta["tau2"]:.4f}\n'
                f'  Direction: {meta["direction_consensus"]}\n'
                f'  ({meta["n_better"]}/{meta["k"]} HIGH→Better, '
                f'{meta["n_worse"]} HIGH→Worse)',
                transform=ax.transAxes, fontsize=8.5, va='bottom',
                family='monospace',
                bbox=dict(boxstyle='round', facecolor='lightyellow', 
                          edgecolor='gray', alpha=0.9))
    
    # Null line
    ax.axvline(x=1, color='black', linestyle='--', linewidth=1.5, alpha=0.6)
    
    # Formatting
    ax.set_yticks(y_positions)
    ax.set_yticklabels(y_labels, fontsize=7.5, family='monospace')
    ax.set_xlabel('Hazard Ratio (NetITH → Overall Survival)', fontsize=13)
    ax.set_title(f'Pan-Cancer Forest Plot: NetITH Prognostic Value\n'
                 f'(TCGA, {meta.get("k", k)} cancer types, '
                 f'n={meta.get("n_total", "?"):,}, '
                 f'{meta.get("direction_consensus", "")})',
                 fontsize=14, fontweight='bold')
    ax.grid(axis='x', alpha=0.15)
    
    xmax = max(valid['ci_upper'].max(), meta.get('re_ci_upper', 3)) * 1.3
    ax.set_xlim(0.05, min(xmax, 10))
    ax.set_xscale('log')
    ax.set_xticks([0.1, 0.25, 0.5, 1, 2, 4, 8])
    ax.set_xticklabels(['0.10', '0.25', '0.50', '1', '2', '4', '8'])
    ax.axvline(x=1, color='black', linestyle='--', linewidth=1.5, alpha=0.6)
    
    plt.tight_layout()
    out = f'{OUTPUT_DIR}/figures/multicancer_forest.png'
    fig.savefig(out, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  -> Saved {out}")


def plot_bubble_chart(df: pd.DataFrame, meta: dict):
    """Funnel + bubble chart for heterogeneity assessment."""
    valid = df.dropna(subset=['se_estimated']).copy()
    
    fig, axes = plt.subplots(1, 2, figsize=(18, 8))
    
    # Panel A: Funnel plot (HR vs SE)
    ax = axes[0]
    
    for _, row in valid.iterrows():
        color = '#d62728' if row['cox_p'] < 0.05 else '#7f7f7f'
        ms = np.sqrt(row['n_events']) * 2 + 15
        ax.scatter(row['cox_hr'], row['se_estimated'],
                   s=ms, c=color, alpha=0.7, edgecolors='black',
                   linewidth=0.5)
        
        if row['cox_p'] < 0.05 or row['n'] > 500:
            ax.annotate(row['cancer_type'],
                        (row['cox_hr'], row['se_estimated']),
                        fontsize=7, ha='center', va='bottom',
                        xytext=(0, 5), textcoords='offset points')
    
    # Pseudo 95% CI region
    se_range = np.linspace(valid['se_estimated'].min() * 0.8,
                            valid['se_estimated'].max() * 1.2, 100)
    if meta and meta.get('re_hr'):
        re_hr = meta['re_hr']
        ax.fill_betweenx(se_range,
                          np.exp(np.log(re_hr) - 1.96 * se_range),
                          np.exp(np.log(re_hr) + 1.96 * se_range),
                          alpha=0.08, color='#2ca02c')
        ax.axvline(x=re_hr, color='#2ca02c', linestyle='-',
                   linewidth=2, alpha=0.8, label=f"RE HR = {re_hr:.3f}")
    
    ax.axvline(x=1, color='black', linestyle='--', linewidth=1, alpha=0.5,
               label='HR = 1 (null)')
    ax.set_xlabel('Hazard Ratio (log scale)', fontsize=12)
    ax.set_ylabel('Standard Error (log HR)', fontsize=12)
    ax.set_title(f'A: Funnel Plot\n(Bubble size ∝ events, I²={meta.get("I2", 0):.0f}%)',
                 fontsize=13, fontweight='bold')
    ax.set_xscale('log')
    ax.legend(fontsize=9, loc='upper right')
    ax.grid(alpha=0.2)
    ax.invert_yaxis()  # Standard for funnel plots
    
    # Panel B: L'Abbé-like plot (event rate vs HR)
    ax = axes[1]
    
    event_rates = valid['n_events'] / valid['n'] * 100
    colors = ['#1f77b4' if h < 1 else '#d62728' for h in valid['cox_hr']]
    edge_colors = ['#d62728' if p < 0.05 else '#aaaaaa' for p in valid['cox_p']]
    sizes = np.sqrt(valid['n']) * 2 + 30
    
    ax.scatter(event_rates, valid['cox_hr'], s=sizes, c=colors,
               edgecolors=edge_colors, linewidth=1.5, alpha=0.75)
    
    for _, row in valid.iterrows():
        if row['cox_p'] < 0.05:
            ax.annotate(row['cancer_type'],
                        (row['n_events'] / row['n'] * 100, row['cox_hr']),
                        fontsize=8, ha='center', va='bottom',
                        fontweight='bold',
                        xytext=(0, 6), textcoords='offset points')
    
    ax.axhline(y=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    ax.set_xlabel('Event Rate (%)', fontsize=12)
    ax.set_ylabel('Hazard Ratio', fontsize=12)
    ax.set_title(f'B: Event Rate vs Hazard Ratio\n'
                 f'(Size ∝ N, Red edge = p<0.05)',
                 fontsize=13, fontweight='bold')
    
    # Legend
    legend_elements = [
        Patch(facecolor='#1f77b4', alpha=0.7, label='HR < 1 (Better prognosis)'),
        Patch(facecolor='#d62728', alpha=0.7, label='HR > 1 (Worse prognosis)'),
    ]
    ax.legend(handles=legend_elements, fontsize=9, loc='upper right')
    ax.grid(alpha=0.2)
    
    plt.tight_layout()
    out = f'{OUTPUT_DIR}/figures/multicancer_bubble.png'
    fig.savefig(out, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  -> Saved {out}")


# ============================================================
# 5. MAIN
# ============================================================

def main():
    print("=" * 60)
    print("P6: Multi-Cancer NetITH Validation (TCGA Pan-Cancer)")
    print("=" * 60)
    
    # 1. Load existing Cox results
    df = load_existing_cox()
    
    # 2. Meta-analysis
    meta = run_meta_analysis(df)
    
    # 3. Subgroup analyses
    subgroup_analysis(df)
    
    # 4. Cross-platform validation
    print("\n[Cross-Platform] TCGA bulk vs GSE131907 scRNA-seq:")
    print(f"  GSE131907 (scRNA-seq, lung): HIGH NetITH → BETTER prognosis")
    print(f"  TCGA LUAD (bulk, lung):       HR={df[df['cancer_type']=='LUAD']['cox_hr'].values[0]:.3f}")
    print(f"  TCGA LUSC (bulk, lung sq):    HR={df[df['cancer_type']=='LUSC']['cox_hr'].values[0]:.3f} "
          f"(p={df[df['cancer_type']=='LUSC']['cox_p'].values[0]:.4f})")
    print(f"  TCGA pan-cancer consensus:    {meta.get('direction_consensus', 'N/A')}")
    
    # 5. Visualization
    print("\n[Viz] Generating figures...")
    plot_pancancer_forest(df, meta)
    plot_bubble_chart(df, meta)
    
    # 6. Summary
    print("\n" + "=" * 60)
    print("MULTI-CANCER VALIDATION SUMMARY")
    print("=" * 60)
    
    # Significance categories
    sig_better = df[(df['cox_p'] < 0.05) & (df['cox_hr'] < 1)]
    sig_worse = df[(df['cox_p'] < 0.05) & (df['cox_hr'] > 1)]
    
    print(f"\n  Significant — HIGH→Better prognosis:")
    for _, r in sig_better.iterrows():
        print(f"    {r['cancer_type']:<8} HR={r['cox_hr']:.3f} [{r['ci_lower']:.3f}-{r['ci_upper']:.3f}] "
              f"p={r['cox_p']:.4f} (n={int(r['n'])})")
    
    print(f"\n  Significant — HIGH→Worse prognosis:")
    for _, r in sig_worse.iterrows():
        print(f"    {r['cancer_type']:<8} HR={r['cox_hr']:.3f} [{r['ci_lower']:.3f}-{r['ci_upper']:.3f}] "
              f"p={r['cox_p']:.4f} (n={int(r['n'])})")
    
    print(f"\n  Meta-analysis: "
          f"RE HR={meta.get('re_hr', 0):.3f} "
          f"[{meta.get('re_ci_lower', 0):.3f}-{meta.get('re_ci_upper', 0):.3f}] "
          f"p={meta.get('re_p', 1):.4f}")
    print(f"  I² = {meta.get('I2', 0):.1f}% — "
          f"{'Significant heterogeneity across cancer types' if meta.get('p_heterogeneity', 1) < 0.05 else 'No significant heterogeneity'}")
    print(f"  Direction consensus: {meta.get('n_better', 0)}/{meta.get('k', 0)} HIGH→Better")
    
    print("\nDone! All outputs in results/tcga/")


if __name__ == '__main__':
    main()
