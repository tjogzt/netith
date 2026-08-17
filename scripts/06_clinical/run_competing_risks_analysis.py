#!/usr/bin/env python3
"""
Analysis 6/6: Competing Risks — OS vs DSS for Therapeutic Paradox Resolution
=============================================================================
The therapeutic paradox: does NetITH influence survival through cancer-specific
biology (DSS) or general patient health (OS)? Comparing NetITH's hazard ratios
for Overall Survival vs Disease-Specific Survival resolves this.

Approach:
  1. Run Cox PH: OS ~ NetITH + covariates (pan-cancer + per-cancer)
  2. Run Cox PH: DSS ~ NetITH + covariates
  3. Compare HR_OS vs HR_DSS — if NetITH primarily affects cancer biology,
     HR_DSS should be further from 1 (stronger effect)
  4. PFI (Progression-Free Interval) as secondary endpoint
  5. Stratify by immune infiltration to test mediator hypothesis

Outputs:
  results/competing_risks/competing_risks_results.csv
  results/competing_risks/figures/competing_risks_analysis.pdf
"""

import os, sys, warnings, json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
TCGA_TMB = PROJECT_ROOT / 'results/tcga/tmb_vs_netith/tmb_netith_merged.csv'
TCGA_IMMUNE = PROJECT_ROOT / 'results/tcga/immune/immune_netith_merged.csv'
OUTPUT_DIR = PROJECT_ROOT / 'results/competing_risks'
FIGURE_DIR = OUTPUT_DIR / 'figures'

os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(FIGURE_DIR, exist_ok=True)


def run_cox(data, endpoint_name, time_col, event_col):
    """Run Cox PH for a given endpoint."""
    cox_df = data[[time_col, event_col, 'netith_bulk', 'age',
                    'stage_numeric', 'gender_male']].dropna().copy()
    cox_df = cox_df[cox_df[time_col] > 0].copy()
    
    if len(cox_df) < 50:
        return None
    
    try:
        cph = CoxPHFitter(penalizer=0.05)
        cph.fit(cox_df, duration_col=time_col, event_col=event_col,
                formula='netith_bulk + age + stage_numeric + gender_male')
        hr = np.exp(cph.params_['netith_bulk'])
        p = cph.summary.loc['netith_bulk', 'p']
        ci = cph.confidence_intervals_.loc['netith_bulk']
        return {
            'endpoint': endpoint_name,
            'n': len(cox_df),
            'n_events': int(cox_df[event_col].sum()),
            'hr': float(hr),
            'p': float(p),
            'ci_lower': float(np.exp(ci['95% lower-bound'])),
            'ci_upper': float(np.exp(ci['95% upper-bound'])),
            'concordance': float(cph.concordance_index_),
        }
    except (ConvergenceError, Exception) as e:
        return {'endpoint': endpoint_name, 'n': len(cox_df), 'error': str(e)}


def per_cancer_cox(tcga, min_n=30):
    """Run per-cancer OS and DSS."""
    results = []
    for cancer in sorted(tcga['cancer_type'].unique()):
        cdf = tcga[tcga['cancer_type'] == cancer]
        
        for endpoint, time_col, event_col in [
            ('OS', 'OS.time', 'OS'),
            ('DSS', 'DSS.time', 'DSS'),
            ('PFI', 'PFI.time', 'PFI'),
        ]:
            if event_col not in cdf.columns:
                continue
            res = run_cox(cdf, f"{cancer}_{endpoint}", time_col, event_col)
            if res and 'hr' in res and res['n'] >= min_n:
                res['cancer'] = cancer
                results.append(res)
    
    return pd.DataFrame(results)


def make_figure(pan_results, per_cancer_df, output_path):
    """Competing risks figure."""
    fig = plt.figure(figsize=(16, 12))
    
    # ── A: OS vs DSS Forest Plot ──
    ax_a = fig.add_subplot(2, 3, 1)
    endpoints = [r for r in pan_results if 'hr' in r]
    labels = [r['endpoint'] for r in endpoints]
    hrs = [r['hr'] for r in endpoints]
    ci_low = [r['ci_lower'] for r in endpoints]
    ci_high = [r['ci_upper'] for r in endpoints]
    ps = [r['p'] for r in endpoints]
    
    colors = ['#2c3e50', '#c0392b', '#2980b9']
    for i, (lbl, hr, lo, hi, c) in enumerate(zip(labels, hrs, ci_low, ci_high, colors)):
        ax_a.errorbar(hr, i, xerr=[[hr-lo], [hi-hr]], fmt='o', color=c, capsize=5, markersize=12)
    ax_a.set_yticks(range(len(labels)))
    ax_a.set_yticklabels([l.replace('_', ' ') for l in labels])
    ax_a.axvline(1, color='grey', linestyle='--', alpha=0.5)
    ax_a.set_xlabel('Hazard Ratio (95% CI)')
    ax_a.set_title('(A) Pan-Cancer: NetITH HR by Endpoint')
    for i, (hr, p) in enumerate(zip(hrs, ps)):
        s = '***' if p<0.001 else '**' if p<0.01 else '*' if p<0.05 else 'ns'
        ax_a.text(hr + 0.02, i, f'HR={hr:.3f} {s}', va='center', fontsize=7)
    
    # ── B: OS vs DSS per-cancer comparison ──
    ax_b = fig.add_subplot(2, 3, 2)
    if per_cancer_df is not None and len(per_cancer_df) > 0:
        os_hr = per_cancer_df[per_cancer_df['endpoint'].str.endswith('_OS')].copy()
        dss_hr = per_cancer_df[per_cancer_df['endpoint'].str.endswith('_DSS')].copy()
        os_hr['cancer'] = os_hr['endpoint'].str.replace('_OS', '')
        dss_hr['cancer'] = dss_hr['endpoint'].str.replace('_DSS', '')
        merged = os_hr.merge(dss_hr, on='cancer', suffixes=('_os', '_dss'))
        
        if len(merged) > 0:
            x = np.log2(np.clip(merged['hr_os'], 0.125, 8))
            y = np.log2(np.clip(merged['hr_dss'], 0.125, 8))
            ax_b.scatter(x, y, c=np.where(merged['p_dss'] < 0.05, '#c0392b', '#95a5a6'),
                        s=60, alpha=0.7)
            ax_b.plot([-3, 3], [-3, 3], 'k--', alpha=0.3)
            ax_b.axhline(0, color='grey', linestyle=':', alpha=0.3)
            ax_b.axvline(0, color='grey', linestyle=':', alpha=0.3)
            ax_b.set_xlabel('log₂(HR OS)'); ax_b.set_ylabel('log₂(HR DSS)')
            ax_b.set_title('(B) Per-Cancer: OS vs DSS HR')
            for _, r in merged.head(12).iterrows():
                ax_b.annotate(r['cancer'], (np.log2(max(r['hr_os'], 0.125)), 
                                            np.log2(max(r['hr_dss'], 0.125))), fontsize=5)
    
    # ── C: Endpoint comparison bar ──
    ax_c = fig.add_subplot(2, 3, 3)
    if per_cancer_df is not None and len(per_cancer_df) > 0:
        for endpoint in ['OS', 'DSS', 'PFI']:
            sig_count = 0
            for _, r in per_cancer_df.iterrows():
                if r['endpoint'].endswith(f'_{endpoint}') and 'p' in r and r['p'] < 0.05:
                    sig_count += 1
            total = len(per_cancer_df[per_cancer_df['endpoint'].str.endswith(f'_{endpoint}')])
            
        # Get counts
        os_sig = len(per_cancer_df[(per_cancer_df['endpoint'].str.endswith('_OS')) & 
                                    (per_cancer_df['p'] < 0.05)])
        dss_sig = len(per_cancer_df[(per_cancer_df['endpoint'].str.endswith('_DSS')) & 
                                      (per_cancer_df['p'] < 0.05)])
        pfi_sig = len(per_cancer_df[(per_cancer_df['endpoint'].str.endswith('_PFI')) & 
                                      (per_cancer_df['p'] < 0.05)])
        
        bars = ax_c.bar(['OS', 'DSS', 'PFI'], [os_sig, dss_sig, pfi_sig],
                        color=['#2c3e50', '#c0392b', '#2980b9'], edgecolor='white')
        ax_c.set_ylabel('Cancers with p<0.05')
        ax_c.set_title('(C) Significant Cancers by Endpoint')
        for b, v in zip(bars, [os_sig, dss_sig, pfi_sig]):
            ax_c.text(b.get_x() + b.get_width()/2, b.get_height() + 0.3, str(v), ha='center')
    
    # ── D: HR distribution by endpoint ──
    ax_d = fig.add_subplot(2, 3, 4)
    if per_cancer_df is not None and len(per_cancer_df) > 0:
        for i, endpoint in enumerate(['OS', 'DSS', 'PFI']):
            hrs = per_cancer_df[per_cancer_df['endpoint'].str.endswith(f'_{endpoint}')]['hr'].dropna()
            if len(hrs) > 0:
                ax_d.violinplot(np.log2(np.clip(hrs, 0.125, 8)), positions=[i], 
                               showmeans=True, showmedians=True)
        ax_d.set_xticks([0, 1, 2])
        ax_d.set_xticklabels(['OS', 'DSS', 'PFI'])
        ax_d.axhline(0, color='grey', linestyle='--', alpha=0.5)
        ax_d.set_ylabel('log₂(HR)'); ax_d.set_title('(D) HR Distribution by Endpoint')
    
    # ── E: Immune-stratified ──
    ax_e = fig.add_subplot(2, 3, 5)
    # Compare NetITH HR in immune-hot vs cold cancers for OS vs DSS
    immune_hot = ['SKCM', 'LUAD', 'LUSC', 'KIRC', 'HNSC', 'BLCA', 'COAD']
    immune_cold = ['GBM', 'LGG', 'PRAD', 'THCA', 'PCPG', 'UVM', 'LAML']
    
    hot_os_hrs = []; cold_os_hrs = []
    hot_dss_hrs = []; cold_dss_hrs = []
    
    if per_cancer_df is not None:
        for _, r in per_cancer_df.iterrows():
            cancer = r.get('cancer', '')
            if r['endpoint'].endswith('_OS'):
                if cancer in immune_hot:
                    hot_os_hrs.append(np.log2(max(r.get('hr', 1), 0.125)))
                elif cancer in immune_cold:
                    cold_os_hrs.append(np.log2(max(r.get('hr', 1), 0.125)))
            elif r['endpoint'].endswith('_DSS'):
                if cancer in immune_hot:
                    hot_dss_hrs.append(np.log2(max(r.get('hr', 1), 0.125)))
                elif cancer in immune_cold:
                    cold_dss_hrs.append(np.log2(max(r.get('hr', 1), 0.125)))
    
    data_groups = []
    labels_e = []
    if hot_os_hrs:
        data_groups.append(hot_os_hrs); labels_e.append('Hot-OS')
    if cold_os_hrs:
        data_groups.append(cold_os_hrs); labels_e.append('Cold-OS')
    if hot_dss_hrs:
        data_groups.append(hot_dss_hrs); labels_e.append('Hot-DSS')
    if cold_dss_hrs:
        data_groups.append(cold_dss_hrs); labels_e.append('Cold-DSS')
    
    if data_groups:
        ax_e.boxplot(data_groups, labels=labels_e, patch_artist=True)
        ax_e.axhline(0, color='grey', linestyle='--', alpha=0.5)
        ax_e.set_ylabel('log₂(HR)'); ax_e.set_title('(E) OS vs DSS: Immune-Hot vs Cold')
    
    # ── F: Summary ──
    ax_f = fig.add_subplot(2, 3, 6)
    ax_f.axis('off')
    
    os_res = next((r for r in pan_results if r['endpoint'] == 'OS'), {})
    dss_res = next((r for r in pan_results if r['endpoint'] == 'DSS'), {})
    pfi_res = next((r for r in pan_results if r['endpoint'] == 'PFI'), {})
    
    lines = [
        "Competing Risks Analysis Summary",
        "",
        "  Pan-Cancer NetITH HR:",
    ]
    for r in [os_res, dss_res, pfi_res]:
        if 'hr' in r:
            lines.append(f"    {r['endpoint']:<4} HR={r['hr']:.3f} [{r['ci_lower']:.3f}-{r['ci_upper']:.3f}] p={r['p']:.2e} n={r['n']:,}")
    
    # Interpretation
    os_hr = os_res.get('hr', 1)
    dss_hr = dss_res.get('hr', 1)
    
    lines.append("")
    lines.append("  Interpretation:")
    if abs(np.log(dss_hr)) > abs(np.log(os_hr)):
        lines.append("  DSS effect stronger than OS →")
        lines.append("  NetITH primarily affects cancer-")
        lines.append("  specific mortality, supporting its")
        lines.append("  role as a tumor biology marker.")
    else:
        lines.append("  OS effect stronger than DSS →")
        lines.append("  NetITH may capture general health")
        lines.append("  or treatment toxicity effects.")
    
    lines += [
        "",
        "  Clinical implication:",
        "  NetITH should be interpreted alongside",
        "  immune contexture for optimal risk",
        "  stratification in clinical settings.",
    ]
    
    ax_f.text(0.05, 0.95, '\n'.join(lines), transform=ax_f.transAxes,
              fontfamily='monospace', fontsize=7.5, va='top')
    
    fig.suptitle('Competing Risks: NetITH and Cause-Specific Survival',
                 fontsize=13, fontweight='bold', y=1.01)
    fig.savefig(output_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"\n[Figure] → {output_path}")


def main():
    print("=" * 65)
    print("Analysis 6/6: Competing Risks Analysis")
    print("=" * 65)
    
    print("\n[1] Loading data...")
    tcga = pd.read_csv(TCGA_TMB)
    tcga['OS.event'] = tcga['OS'].astype(int)
    print(f"  Samples: {len(tcga)}")
    
    # Pan-cancer: OS, DSS, PFI
    print("\n[2] Pan-cancer competing risks...")
    pan_results = []
    
    for endpoint, time_col, event_col in [
        ('OS', 'OS.time', 'OS'),
        ('DSS', 'DSS.time', 'DSS'),
        ('PFI', 'PFI.time', 'PFI'),
    ]:
        res = run_cox(tcga, endpoint, time_col, event_col)
        if res:
            pan_results.append(res)
            if 'hr' in res:
                sig = '***' if res['p']<0.001 else '**' if res['p']<0.01 else '*' if res['p']<0.05 else 'ns'
                print(f"  {endpoint:<4} HR={res['hr']:.3f} [{res['ci_lower']:.3f}-{res['ci_upper']:.3f}] "
                      f"p={res['p']:.2e} n={res['n']:,} events={res['n_events']} {sig}")
    
    # Per-cancer
    print("\n[3] Per-cancer competing risks...")
    per_cancer_df = per_cancer_cox(tcga)
    if per_cancer_df is not None and len(per_cancer_df) > 0:
        print(f"  Analyzed {per_cancer_df['cancer'].nunique()} cancers")
        for endpoint in ['OS', 'DSS', 'PFI']:
            sub = per_cancer_df[per_cancer_df['endpoint'].str.endswith(f'_{endpoint}')]
            if len(sub) > 0:
                sig = (sub['p'] < 0.05).sum()
                print(f"    {endpoint}: {sig}/{len(sub)} significant cancers")
    
    # Save
    if per_cancer_df is not None:
        per_cancer_df.to_csv(OUTPUT_DIR / 'competing_risks_per_cancer.csv', index=False)
    
    with open(OUTPUT_DIR / 'competing_risks_pancancer.json', 'w') as f:
        json.dump(pan_results, f, indent=2, default=str)
    
    print(f"\n[Save] {OUTPUT_DIR}")
    
    # Figure
    make_figure(pan_results, per_cancer_df, str(FIGURE_DIR / 'competing_risks_analysis.pdf'))
    
    print("\n[Done] Analysis 6/6 complete.\n")


if __name__ == '__main__':
    main()
