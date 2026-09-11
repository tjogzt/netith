#!/usr/bin/env python3
"""
METABRIC Extension Analyses (1–4, 8)
======================================
Loads cached NetITH + clinical data, then runs:
  1. RFS (relapse-free survival) validation
  2. Treatment-stratified survival (chemo/hormone/radio)
  3. TMB/Genomic ITH vs NetITH correlation
  4. INTCLUST integrative cluster analysis
  8. PAM50 × NetITH interaction model

Outputs:
  results/metabric_validation/extensions/
"""

import os, sys, warnings, time
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, mannwhitneyu
from lifelines import CoxPHFitter, KaplanMeierFitter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
INPUT_DIR = PROJECT_ROOT / 'results/metabric_validation'
OUTPUT_DIR = INPUT_DIR / 'extensions'
os.makedirs(OUTPUT_DIR, exist_ok=True)

FIG_DIR = OUTPUT_DIR / 'figures'
os.makedirs(FIG_DIR, exist_ok=True)


def load_data():
    """Load cached NetITH and clinical data."""
    print("Loading cached data...")
    netith = pd.read_csv(INPUT_DIR / 'metabric_netith.csv')
    clinical = pd.read_csv(INPUT_DIR / 'metabric_clinical.csv')
    merged = netith.merge(clinical, left_on='sample', right_on='sampleId', how='inner')
    print(f"  Merged: {len(merged)} samples")
    return netith, clinical, merged


# ══════════════════════════════════════════════════════════════
# 1. RFS (Relapse-Free Survival) Validation
# ══════════════════════════════════════════════════════════════

def analyze_rfs(merged):
    print("\n" + "="*60)
    print("1. RFS (Relapse-Free Survival) Validation")
    print("="*60)
    
    rfs_time = pd.to_numeric(merged.get('RFS_MONTHS', pd.Series([np.nan]*len(merged))), errors='coerce')
    rfs_status_raw = merged.get('RFS_STATUS', pd.Series(['']*len(merged)))
    # RFS_STATUS: "0:Not Recurred" vs "1:Recurred" — must check prefix, not substring
    rfs_event = rfs_status_raw.apply(lambda x: 1 if str(x).startswith('1:') else 0)
    
    df = merged.copy()
    df['RFS.time'] = np.maximum(rfs_time.values, 1)
    df['RFS'] = rfs_event.values
    
    valid = df[['RFS.time', 'RFS', 'netith']].dropna()
    valid = valid[valid['RFS.time'] > 0]
    print(f"  Analyzable: {len(valid)}, events: {int(valid['RFS'].sum())}")
    
    results = []
    for label, use_cov in [('NetITH only', False), ('NetITH + stage/grade/ER', True)]:
        try:
            cph = CoxPHFitter(penalizer=0.1)
            if use_cov:
                cov_cols = []
                for c in ['TUMOR_STAGE', 'AGE_AT_DIAGNOSIS', 'ER_STATUS']:
                    if c in df.columns:
                        if c == 'TUMOR_STAGE':
                            df['stage_num'] = pd.to_numeric(df[c], errors='coerce')
                            cov_cols.append('stage_num')
                        elif c == 'AGE_AT_DIAGNOSIS':
                            df['age_num'] = pd.to_numeric(df[c], errors='coerce')
                            cov_cols.append('age_num')
                        elif c == 'ER_STATUS':
                            df['er_pos'] = df[c].apply(lambda x: 1 if str(x).upper().startswith('POS') else 0)
                            cov_cols.append('er_pos')
                cols = ['RFS.time', 'RFS', 'netith'] + cov_cols
                formula = 'netith + ' + ' + '.join(cov_cols)
                sub = df[cols].dropna()
            else:
                sub = df[['RFS.time', 'RFS', 'netith']].dropna()
                formula = 'netith'
            
            sub = sub[sub['RFS.time'] > 0]
            cph.fit(sub, 'RFS.time', 'RFS', formula=formula)
            results.append({
                'model': label,
                'n': len(sub),
                'n_events': int(sub['RFS'].sum()),
                'hr_netith': float(np.exp(cph.params_['netith'])),
                'p_netith': float(cph.summary.loc['netith', 'p']),
            })
            sig = '***' if results[-1]['p_netith']<0.001 else '**' if results[-1]['p_netith']<0.01 else '*' if results[-1]['p_netith']<0.05 else 'ns'
            print(f"  {label}: HR={results[-1]['hr_netith']:.3f} p={results[-1]['p_netith']:.2e} {sig}")
        except Exception as e:
            print(f"  {label}: {e}")
    
    if results:
        pd.DataFrame(results).to_csv(OUTPUT_DIR / 'rfs_cox.csv', index=False)
    
    return results, valid


# ══════════════════════════════════════════════════════════════
# 2. Treatment-Stratified Survival
# ══════════════════════════════════════════════════════════════

def analyze_treatment(merged):
    print("\n" + "="*60)
    print("2. Treatment-Stratified Survival")
    print("="*60)
    
    # Parse OS
    os_time = pd.to_numeric(merged.get('OS_MONTHS', pd.Series([np.nan]*len(merged))), errors='coerce')
    os_status_raw = merged.get('OS_STATUS', pd.Series(['']*len(merged)))
    os_event = os_status_raw.apply(lambda x: 1 if 'DECEASED' in str(x).upper() else 0)
    
    df = merged.copy()
    df['OS.time'] = np.maximum(os_time.values, 1)
    df['OS'] = os_event.values
    
    treatments = {
        'CHEMOTHERAPY': 'Chemotherapy',
        'HORMONE_THERAPY': 'Hormone Therapy',
        'RADIO_THERAPY': 'Radio Therapy',
    }
    
    all_results = []
    
    for col, label in treatments.items():
        if col not in df.columns:
            continue
        
        print(f"\n  --- {label} ---")
        values = df[col].dropna().unique()
        print(f"  Values: {list(values)}")
        
        for val in values:
            sub = df[df[col] == val]
            sub = sub[['OS.time', 'OS', 'netith']].dropna()
            sub = sub[sub['OS.time'] > 0]
            if len(sub) < 50 or sub['OS'].sum() < 5:
                print(f"    {val}: n={len(sub)} (insufficient)")
                continue
            try:
                cph = CoxPHFitter(penalizer=0.1)
                cph.fit(sub, 'OS.time', 'OS', formula='netith')
                hr = float(np.exp(cph.params_['netith']))
                p = float(cph.summary.loc['netith', 'p'])
                all_results.append({
                    'treatment': label,
                    'group': str(val),
                    'n': len(sub),
                    'n_events': int(sub['OS'].sum()),
                    'hr_netith': hr,
                    'p_netith': p,
                })
                sig = '***' if p<0.001 else '**' if p<0.01 else '*' if p<0.05 else 'ns'
                print(f"    {val}: n={len(sub)}, events={int(sub['OS'].sum())}, HR={hr:.3f} p={p:.2e} {sig}")
            except Exception as e:
                print(f"    {val}: {e}")
        
        # Interaction test: NetITH × treatment
        values_list = sorted(df[col].dropna().unique())
        if len(values_list) == 2:
            v0, v1 = values_list
            sub0 = df[df[col] == v0][['OS.time', 'OS', 'netith']].dropna()
            sub1 = df[df[col] == v1][['OS.time', 'OS', 'netith']].dropna()
            sub0 = sub0[sub0['OS.time'] > 0]
            sub1 = sub1[sub1['OS.time'] > 0]
            if len(sub0) >= 30 and len(sub1) >= 30:
                m0 = sub0['netith'].median()
                m1 = sub1['netith'].median()
                _, p_diff = mannwhitneyu(sub0['netith'], sub1['netith'])
                print(f"    NetITH median: {str(v0)}={m0:.3f} vs {str(v1)}={m1:.3f}, MWU p={p_diff:.4f}")
    
    if all_results:
        pd.DataFrame(all_results).to_csv(OUTPUT_DIR / 'treatment_cox.csv', index=False)
    
    return all_results, df


# ══════════════════════════════════════════════════════════════
# 3. TMB/Genomic ITH vs NetITH Correlation
# ══════════════════════════════════════════════════════════════

def analyze_tmb_correlation(merged):
    print("\n" + "="*60)
    print("3. TMB / Genomic ITH vs NetITH Correlation")
    print("="*60)
    
    results = []
    
    for col in ['TMB_NONSYNONYMOUS', 'MUTATION_COUNT']:
        if col not in merged.columns:
            continue
        
        sub = merged[['netith', col]].dropna()
        tmb_vals = pd.to_numeric(sub[col], errors='coerce')
        sub[col] = tmb_vals
        sub = sub.dropna()
        
        if len(sub) < 50:
            continue
        
        rho, p = spearmanr(sub['netith'], sub[col])
        
        # Also try log-TMB
        sub['tmb_log'] = np.log2(sub[col].clip(lower=1))
        rho_log, p_log = spearmanr(sub['netith'], sub['tmb_log'])
        
        print(f"  {col}: n={len(sub)}")
        print(f"    Raw:     ρ={rho:.4f}, p={p:.4f}")
        print(f"    Log2:    ρ={rho_log:.4f}, p={p_log:.4f}")
        
        results.append({
            'metric': col,
            'n': len(sub),
            'spearman_raw': rho,
            'p_raw': p,
            'spearman_log2': rho_log,
            'p_log2': p_log,
        })
    
    # Also check NetITH across TMB tertiles
    if 'TMB_NONSYNONYMOUS' in merged.columns:
        sub = merged[['netith', 'TMB_NONSYNONYMOUS']].dropna()
        sub['TMB_NONSYNONYMOUS'] = pd.to_numeric(sub['TMB_NONSYNONYMOUS'], errors='coerce')
        sub = sub.dropna()
        if len(sub) >= 90:
            sub['tmb_tertile'] = pd.qcut(sub['TMB_NONSYNONYMOUS'], 3, labels=['Low','Mid','High'])
            for tert in ['Low', 'Mid', 'High']:
                vals = sub[sub['tmb_tertile'] == tert]['netith']
                print(f"  TMB {tert}: NetITH mean={vals.mean():.4f}, median={vals.median():.4f}, n={len(vals)}")
    
    if results:
        pd.DataFrame(results).to_csv(OUTPUT_DIR / 'tmb_correlation.csv', index=False)
    
    return results


# ══════════════════════════════════════════════════════════════
# 4. INTCLUST Integrative Cluster Analysis
# ══════════════════════════════════════════════════════════════

def analyze_intclust(merged):
    print("\n" + "="*60)
    print("4. INTCLUST Integrative Cluster Analysis")
    print("="*60)
    
    if 'INTCLUST' not in merged.columns:
        print("  INTCLUST not available")
        return None
    
    for cluster_col in ['INTCLUST', 'THREEGENE']:
        if cluster_col not in merged.columns:
            continue
        
        print(f"\n  --- {cluster_col} ---")
        clusters = merged[cluster_col].dropna().unique()
        print(f"  Clusters: {sorted(clusters)}")
        
        cluster_stats = []
        for cl in sorted(clusters):
            sub = merged[merged[cluster_col] == cl]
            vals = sub['netith'].dropna()
            cluster_stats.append({
                'cluster': cl,
                'n': len(vals),
                'netith_mean': vals.mean(),
                'netith_median': vals.median(),
                'netith_std': vals.std(),
            })
            print(f"    {cl}: n={len(vals)}, mean={vals.mean():.4f}, median={vals.median():.4f}")
        
        # ANOVA-like: Kruskal-Wallis
        from scipy.stats import kruskal
        groups = [merged[merged[cluster_col]==cl]['netith'].dropna().values 
                  for cl in sorted(clusters) 
                  if merged[merged[cluster_col]==cl]['netith'].notna().sum() >= 5]
        if len(groups) >= 2:
            h, p_kw = kruskal(*groups)
            print(f"  Kruskal-Wallis: H={h:.2f}, p={p_kw:.2e}")
        
        pd.DataFrame(cluster_stats).to_csv(OUTPUT_DIR / f'{cluster_col.lower()}_netith.csv', index=False)
    
    return cluster_stats


# ══════════════════════════════════════════════════════════════
# 8. PAM50 × NetITH Interaction Model
# ══════════════════════════════════════════════════════════════

def analyze_pam50_interaction(merged):
    print("\n" + "="*60)
    print("8. PAM50 × NetITH Interaction Model")
    print("="*60)
    
    os_time = pd.to_numeric(merged.get('OS_MONTHS', pd.Series([np.nan]*len(merged))), errors='coerce')
    os_event = merged.get('OS_STATUS', pd.Series(['']*len(merged))).apply(
        lambda x: 1 if 'DECEASED' in str(x).upper() else 0)
    
    df = merged.copy()
    df['OS.time'] = np.maximum(os_time.values, 1)
    df['OS'] = os_event.values
    
    # Also RFS
    rfs_time = pd.to_numeric(merged.get('RFS_MONTHS', pd.Series([np.nan]*len(merged))), errors='coerce')
    rfs_event = merged.get('RFS_STATUS', pd.Series(['']*len(merged))).apply(
        lambda x: 1 if str(x).startswith('1:') else 0)
    df['RFS.time'] = np.maximum(rfs_time.values, 1)
    df['RFS'] = rfs_event.values
    
    for pam_col in ['CLAUDIN_SUBTYPE', 'PAM50']:
        if pam_col not in df.columns or df[pam_col].nunique() < 3:
            continue
        
        print(f"\n  --- Stratifying by {pam_col} ---")
        
        # Get major subtypes (enough events)
        subtypes = []
        for st, sdf in df.groupby(pam_col):
            sub = sdf[['OS.time', 'OS', 'netith']].dropna()
            sub = sub[sub['OS.time'] > 0]
            if len(sub) >= 30 and sub['OS'].sum() >= 5:
                subtypes.append(st)
        
        print(f"  Analyzable subtypes: {subtypes}")
        
        # 1. NetITH-only within each subtype
        pam_results = []
        for st in subtypes:
            sub = df[df[pam_col] == st][['OS.time', 'OS', 'netith']].dropna()
            sub = sub[sub['OS.time'] > 0]
            try:
                cph = CoxPHFitter(penalizer=0.1)
                cph.fit(sub, 'OS.time', 'OS', formula='netith')
                pam_results.append({
                    'subtype': st,
                    'n': len(sub),
                    'n_events': int(sub['OS'].sum()),
                    'hr_netith': float(np.exp(cph.params_['netith'])),
                    'p_netith': float(cph.summary.loc['netith', 'p']),
                    'endpoint': 'OS',
                })
            except Exception as e:
                print(f"    {st} OS: {e}")
            
            # Also RFS
            sub_r = df[df[pam_col] == st][['RFS.time', 'RFS', 'netith']].dropna()
            sub_r = sub_r[sub_r['RFS.time'] > 0]
            if len(sub_r) >= 30 and sub_r['RFS'].sum() >= 5:
                try:
                    cph_r = CoxPHFitter(penalizer=0.1)
                    cph_r.fit(sub_r, 'RFS.time', 'RFS', formula='netith')
                    pam_results.append({
                        'subtype': st,
                        'n': len(sub_r),
                        'n_events': int(sub_r['RFS'].sum()),
                        'hr_netith': float(np.exp(cph_r.params_['netith'])),
                        'p_netith': float(cph_r.summary.loc['netith', 'p']),
                        'endpoint': 'RFS',
                    })
                except:
                    pass
        
        # 2. Interaction: NetITH × PAM50 (dummy-coded)
        print(f"\n  --- NetITH × {pam_col} interaction ---")
        # Pick reference level (largest subtype)
        subtype_sizes = {st: (df[df[pam_col]==st]['netith'].notna()).sum() for st in subtypes}
        ref = max(subtype_sizes, key=subtype_sizes.get)
        print(f"  Reference: {ref}")
        
        for endpoint in ['OS', 'RFS']:
            time_col = f'{endpoint}.time'
            sub = df[[time_col, endpoint, 'netith', pam_col]].dropna()
            sub = sub[sub[time_col] > 0]
            sub = sub[sub[pam_col].isin(subtypes)]
            
            if len(sub) < 100 or sub[endpoint].sum() < 20:
                continue
            
            # Dummy-code (replace hyphens and special chars for formula compatibility)
            subtype_map = {}
            for idx, st in enumerate(subtypes):
                if st != ref:
                    safe_name = f'st{idx}'  # safe alphanumeric name
                    sub[safe_name] = (sub[pam_col] == st).astype(int)
                    sub[f'nx{idx}'] = sub['netith'] * sub[safe_name]
                    subtype_map[st] = (safe_name, f'nx{idx}')
            
            interaction_terms = [v[1] for v in subtype_map.values()]
            main_terms = [v[0] for v in subtype_map.values()]
            formula = 'netith + ' + ' + '.join(main_terms + interaction_terms)
            
            try:
                cph = CoxPHFitter(penalizer=0.1)
                cph.fit(sub, time_col, endpoint, formula=formula)
                
                # Check interaction significance
                for st, (safe_name, nx_name) in subtype_map.items():
                    if nx_name in cph.summary.index:
                        p_int = float(cph.summary.loc[nx_name, 'p'])
                        sig = '*' if p_int < 0.05 else 'ns'
                        hr_int = float(np.exp(cph.summary.loc[nx_name, 'coef']))
                        print(f"    {ref}→{st} interaction ({endpoint}): HR={hr_int:.3f} p={p_int:.2e} {sig}")
            except Exception as e:
                print(f"    {endpoint} interaction: {e}")
        
        if pam_results:
            pd.DataFrame(pam_results).to_csv(OUTPUT_DIR / 'pam50_interaction.csv', index=False)
    
    return pam_results


# ══════════════════════════════════════════════════════════════
# Figure
# ══════════════════════════════════════════════════════════════

def make_figure(rfs_results, treatment_results, tmb_results, cluster_stats, pam_results, merged):
    print("\n" + "="*60)
    print("Generating extension figure...")
    print("="*60)
    
    fig = plt.figure(figsize=(24, 14))
    
    # --- A: RFS Forest Plot ---
    ax_a = fig.add_subplot(2, 4, 1)
    if rfs_results:
        for i, rr in enumerate(rfs_results):
            ax_a.errorbar(rr['hr_netith'], i, xerr=[[0.05], [0.05]], fmt='o',
                         color=['#e74c3c','#3498db'][i], capsize=4, markersize=12)
        ax_a.set_yticks(range(len(rfs_results)))
        ax_a.set_yticklabels([r['model'] for r in rfs_results], fontsize=9)
        ax_a.axvline(1, color='grey', linestyle='--', alpha=0.4)
        ax_a.set_xlabel('NetITH HR (RFS)')
        ax_a.set_title('(A) METABRIC RFS Validation', fontsize=10, fontweight='bold')
        for i, rr in enumerate(rfs_results):
            sig = '*' if rr['p_netith']<0.05 else 'ns'
            ax_a.text(rr['hr_netith']+0.03, i, f'HR={rr["hr_netith"]:.2f} {sig}', va='center', fontsize=7)
    
    # --- B: Treatment Forest Plot ---
    ax_b = fig.add_subplot(2, 4, 2)
    if treatment_results:
        tr_df = pd.DataFrame(treatment_results)
        tr_df = tr_df.sort_values('treatment')
        for i, (_, tr) in enumerate(tr_df.iterrows()):
            color = '#2ecc71' if tr['p_netith'] < 0.05 else '#95a5a6'
            ax_b.errorbar(tr['hr_netith'], i, xerr=[[0.05], [0.05]], fmt='o',
                         color=color, capsize=3, markersize=10)
        ax_b.set_yticks(range(len(tr_df)))
        ax_b.set_yticklabels([f"{r['treatment']} {r['group']}" for _, r in tr_df.iterrows()], fontsize=7)
        ax_b.axvline(1, color='grey', linestyle='--', alpha=0.4)
        ax_b.set_xlabel('NetITH HR (OS)')
        ax_b.set_title('(B) Treatment-Stratified', fontsize=10, fontweight='bold')
        sig_n = (tr_df['p_netith'] < 0.05).sum()
        ax_b.text(0.95, 0.95, f'{sig_n}/{len(tr_df)} sig', transform=ax_b.transAxes, 
                 ha='right', fontsize=8, va='top')
    
    # --- C: TMB vs NetITH Scatter ---
    ax_c = fig.add_subplot(2, 4, 3)
    if 'TMB_NONSYNONYMOUS' in merged.columns:
        sub = merged[['netith', 'TMB_NONSYNONYMOUS']].dropna().copy()
        sub['TMB_NONSYNONYMOUS'] = pd.to_numeric(sub['TMB_NONSYNONYMOUS'], errors='coerce')
        sub = sub.dropna()
        if len(sub) > 50:
            ax_c.scatter(sub['TMB_NONSYNONYMOUS'], sub['netith'], alpha=0.3, s=3, color='#8e44ad')
            rho, p = spearmanr(sub['netith'], sub['TMB_NONSYNONYMOUS'])
            ax_c.set_xlabel('TMB (nonsynonymous)')
            ax_c.set_ylabel('NetITH')
            ax_c.set_title(f'(C) TMB vs NetITH\nρ={rho:.3f}, p={p:.3f}', fontsize=10, fontweight='bold')
    
    # --- D: INTCLUST Boxplot ---
    ax_d = fig.add_subplot(2, 4, 4)
    if 'INTCLUST' in merged.columns:
        clusters = sorted(merged['INTCLUST'].dropna().unique())
        data_d = [merged[merged['INTCLUST']==c]['netith'].dropna().values for c in clusters]
        bp = ax_d.boxplot(data_d, labels=[str(c) for c in clusters], patch_artist=True, showfliers=False)
        for patch in bp['boxes']:
            patch.set_facecolor('#e91e63')
            patch.set_alpha(0.6)
        ax_d.set_xlabel('INTCLUST')
        ax_d.set_ylabel('NetITH')
        ax_d.set_title('(D) NetITH by INTCLUST', fontsize=10, fontweight='bold')
        ax_d.tick_params(axis='x', rotation=30, labelsize=7)
    
    # --- E: RFS KM by NetITH Tertile ---
    ax_e = fig.add_subplot(2, 4, 5)
    rfs_time = pd.to_numeric(merged.get('RFS_MONTHS', pd.Series([np.nan]*len(merged))), errors='coerce')
    rfs_event = merged.get('RFS_STATUS', pd.Series(['']*len(merged))).apply(
        lambda x: 1 if 'RECURRED' in str(x).upper() or 'RELAPSED' in str(x).upper() else 0)
    rfs_df = pd.DataFrame({
        'time': np.maximum(rfs_time.values, 1),
        'event': rfs_event.values,
        'netith': merged['netith'].values,
    }).dropna()
    rfs_df = rfs_df[rfs_df['time'] > 0]
    if len(rfs_df) > 100:
        try:
            rfs_df['tertile'] = pd.qcut(rfs_df['netith'], 3, labels=['Low','Mid','High'])
            kmf = KaplanMeierFitter()
            colors = ['#2ecc71','#f39c12','#e74c3c']
            for i, (label, group) in enumerate(rfs_df.groupby('tertile', observed=False)):
                kmf.fit(group['time'], group['event'], label=f'{label} (n={len(group)})')
                kmf.plot_survival_function(ax=ax_e, color=colors[i], linewidth=2)
            ax_e.set_xlabel('RFS (months)')
            ax_e.set_ylabel('Survival')
            ax_e.set_title('(E) RFS by NetITH Tertile', fontsize=10, fontweight='bold')
            ax_e.legend(fontsize=7)
        except:
            ax_e.text(0.5,0.5,'KM error',ha='center')
    
    # --- F: PAM50 Forest Plot ---
    ax_f = fig.add_subplot(2, 4, 6)
    if pam_results:
        pam_df = pd.DataFrame([r for r in pam_results if r['endpoint'] == 'OS'])
        if len(pam_df) > 0:
            pam_df = pam_df.sort_values('hr_netith')
            colors_f = ['#c0392b' if r['p_netith']<0.05 else '#95a5a6' for _, r in pam_df.iterrows()]
            ax_f.barh(range(len(pam_df)), pam_df['hr_netith'], color=colors_f, edgecolor='white')
            ax_f.set_yticks(range(len(pam_df)))
            ax_f.set_yticklabels([f"{r['subtype'][:12]} (n={r['n']})" for _, r in pam_df.iterrows()], fontsize=7)
            ax_f.axvline(1, color='grey', linestyle='--', alpha=0.4)
            ax_f.set_xlabel('NetITH HR (OS)')
            sig_n = (pam_df['p_netith']<0.05).sum()
            ax_f.set_title(f'(F) PAM50 Subtype HRs\n{sig_n}/{len(pam_df)} significant', fontsize=10, fontweight='bold')
    
    # --- G: NetITH distribution by treatment ---
    ax_g = fig.add_subplot(2, 4, 7)
    if 'CHEMOTHERAPY' in merged.columns:
        chemo = merged[['netith', 'CHEMOTHERAPY']].dropna()
        vals = [chemo[chemo['CHEMOTHERAPY']==v]['netith'].values for v in chemo['CHEMOTHERAPY'].unique()]
        labels = [str(v) for v in chemo['CHEMOTHERAPY'].unique()]
        bp = ax_g.boxplot(vals, labels=labels, patch_artist=True, showfliers=True)
        for patch in bp['boxes']:
            patch.set_facecolor('#3498db')
            patch.set_alpha(0.5)
        ax_g.set_ylabel('NetITH')
        ax_g.set_title('(G) NetITH by Chemotherapy', fontsize=10, fontweight='bold')
    
    # --- H: Summary Text ---
    ax_h = fig.add_subplot(2, 4, 8)
    ax_h.axis('off')
    
    lines = [
        "╔══════════════════════════════╗",
        "║  METABRIC DEEP EXTENSIONS   ║",
        "╚══════════════════════════════╝",
        "",
        "1. RFS Validation:",
    ]
    
    if rfs_results:
        r = rfs_results[0]
        sig = '*' if r['p_netith']<0.05 else 'ns'
        lines.append(f"   HR={r['hr_netith']:.3f} p={r['p_netith']:.2e} {sig}")
    
    lines.append("")
    lines.append("2. Treatment stratification:")
    if treatment_results:
        tr_df = pd.DataFrame(treatment_results)
        for _, tr in tr_df.iterrows():
            sig = '*' if tr['p_netith']<0.05 else ''
            lines.append(f"   {tr['treatment']} {tr['group']}: HR={tr['hr_netith']:.2f}{sig}")
    
    lines.append("")
    lines.append("3. TMB vs NetITH:")
    if tmb_results:
        tr = tmb_results[0]
        lines.append(f"   ρ={tr['spearman_raw']:.3f} p={tr['p_raw']:.3f}")
    
    lines.append("")
    lines.append("8. PAM50 interaction p-values:")
    os_time = pd.to_numeric(merged.get('OS_MONTHS', pd.Series([np.nan]*len(merged))), errors='coerce')
    lines.append(f"   See pam50_interaction.csv")
    
    ax_h.text(0.05, 0.95, '\n'.join(lines), transform=ax_h.transAxes,
              fontfamily='monospace', fontsize=6.5, va='top')
    
    fig.suptitle('METABRIC Extension Analyses: RFS, Treatment, TMB, INTCLUST, PAM50 Interaction\n'
                 'Breast Cancer — 2,509 Tumors — Illumina HT-12 v3 Microarray',
                 fontsize=13, fontweight='bold')
    
    pdf_path = FIG_DIR / 'metabric_extensions.pdf'
    fig.savefig(pdf_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"  [Figure] → {pdf_path}")


# ══════════════════════════════════════════════════════════════
# Main
# ══════════════════════════════════════════════════════════════

def main():
    print("="*60)
    print("METABRIC Extension Analyses")
    print("="*60)
    
    t0 = time.time()
    netith, clinical, merged = load_data()
    
    # 1. RFS
    rfs_results, rfs_valid = analyze_rfs(merged)
    
    # 2. Treatment
    treatment_results, merged_with_os = analyze_treatment(merged)
    
    # 3. TMB
    tmb_results = analyze_tmb_correlation(merged)
    
    # 4. INTCLUST
    cluster_stats = analyze_intclust(merged)
    
    # 8. PAM50 interaction
    pam_results = analyze_pam50_interaction(merged)
    
    # Figure
    make_figure(rfs_results, treatment_results, tmb_results, cluster_stats, pam_results, merged)
    
    elapsed = time.time() - t0
    print(f"\n{'='*60}")
    print(f"ALL EXTENSIONS COMPLETE ({elapsed:.0f}s)")
    print(f"Results: {OUTPUT_DIR}")


if __name__ == '__main__':
    main()
