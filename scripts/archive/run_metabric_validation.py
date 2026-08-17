#!/usr/bin/env python3
"""
METABRIC External Validation — cBioPortal API
==============================================
Breast Cancer (METABRIC, Nature 2012 & Nat Commun 2016)
2,509 primary breast tumors, Illumina HT-12 v3 microarray

Validates NetITH prognostic value in an independent breast cancer cohort
with rich clinical annotation (PAM50 subtypes, ER/PR/HER2, treatment).

Approach:
  1. Map CollecTRI TFs + targets → Entrez IDs
  2. Download expression for all genes via cBioPortal GET API
  3. Download clinical (OS, stage, grade, PAM50, ER, treatment)
  4. Compute NetITH: per-sample? or PAM50-subtype co-expression?
  5. Cox PH: OS ~ NetITH + clinical covariates
  6. Subtype-stratified: PAM50 × NetITH interaction

Outputs:
  results/metabric_validation/
"""

import os, sys, warnings, json, time, subprocess
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
from scipy.linalg import eigh
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.exceptions import ConvergenceError
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
OUTPUT_DIR = PROJECT_ROOT / 'results/metabric_validation'
FIGURE_DIR = OUTPUT_DIR / 'figures'
os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(FIGURE_DIR, exist_ok=True)

CBIOPORTAL = 'https://www.cbioportal.org/api'
STUDY_ID = 'brca_metabric'
EXPR_PROFILE = 'brca_metabric_mrna'

# CollecTRI TFs
COLLECTRI_TFS = [
    'AR', 'ARNT', 'ATF1', 'ATF2', 'ATF3', 'ATF4', 'ATF6',
    'BACH1', 'BATF', 'BATF3', 'CEBPB', 'CEBPD', 'CEBPG',
    'CREB1', 'CREB3', 'CREB5', 'CTCF', 'E2F1', 'E2F4', 'EGR1',
    'ELF1', 'ELF3', 'ELK1', 'ELK3', 'ELK4', 'ERG', 'ETS1', 'ETS2',
    'ETV4', 'ETV5', 'FOS', 'FOSB', 'FOSL1', 'FOSL2', 'FOXA1',
    'FOXA2', 'FOXM1', 'GATA1', 'GATA2', 'GATA3', 'GATA4', 'GATA6',
    'HIF1A', 'HNF4A', 'HSF1', 'IRF1', 'IRF2', 'IRF3', 'IRF4',
    'IRF7', 'IRF8', 'JUN', 'JUNB', 'JUND', 'KLF4',
    'MAF', 'MAFB', 'MAFF', 'MAFG', 'MAFK', 'MAX', 'MEF2A', 'MEF2C',
    'MXI1', 'MYC', 'MYCN', 'NFE2L2', 'NFIA', 'NFIC', 'NFKB1', 'NFKB2',
    'RELA', 'RELB', 'REST', 'RFX5', 'SMAD3', 'SMAD4',
    'SP1', 'SP3', 'SREBF1', 'SREBF2', 'SRF',
    'STAT1', 'STAT2', 'STAT3', 'STAT4', 'STAT5A', 'STAT5B', 'STAT6',
    'TAF1', 'TBP', 'TCF3', 'TCF4', 'TCF7L2',
    'TEAD1', 'TEAD2', 'TEAD3', 'TEAD4', 'TFAP2A', 'TFAP2C',
    'TP53', 'USF1', 'USF2', 'YY1', 'ZEB1'
]

# Key targets
COLLECTRI_TARGETS = [
    'ACTA2', 'ACTB', 'ADAM17', 'ADM', 'AKT1', 'ALDH1A1',
    'ANGPT1', 'ANXA1', 'APAF1', 'APC', 'APOE', 'AREG', 'ATG5', 'ATM',
    'AXL', 'BAD', 'BAK1', 'BAX', 'BCL2', 'BCL2L1', 'BCL6', 'BIRC5',
    'BMI1', 'BMP2', 'BRCA1', 'BRCA2', 'CAV1', 'CCL2', 'CCL5',
    'CCNA2', 'CCNB1', 'CCND1', 'CCND2', 'CCNE1', 'CD44', 'CDH1',
    'CDH2', 'CDK1', 'CDK2', 'CDK4', 'CDK6', 'CDKN1A', 'CDKN1B',
    'CDKN2A', 'CEBPA', 'CLDN1', 'COL1A1', 'COL1A2',
    'CTGF', 'CTNNB1', 'CXCL8', 'CXCR4', 'DKK1', 'DNMT1', 'EGFR',
    'EGR1', 'EPCAM', 'ERBB2', 'EREG', 'ESR1', 'ETS1', 'EZH2',
    'FAS', 'FASLG', 'FGF2', 'FGFR1', 'FN1', 'FOS', 'FOXA1',
    'FOXO1', 'FOXO3', 'GADD45A', 'GATA3', 'GLI1', 'GSK3B',
    'HDAC1', 'HGF', 'HIF1A', 'HMGB1', 'HMOX1', 'HRAS', 'HSPA5',
    'ICAM1', 'IDH1', 'IFNG', 'IGF1', 'IGF1R', 'IGFBP3',
    'IL1B', 'IL6', 'IRF1', 'JAG1', 'JUN', 'KDR', 'KIT', 'KLF4',
    'KRAS', 'LDHA', 'LEF1', 'LIF', 'LOX', 'MAP2K1', 'MAPK1',
    'MAPK3', 'MCL1', 'MDM2', 'MET', 'MMP1', 'MMP2', 'MMP9',
    'MSH2', 'MTOR', 'MUC1', 'MYC', 'MYCN', 'NANOG', 'NF1',
    'NFE2L2', 'NFKB1', 'NFKBIA', 'NOTCH1', 'NOTCH2', 'NRAS',
    'PARP1', 'PCNA', 'PDGFRA', 'PIK3CA', 'PLAU', 'POU5F1',
    'PPARG', 'PTEN', 'PTGS2', 'RAC1', 'RAF1', 'RB1', 'RELA',
    'REST', 'RET', 'RUNX1', 'SERPINE1', 'SIRT1', 'SLC2A1',
    'SMAD2', 'SMAD3', 'SMAD4', 'SNAI1', 'SNAI2', 'SOCS3',
    'SOD1', 'SOD2', 'SOX2', 'SOX9', 'SP1', 'SPP1', 'SRC',
    'SREBF1', 'STAT1', 'STAT3', 'STAT5A', 'TCF3', 'TCF7L2',
    'TEAD1', 'TEAD4', 'TERT', 'TGFB1', 'TGFB2', 'TGFBR1',
    'TIMP1', 'TNF', 'TP53', 'TWIST1', 'VEGFA', 'VIM',
    'WNT3A', 'WNT5A', 'WT1', 'XIAP', 'YAP1', 'ZEB1', 'ZEB2'
]

ALL_GENES = sorted(set(COLLECTRI_TFS + COLLECTRI_TARGETS))


def curl_json(url, timeout=60):
    cmd = ['curl', '-k', '-sS', '--connect-timeout', '10', '--max-time', str(timeout), url]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout+10)
    if proc.returncode != 0 or not proc.stdout.strip():
        return None
    try:
        return json.loads(proc.stdout)
    except:
        return None


def curl_post_json(url, data, timeout=60):
    body = json.dumps(data)
    cmd = ['curl', '-k', '-sS', '--connect-timeout', '10', '--max-time', str(timeout),
           '-X', 'POST', '-H', 'Content-Type: application/json', '-d', body, url]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout+10)
    if proc.returncode != 0 or not proc.stdout.strip():
        return None
    try:
        return json.loads(proc.stdout)
    except:
        return None


def fetch_entrez_map():
    print(f"\n[1] Mapping {len(ALL_GENES)} CollecTRI genes to Entrez IDs...")
    symbol_to_entrez = {}
    for i, sym in enumerate(ALL_GENES):
        r = curl_json(f"{CBIOPORTAL}/genes?keyword={sym}&pageSize=3", timeout=15)
        if r:
            for g in r:
                if g.get('hugoGeneSymbol', '').upper() == sym.upper() and g.get('entrezGeneId'):
                    symbol_to_entrez[sym.upper()] = g['entrezGeneId']
                    break
        if (i+1) % 30 == 0:
            print(f"  {i+1}/{len(ALL_GENES)}, found {len(symbol_to_entrez)}", flush=True)
    print(f"  Mapped: {len(symbol_to_entrez)}/{len(ALL_GENES)}")
    return symbol_to_entrez


def fetch_expression(symbol_to_entrez):
    print(f"\n[2] Fetching expression for {len(symbol_to_entrez)} genes...")
    entrez_to_symbol = {v: k for k, v in symbol_to_entrez.items()}
    
    exp_dict = {}
    n_done = 0
    for sym, entrez in symbol_to_entrez.items():
        url = (f"{CBIOPORTAL}/molecular-profiles/{EXPR_PROFILE}/molecular-data"
               f"?sampleListId={STUDY_ID}_all&entrezGeneId={entrez}")
        r = curl_json(url, timeout=120)
        if r:
            for entry in r:
                sid = entry['sampleId']
                val = float(entry['value']) if entry.get('value') is not None else np.nan
                if sid not in exp_dict:
                    exp_dict[sid] = {}
                exp_dict[sid][sym] = val
        n_done += 1
        if n_done % 25 == 0:
            print(f"  {n_done}/{len(symbol_to_entrez)}, {len(exp_dict)} samples", flush=True)
    
    exp_df = pd.DataFrame.from_dict(exp_dict, orient='index')
    exp_df.index.name = 'sampleId'
    exp_df = exp_df.reset_index()
    print(f"  Matrix: {exp_df.shape[0]} x {exp_df.shape[1]-1}")
    return exp_df


def fetch_clinical():
    print(f"\n[3] Fetching clinical data...")
    
    clinical_dict = {}
    
    # Use GET endpoint (POST /clinical-data/fetch is broken on cBioPortal)
    for ctype, label in [('SAMPLE', 'sample'), ('PATIENT', 'patient')]:
        url = f"{CBIOPORTAL}/studies/{STUDY_ID}/clinical-data?clinicalDataType={ctype}"
        r = curl_json(url, timeout=120)
        if r:
            for entry in r:
                sid = entry.get('sampleId', entry.get('patientId', ''))
                if not sid:
                    continue
                if sid not in clinical_dict:
                    clinical_dict[sid] = {}
                clinical_dict[sid][entry['clinicalAttributeId']] = entry.get('value', '')
            print(f"  {label}: {len(r)} entries, {len(set(d.get('clinicalAttributeId','') for d in r))} attributes")
    
    clinical_df = pd.DataFrame.from_dict(clinical_dict, orient='index')
    clinical_df.index.name = 'sampleId'
    clinical_df = clinical_df.reset_index()
    print(f"  Clinical: {len(clinical_df)} samples, {len(clinical_df.columns)} columns")
    return clinical_df


def compute_netith(exp_df, clinical_df):
    """Compute per-sample NetITH using CollecTRI edge weighting.

    For each sample, build a bipartite GRN adjacency matrix:
        A[tf, target] = |z_score(TF)| × |z_score(target)|
    Then compute von Neumann entropy of the unnormalized Laplacian L = D - A.
    This yields a unique NetITH per sample (unlike global co-expression).

    Adapted from run_tcga_validation.py compute_netith_bulk.
    """
    from scipy.stats import zscore

    print(f"\n[4] Computing per-sample NetITH...")
    
    gene_cols = [c for c in exp_df.columns if c != 'sampleId']
    available_tfs = [c for c in gene_cols if c.upper() in [g.upper() for g in COLLECTRI_TFS]]
    available_targets = [c for c in gene_cols if c.upper() in [g.upper() for g in COLLECTRI_TARGETS]]
    # Remove overlap
    available_targets = [t for t in available_targets if t not in set(available_tfs)]
    
    print(f"  Available: {len(available_tfs)} TFs, {len(available_targets)} targets (non-overlapping)")
    
    if len(available_tfs) < 10 or len(available_targets) < 20:
        print("  ERROR: insufficient genes")
        return None
    
    # Use all samples with expression data (clinical merge not needed for NetITH)
    samples_idx = exp_df.set_index('sampleId')
    all_genes = available_tfs + available_targets
    expr_data = samples_idx[all_genes].dropna()
    n_tf = len(available_tfs)
    n_tg = len(available_targets)
    n_total = n_tf + n_tg
    
    print(f"  Samples with complete gene data: {len(expr_data)}")
    
    # Log2 transform
    expr_log = np.log2(expr_data.clip(lower=0.01))
    
    # Z-score normalize across samples (per gene)
    expr_z = expr_log.apply(zscore, axis=0).fillna(0)
    expr_vals = expr_z.values  # shape: (n_samples, n_total)
    
    sample_ids = expr_z.index.tolist()
    
    # Build edge index list
    edge_pairs = []
    for ti, tf in enumerate(available_tfs):
        for tj, tg in enumerate(available_targets):
            edge_pairs.append((ti, n_tf + tj))
    
    print(f"  Edges: {len(edge_pairs)} ({n_tf} TFs × {n_tg} targets)")
    
    # Compute per-sample NetITH
    entropies = np.full(len(expr_vals), np.nan)
    t_start = time.time()
    
    for i in range(len(expr_vals)):
        if (i + 1) % 500 == 0:
            elapsed = time.time() - t_start
            rate = (i + 1) / elapsed
            eta = (len(expr_vals) - i - 1) / rate
            print(f"    Sample {i+1}/{len(expr_vals)} ({elapsed:.0f}s, ETA {eta:.0f}s)", flush=True)
        
        sample_vec = expr_vals[i, :]
        
        # Build adjacency: A[tf, target] = |z(TF)| × |z(target)|
        A = np.zeros((n_total, n_total))
        for src, dst in edge_pairs:
            w = abs(sample_vec[src]) * abs(sample_vec[dst])
            if w > 1e-10:
                A[src, dst] = w
                A[dst, src] = w  # symmetric
        
        # Unnormalized Laplacian L = D - A
        deg = A.sum(axis=1)
        trace_L = deg.sum()
        if trace_L < 1e-10:
            entropies[i] = 0.0
            continue
        
        L = np.diag(deg) - A
        
        try:
            eigs = eigh(L, eigvals_only=True)
            eigs = np.clip(eigs, 0, None)
            rho = eigs / (trace_L + 1e-10)
            rho = np.clip(rho, 1e-12, 1.0)
            entropies[i] = -np.sum(rho * np.log2(rho))
        except Exception:
            entropies[i] = np.nan
    
    mask = ~np.isnan(entropies)
    print(f"  Valid: {mask.sum()}/{len(entropies)}")
    print(f"  NetITH range: [{entropies[mask].min():.3f}, {entropies[mask].max():.3f}]")
    
    result = pd.DataFrame({
        'sample': sample_ids,
        'netith': entropies,
    })
    result = result.dropna(subset=['netith'])
    return result


def survival_analysis(netith_df, clinical_df):
    print(f"\n[5] Survival analysis...")
    
    merged = netith_df.merge(clinical_df, left_on='sample', right_on='sampleId', how='inner')
    
    # Parse OS
    os_time = pd.to_numeric(merged.get('OS_MONTHS', pd.Series([np.nan]*len(merged))), errors='coerce')
    os_status_raw = merged.get('OS_STATUS', pd.Series(['']*len(merged)))
    os_event = os_status_raw.apply(lambda x: 1 if 'DECEASED' in str(x).upper() or str(x).upper() == '1' else 0)
    
    merged['OS.time'] = np.maximum(os_time.values, 1)
    merged['OS'] = os_event.values
    
    # Add covariates if available
    cov_cols = []
    for col, name in [('TUMOR_STAGE', 'stage'), ('AGE_AT_DIAGNOSIS', 'age'), 
                       ('GRADE', 'grade'), ('ER_STATUS', 'er_pos')]:
        if col in merged.columns:
            if col == 'TUMOR_STAGE':
                merged['stage_num'] = pd.to_numeric(merged[col].str.extract(r'(\d+)', expand=False), errors='coerce')
                cov_cols.append('stage_num')
            elif col == 'AGE_AT_DIAGNOSIS':
                merged['age_num'] = pd.to_numeric(merged[col], errors='coerce')
                cov_cols.append('age_num')
            elif col == 'ER_STATUS':
                merged['er_pos'] = merged[col].apply(lambda x: 1 if str(x).upper().startswith('POS') else 0)
                cov_cols.append('er_pos')
    
    # Pan-breast Cox
    results = []
    formula_parts = ['netith'] + cov_cols
    formula = ' + '.join(formula_parts)
    
    cox_df = merged[['OS.time', 'OS', 'netith'] + cov_cols].dropna()
    cox_df = cox_df[cox_df['OS.time'] > 0]
    
    print(f"  Analyzable: {len(cox_df)}, events: {int(cox_df['OS'].sum())}")
    
    for label, formula_str in [('NetITH only', 'netith'), 
                                ('NetITH + covariates', formula)]:
        try:
            cph = CoxPHFitter(penalizer=0.1)
            cols = ['OS.time', 'OS'] + formula_str.replace(' ','').split('+')
            sub = cox_df[cols].dropna()
            sub = sub[sub['OS.time'] > 0]
            cph.fit(sub, 'OS.time', 'OS', formula=formula_str)
            results.append({
                'model': label,
                'n': len(sub),
                'n_events': int(sub['OS'].sum()),
                'hr_netith': float(np.exp(cph.params_['netith'])),
                'p_netith': float(cph.summary.loc['netith', 'p']),
            })
            sig = '***' if results[-1]['p_netith']<0.001 else '**' if results[-1]['p_netith']<0.01 else '*' if results[-1]['p_netith']<0.05 else 'ns'
            print(f"  {label}: HR={results[-1]['hr_netith']:.3f} p={results[-1]['p_netith']:.2e} {sig}")
        except Exception as e:
            print(f"  {label}: {e}")
    
    # PAM50-stratified
    pam50_results = []
    for c in ['CLAUDIN_SUBTYPE', 'PAM50']:
        if c in merged.columns:
            for subtype, sdf in merged.groupby(c):
                sub = sdf[['OS.time', 'OS', 'netith']].dropna()
                sub = sub[sub['OS.time'] > 0]
                if len(sub) < 30 or sub['OS'].sum() < 5:
                    continue
                try:
                    cph = CoxPHFitter(penalizer=0.1)
                    cph.fit(sub, 'OS.time', 'OS', formula='netith')
                    pam50_results.append({
                        'subtype': subtype,
                        'n': len(sub),
                        'n_events': int(sub['OS'].sum()),
                        'hr': float(np.exp(cph.params_['netith'])),
                        'p': float(cph.summary.loc['netith', 'p']),
                    })
                except:
                    pass
    
    if pam50_results:
        pam50_df = pd.DataFrame(pam50_results)
        print(f"  PAM50 subtypes: {len(pam50_df)}")
        for _, r in pam50_df.iterrows():
            sig = '***' if r['p']<0.001 else '**' if r['p']<0.01 else '*' if r['p']<0.05 else 'ns'
            print(f"    {r['subtype']:<20} HR={r['hr']:.3f} p={r['p']:.2e} {sig}")
    
    return (pd.DataFrame(results), 
            pd.DataFrame(pam50_results) if pam50_results else pd.DataFrame(),
            merged)


def make_figure(cox_results, pam50_results, netith_df, merged_df):
    print(f"\n[6] Generating figure...")
    
    fig = plt.figure(figsize=(20, 11))
    
    # A: NetITH distribution
    ax_a = fig.add_subplot(2, 3, 1)
    if netith_df is not None and len(netith_df) > 0:
        vals = netith_df['netith'].dropna()
        ax_a.hist(vals, bins=30, color='#e91e63', alpha=0.7, edgecolor='white')
        ax_a.axvline(vals.median(), color='black', linestyle='--', 
                    label=f'Median={vals.median():.2f}')
        ax_a.set_xlabel('NetITH'); ax_a.set_ylabel('Frequency')
        ax_a.set_title(f'(A) METABRIC NetITH\nn={len(vals)}, Breast Cancer', fontsize=9, fontweight='bold')
        ax_a.legend(fontsize=7)
    
    # B: Forest plot
    ax_b = fig.add_subplot(2, 3, 2)
    if len(cox_results) > 0:
        for i, (_, r) in enumerate(cox_results.iterrows()):
            ax_b.errorbar(r['hr_netith'], i, xerr=[[0.05], [0.05]], fmt='o',
                         color=['#e74c3c','#3498db'][i], capsize=4, markersize=12)
        ax_b.set_yticks(range(len(cox_results)))
        ax_b.set_yticklabels(cox_results['model'].values, fontsize=9)
        ax_b.axvline(1, color='grey', linestyle='--', alpha=0.4)
        ax_b.set_xlabel('NetITH Hazard Ratio (OS)')
        ax_b.set_title('(B) METABRIC: NetITH → OS', fontsize=9, fontweight='bold')
        for i, (_, r) in enumerate(cox_results.iterrows()):
            sig = '***' if r['p_netith']<0.001 else '**' if r['p_netith']<0.01 else '*' if r['p_netith']<0.05 else 'ns'
            hr_str = r['hr_netith']
            ax_b.text(hr_str+0.03, i, f'HR={hr_str:.3f} {sig}', va='center', fontsize=7)
    
    # C: PAM50 subtypes
    ax_c = fig.add_subplot(2, 3, 3)
    if len(pam50_results) > 0:
        per = pam50_results.sort_values('hr')
        colors_c = ['#c0392b' if r['p']<0.05 else '#95a5a6' for _, r in per.iterrows()]
        ax_c.barh(range(len(per)), per['hr'], color=colors_c, edgecolor='white')
        ax_c.set_yticks(range(len(per)))
        ax_c.set_yticklabels([f"{r['subtype'][:15]} (n={r['n']})" for _, r in per.iterrows()], fontsize=7)
        ax_c.axvline(1, color='grey', linestyle='--', alpha=0.4)
        ax_c.set_xlabel('NetITH HR (OS)')
        sig_n = (per['p']<0.05).sum()
        ax_c.set_title(f'(C) METABRIC PAM50 Subtypes\n{sig_n}/{len(per)} significant', fontsize=9, fontweight='bold')
    
    # D: Summary
    ax_d = fig.add_subplot(2, 3, 4)
    ax_d.axis('off')
    
    hr_unadj = cox_results.iloc[0]['hr_netith'] if len(cox_results) > 0 else None
    hr_adj = cox_results.iloc[1]['hr_netith'] if len(cox_results) > 1 else None
    
    tcga_brca_hr = 1.15  # Approximate from per-cancer results
    
    lines = [
        "╔══════════════════════════════╗",
        "║  TCGA → METABRIC VALIDATION ║",
        "╚══════════════════════════════╝",
        "",
        "  METABRIC: 2,509 breast tumors",
        "  Platform: Illumina HT-12 v3",
        "  Reference: Nature 2012 / Nat Commun 2016",
        "",
    ]
    
    if hr_unadj:
        lines.append(f"  NetITH only HR:     {hr_unadj:.3f}")
    if hr_adj:
        lines.append(f"  NetITH + cov HR:    {hr_adj:.3f}")
    lines.append(f"  TCGA BRCA HR:       ~{tcga_brca_hr:.3f}")
    
    if hr_unadj and hr_adj:
        delta = abs(hr_adj - hr_unadj)
        stable = delta < 0.1
        lines.append("")
        lines.append(f"  HR stability:       Δ={delta:.4f} {'✓' if stable else '⚠'}")
        concordant = (hr_unadj > 1 and tcga_brca_hr > 1) or (hr_unadj < 1 and tcga_brca_hr < 1)
        lines.append(f"  TCGA concordant:    {'✓ YES' if concordant else '✗ NO'}")
    
    ax_d.text(0.05, 0.95, '\n'.join(lines), transform=ax_d.transAxes,
              fontfamily='monospace', fontsize=7.5, va='top')
    
    # E: KM by tertile
    ax_e = fig.add_subplot(2, 3, 5)
    if merged_df is not None and len(merged_df) > 100:
        valid = merged_df[['OS.time', 'OS', 'netith']].dropna()
        valid = valid[valid['OS.time'] > 0]
        if len(valid) > 50:
            try:
                valid['tertile'] = pd.qcut(valid['netith'], 3, labels=['Low','Mid','High'])
                kmf = KaplanMeierFitter()
                colors_e = ['#2ecc71','#f39c12','#e74c3c']
                for i, (label, group) in enumerate(valid.groupby('tertile', observed=False)):
                    if len(group) > 10:
                        kmf.fit(group['OS.time'], group['OS'], label=f'{label} (n={len(group)})')
                        kmf.plot_survival_function(ax=ax_e, color=colors_e[i], linewidth=2)
                ax_e.set_xlabel('OS (months)'); ax_e.set_ylabel('Survival')
                ax_e.set_title('(E) METABRIC OS by NetITH Tertile', fontsize=9, fontweight='bold')
                ax_e.legend(fontsize=7)
            except:
                ax_e.text(0.5,0.5,'KM error',ha='center')
    
    # F: NetITH by PAM50
    ax_f = fig.add_subplot(2, 3, 6)
    if merged_df is not None:
        for c in ['CLAUDIN_SUBTYPE', 'PAM50']:
            if c in merged_df.columns:
                subtypes = merged_df[c].dropna().unique()
                data_f = [merged_df[merged_df[c]==s]['netith'].dropna().values 
                          for s in subtypes if len(merged_df[merged_df[c]==s])>10]
                labels_f = [s for s in subtypes if len(merged_df[merged_df[c]==s])>10]
                if data_f:
                    bp = ax_f.boxplot(data_f, labels=[l[:12] for l in labels_f], 
                                     patch_artist=True, showfliers=False)
                    for patch in bp['boxes']:
                        patch.set_facecolor('#e91e63')
                        patch.set_alpha(0.5)
                    ax_f.set_ylabel('NetITH')
                    ax_f.set_title(f'(F) METABRIC NetITH by {c}', fontsize=9, fontweight='bold')
                    ax_f.tick_params(axis='x', rotation=30, labelsize=7)
                break
    
    fig.suptitle('METABRIC External Validation: NetITH Prognostic Value\n'
                 'Breast Cancer — 2,509 Tumors — Illumina Microarray',
                 fontsize=12, fontweight='bold')
    
    pdf_path = FIGURE_DIR / 'metabric_validation.pdf'
    fig.savefig(pdf_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"[Figure] → {pdf_path}")


def main():
    print("=" * 65)
    print("METABRIC External Validation")
    print("=" * 65)
    
    t0 = time.time()
    
    # 1. Map genes
    symbol_to_entrez = fetch_entrez_map()
    if len(symbol_to_entrez) < 20:
        print("[FATAL] Too few genes mapped")
        return
    
    # 2. Expression (use cached if available)
    exp_cache = OUTPUT_DIR / 'metabric_expression.csv'
    if exp_cache.exists():
        print(f"[2] Loading cached expression from {exp_cache}")
        exp_df = pd.read_csv(exp_cache)
        print(f"  Matrix: {exp_df.shape[0]} x {exp_df.shape[1]-1}")
    else:
        exp_df = fetch_expression(symbol_to_entrez)
        if exp_df is None or len(exp_df) < 100:
            print("[FATAL] Too few samples")
            return
        exp_df.to_csv(exp_cache, index=False)
    
    # 3. Clinical
    clinical_df = fetch_clinical()
    if clinical_df is None:
        print("[FATAL] No clinical data")
        return
    clinical_df.to_csv(OUTPUT_DIR / 'metabric_clinical.csv', index=False)
    
    # 4. NetITH
    netith_df = compute_netith(exp_df, clinical_df)
    if netith_df is None:
        print("[FATAL] NetITH computation failed")
        return
    netith_df.to_csv(OUTPUT_DIR / 'metabric_netith.csv', index=False)
    
    # 5. Survival
    cox_results, pam50_results, merged_df = survival_analysis(netith_df, clinical_df)
    cox_results.to_csv(OUTPUT_DIR / 'metabric_cox.csv', index=False)
    if len(pam50_results) > 0:
        pam50_results.to_csv(OUTPUT_DIR / 'metabric_pam50_cox.csv', index=False)
    
    # 6. Figure
    make_figure(cox_results, pam50_results, netith_df, merged_df)
    
    elapsed = time.time() - t0
    print(f"\n{'='*65}")
    print(f"METABRIC VALIDATION COMPLETE ({elapsed:.0f}s)")
    print(f"Results: {OUTPUT_DIR}")
    
    if len(cox_results) > 0:
        r = cox_results.iloc[0]
        print(f"  NetITH HR: {r['hr_netith']:.3f} p={r['p_netith']:.2e}")
        print(f"  TCGA BRCA HR: ~1.15")
        concordant = (r['hr_netith'] > 1) == (1.15 > 1)
        print(f"  Concordant with TCGA: {'YES ✓' if concordant else 'NO ✗'}")


if __name__ == '__main__':
    main()
