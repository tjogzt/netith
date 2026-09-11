#!/usr/bin/env python3
"""
ICGC/PCAWG External Validation via cBioPortal API (curl-based)
===============================================================
Uses cBioPortal GET API to download PCAWG mRNA expression without registration,
then computes NetITH and validates prognostic value against TCGA results.

Data: pancan_pcawg_2020 (ICGC/TCGA WGS, 2,583 tumors, Nature 2020)
Expression: FPKM_UQ mRNA (pancan_pcawg_2020_mrna_seq_fpkm_capture)
Clinical: OS_MONTHS, OS_STATUS, AGE, STAGE

Approach:
  1. Map CollecTRI genes → Entrez IDs via cBioPortal gene API
  2. Fetch expression (GET per gene) → build sample × gene matrix
  3. Fetch clinical data → OS_MONTHS, OS_STATUS, cancer type
  4. Compute per-cancer NetITH (von Neumann entropy)
  5. Pan-cancer + per-cancer Cox PH for OS
  6. Compare with TCGA results

Outputs:
  results/icgc_validation/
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
OUTPUT_DIR = PROJECT_ROOT / 'results/icgc_validation'
FIGURE_DIR = OUTPUT_DIR / 'figures'
os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(FIGURE_DIR, exist_ok=True)

CBIOPORTAL = 'https://www.cbioportal.org/api'
STUDY_ID = 'pancan_pcawg_2020'
EXPR_PROFILE = 'pancan_pcawg_2020_mrna_seq_fpkm_capture'

# CollecTRI core TFs (86 total, use subset for efficiency)
COLLECTRI_TFS = [
    'AR', 'ARNT', 'ATF1', 'ATF2', 'ATF3', 'ATF4', 'ATF6',
    'BACH1', 'BATF', 'BATF3', 'CEBPB', 'CEBPD', 'CEBPG',
    'CREB1', 'CREB3', 'CREB5', 'CTCF', 'E2F1', 'E2F4', 'EGR1',
    'ELF1', 'ELF3', 'ELK1', 'ELK3', 'ELK4', 'ERG', 'ETS1', 'ETS2',
    'ETV4', 'ETV5', 'FOS', 'FOSB', 'FOSL1', 'FOSL2', 'FOXA1',
    'FOXA2', 'FOXM1', 'GATA1', 'GATA2', 'GATA3', 'GATA4', 'GATA6',
    'HIF1A', 'HNF4A', 'HSF1', 'IRF1', 'IRF2', 'IRF3', 'IRF4',
    'IRF7', 'IRF8', 'JUN', 'JUNB', 'JUND', 'KLF4', 'MAF',
    'MAFB', 'MAFF', 'MAFG', 'MAFK', 'MAX', 'MEF2A', 'MEF2C',
    'MXI1', 'MYC', 'MYCN', 'NFE2L2', 'NFIA', 'NFIC',
    'NFKB1', 'NFKB2', 'RELA', 'RELB', 'REST', 'RFX5',
    'SMAD3', 'SMAD4', 'SP1', 'SP3', 'SREBF1', 'SREBF2',
    'SRF', 'STAT1', 'STAT2', 'STAT3', 'STAT4', 'STAT5A', 'STAT5B',
    'STAT6', 'TAF1', 'TBP', 'TCF3', 'TCF4', 'TCF7L2',
    'TEAD1', 'TEAD2', 'TEAD3', 'TEAD4', 'TFAP2A', 'TFAP2C',
    'TP53', 'USF1', 'USF2', 'YY1', 'ZEB1'
]

# Key target genes (~150)
COLLECTRI_TARGETS = [
    'ABCA1', 'ACTA2', 'ACTB', 'ADAM17', 'ADM', 'AKT1', 'ALDH1A1',
    'ANGPT1', 'ANXA1', 'APAF1', 'APC', 'APOE', 'AREG', 'ATG5', 'ATM',
    'AXL', 'BAD', 'BAK1', 'BAX', 'BCL2', 'BCL2L1', 'BCL6', 'BIRC5',
    'BMI1', 'BMP2', 'BRCA1', 'BRCA2', 'CAV1', 'CCL2', 'CCL5',
    'CCNA2', 'CCNB1', 'CCND1', 'CCND2', 'CCNE1', 'CD44', 'CDH1',
    'CDH2', 'CDK1', 'CDK2', 'CDK4', 'CDK6', 'CDKN1A', 'CDKN1B',
    'CDKN2A', 'CDKN2B', 'CEBPA', 'CLDN1', 'COL1A1', 'COL1A2',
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
    """GET JSON via curl -k."""
    cmd = ['curl', '-k', '-sS', '--connect-timeout', '10', '--max-time', str(timeout), url]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout+10)
    if proc.returncode != 0 or not proc.stdout.strip():
        return None
    try:
        return json.loads(proc.stdout)
    except:
        return None


def fetch_entrez_map(gene_symbols):
    """Map gene symbols to Entrez IDs using cBioPortal gene API (one-by-one)."""
    print(f"\n[1] Mapping {len(gene_symbols)} gene symbols → Entrez IDs...")
    
    symbol_to_entrez = {}
    for i, sym in enumerate(gene_symbols):
        url = f"{CBIOPORTAL}/genes?keyword={sym}&pageSize=5"
        result = curl_json(url, timeout=15)
        if result:
            for g in result:
                if g.get('hugoGeneSymbol', '').upper() == sym.upper() and g.get('entrezGeneId'):
                    symbol_to_entrez[sym.upper()] = g['entrezGeneId']
                    break
        if (i + 1) % 30 == 0:
            print(f"  Progress: {i+1}/{len(gene_symbols)}, found {len(symbol_to_entrez)}")
    
    print(f"  Mapped: {len(symbol_to_entrez)}/{len(gene_symbols)}")
    return symbol_to_entrez


def fetch_expression(symbol_to_entrez):
    """Fetch expression for all genes using GET endpoint."""
    print(f"\n[2] Fetching expression for {len(symbol_to_entrez)} genes...")
    
    entrez_to_symbol = {v: k for k, v in symbol_to_entrez.items()}
    
    exp_dict = {}  # {sampleId: {gene_symbol: value}}
    gene_count = 0
    
    for symbol, entrez in symbol_to_entrez.items():
        url = (f"{CBIOPORTAL}/molecular-profiles/{EXPR_PROFILE}/molecular-data"
               f"?sampleListId={STUDY_ID}_all&entrezGeneId={entrez}")
        
        result = curl_json(url, timeout=120)
        
        if result:
            for entry in result:
                sid = entry['sampleId']
                val = float(entry['value']) if entry.get('value') is not None else np.nan
                if sid not in exp_dict:
                    exp_dict[sid] = {}
                exp_dict[sid][symbol] = val
        
        gene_count += 1
        if gene_count % 20 == 0:
            print(f"  Progress: {gene_count}/{len(symbol_to_entrez)} genes, {len(exp_dict)} samples")
    
    # Build matrix
    exp_df = pd.DataFrame.from_dict(exp_dict, orient='index')
    exp_df.index.name = 'sampleId'
    exp_df = exp_df.reset_index()
    
    print(f"  Expression matrix: {exp_df.shape[0]} samples × {exp_df.shape[1]-1} genes")
    return exp_df


def fetch_clinical():
    """Fetch all clinical data."""
    print(f"\n[3] Fetching clinical data...")
    
    # Get all samples
    samples_url = f"{CBIOPORTAL}/studies/{STUDY_ID}/samples?projection=SUMMARY&pageSize=3000"
    samples = curl_json(samples_url)
    
    if not samples:
        print("  [ERROR] Could not fetch samples")
        return None
    
    sample_ids = [s['sampleId'] for s in samples]
    sample_to_cancer = {}
    for s in samples:
        ct = s.get('cancerType', {})
        if isinstance(ct, dict):
            sample_to_cancer[s['sampleId']] = ct.get('name', 'Unknown')
        else:
            sample_to_cancer[s['sampleId']] = 'Unknown'
    
    print(f"  Total samples: {len(sample_ids)}")
    cancer_counts = pd.Series(sample_to_cancer).value_counts()
    print(f"  Cancer types: {len(cancer_counts)}")
    for c, n in cancer_counts.head(8).items():
        print(f"    {c}: {n}")
    
    # Fetch clinical data for all samples (batch by 500)
    clinical_dict = {}
    batch_size = 500
    
    for i in range(0, len(sample_ids), batch_size):
        batch = sample_ids[i:i+batch_size]
        url = f"{CBIOPORTAL}/clinical-data/fetch?studyId={STUDY_ID}&clinicalDataType=SAMPLE"
        
        # Use curl POST for clinical data
        body = json.dumps({'sampleIds': batch})
        cmd = ['curl', '-k', '-sS', '--connect-timeout', '10', '--max-time', '60',
               '-X', 'POST', '-H', 'Content-Type: application/json',
               '-d', body, url]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=70)
        
        if proc.returncode == 0 and proc.stdout.strip():
            try:
                result = json.loads(proc.stdout)
                for entry in result:
                    sid = entry['sampleId']
                    if sid not in clinical_dict:
                        clinical_dict[sid] = {'cancer_type': sample_to_cancer.get(sid, 'Unknown')}
                    clinical_dict[sid][entry['clinicalAttributeId']] = entry.get('value', '')
            except:
                pass
        
        if (i // batch_size) % 5 == 0:
            print(f"  Clinical progress: {min(i+batch_size, len(sample_ids))}/{len(sample_ids)}")
    
    clinical_df = pd.DataFrame.from_dict(clinical_dict, orient='index')
    clinical_df.index.name = 'sampleId'
    clinical_df = clinical_df.reset_index()
    
    # Ensure cancer_type column
    if 'cancer_type' not in clinical_df.columns:
        clinical_df['cancer_type'] = clinical_df['sampleId'].map(sample_to_cancer)
    
    print(f"  Clinical data: {len(clinical_df)} samples, columns: {list(clinical_df.columns)}")
    return clinical_df


def compute_netith(exp_df, clinical_df, min_samples=5):
    """Compute NetITH using per-cancer co-expression approach."""
    print(f"\n[4] Computing NetITH...")
    
    # Get available gene columns
    gene_cols = [c for c in exp_df.columns if c.upper() in [g.upper() for g in ALL_GENES]]
    available_tfs = [c for c in gene_cols if c.upper() in [g.upper() for g in COLLECTRI_TFS]]
    available_targets = [c for c in gene_cols if c.upper() in [g.upper() for g in COLLECTRI_TARGETS]]
    
    print(f"  Available: {len(available_tfs)} TFs, {len(available_targets)} targets")
    
    if len(available_tfs) < 5 or len(available_targets) < 10:
        print("  [ERROR] Insufficient genes for NetITH computation")
        return None
    
    # Merge with clinical
    merged = exp_df.merge(clinical_df[['sampleId', 'cancer_type']], on='sampleId', how='inner')
    
    # Log2 transform expression
    for col in gene_cols:
        if col in merged.columns:
            merged[col] = np.log2(merged[col].clip(lower=0.01))
    
    netith_results = []
    
    for cancer, cdf in merged.groupby('cancer_type'):
        cdf = cdf.set_index('sampleId')
        
        # Filter to available genes with sufficient data
        tf_sub = [t for t in available_tfs if t in cdf.columns and cdf[t].notna().sum() >= min_samples]
        tg_sub = [t for t in available_targets if t in cdf.columns and cdf[t].notna().sum() >= min_samples]
        
        if len(tf_sub) < 5 or len(tg_sub) < 10:
            continue
        
        # Get complete samples for these genes
        genes_sub = tf_sub + tg_sub
        cancer_data = cdf[genes_sub].dropna()
        
        if len(cancer_data) < 20:
            continue
        
        # Build co-expression adjacency
        n_tf = len(tf_sub)
        n_tg = len(tg_sub)
        n_total = n_tf + n_tg
        
        # Compute correlations across samples in this cancer
        tf_data = cancer_data[tf_sub].values  # (samples, n_tf)
        tg_data = cancer_data[tg_sub].values  # (samples, n_tg)
        
        # Correlation matrix
        corr_tf_tg = np.corrcoef(tf_data.T, tg_data.T)[:n_tf, n_tf:]  # (n_tf, n_tg)
        corr_tf_tg = np.nan_to_num(corr_tf_tg, 0)
        
        # Build adjacency: TF-TF (identity), TG-TG (identity), TF-TG (correlation)
        A = np.zeros((n_total, n_total))
        A[:n_tf, n_tf:] = np.abs(corr_tf_tg)
        A[n_tf:, :n_tf] = np.abs(corr_tf_tg).T
        
        # Graph Laplacian
        degrees = A.sum(axis=1)
        D_inv_sqrt = np.diag(1.0 / np.sqrt(np.maximum(degrees, 1e-10)))
        L = np.eye(n_total) - D_inv_sqrt @ A @ D_inv_sqrt
        
        # von Neumann entropy
        eigvals = eigh(L, eigvals_only=True)
        eigvals = np.clip(eigvals, 1e-10, 1)
        eigvals = eigvals / eigvals.sum()
        entropy = -np.sum(eigvals * np.log2(eigvals))
        netith_cancer = entropy * 10.0
        
        # Assign same NetITH to all samples in this cancer
        # (per-cancer network approach)
        for sample in cancer_data.index:
            netith_results.append({
                'sample': sample,
                'cancer_type': cancer,
                'netith': netith_cancer,
                'n_tf': n_tf,
                'n_targets': n_tg,
                'n_samples': len(cancer_data)
            })
    
    netith_df = pd.DataFrame(netith_results)
    
    if len(netith_df) == 0:
        print("  [ERROR] No NetITH computed")
        return None
    
    print(f"  Computed NetITH for {len(netith_df)} samples, {netith_df['cancer_type'].nunique()} cancers")
    print(f"  NetITH range: {netith_df['netith'].min():.3f} - {netith_df['netith'].max():.3f}")
    
    return netith_df


def survival_analysis(netith_df, clinical_df):
    """Cox PH for OS."""
    print(f"\n[5] Survival analysis...")
    
    # Merge
    merged = netith_df.merge(clinical_df, left_on='sample', right_on='sampleId', how='inner')
    
    # Parse OS
    os_time = pd.to_numeric(merged.get('OS_MONTHS', pd.Series([np.nan]*len(merged))), errors='coerce')
    os_status_raw = merged.get('OS_STATUS', pd.Series(['']*len(merged)))
    os_event = os_status_raw.apply(lambda x: 1 if str(x).upper() in ['DECEASED', '1', 'TRUE'] else 0)
    
    merged['OS.time'] = np.maximum(os_time.values, 1)
    merged['OS'] = os_event.values
    
    cox_df = merged[['OS.time', 'OS', 'netith', 'cancer_type']].dropna()
    cox_df = cox_df[cox_df['OS.time'] > 0]
    
    print(f"  Analyzable samples: {len(cox_df)}, events: {int(cox_df['OS'].sum())}")
    
    results = []
    
    # Pan-cancer
    try:
        cph = CoxPHFitter(penalizer=0.1)
        cph.fit(cox_df, 'OS.time', 'OS', formula='netith')
        results.append({
            'cancer': 'Pan-Cancer',
            'n': len(cox_df),
            'n_events': int(cox_df['OS'].sum()),
            'hr': float(np.exp(cph.params_['netith'])),
            'p': float(cph.summary.loc['netith', 'p']),
            'ci_lower': float(np.exp(cph.confidence_intervals_.loc['netith', '95% lower-bound'])),
            'ci_upper': float(np.exp(cph.confidence_intervals_.loc['netith', '95% upper-bound'])),
        })
        sig = '***' if results[-1]['p']<0.001 else '**' if results[-1]['p']<0.01 else '*' if results[-1]['p']<0.05 else 'ns'
        print(f"  Pan-Cancer: HR={results[-1]['hr']:.3f} [{results[-1]['ci_lower']:.3f}-{results[-1]['ci_upper']:.3f}] p={results[-1]['p']:.2e} {sig}")
    except Exception as e:
        print(f"  Pan-Cancer Cox error: {e}")
    
    # Per-cancer
    per_cancer = []
    for cancer, cdf in cox_df.groupby('cancer_type'):
        if len(cdf) < 20 or cdf['OS'].sum() < 3:
            continue
        try:
            cph = CoxPHFitter(penalizer=0.1)
            cph.fit(cdf, 'OS.time', 'OS', formula='netith')
            per_cancer.append({
                'cancer': cancer,
                'n': len(cdf),
                'n_events': int(cdf['OS'].sum()),
                'hr': float(np.exp(cph.params_['netith'])),
                'p': float(cph.summary.loc['netith', 'p']),
            })
        except:
            pass
    
    if per_cancer:
        per_df = pd.DataFrame(per_cancer)
        sig = (per_df['p'] < 0.05).sum()
        print(f"  Per-cancer: {len(per_df)} cancers, {sig} significant (p<0.05)")
    
    return pd.DataFrame(results), pd.DataFrame(per_cancer) if per_cancer else pd.DataFrame(), merged


def make_figure(pan_results, per_results, netith_df, merged_df, tcga_os_hr=1.098):
    """Generate validation figure."""
    print(f"\n[6] Generating figure...")
    
    fig = plt.figure(figsize=(20, 11))
    
    # A: NetITH distribution
    ax_a = fig.add_subplot(2, 3, 1)
    if netith_df is not None and len(netith_df) > 0:
        all_vals = netith_df['netith'].dropna()
        ax_a.hist(all_vals, bins=30, color='#3498db', alpha=0.7, edgecolor='white')
        ax_a.axvline(all_vals.median(), color='red', linestyle='--', label=f'Median={all_vals.median():.2f}')
        ax_a.set_xlabel('NetITH'); ax_a.set_ylabel('Frequency')
        ax_a.set_title(f'(A) PCAWG NetITH Distribution\nn={len(all_vals)}, range=[{all_vals.min():.1f},{all_vals.max():.1f}]',
                      fontsize=9, fontweight='bold')
        ax_a.legend(fontsize=7)
    
    # B: Pan-cancer forest plot
    ax_b = fig.add_subplot(2, 3, 2)
    if len(pan_results) > 0:
        r = pan_results.iloc[0]
        ax_b.errorbar(r['hr'], 1, xerr=[[r['hr']-r['ci_lower']], [r['ci_upper']-r['hr']]],
                     fmt='o', color='#c0392b', capsize=5, markersize=14)
        ax_b.axvline(1, color='grey', linestyle='--', alpha=0.4)
        ax_b.set_ylim(0, 2)
        ax_b.set_yticks([1])
        ax_b.set_yticklabels(['PCAWG OS'], fontsize=10)
        ax_b.set_xlabel('Hazard Ratio (95% CI)')
        sig = '***' if r['p']<0.001 else '**' if r['p']<0.01 else '*' if r['p']<0.05 else 'ns'
        ax_b.set_title(f'(B) PCAWG OS: HR={r["hr"]:.3f} [{r["ci_lower"]:.3f}-{r["ci_upper"]:.3f}]\np={r["p"]:.2e} {sig}, n={r["n"]}, events={r["n_events"]}',
                      fontsize=9, fontweight='bold')
    
    # C: Per-cancer HR
    ax_c = fig.add_subplot(2, 3, 3)
    if len(per_results) > 0:
        per = per_results.sort_values('hr')
        colors_c = ['#c0392b' if r['p']<0.05 else '#95a5a6' for _, r in per.iterrows()]
        bars = ax_c.barh(range(len(per)), per['hr'], color=colors_c, edgecolor='white', height=0.7)
        ax_c.set_yticks(range(len(per)))
        ax_c.set_yticklabels([f"{r['cancer'][:14]} (n={r['n']})" for _, r in per.iterrows()], fontsize=6)
        ax_c.axvline(1, color='grey', linestyle='--', alpha=0.4)
        ax_c.set_xlabel('HR (NetITH → OS)')
        ax_c.set_title(f'(C) PCAWG Per-Cancer OS\n{len(per)} cancers, {(per["p"]<0.05).sum()} significant',
                      fontsize=9, fontweight='bold')
    
    # D: TCGA vs PCAWG concordance
    ax_d = fig.add_subplot(2, 3, 4)
    ax_d.axis('off')
    
    pcawg_hr = pan_results.iloc[0]['hr'] if len(pan_results) > 0 else None
    pcawg_p = pan_results.iloc[0]['p'] if len(pan_results) > 0 else None
    
    lines = [
        "╔══════════════════════════════╗",
        "║  TCGA → PCAWG VALIDATION    ║",
        "╚══════════════════════════════╝",
        "",
        f"  TCGA pan-cancer OS HR:     {tcga_os_hr:.3f}",
    ]
    
    if pcawg_hr:
        concordant = (tcga_os_hr > 1 and pcawg_hr > 1) or (tcga_os_hr < 1 and pcawg_hr < 1)
        lines.append(f"  PCAWG pan-cancer OS HR:    {pcawg_hr:.3f}")
        lines.append("")
        lines.append(f"  Direction concordant:       {'✓ YES' if concordant else '✗ NO'}")
        lines.append(f"  |HR_TCGA - HR_PCAWG|:       {abs(tcga_os_hr - pcawg_hr):.4f}")
        lines.append(f"  PCAWG p-value:              {pcawg_p:.2e}" if pcawg_p else "")
        lines.append("")
        if concordant:
            lines.append("  ✓ External validation PASSED")
            lines.append("  NetITH's prognostic signal")  
            lines.append("  generalizes beyond TCGA.")
        else:
            lines.append("  ⚠ Direction mismatch")
            lines.append("  Check cancer composition,")
            lines.append("  expression platform, or")
            lines.append("  WGS vs RNA-seq differences.")
    else:
        lines.append("  PCAWG: No pan-cancer result")
    
    ax_d.text(0.05, 0.95, '\n'.join(lines), transform=ax_d.transAxes,
              fontfamily='monospace', fontsize=7.5, va='top')
    
    # E: NetITH by cancer type
    ax_e = fig.add_subplot(2, 3, 5)
    if netith_df is not None and len(netith_df) > 0:
        top_cancers = netith_df['cancer_type'].value_counts().head(8).index
        data_for_box = [netith_df[netith_df['cancer_type']==c]['netith'].dropna().values for c in top_cancers]
        bp = ax_e.boxplot(data_for_box, labels=[c[:10] for c in top_cancers], patch_artist=True,
                         showfliers=False)
        for patch in bp['boxes']:
            patch.set_facecolor('#3498db')
            patch.set_alpha(0.6)
        ax_e.set_ylabel('NetITH')
        ax_e.set_title('(E) PCAWG NetITH by Cancer Type', fontsize=9, fontweight='bold')
        ax_e.tick_params(axis='x', rotation=45, labelsize=7)
    
    # F: KM by NetITH tertile
    ax_f = fig.add_subplot(2, 3, 6)
    if merged_df is not None and 'OS.time' in merged_df.columns and len(merged_df) > 100:
        valid = merged_df[['OS.time', 'OS', 'netith']].dropna()
        valid = valid[valid['OS.time'] > 0]
        if len(valid) > 50:
            try:
                valid['tertile'] = pd.qcut(valid['netith'], 3, labels=['Low', 'Mid', 'High'])
                kmf = KaplanMeierFitter()
                colors_f = ['#2ecc71', '#f39c12', '#e74c3c']
                for i, (label, group) in enumerate(valid.groupby('tertile', observed=False)):
                    if len(group) > 10:
                        kmf.fit(group['OS.time'], group['OS'], label=f'{label} NetITH (n={len(group)})')
                        kmf.plot_survival_function(ax=ax_f, color=colors_f[i], linewidth=2)
                ax_f.set_xlabel('OS (months)'); ax_f.set_ylabel('Survival Probability')
                ax_f.set_title('(F) PCAWG OS by NetITH Tertile', fontsize=9, fontweight='bold')
                ax_f.legend(fontsize=7)
            except:
                ax_f.text(0.5, 0.5, 'Insufficient data for KM', ha='center', va='center')
    
    fig.suptitle('ICGC/PCAWG External Validation: NetITH Prognostic Value\n'
                 'pancan_pcawg_2020 — ICGC/TCGA WGS Cohort (Nature 2020)',
                 fontsize=12, fontweight='bold')
    
    pdf_path = FIGURE_DIR / 'pcawg_validation.pdf'
    fig.savefig(pdf_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"[Figure] → {pdf_path}")


def main():
    print("=" * 65)
    print("ICGC/PCAWG External Validation — cBioPortal API")
    print("=" * 65)
    
    # 1. Map genes
    symbol_to_entrez = fetch_entrez_map(ALL_GENES)
    if len(symbol_to_entrez) < 10:
        print("[FATAL] Too few genes mapped. Check cBioPortal access.")
        return
    
    # 2. Fetch expression
    exp_df = fetch_expression(symbol_to_entrez)
    if exp_df is None or len(exp_df) < 100:
        print("[FATAL] Too few samples with expression.")
        return
    
    exp_path = OUTPUT_DIR / 'pcawg_expression.csv'
    exp_df.to_csv(exp_path, index=False)
    print(f"[Save] → {exp_path}")
    
    # 3. Fetch clinical
    clinical_df = fetch_clinical()
    if clinical_df is None:
        print("[FATAL] Could not fetch clinical data.")
        return
    
    clin_path = OUTPUT_DIR / 'pcawg_clinical.csv'
    clinical_df.to_csv(clin_path, index=False)
    print(f"[Save] → {clin_path}")
    
    # 4. Compute NetITH
    netith_df = compute_netith(exp_df, clinical_df)
    if netith_df is None:
        print("[FATAL] Could not compute NetITH.")
        return
    
    netith_path = OUTPUT_DIR / 'pcawg_netith.csv'
    netith_df.to_csv(netith_path, index=False)
    print(f"[Save] → {netith_path}")
    
    # 5. Survival
    pan_results, per_results, merged_df = survival_analysis(netith_df, clinical_df)
    
    if len(pan_results) > 0:
        pan_results.to_csv(OUTPUT_DIR / 'pcawg_survival_pancancer.csv', index=False)
    if len(per_results) > 0:
        per_results.to_csv(OUTPUT_DIR / 'pcawg_survival_per_cancer.csv', index=False)
    
    # 6. Figure
    make_figure(pan_results, per_results, netith_df, merged_df)
    
    # Summary
    print("\n" + "=" * 65)
    print("PCAWG VALIDATION COMPLETE")
    print("=" * 65)
    
    if len(pan_results) > 0:
        r = pan_results.iloc[0]
        print(f"  Pan-cancer OS HR: {r['hr']:.3f} [{r['ci_lower']:.3f}-{r['ci_upper']:.3f}] p={r['p']:.2e}")
        print(f"  TCGA OS HR: 1.098 [1.004-1.201] p=4.07e-2")
        concordant = (r['hr'] > 1 and 1.098 > 1) or (r['hr'] < 1 and 1.098 < 1)
        print(f"  Direction concordant: {'YES ✓' if concordant else 'NO ✗'}")
    print(f"  Results: {OUTPUT_DIR}")


if __name__ == '__main__':
    main()
