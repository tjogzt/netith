"""
TCGA Pan-Cancer Validation: AP-1 Hypothesis

Key validations:
1. JUN expression ≠ NetITH (replicate GDSC ρ≈0)
2. JUN GRN contribution vs NetITH (replicate GDSC ρ≈-0.75)
3. JUN expression vs survival (pan-cancer, per-cancer)
4. NetITH vs survival controlling for JUN
5. Forest plot: JUN vs NetITH as survival predictors

Strategy: Stream TCGA expression to extract only JUN/AP-1 + 300 GRN genes.
"""

import numpy as np
import pandas as pd
import os, sys, gzip, pickle, warnings
from pathlib import Path
from scipy.stats import spearmanr, false_discovery_control
from scipy.linalg import eigvalsh
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent.parent))

TCGA_EXPR_PATH = f"{DATA_ROOT}/data/xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"
TCGA_SURV_PATH = f"{DATA_ROOT}/data/xena/tcgapancan/Survival_SupplementalTable_S1_20171025_xena_sp"
OUTPUT_DIR = Path(f"{ROOT}/results/tcga")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
(OUTPUT_DIR / "figures").mkdir(exist_ok=True)

SEED = 42
N_TOP_GENES = 300


# ─── 1. Stream expression to extract needed genes ────────────
def stream_expression(target_genes: set):
    """Stream gzipped TCGA expression, extract only target genes (rows)."""
    print(f"[1/6] Streaming TCGA expression for {len(target_genes)} genes...")
    
    with gzip.open(TCGA_EXPR_PATH, 'rt') as f:
        header = f.readline().strip().split('\t')
        samples = header[1:]  # first column is 'sample'
    
        # Handle duplicate sample IDs: deduplicate by position
        seen = {}
        pos_to_sample = []
        for i, s in enumerate(samples):
            if s not in seen:
                seen[s] = i
                pos_to_sample.append((i, s))
        print(f"  Samples: {len(samples)} total, {len(pos_to_sample)} unique, "
              f"{len(samples)-len(pos_to_sample)} duplicates removed")
        
        # Initialize gene_data with only unique positions
        gene_data = {}
        for g in target_genes:
            gene_data[g] = {}
        
        # Stream line by line
        n_found = 0
        for line in f:
            parts = line.strip().split('\t')
            gene_id = parts[0]
            symbol = gene_id.split('|')[0] if '|' in gene_id else gene_id
            
            if symbol in target_genes:
                values = parts[1:]
                for pos, s in pos_to_sample:
                    try:
                        gene_data[symbol][s] = float(values[pos])
                    except (ValueError, IndexError):
                        pass
                n_found += 1
                if n_found == len(target_genes):
                    break
    
    # Build DataFrame
    sample_ids = [s for _, s in pos_to_sample]
    expr_df = pd.DataFrame(index=sample_ids)
    for g in target_genes:
        if g in gene_data and len(gene_data[g]) > 0:
            expr_df[g] = pd.Series(gene_data[g], index=sample_ids)
    
    # Harmonize: TCGA IDs use dashes; convert to dots for NetITH matching
    expr_df.index = expr_df.index.str.replace('-', '.', regex=False)
    
    # Ensure no duplicate indices after harmonization
    if expr_df.index.duplicated().any():
        n_dup = expr_df.index.duplicated().sum()
        print(f"  WARNING: {n_dup} duplicate indices after harmonization, deduplicating...")
        expr_df = expr_df[~expr_df.index.duplicated(keep='first')]
    
    # Remove columns that are all NaN
    expr_df = expr_df.dropna(axis=1, how='all')
    found_genes = list(expr_df.columns)
    print(f"  Found {len(found_genes)}/{len(target_genes)} genes")
    print(f"  Expression matrix: {expr_df.shape}")
    
    return expr_df


# ─── 2. Load NetITH and Survival ────────────────────────────
def load_netith_survival():
    """Load existing TCGA NetITH and survival data."""
    print("[2/6] Loading NetITH and survival...")
    
    # NetITH — fix: file has extra leading column
    netith_raw = pd.read_csv(f"{OUTPUT_DIR}/tcga_netith.csv")
    # netith_raw columns: Unnamed:0, sample, netith_bulk
    sample_col = 'sample' if 'sample' in netith_raw.columns else netith_raw.columns[1]
    netith = netith_raw.set_index(sample_col)[['netith_bulk']]
    # Harmonize: TCGA IDs use '-' but expression uses '.'
    netith.index = netith.index.str.replace('-', '.', regex=False)
    print(f"  NetITH: {netith.shape}, index sample: {netith.index[0]}")
    
    # Survival — fix: file has 7 R code lines before tab-separated data
    # Lines 1-6: R comments/commands, Line 7: "head(data)sample\t_PATIENT\t..."
    surv_lines = []
    with open(TCGA_SURV_PATH, 'r', encoding='utf-8') as f:
        for line in f:
            stripped = line.strip()
            # Skip pure R code lines (comment, empty, assignment)
            if stripped.startswith('#') or not stripped or '<-' in stripped:
                continue
            # Fix line 7: "head(data)sample\t..." → "sample\t..."
            if stripped.startswith('head(data)'):
                stripped = stripped[len('head(data)'):]
            surv_lines.append(stripped)
    
    from io import StringIO
    surv = pd.read_csv(StringIO('\n'.join(surv_lines)), sep='\t')
    
    # Harmonize sample IDs
    surv['sample'] = surv['sample'].str.replace('-', '.', regex=False)
    surv = surv.set_index('sample')
    
    # Use the actual cancer type column from survival table
    cancer_col = 'cancer type abbreviation'
    if cancer_col not in surv.columns:
        # fallback: find column with 'cancer' in name
        for c in surv.columns:
            if 'cancer' in c.lower():
                cancer_col = c
                break
    
    print(f"  Survival: {surv.shape}, cancer_col='{cancer_col}'")
    
    # Merge (include cancer type abbreviation)
    merged = netith.join(surv[['OS', 'OS.time', cancer_col]], how='inner')
    merged = merged.rename(columns={cancer_col: 'cancer'})
    
    # Drop rows with missing cancer type
    merged = merged.dropna(subset=['cancer'])
    
    print(f"  Merged: {len(merged)} samples with NetITH + survival")
    print(f"  Cancer types: {merged['cancer'].nunique()}, top: "
          f"{merged['cancer'].value_counts().head(6).index.tolist()}")
    
    return merged


# ─── 3. Compute JUN GRN Contribution ────────────────────────
def compute_jun_grn_contribution(expr_df, netith_df):
    """
    Compute JUN GRN contribution: for each sample, sum of 
    |edge_weight| × |JUN_expr_z| × |target_expr_z| over all JUN targets.
    """
    print("[3/6] Computing JUN GRN contribution...")
    
    # Load CollecTRI edges
    with open('/tmp/collectri_net.pkl', 'rb') as f:
        net = pickle.load(f)
    
    # Get JUN targets
    jun_edges = net[net['source'] == 'JUN']
    jun_targets = set(jun_edges['target'])
    
    print(f"  JUN targets in CollecTRI: {len(jun_targets)}")
    
    # Which targets are in our expression data
    available_targets = sorted(jun_targets & set(expr_df.columns))
    print(f"  Available in TCGA: {len(available_targets)}")
    
    if 'JUN' not in expr_df.columns:
        print("  ERROR: JUN not in expression data!")
        return None
    
    # Z-score across samples
    genes_for_z = ['JUN'] + available_targets
    # Ensure no duplicate columns (JUN might appear in targets if self-loop)
    genes_for_z = list(dict.fromkeys(genes_for_z))
    
    # Ensure no duplicate index
    if expr_df.index.duplicated().any():
        print(f"  WARNING: {expr_df.index.duplicated().sum()} duplicate indices, deduplicating...")
        expr_df = expr_df[~expr_df.index.duplicated(keep='first')]
    
    expr_z = expr_df[genes_for_z].apply(
        lambda x: (x - x.mean()) / (x.std() + 1e-10), axis=0
    )
    
    # Verify uniqueness
    assert not expr_z.index.duplicated().any(), "expr_z has duplicate index!"
    print(f"  expr_z: {expr_z.shape}, index unique: {expr_z.index.is_unique}")
    
    # Build edge weight map
    target_to_weight = {}
    for _, row in jun_edges.iterrows():
        target = row['target']
        if target in expr_z.columns:
            target_to_weight[target] = float(row.get('weight', 1.0))
    
    # Per-sample JUN GRN contribution
    jun_contribs = pd.Series(0.0, index=expr_z.index)
    for target, w in target_to_weight.items():
        contrib = abs(w) * abs(expr_z['JUN']) * abs(expr_z[target])
        jun_contribs += contrib.fillna(0.0)
    
    # Check for NaN/Inf
    n_nan = jun_contribs.isna().sum()
    n_inf = np.isinf(jun_contribs).sum()
    if n_nan > 0 or n_inf > 0:
        print(f"  WARNING: {n_nan} NaN, {n_inf} Inf in JUN GRN — dropping")
        jun_contribs = jun_contribs.replace([np.inf, -np.inf], np.nan).dropna()
    
    print(f"  JUN GRN contribution: mean={jun_contribs.mean():.3f}, std={jun_contribs.std():.3f}")
    
    # Merge with NetITH
    common = sorted(set(jun_contribs.index) & set(netith_df.index))
    print(f"  Common samples: {len(common)}")
    
    return jun_contribs.loc[common], expr_z.loc[common, 'JUN']


# ─── 4. Validation Correlations ─────────────────────────────
def validate_correlations(jun_expr, jun_grn, netith, merged):
    """Replicate GDSC findings in TCGA."""
    print("[4/6] Validating GDSC correlations in TCGA...")
    
    common = sorted(set(jun_expr.index) & set(jun_grn.index) & set(netith.index) & set(merged.index))
    print(f"  Complete samples: {len(common)}")
    
    j_e = jun_expr.loc[common]
    j_g = jun_grn.loc[common]
    n_i = netith.loc[common]
    
    # Drop NaN/Inf for correlations
    mask = ~(np.isnan(j_e) | np.isnan(n_i) | np.isinf(j_e) | np.isinf(n_i))
    
    # 1. JUN expression vs NetITH
    r1, p1 = spearmanr(j_e[mask], n_i[mask])
    print(f"\n  [GDSC: ρ=+0.037, p=0.26]")
    print(f"  JUN expr × NetITH: ρ={r1:+.4f}, p={p1:.2e}")
    
    # 2. JUN GRN contribution vs NetITH
    mask2 = mask & ~(np.isnan(j_g) | np.isinf(j_g))
    if mask2.sum() >= 3:
        r2, p2 = spearmanr(j_g[mask2], n_i[mask2])
    else:
        r2, p2 = np.nan, np.nan
    print(f"\n  [GDSC: ρ=-0.749, p<1e-100]")
    print(f"  JUN GRN × NetITH: ρ={r2:+.4f}, p={p2:.2e}")
    
    # 3. JUN expr vs JUN GRN
    if mask2.sum() >= 3:
        r3, p3 = spearmanr(j_e[mask2], j_g[mask2])
    else:
        r3, p3 = np.nan, np.nan
    print(f"\n  JUN expr × JUN GRN: ρ={r3:+.4f}, p={p3:.2e}")
    
    return common, j_e, j_g, n_i


# ─── 5. Per-Cancer Survival Analysis ────────────────────────
def per_cancer_survival(merged, jun_expr, netith, common):
    """For each cancer type: JUN vs NetITH as survival predictors."""
    print("[5/6] Per-cancer survival analysis...")
    
    j_e = jun_expr.loc[common]
    n_i = netith.loc[common]
    mg = merged.loc[common]
    
    results = []
    for cancer in sorted(mg['cancer'].unique()):
        mask = mg['cancer'] == cancer
        n_cancer = mask.sum()
        
        if n_cancer < 30:
            continue
        
        sub = mg.loc[mask]
        j_sub = j_e.loc[sub.index]
        n_sub = n_i.loc[sub.index]
        
        # Prepare data — safely handle NaN/Inf in OS
        os_time = pd.to_numeric(sub['OS.time'], errors='coerce')
        os_event = pd.to_numeric(sub['OS'], errors='coerce')
        df = pd.DataFrame({
            'OS.time': os_time,
            'OS': os_event,
            'JUN': j_sub.values,
            'NetITH': n_sub.values,
        }).dropna()
        # Remove Inf
        df = df.replace([np.inf, -np.inf], np.nan).dropna()
        df['OS'] = df['OS'].astype(int)
        
        if len(df) < 30 or df['OS'].sum() < 3:
            continue
        
        # JUN alone
        try:
            cph_j = CoxPHFitter()
            cph_j.fit(df[['OS.time', 'OS', 'JUN']], duration_col='OS.time', event_col='OS')
            hr_j = cph_j.hazard_ratios_['JUN']
            p_j = cph_j.summary.loc['JUN', 'p']
        except:
            hr_j, p_j = np.nan, np.nan
        
        # NetITH alone
        try:
            cph_n = CoxPHFitter()
            cph_n.fit(df[['OS.time', 'OS', 'NetITH']], duration_col='OS.time', event_col='OS')
            hr_n = cph_n.hazard_ratios_['NetITH']
            p_n = cph_n.summary.loc['NetITH', 'p']
        except:
            hr_n, p_n = np.nan, np.nan
        
        # Both
        try:
            cph_b = CoxPHFitter()
            cph_b.fit(df[['OS.time', 'OS', 'JUN', 'NetITH']], duration_col='OS.time', event_col='OS')
            hr_jb = cph_b.hazard_ratios_['JUN']
            p_jb = cph_b.summary.loc['JUN', 'p']
            hr_nb = cph_b.hazard_ratios_['NetITH']
            p_nb = cph_b.summary.loc['NetITH', 'p']
        except:
            hr_jb, p_jb, hr_nb, p_nb = np.nan, np.nan, np.nan, np.nan
        
        # KM: JUN high vs low
        jun_med = df['JUN'].median()
        high_jun = df['JUN'] > jun_med
        try:
            kmf_h = KaplanMeierFitter()
            kmf_h.fit(df.loc[high_jun, 'OS.time'], df.loc[high_jun, 'OS'], label='JUN High')
            kmf_l = KaplanMeierFitter()
            kmf_l.fit(df.loc[~high_jun, 'OS.time'], df.loc[~high_jun, 'OS'], label='JUN Low')
            lr_j = logrank_test(
                df.loc[high_jun, 'OS.time'], df.loc[~high_jun, 'OS.time'],
                df.loc[high_jun, 'OS'], df.loc[~high_jun, 'OS']
            )
            p_km_j = lr_j.p_value
        except:
            p_km_j = np.nan
        
        # KM: NetITH high vs low
        n_med = df['NetITH'].median()
        high_n = df['NetITH'] > n_med
        try:
            lr_n = logrank_test(
                df.loc[high_n, 'OS.time'], df.loc[~high_n, 'OS.time'],
                df.loc[high_n, 'OS'], df.loc[~high_n, 'OS']
            )
            p_km_n = lr_n.p_value
        except:
            p_km_n = np.nan
        
        results.append({
            'cancer': cancer,
            'n': n_cancer,
            'n_events': int(df['OS'].sum()),
            'HR_JUN': hr_j, 'p_JUN_Cox': p_j,
            'HR_NetITH': hr_n, 'p_NetITH_Cox': p_n,
            'HR_JUN_both': hr_jb, 'p_JUN_both': p_jb,
            'HR_NetITH_both': hr_nb, 'p_NetITH_both': p_nb,
            'p_JUN_KM': p_km_j,
            'p_NetITH_KM': p_km_n,
        })
    
    results_df = pd.DataFrame(results)
    
    # FDR (per-cancer Cox p-values)
    for col in ['p_JUN_Cox', 'p_NetITH_Cox', 'p_JUN_both', 'p_NetITH_both']:
        pvals = results_df[col].dropna().values
        if len(pvals) > 0:
            fdr_vals = false_discovery_control(pvals, method='bh')
            results_df.loc[results_df[col].notna(), f'fdr_{col}'] = fdr_vals
    
    n_jun_sig = (results_df['fdr_p_JUN_Cox'] < 0.05).sum() if 'fdr_p_JUN_Cox' in results_df.columns else 0
    n_netith_sig = (results_df['fdr_p_NetITH_Cox'] < 0.05).sum() if 'fdr_p_NetITH_Cox' in results_df.columns else 0
    
    print(f"  Cancer types analyzed: {len(results_df)}")
    print(f"  JUN FDR<0.05: {n_jun_sig}/{len(results_df)}")
    print(f"  NetITH FDR<0.05: {n_netith_sig}/{len(results_df)}")
    
    top_jun = results_df.nsmallest(5, 'p_JUN_Cox')[['cancer', 'n', 'HR_JUN', 'p_JUN_Cox', 'p_NetITH_Cox']]
    print(f"\n  Top cancers for JUN:")
    for _, r in top_jun.iterrows():
        rj = r.get('HR_JUN', np.nan)
        rn = results_df.loc[_, 'HR_NetITH'] if 'HR_NetITH' in results_df.columns else np.nan
        pn = results_df.loc[_, 'p_NetITH_Cox'] if 'p_NetITH_Cox' in results_df.columns else np.nan
        print(f"    {r['cancer']:6s} (n={int(r['n']):4d})  HR_JUN={rj:.2f} p={r['p_JUN_Cox']:.4f}  "
              f"HR_NetITH={rn:.2f} p={pn:.4f}")
    
    return results_df


# ─── 6. Visualization ──────────────────────────────────────
def plot_tcga_validation(merged, jun_expr, netith, jun_grn, common, results_df):
    """Multi-panel TCGA validation figure."""
    print("[6/6] Plotting...")
    
    j_e = jun_expr.loc[common]
    n_i = netith.loc[common]
    j_g = jun_grn.loc[common]
    mg = merged.loc[common]
    
    sns.set_style("whitegrid")
    fig, axes = plt.subplots(2, 3, figsize=(22, 14))
    
    # A: JUN expr vs NetITH scatter
    ax = axes[0, 0]
    mask_a = ~(np.isnan(j_e) | np.isnan(n_i) | np.isinf(j_e) | np.isinf(n_i))
    ax.scatter(j_e[mask_a], n_i[mask_a], alpha=0.1, s=5, c='#e74c3c', edgecolors='none')
    r1, p1 = spearmanr(j_e[mask_a], n_i[mask_a])
    from numpy.polynomial.polynomial import polyfit
    b, m = polyfit(j_e[mask_a], n_i[mask_a], 1)
    x_line = np.linspace(j_e[mask_a].min(), j_e[mask_a].max(), 100)
    ax.plot(x_line, b + m * x_line, 'navy', alpha=0.5, linewidth=2)
    ax.set_xlabel('JUN Expression (z-score)')
    ax.set_ylabel('NetITH (bits)')
    ax.set_title(f'TCGA: JUN expr × NetITH\nρ={r1:+.4f}, p={p1:.2e}\n[GDSC: ρ=+0.037]')
    
    # B: JUN GRN contribution vs NetITH
    ax = axes[0, 1]
    mask_b = ~(np.isnan(j_g) | np.isnan(n_i) | np.isinf(j_g) | np.isinf(n_i))
    ax.scatter(j_g[mask_b], n_i[mask_b], alpha=0.1, s=5, c='#3498db', edgecolors='none')
    r2, p2 = spearmanr(j_g[mask_b], n_i[mask_b])
    b2, m2 = polyfit(j_g[mask_b], n_i[mask_b], 1)
    ax.plot([j_g[mask_b].min(), j_g[mask_b].max()], 
            [b2 + m2*j_g[mask_b].min(), b2 + m2*j_g[mask_b].max()], 
            'navy', alpha=0.5, linewidth=2)
    ax.set_xlabel('JUN GRN Contribution')
    ax.set_ylabel('NetITH (bits)')
    ax.set_title(f'TCGA: JUN GRN × NetITH\nρ={r2:+.4f}, p={p2:.2e}\n[GDSC: ρ=-0.749]')
    
    # C: Forest plot — JUN vs NetITH HRs
    ax = axes[0, 2]
    hr_cols = ['HR_JUN', 'HR_NetITH']
    valid_forest = results_df.dropna(subset=[c for c in hr_cols if c in results_df.columns])
    if 'HR_NetITH' not in valid_forest.columns:
        valid_forest['HR_NetITH'] = 1.0  # default
    valid_forest = valid_forest.sort_values('HR_JUN')
    
    x = np.arange(len(valid_forest))
    w = 0.35
    ax.barh(x - w/2, np.log2(valid_forest['HR_JUN']), w, 
            label='JUN', alpha=0.8, color='#e74c3c')
    ax.barh(x + w/2, np.log2(valid_forest['HR_NetITH']), w,
            label='NetITH', alpha=0.8, color='#3498db')
    ax.axvline(0, color='black', alpha=0.5)
    ax.set_yticks(x)
    ax.set_yticklabels(valid_forest['cancer'], fontsize=5)
    ax.set_xlabel('log₂(Hazard Ratio)')
    ax.set_title(f'Per-Cancer Survival: JUN vs NetITH\n({len(valid_forest)} cancers)')
    ax.legend(fontsize=7)
    
    # D: Pan-cancer stratified Cox comparison
    ax = axes[1, 0]
    total = len(results_df)
    
    # Use nominal p-values for consistency across all cancer types
    p_jun_col = 'p_JUN_Cox'
    p_net_col = 'p_NetITH_Cox'
    if p_jun_col in results_df.columns and p_net_col in results_df.columns:
        j_sig = (results_df[p_jun_col] < 0.05).sum()
        n_sig = (results_df[p_net_col] < 0.05).sum()
        both = ((results_df[p_jun_col] < 0.05) & (results_df[p_net_col] < 0.05)).sum()
        j_only = ((results_df[p_jun_col] < 0.05) & (results_df[p_net_col] >= 0.05)).sum()
        n_only = ((results_df[p_jun_col] >= 0.05) & (results_df[p_net_col] < 0.05)).sum()
    else:
        j_sig, n_sig, both, j_only, n_only = 0, 0, 0, 0, 0
    
    categories = ['JUN only', 'Both', 'NetITH only', 'Neither']
    neither = total - j_only - n_only - both
    
    counts = [j_only, both, n_only, neither]
    colors_v = ['#e74c3c', '#9b59b6', '#3498db', '#bdc3c7']
    ax.bar(range(4), counts, color=colors_v, alpha=0.8)
    ax.set_xticks(range(4))
    ax.set_xticklabels(categories, fontsize=9)
    for i, cnt in enumerate(counts):
        ax.text(i, cnt + 0.5, str(cnt), ha='center', fontweight='bold')
    ax.set_ylabel('Number of Cancer Types (p<0.05)')
    ax.set_title('Significant Survival Predictors by Cancer Type')
    
    # E: KM for top JUN cancer
    ax = axes[1, 1]
    top_jun_cancer = results_df.nsmallest(1, 'p_JUN_Cox')['cancer'].values[0]
    mask = mg['cancer'] == top_jun_cancer
    sub = mg.loc[mask].copy()
    j_sub = j_e.loc[sub.index]
    
    # Clean NaN/Inf before KM
    sub['OS.time'] = pd.to_numeric(sub['OS.time'], errors='coerce')
    sub['OS'] = pd.to_numeric(sub['OS'], errors='coerce')
    sub = sub.replace([np.inf, -np.inf], np.nan).dropna(subset=['OS.time', 'OS'])
    
    # Align j_sub to cleaned sub
    common_km = j_sub.index.intersection(sub.index)
    sub = sub.loc[common_km]
    j_sub_km = j_sub.loc[common_km]
    
    jun_med = j_sub_km.median()
    high_idx = common_km[j_sub_km > jun_med]
    low_idx = common_km[j_sub_km <= jun_med]
    
    lr_p = np.nan
    if len(high_idx) > 5 and len(low_idx) > 5:
        kmf_h = KaplanMeierFitter()
        kmf_h.fit(sub.loc[high_idx, 'OS.time'].astype(float), sub.loc[high_idx, 'OS'].astype(int), label='JUN High')
        kmf_l = KaplanMeierFitter()
        kmf_l.fit(sub.loc[low_idx, 'OS.time'].astype(float), sub.loc[low_idx, 'OS'].astype(int), label='JUN Low')
        
        kmf_h.plot_survival_function(ax=ax, color='#e74c3c')
        kmf_l.plot_survival_function(ax=ax, color='#3498db')
        
        lr = logrank_test(
            sub.loc[high_idx, 'OS.time'].astype(float), sub.loc[low_idx, 'OS.time'].astype(float),
            sub.loc[high_idx, 'OS'].astype(int), sub.loc[low_idx, 'OS'].astype(int)
        )
        lr_p = lr.p_value
    else:
        lr_p = np.nan
        ax.text(0.5, 0.5, 'Insufficient data', transform=ax.transAxes, ha='center')
    ax.set_title(f'{top_jun_cancer}: JUN KM (n={len(sub)})\nlog-rank p={lr_p:.2e}' if not np.isnan(lr_p) else 
                 f'{top_jun_cancer}: JUN KM (n={len(sub)})\nInsufficient data')
    ax.set_xlabel('Time (days)')
    ax.set_ylabel('Survival')
    
    # F: JUN expr vs JUN GRN scatter
    ax = axes[1, 2]
    mask_f = ~(np.isnan(j_e) | np.isnan(j_g) | np.isinf(j_e) | np.isinf(j_g))
    ax.scatter(j_e[mask_f], j_g[mask_f], alpha=0.1, s=5, c='#9b59b6', edgecolors='none')
    r3, p3 = spearmanr(j_e[mask_f], j_g[mask_f])
    b3, m3 = polyfit(j_e[mask_f], j_g[mask_f], 1)
    ax.plot([j_e[mask_f].min(), j_e[mask_f].max()], 
            [b3 + m3*j_e[mask_f].min(), b3 + m3*j_e[mask_f].max()],
            'navy', alpha=0.5, linewidth=2)
    ax.set_xlabel('JUN Expression (z-score)')
    ax.set_ylabel('JUN GRN Contribution')
    ax.set_title(f'TCGA: JUN expr × JUN GRN\nρ={r3:+.4f}, p={p3:.2e}')
    
    plt.tight_layout()
    figpath = f"{OUTPUT_DIR}/figures/tcga_jun_validation.png"
    fig.savefig(figpath, dpi=150, bbox_inches='tight')
    print(f"  Saved: {figpath}")
    plt.close()


def main():
    # Target genes: JUN + AP-1 family + 300 TCGA GRN genes
    ap1_genes = ['JUN', 'FOS', 'JUNB', 'JUND', 'FOSL1', 'FOSL2', 'FOSB',
                 'ATF2', 'ATF3', 'ATF4', 'ATF7', 'BATF', 'BATF2', 'BATF3']
    
    # Also need the 300 GRN genes used for TCGA NetITH computation
    # We'll include all CollecTRI genes to ensure coverage
    with open('/tmp/collectri_net.pkl', 'rb') as f:
        net = pickle.load(f)
    collectri_genes = set(net['source']) | set(net['target'])
    
    # Get JUN targets specifically for GRN contribution
    jun_targets = set(net[net['source'] == 'JUN']['target'])
    
    # All genes we need
    target_genes = set(ap1_genes) | jun_targets
    print(f"Total target genes: {len(target_genes)}")
    
    # Stream expression
    expr_df = stream_expression(target_genes)
    
    # Load NetITH and survival (merged already has sample IDs with dots)
    merged = load_netith_survival()
    netith_series = merged['netith_bulk']
    
    # Compute JUN GRN contribution
    jun_result = compute_jun_grn_contribution(expr_df, netith_series)
    if jun_result is None:
        print("FATAL: Cannot compute JUN GRN contribution")
        return
    jun_grn, jun_expr = jun_result
    
    # Validate
    common, j_e, j_g, n_i = validate_correlations(jun_expr, jun_grn, netith_series, merged)
    
    # Per-cancer survival
    results_df = per_cancer_survival(merged, jun_expr, netith_series, common)
    results_df.to_csv(f"{OUTPUT_DIR}/tcga_jun_survival.csv", index=False)
    
    # Plot
    plot_tcga_validation(merged, jun_expr, netith_series, jun_grn, common, results_df)
    
    # Summary — with NaN mask
    mask_s = ~(np.isnan(j_e) | np.isnan(n_i) | np.isinf(j_e) | np.isinf(n_i))
    r_expr, _ = spearmanr(j_e[mask_s], n_i[mask_s])
    mask_s2 = mask_s & ~(np.isnan(j_g) | np.isinf(j_g))
    r_grn, _ = spearmanr(j_g[mask_s2], n_i[mask_s2]) if mask_s2.sum() >= 3 else (np.nan, np.nan)
    
    print("\n" + "=" * 60)
    print("SUMMARY: TCGA Pan-Cancer Validation")
    print("=" * 60)
    print(f"  Samples: {len(common)}")
    print(f"  Cancer types: {merged.loc[common, 'cancer'].nunique()}")
    print(f"")
    print(f"  GDSC → TCGA replication:")
    print(f"    JUN expr × NetITH:  GDSC ρ=+0.037  →  TCGA ρ={r_expr:+.4f}")
    print(f"    JUN GRN × NetITH:   GDSC ρ=-0.749  →  TCGA ρ={r_grn:+.4f}")
    print(f"")
    
    n_jun_sig = (results_df['p_JUN_Cox'] < 0.05).sum() if 'p_JUN_Cox' in results_df.columns else 0
    n_netith_sig = (results_df['p_NetITH_Cox'] < 0.05).sum() if 'p_NetITH_Cox' in results_df.columns else 0
    print(f"  Survival predictors (nominal p<0.05):")
    print(f"    JUN: {n_jun_sig}/{len(results_df)}")
    print(f"    NetITH: {n_netith_sig}/{len(results_df)}")
    print("=" * 60)


if __name__ == "__main__":
    main()
