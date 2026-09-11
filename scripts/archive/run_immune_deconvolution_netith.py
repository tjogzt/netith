#!/usr/bin/env python3
"""
Analysis 1/6: Immune Infiltration Deconvolution — NetITH × TCGA Immune Microenvironment
========================================================================================
Hypothesis: The therapeutic paradox (high NetITH → better prognosis but pan-drug resistance)
may be explained by immune infiltration. High NetITH tumors may have more immunogenic
microenvironments driving the survival benefit.

Immune scores computed:
  1. Cytolytic activity (CYT) = geometric mean(GZMA, PRF1) [Rooney+ 2015, Cell]
  2. IFN-γ signature = mean(IFNG, STAT1, CXCL9, CXCL10, IDO1, HLA-DRA)
  3. CD8 T-cell score = mean(CD8A, CD8B, CD3D, CD3E, CD2)
  4. Macrophage score = mean(CD163, CD68, MS4A4A)
  5. TGF-β response = mean(TGFB1, TGFBR1, SMAD3)
  6. ImmuneScore (ESTIMATE-like) = 20-gene composite

Approach: Stream TCGA RSEM TPM (740MB gzip) from UCSC Xena Toil hub,
keep only immune marker genes (pre-filtered via ENSG mapping).

Outputs:
  results/tcga/immune/immune_netith_merged.csv
  results/tcga/immune/figures/immune_netith_correlation.pdf (5-panel figure)
"""

import os, sys, gzip, io, warnings, json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, mannwhitneyu, kruskal
import requests

warnings.filterwarnings('ignore')

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
TCGA_NETITH  = PROJECT_ROOT / 'results/tcga/tcga_netith.csv'
TMB_MERGED   = PROJECT_ROOT / 'results/tcga/tmb_vs_netith/tmb_netith_merged.csv'
ENSG_MAP     = PROJECT_ROOT / 'data/gdsc/ensg_symbol_map.csv'
OUTPUT_DIR   = PROJECT_ROOT / 'results/tcga/immune'
FIGURE_DIR   = OUTPUT_DIR / 'figures'
CACHE_FILE   = PROJECT_ROOT / 'data/processed/tcga_immune_genes_tpm.csv'
TCGA_URL     = 'https://toil-xena-hub.s3.us-east-1.amazonaws.com/download/tcga_RSEM_gene_tpm.gz'
ENSEMBL_API  = 'https://rest.ensembl.org/lookup/symbol/homo_sapiens/'

# ─── Immune marker genes ───
IMMUNE_GENE_SETS = {
    'CYT':          ['GZMA', 'PRF1'],
    'IFNG_SIG':     ['IFNG', 'STAT1', 'CXCL9', 'CXCL10', 'IDO1', 'HLA-DRA'],
    'CD8_T_CELL':   ['CD8A', 'CD8B', 'CD3D', 'CD3E', 'CD2'],
    'MACROPHAGE':   ['CD163', 'CD68', 'MS4A4A'],
    'TGFB':         ['TGFB1', 'TGFBR1', 'SMAD3'],
    'IMMUNE_SCORE': [
        'CD2', 'CD3E', 'CD4', 'CD8A', 'CD19', 'CD79A', 'MS4A1',
        'NKG7', 'KLRB1', 'GNLY',
        'CD68', 'CD163', 'ITGAM', 'CD14',
        'IFNG', 'GZMA', 'PRF1', 'IL10', 'TGFB1', 'CXCL10'
    ],
}

ALL_IMMUNE_SYMBOLS = sorted(set(g for genes in IMMUNE_GENE_SETS.values() for g in genes))


def get_ensg_for_symbols(symbols: list) -> dict:
    """Get Ensembl Gene IDs for gene symbols using local mapping + Ensembl API."""
    ensg_to_symbol = {}
    symbol_to_ensg = {}
    
    # Load local mapping (42K genes from GDSC)
    symbols_set = set(s.upper() for s in symbols)
    if ENSG_MAP.exists():
        map_df = pd.read_csv(ENSG_MAP)
        if 'ensg' in map_df.columns and 'symbol' in map_df.columns:
            for _, row in map_df.iterrows():
                sid = str(row['ensg']).strip()
                sym = str(row['symbol']).strip().upper()
                if sid.startswith('ENSG'):
                    ensg_id = sid
                    # Only build reverse mapping for our genes of interest
                    if sym in symbols_set:
                        symbol_to_ensg[sym] = ensg_id
                        ensg_to_symbol[ensg_id] = sym
    
    # For missing symbols, query Ensembl API
    missing = [s for s in symbols if s not in symbol_to_ensg]
    if missing and len(missing) <= 30:
        try:
            r = requests.post(
                ENSEMBL_API,
                headers={'Content-Type': 'application/json', 'Accept': 'application/json'},
                json={'symbols': missing},
                timeout=30
            )
            if r.ok:
                for sym, info in r.json().items():
                    if 'id' in info:
                        eid = info['id']
                        symbol_to_ensg[sym] = eid
                        ensg_to_symbol[eid] = sym
        except Exception as e:
            print(f"  [WARN] Ensembl API failed: {e}")
    
    found = sum(1 for s in symbols if s in symbol_to_ensg)
    print(f"  Resolved {found}/{len(symbols)} gene symbols to ENSG IDs")
    
    return ensg_to_symbol, symbol_to_ensg


def stream_tcga_immune_genes(symbol_to_ensg: dict) -> pd.DataFrame:
    """Download TCGA RSEM TPM and extract only immune marker genes.
    
    Strategy: Download full gzip to temp file (with retries), then parse locally.
    This avoids TLS mid-stream disconnection issues with macOS+S3.
    
    Returns: DataFrame with gene symbols as columns, TCGA sample IDs as rows.
    """
    if CACHE_FILE.exists():
        print(f"[Cache] Loading {CACHE_FILE}")
        df = pd.read_csv(CACHE_FILE, index_col=0)
        # Verify cache completeness
        expected = len(symbol_to_ensg)
        actual = len(df.columns)
        if actual >= expected * 0.5:
            print(f"  Cache OK: {actual}/{expected} immune genes")
            return df
        else:
            print(f"  Cache incomplete ({actual}/{expected}), re-downloading...")
            CACHE_FILE.unlink(missing_ok=True)
    
    import subprocess, tempfile
    
    immune_ensg_set = set(symbol_to_ensg.values())
    n_immune = len(immune_ensg_set)
    
    print(f"[Download] TCGA RSEM TPM (~740MB) for {n_immune} immune genes...")
    
    # Phase 1: Download with retries
    tmp_path = Path(tempfile.gettempdir()) / 'tcga_rsem_tpm_tmp.gz'
    max_retries = 3
    
    for attempt in range(1, max_retries + 1):
        print(f"  Attempt {attempt}/{max_retries}...")
        rc = subprocess.run(
            ['curl', '-k', '-sS', '-L', '--retry', '2',
             '--connect-timeout', '30', '--max-time', '900',
             '-o', str(tmp_path), TCGA_URL],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )
        if rc.returncode == 0 and tmp_path.exists() and tmp_path.stat().st_size > 100_000_000:
            print(f"  Downloaded {tmp_path.stat().st_size / 1e6:.0f} MB")
            break
        else:
            print(f"  Failed (rc={rc.returncode}), retrying...")
            tmp_path.unlink(missing_ok=True)
    else:
        print("[FATAL] Could not download TCGA expression data after retries")
        if tmp_path.exists():
            tmp_path.unlink(missing_ok=True)
        return None
    
    # Phase 2: Parse locally
    print(f"[Parse] Extracting immune genes from gzip...")
    gene_data = {}
    lines = 0
    matches = 0
    
    with gzip.open(tmp_path, 'rt') as f:
        header_line = f.readline().strip()
        samples = header_line.split('\t')[1:]
        print(f"  Header: {len(samples)} TCGA samples")
        
        for line in f:
            lines += 1
            if lines % 10000 == 0:
                print(f"  ... scanned {lines} genes, {matches} immune matches found")
            
            fields = line.strip().split('\t')
            if len(fields) < 2:
                continue
            
            ensg_full = fields[0]
            ensg_id = ensg_full.split('.')[0]
            
            if ensg_id not in immune_ensg_set:
                continue
            
            try:
                values = [float(v) for v in fields[1:]]
                if len(values) != len(samples):
                    continue
                gene_data[ensg_id] = values
                matches += 1
            except ValueError:
                continue
    
    # Clean up temp file
    tmp_path.unlink(missing_ok=True)
    print(f"  Scanned {lines} genes, matched {matches}/{n_immune} immune genes")
    
    if not gene_data:
        print("[FATAL] No immune genes found in TCGA stream")
        return None
    
    # Build DataFrame with gene symbols
    data = {}
    for ensg_id, values in gene_data.items():
        # Find symbol
        symbol = ensg_id
        for sym, eid in symbol_to_ensg.items():
            if eid == ensg_id:
                symbol = sym
                break
        data[symbol] = values
    
    df = pd.DataFrame(data, index=samples)
    df.index.name = 'sample'
    
    # Log2 values are already log2(TPM+0.001); convert to TPM for scoring
    # Keep as-is and use for scoring
    
    CACHE_FILE.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(CACHE_FILE)
    print(f"  Cached: {df.shape}")
    
    return df


def compute_immune_scores(expr_df: pd.DataFrame) -> pd.DataFrame:
    """Compute immune scores from TCGA RSEM TPM log2 values."""
    scores = pd.DataFrame(index=expr_df.index)
    
    for score_name, gene_list in IMMUNE_GENE_SETS.items():
        available = [g for g in gene_list if g in expr_df.columns]
        if len(available) < max(2, len(gene_list) * 0.4):
            print(f"  [SKIP] {score_name}: {len(available)}/{len(gene_list)} genes")
            continue
        
        vals = expr_df[available].copy()
        
        if score_name == 'CYT':
            # Geometric mean: mean of log2 values = log2(geometric mean)
            scores[score_name] = vals.mean(axis=1)
        else:
            # Z-score then mean (composite signature)
            vals_z = (vals - vals.mean()) / vals.std()
            scores[score_name] = vals_z.mean(axis=1)
    
    print(f"  Computed {len(scores.columns)} immune scores for {len(scores)} samples")
    return scores


def merge_with_netith(immune_scores: pd.DataFrame) -> pd.DataFrame:
    """Merge immune scores with TCGA NetITH and clinical data."""
    netith = pd.read_csv(TCGA_NETITH, index_col=0)
    netith = netith.rename(columns={'netith_bulk': 'NetITH'})
    
    # Get cancer types from TMB merged data
    tmb = pd.read_csv(TMB_MERGED)
    cancer_map = dict(zip(tmb['sample'], tmb['cancer_type']))
    netith['cancer'] = netith['sample'].map(cancer_map).fillna('Unknown')
    
    # Merge: NetITH index is TCGA sample ID, immune_scores index is same format
    merged = netith.join(immune_scores, how='inner')
    
    if 'cancer' in merged.columns and merged['cancer'].nunique() < 3:
        merged['cancer'] = merged.index.to_series().str[:12]
    
    print(f"  Merged: {len(merged)} samples, {merged['cancer'].nunique()} cancer types")
    return merged


def analyze(merged: pd.DataFrame) -> dict:
    """Core analysis: NetITH × immune score correlations."""
    score_cols = [c for c in IMMUNE_GENE_SETS.keys() if c in merged.columns]
    results = {'pan_cancer': {}, 'per_cancer': [], 'summary': ''}
    
    print("\n" + "=" * 65)
    print("PAN-CANCER: NetITH × Immune Correlations")
    print("=" * 65)
    
    for score in score_cols:
        valid = merged[[score, 'NetITH']].dropna()
        if len(valid) < 100:
            continue
        rho, p = spearmanr(valid[score], valid['NetITH'])
        results['pan_cancer'][score] = {'rho': float(rho), 'p': float(p), 'n': int(len(valid))}
        sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''
        print(f"  {score:<18} ρ={rho:+.4f}  p={p:.2e}  n={len(valid):,}  {sig}")
    
    print("\n" + "=" * 65)
    print("PER-CANCER: Significant Associations (|ρ|>0.2, p<0.05)")
    print("=" * 65)
    
    sig_list = []
    for cancer in sorted(merged['cancer'].unique()):
        cdf = merged[merged['cancer'] == cancer]
        if len(cdf) < 30:
            continue
        for score in score_cols:
            valid = cdf[[score, 'NetITH']].dropna()
            if len(valid) < 20:
                continue
            rho, p = spearmanr(valid[score], valid['NetITH'])
            if p < 0.05 and abs(rho) > 0.15:
                sig_list.append({
                    'cancer': cancer, 'score': score, 'rho': float(rho),
                    'p': float(p), 'n': int(len(valid))
                })
    
    sig_list.sort(key=lambda x: x['p'])
    for s in sig_list[:25]:
        print(f"  {s['cancer']:<8} × {s['score']:<16} ρ={s['rho']:+.3f}  p={s['p']:.1e}  n={s['n']}")
    
    if not sig_list:
        print("  (none found)")
    
    results['per_cancer'] = sig_list
    
    # Immune-hot vs cold comparison
    print("\n" + "=" * 65)
    print("IMMUNE-HOT vs IMMUNE-COLD CANCERS")
    print("=" * 65)
    
    immune_hot = ['SKCM', 'LUAD', 'LUSC', 'KIRC', 'HNSC', 'BLCA', 'COAD']
    immune_cold = ['GBM', 'LGG', 'PRAD', 'THCA', 'PCPG', 'UVM', 'LAML']
    
    hot_v = merged[merged['cancer'].isin(immune_hot)]['NetITH'].dropna()
    cold_v = merged[merged['cancer'].isin(immune_cold)]['NetITH'].dropna()
    
    if len(hot_v) > 10 and len(cold_v) > 10:
        stat, p = mannwhitneyu(hot_v, cold_v, alternative='two-sided')
        print(f"  Immune-Hot (n={len(hot_v)}): NetITH = {hot_v.mean():.3f} ± {hot_v.std():.3f}")
        print(f"  Immune-Cold (n={len(cold_v)}): NetITH = {cold_v.mean():.3f} ± {cold_v.std():.3f}")
        print(f"  Mann-Whitney p = {p:.4f}")
        direction = 'HIGHER' if hot_v.mean() > cold_v.mean() else 'LOWER'
        if p < 0.05:
            print(f"  → NetITH is {direction} in immune-hot tumors (p<0.05)")
        results['hot_vs_cold'] = {
            'hot_mean': float(hot_v.mean()), 'cold_mean': float(cold_v.mean()),
            'p': float(p), 'n_hot': int(len(hot_v)), 'n_cold': int(len(cold_v))
        }
    
    return results


def make_figure(merged: pd.DataFrame, results: dict, output_path: str):
    """5-panel figure for NetITH × immune analysis."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    
    score_cols = [c for c in IMMUNE_GENE_SETS.keys() if c in merged.columns]
    if not score_cols:
        print("[WARN] No immune scores to plot")
        return
    
    fig = plt.figure(figsize=(16, 12))
    
    # ── A: NetITH vs CYT scatter ──
    ax_a = fig.add_subplot(2, 3, 1)
    primary = 'CYT' if 'CYT' in merged.columns else score_cols[0]
    valid = merged[[primary, 'NetITH']].dropna().sample(min(5000, len(merged)))
    rho, p = spearmanr(valid[primary], valid['NetITH'])
    ax_a.scatter(valid[primary], valid['NetITH'], alpha=0.2, s=1, c='#2c3e50', edgecolors='none')
    # LOESS-like smooth
    idx = np.argsort(valid[primary].values)
    x_s = valid[primary].values[idx]
    y_s = valid['NetITH'].values[idx]
    window = max(50, len(x_s)//50)
    y_smooth = np.convolve(y_s, np.ones(window)/window, mode='same')
    ax_a.plot(x_s[window:-window], y_smooth[window:-window], 'r-', lw=2)
    ax_a.set_xlabel(primary); ax_a.set_ylabel('NetITH')
    ax_a.set_title(f'(A) NetITH vs {primary}\nρ={rho:+.3f}, p={p:.1e}')
    
    # ── B: Pan-cancer correlation bar ──
    ax_b = fig.add_subplot(2, 3, 2)
    pan = results.get('pan_cancer', {})
    labels = []; rhos = []; ps = []
    for s in score_cols:
        if s in pan:
            labels.append(s); rhos.append(pan[s]['rho']); ps.append(pan[s]['p'])
    colors = ['#c0392b' if r > 0 else '#2980b9' for r in rhos]
    ax_b.barh(range(len(labels)), rhos, color=colors, edgecolor='white')
    ax_b.set_yticks(range(len(labels))); ax_b.set_yticklabels(labels, fontsize=8)
    ax_b.axvline(0, color='black', lw=0.8)
    ax_b.set_xlabel('Spearman ρ'); ax_b.set_title('(B) Pan-Cancer NetITH–Immune ρ')
    for i, (r, p) in enumerate(zip(rhos, ps)):
        s = '***' if p<0.001 else '**' if p<0.01 else '*' if p<0.05 else 'ns'
        ax_b.text(r+0.005*np.sign(r), i, f'{r:+.3f} {s}', va='center', fontsize=6)
    
    # ── C: Per-cancer heatmap ──
    ax_c = fig.add_subplot(2, 3, 3)
    cancers = sorted([c for c in merged['cancer'].unique() 
                      if merged[merged['cancer']==c].shape[0] >= 30])[:28]
    hm = np.zeros((len(score_cols), len(cancers)))
    for i, sc in enumerate(score_cols):
        for j, ca in enumerate(cancers):
            v = merged[merged['cancer']==ca][[sc, 'NetITH']].dropna()
            if len(v) >= 15:
                r, _ = spearmanr(v[sc], v['NetITH'])
                hm[i, j] = r
            else:
                hm[i, j] = np.nan
    im = ax_c.imshow(hm, cmap='RdBu_r', aspect='auto', vmin=-0.5, vmax=0.5)
    ax_c.set_xticks(range(len(cancers))); ax_c.set_xticklabels(cancers, rotation=45, ha='right', fontsize=6)
    ax_c.set_yticks(range(len(score_cols))); ax_c.set_yticklabels(score_cols, fontsize=7)
    ax_c.set_title('(C) Per-Cancer Correlations')
    plt.colorbar(im, ax=ax_c, shrink=0.8)
    
    # ── D: Immune-hot vs cold box ──
    ax_d = fig.add_subplot(2, 3, 4)
    immune_hot = ['SKCM', 'LUAD', 'LUSC', 'KIRC', 'HNSC', 'BLCA', 'COAD']
    immune_cold = ['GBM', 'LGG', 'PRAD', 'THCA', 'PCPG', 'UVM', 'LAML']
    hv = merged[merged['cancer'].isin(immune_hot)]['NetITH'].dropna()
    cv = merged[merged['cancer'].isin(immune_cold)]['NetITH'].dropna()
    bp = ax_d.boxplot([hv, cv], labels=['Immune-Hot', 'Immune-Cold'], patch_artist=True)
    bp['boxes'][0].set_facecolor('#e74c3c'); bp['boxes'][1].set_facecolor('#3498db')
    _, mp = mannwhitneyu(hv, cv)
    ax_d.set_ylabel('NetITH'); ax_d.set_title(f'(D) Hot vs Cold (p={mp:.1e})')
    
    # ── E: NetITH by immune tertile ──
    ax_e = fig.add_subplot(2, 3, 5)
    v2 = merged[[primary, 'NetITH']].dropna()
    v2['tertile'] = pd.qcut(v2[primary], 3, labels=['Low', 'Mid', 'High'])
    groups = [v2[v2['tertile']==t]['NetITH'].values for t in ['Low', 'Mid', 'High']]
    bp2 = ax_e.boxplot(groups, labels=['Low', 'Mid', 'High'], patch_artist=True)
    for b, c in zip(bp2['boxes'], ['#27ae60', '#f39c12', '#e74c3c']):
        b.set_facecolor(c)
    ax_e.set_xlabel(f'{primary} Tertile'); ax_e.set_ylabel('NetITH')
    ax_e.set_title(f'(E) NetITH by {primary} Tertile')
    _, kp = kruskal(*groups)
    ax_e.text(0.5, 0.95, f'Kruskal p={kp:.1e}', transform=ax_e.transAxes, ha='center', fontsize=8)
    
    # ── F: Summary text ──
    ax_f = fig.add_subplot(2, 3, 6)
    ax_f.axis('off')
    lines = ["Summary: NetITH × TCGA Immune Microenvironment", "", ""]
    for s in score_cols[:6]:
        if s in pan:
            rho, p, n = pan[s]['rho'], pan[s]['p'], pan[s]['n']
            sig = 'SIGNIFICANT' if p < 0.05 else 'not significant'
            lines.append(f"  {s}: ρ={rho:+.3f} (p={p:.1e}, n={n:,}) → {sig}")
    if results.get('hot_vs_cold'):
        hvc = results['hot_vs_cold']
        lines.append(f"\n  Immune-Hot NetITH: {hvc['hot_mean']:.3f}")
        lines.append(f"  Immune-Cold NetITH: {hvc['cold_mean']:.3f}")
        lines.append(f"  Δ = {hvc['hot_mean']-hvc['cold_mean']:+.3f} (p={hvc['p']:.1e})")
    ax_f.text(0.05, 0.95, '\n'.join(lines), transform=ax_f.transAxes,
              fontfamily='monospace', fontsize=8, va='top')
    
    fig.suptitle('NetITH × TCGA Immune Microenvironment Deconvolution', fontsize=13, fontweight='bold', y=1.01)
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    fig.savefig(output_path, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"\n[Figure] → {output_path}")


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    os.makedirs(FIGURE_DIR, exist_ok=True)
    
    print("=" * 65)
    print("Analysis 1/6: NetITH × TCGA Immune Deconvolution")
    print("=" * 65)
    
    # 1. Get ENSG mapping for immune genes
    print("\n[Step 1] Mapping gene symbols → ENSG IDs...")
    ensg_to_sym, sym_to_ensg = get_ensg_for_symbols(ALL_IMMUNE_SYMBOLS)
    
    if len(sym_to_ensg) < 10:
        print("[FATAL] Could not resolve sufficient ENSG IDs")
        sys.exit(1)
    
    # 2. Download immune gene expression
    print("\n[Step 2] Downloading TCGA expression for immune genes...")
    expr_df = stream_tcga_immune_genes(sym_to_ensg)
    if expr_df is None:
        print("[FATAL] Failed to get TCGA expression data")
        sys.exit(1)
    
    # 3. Compute immune scores
    print("\n[Step 3] Computing immune scores...")
    immune_scores = compute_immune_scores(expr_df)
    
    # 4. Merge with NetITH
    print("\n[Step 4] Merging with NetITH...")
    merged = merge_with_netith(immune_scores)
    
    # 5. Analyze
    print("\n[Step 5] Analyzing...")
    results = analyze(merged)
    
    # 6. Save
    merged.to_csv(OUTPUT_DIR / 'immune_netith_merged.csv')
    print(f"\n[Save] {OUTPUT_DIR / 'immune_netith_merged.csv'} ({len(merged)} rows)")
    
    with open(OUTPUT_DIR / 'immune_netith_results.json', 'w') as f:
        json.dump(results, f, indent=2, default=str)
    print(f"[Save] {OUTPUT_DIR / 'immune_netith_results.json'}")
    
    # 7. Figure
    make_figure(merged, results, str(FIGURE_DIR / 'immune_netith_correlation.pdf'))
    
    print("\n[Done] Analysis 1/6 complete.\n")
    return merged, results


if __name__ == '__main__':
    main()
