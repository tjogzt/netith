#!/usr/bin/env python3
"""P0 supplement: independent neoadjuvant validation, GSE20194 (MAQC-II BR, 278 samples, pCR annotated).
Fixed-network construction identical to the manuscript GSE25066 fixed-network recomputation.
Pre-specified in results/P01_supplement/P01_PROTOCOL.md (2026-11-28).

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : results/P01_supplement/GSE20194_series_matrix.txt.gz; $NETITH_DATA_ROOT/geo/GPL570.annot.gz; results/focused_genes_collectri.txt; data/collectri_network.csv
Outputs : results/P01_supplement/gse20194_netith_pcr.csv; results/P01_supplement/gse20194_summary.json
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import gzip, json, time
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / "results" / "P01_supplement"
SM = OUT / "GSE20194_series_matrix.txt.gz"
ANNOT = str(DATA_ROOT / "geo/GPL570.annot.gz")
FOCUSED = ROOT / "results" / "focused_genes_collectri.txt"

def vn_entropy(L):
    ev = np.linalg.eigvalsh(L)
    ev = ev[ev > 1e-12]
    s = ev.sum()
    if s <= 0: return 0.0
    rho = ev / s
    return float(-np.sum(rho * np.log2(rho)))

def parse_series_matrix(path):
    titles, accessions, char_lines = None, None, []
    with gzip.open(path, 'rt') as f:
        in_table = False; header = None; rows = []
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('!Sample_title'):
                titles = [p.strip().strip('"') for p in line.split('\t')[1:]]
            elif line.startswith('!Sample_geo_accession'):
                accessions = [p.strip().strip('"') for p in line.split('\t')[1:]]
            elif line.startswith('!Sample_characteristics'):
                char_lines.append([p.strip().strip('"') for p in line.split('\t')[1:]])
            elif line.startswith('!series_matrix_table_begin'):
                in_table = True
            elif line.startswith('!series_matrix_table_end'):
                break
            elif in_table:
                cells = [c.strip().strip('"') for c in line.split('\t')]
                if header is None: header = cells
                else: rows.append(cells)
    clin = {'title': titles, 'accession': accessions}
    for cl in char_lines:
        first = cl[0]
        if ':' in first:
            key = first.split(':', 1)[0].strip()
            vals = [v.split(':', 1)[1].strip() if ':' in v else v for v in cl]
            clin[key] = vals
    expr = pd.DataFrame(rows); expr.columns = header
    expr = expr.set_index(expr.columns[0])
    expr = expr.loc[:, [c != '' for c in expr.columns]]
    maxlen = max((len(v) for v in clin.values()), default=0)
    for k, v in clin.items():
        if len(v) < maxlen: clin[k] = v + [''] * (maxlen - len(v))
    return clin, expr

def parse_gpl570_annot(path):
    mapping = {}
    with gzip.open(path, 'rt', errors='replace') as f:
        header = None
        for line in f:
            if line.startswith('#') or line.startswith('!') or line.startswith('^'):
                continue
            if not line.strip(): continue
            parts = line.rstrip('\n').split('\t')
            if header is None:
                header = parts
                i_id = 0
                i_sym = header.index('Gene symbol') if 'Gene symbol' in header else 2
                continue
            if parts and parts[0].strip():
                mapping[parts[0].strip()] = parts[i_sym].strip().split('///')[0].strip() if len(parts) > i_sym else ''
    return mapping

def main():
    t0 = time.time()
    clin, expr = parse_series_matrix(SM)
    print('samples', expr.shape[1], 'probes', expr.shape[0], flush=True)
    mapping = parse_gpl570_annot(ANNOT)
    print('mapping', len(mapping), flush=True)
    expr_f = expr.apply(pd.to_numeric, errors='coerce')
    syms = [mapping.get(p, '') for p in expr_f.index]
    expr_f['symbol'] = syms
    expr_f = expr_f[expr_f['symbol'] != '']
    gexpr = expr_f.groupby('symbol').mean()
    print('genes', gexpr.shape[0], flush=True)

    focused = [g.strip() for g in open(FOCUSED).read().splitlines() if g.strip()]
    net = pd.read_csv(ROOT / 'data' / 'collectri_network.csv')
    genes = [g for g in focused if g in gexpr.index]
    net_f = net[net['source'].isin(genes) & net['target'].isin(genes)]
    edges = [(r['source'], r['target'], abs(float(r['weight']))) for _, r in net_f.iterrows()]
    print('focused genes detected', len(genes), 'edges', len(edges), flush=True)

    X = gexpr.loc[genes].values.astype(float)
    Z = (X - X.mean(1, keepdims=True)) / (X.std(1, keepdims=True) + 1e-10)
    Z = np.clip(Z, -3, 3)
    gi = {g: i for i, g in enumerate(genes)}
    n = X.shape[1]
    netith = np.full(n, np.nan)
    for s in range(n):
        A = np.zeros((len(genes), len(genes)))
        for (src, dst, w) in edges:
            A[gi[src], gi[dst]] = w * abs(Z[gi[src], s]) * abs(Z[gi[dst], s])
        A = A + A.T
        deg = A.sum(1); tr = deg.sum()
        if tr < 1e-10: netith[s] = 0.0; continue
        netith[s] = vn_entropy(np.diag(deg) - A)
    print('NetITH median %.3f n=%d (%.0fs)' % (np.nanmedian(netith), np.isfinite(netith).sum(), time.time()-t0), flush=True)

    cdf = pd.DataFrame({'accession': [str(c) for c in gexpr.columns], 'NetITH': netith})
    for k, v in clin.items():
        if k in ('title','accession'): continue
        if len(v) == len(cdf): cdf[k] = v
    cdf['pcr_bin'] = cdf['pcr_vs_rd'].astype(str).str.lower().map(lambda x: 1 if x=='pcr' else (0 if x=='rd' else np.nan))
    cdf = cdf.dropna(subset=['pcr_bin']).reset_index(drop=True)
    print('analysable', len(cdf), 'pCR', int(cdf.pcr_bin.sum()), flush=True)

    import statsmodels.api as sm
    cdf['z'] = (cdf['NetITH'] - cdf['NetITH'].mean()) / cdf['NetITH'].std()
    m = sm.Logit(cdf['pcr_bin'], sm.add_constant(cdf['z'])).fit(disp=0)
    orv = float(np.exp(m.params['z'])); lo, hi = np.exp(m.conf_int().loc['z'])
    pval = float(m.pvalues['z'])
    print('OR per SD %.3f [%.3f-%.3f] p=%.4f' % (orv, lo, hi, pval), flush=True)
    mw = mannwhitneyu(cdf.loc[cdf.pcr_bin==1,'NetITH'], cdf.loc[cdf.pcr_bin==0,'NetITH'])
    print('MW p=%.4f' % mw.pvalue, flush=True)
    tert = pd.qcut(cdf['NetITH'], 3, labels=['low','mid','high'])
    rates = cdf.groupby(tert, observed=True)['pcr_bin'].agg(['mean','count'])
    print(rates.to_string(), flush=True)
    if 'er_status' in cdf.columns:
        cdf['er_pos'] = cdf['er_status'].astype(str).str.upper().str.contains('POS')
        for er in [True, False]:
            sub = cdf[cdf.er_pos == er]
            if len(sub) >= 30:
                m2 = sm.Logit(sub['pcr_bin'], sm.add_constant(sub['z'])).fit(disp=0)
                print('ER%s n=%d OR=%.3f p=%.4f' % ('+' if er else '-', len(sub), float(np.exp(m2.params['z'])), float(m2.pvalues['z'])), flush=True)
    if 'treatment code' in cdf.columns:
        for tc in sorted(set(cdf['treatment code'].astype(str))):
            sub = cdf[cdf['treatment code'].astype(str)==tc]
            if len(sub) >= 40:
                m3 = sm.Logit(sub['pcr_bin'], sm.add_constant(sub['z'])).fit(disp=0)
                print('tx=%s n=%d OR=%.3f p=%.4f' % (tc, len(sub), float(np.exp(m3.params['z'])), float(m3.pvalues['z'])), flush=True)

    cdf.to_csv(OUT / 'gse20194_netith_pcr.csv', index=False)
    summary = {
        'cohort': 'GSE20194', 'n': int(len(cdf)), 'n_pcr': int(cdf.pcr_bin.sum()),
        'netith_median': float(cdf.NetITH.median()),
        'or_per_sd': orv, 'ci': [float(lo), float(hi)], 'p': pval,
        'mw_p': float(mw.pvalue),
        'pcr_rate_high_vs_low_tertile': float(rates['mean'].iloc[-1] - rates['mean'].iloc[0]),
        'pcr_rate_by_tertile': [float(x) for x in rates['mean']],
        'tertile_n': [int(x) for x in rates['count']],
        'n_edges': len(edges), 'n_genes': len(genes),
    }
    (OUT / 'gse20194_summary.json').write_text(json.dumps(summary, indent=1))
    print('DONE', json.dumps(summary), flush=True)

if __name__ == '__main__':
    main()
