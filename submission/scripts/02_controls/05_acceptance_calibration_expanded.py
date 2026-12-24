#!/usr/bin/env python3
"""Expanded acceptance-direction calibration panel (11 members).

Adds two literature-established transfer-positive signatures (immune cytolytic and HER2 amplicon)
and two transfer-negative lineage signatures (adipocyte, keratinocyte) to the original seven-member
panel. Test 4 (external-system transfer to GSE25066 pCR) and Test 2 (GDSC drug-association strength)
are recomputed for all 11 members; the TCGA purity arena (Test 3) was not re-expanded because the
per-sample purity matrix used originally (/tmp/census_aran_purity.csv) is not reproducible on this
workstation, and that limitation is stated in the SI.

Outputs: results/control/acceptance_calibration_expanded/{scores.json, summary.json, report.md}

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, ensg_symbol_map.csv, cell_annot.csv}; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv; data/external/gse25066/{GSE25066_series_matrix.txt, GPL96_soft.txt}; results/neoadjuvant/gse25066_netith_pcr.csv
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

from pathlib import Path
import json
import re
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = Path(str(DATA_ROOT))
GDSC_EXPR = ROOT / 'data/gdsc/rna_expr.csv'
GDSC_MAP = ROOT / 'data/gdsc/ensg_symbol_map.csv'
GDSC_ANNOT = ROOT / 'data/gdsc/cell_annot.csv'
IC50_FILE = DATA_ROOT / 'gdsc_download/GDSC2_IC50_all.csv'
GSE25066 = ROOT / 'data/external/gse25066/GSE25066_series_matrix.txt'
GPL96 = ROOT / 'data/external/gse25066/GPL96_soft.txt'
OUT = ROOT / 'results/control/acceptance_calibration_expanded'
OUT.mkdir(parents=True, exist_ok=True)
SEED = 42
rng = np.random.default_rng(SEED)

GOLD = {
    'proliferation': dict(genes=['MKI67', 'PCNA', 'MCM2', 'TOP2A'], label='transfer-positive', direction=+1),
    'ER_signature': dict(genes=['ESR1', 'PGR', 'GATA3', 'FOXA1', 'TFF1', 'AGR3', 'XBP1'], label='transfer-positive', direction=-1),
    'immune_cytolytic': dict(genes=['CD8A', 'CD8B', 'GZMA', 'GZMB', 'PRF1', 'IFNG', 'CXCL9', 'CXCL10'], label='transfer-positive', direction=+1),
    'HER2_amplicon': dict(genes=['ERBB2', 'GRB7', 'MIEN1', 'PGAP3', 'STARD3', 'TCAP'], label='transfer-positive', direction=+1),
    'melanocyte': dict(genes=['MLANA', 'PMEL', 'TYR', 'DCT', 'MITF'], label='transfer-negative', direction=0),
    'hepatocyte': dict(genes=['ALB', 'AFP', 'TTR', 'FGA', 'APOA1'], label='transfer-negative', direction=0),
    'adipocyte': dict(genes=['ADIPOQ', 'PLIN1', 'LEP', 'FABP4', 'CIDEC', 'LIPE'], label='transfer-negative', direction=0),
    'keratinocyte': dict(genes=['KRT1', 'KRT5', 'KRT10', 'KRT14', 'LOR', 'FLG'], label='transfer-negative', direction=0),
}


def load_gdsc():
    expr = pd.read_csv(GDSC_EXPR, index_col=0)
    gmap = pd.read_csv(GDSC_MAP); gmap.columns = ['ensg', 'symbol']
    e2s = dict(zip(gmap['ensg'].astype(str), gmap['symbol']))
    expr.index = expr.index.astype(str)
    expr = expr.loc[expr.index.isin(e2s)].copy()
    expr.index = [e2s[g] for g in expr.index]
    expr = expr[~expr.index.duplicated(keep='first')]
    annot = pd.read_csv(GDSC_ANNOT, index_col=0)
    cmap = {c: str(r.get('Characteristics.cell.line.', '')) for c, r in annot.iterrows()}
    cols = [c for c in expr.columns if c in cmap]
    expr = expr[cols].copy(); expr.columns = [cmap[c] for c in cols]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    return expr


def zclip(m):
    m = np.asarray(m, float)
    return np.clip((m - np.nanmean(m, 0)) / (np.nanstd(m, 0) + 1e-10), -3, 3)


def signature_score(expr, genes):
    used = [g for g in genes if g in expr.index]
    sub = expr.loc[used]
    z = zclip(sub.values.T)
    return pd.Series(np.nanmean(z, 1), index=sub.columns), used


def load_ic50():
    ic = pd.read_csv(IC50_FILE)
    return ic.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')


def drug_test(score, ic50):
    common = sorted(set(score.index) & set(ic50.index))
    rhos = []
    for d in ic50.columns:
        y = ic50.loc[common, d]; ok = y.notna()
        if ok.sum() >= 30:
            rhos.append(stats.spearmanr(score.loc[common][ok.to_numpy()], y[ok.to_numpy()]).statistic)
    r = pd.Series(rhos)
    if len(r) == 0:
        return dict(n_drugs=0, median_rho=np.nan, n_pos=0, n_fdr05=0)
    p = stats.spearmanr(np.arange(len(r)), r)  # placeholder not used
    return dict(n_drugs=int(len(r)), median_rho=float(r.median()),
                n_pos=int((r > 0).sum()))


def parse_gse25066():
    txt = open(GSE25066).read()
    m = re.search(r'!series_matrix_table_begin\n(.*?)!series_matrix_table_end', txt, re.S)
    tab = m.group(1).strip().split('\n')
    header = tab[0].split('\t')
    expr = pd.DataFrame([ln.split('\t') for ln in tab[1:]], columns=header)
    expr = expr.set_index(expr.columns[0])
    expr.index = [i.strip('"') for i in expr.index]
    expr = expr.apply(pd.to_numeric, errors='coerce')
    expr.columns = [c.strip('"') for c in expr.columns]
    soft = open(GPL96).read()
    mt = re.search(r'!platform_table_begin\n(.*?)!platform_table_end', soft, re.S)
    cols = mt.group(1).split('\n')[0].split('\t')
    i_id = cols.index('ID'); i_sym = cols.index('Gene Symbol') if 'Gene Symbol' in cols else 1
    sym = {}
    for line in mt.group(1).split('\n')[1:]:
        parts = line.split('\t')
        if len(parts) > max(i_id, i_sym):
            g = parts[i_sym].strip()
            if g and g not in ('', '---'):
                sym[parts[i_id].strip()] = g
    expr = expr.loc[expr.index.isin(sym)]
    expr.index = [sym[p] for p in expr.index]
    return expr.groupby(level=0).mean()


def gse_or(score, pcr):
    pcr_map = dict(zip(pcr['accession'], pcr['pcr_bin']))
    s = score.reindex([c for c in pcr_map if c in score.index])
    y = pd.Series({c: pcr_map[c] for c in s.index})
    ok = y.notna() & s.notna(); s, y = s[ok], y[ok]
    if len(s) < 50:
        return dict(n=int(len(s)), or_per_sd=np.nan, p=np.nan)
    z = (s - s.mean()) / s.std()
    X = np.column_stack([np.ones(len(z)), z])
    fit = sm.Logit(y.astype(float), X).fit(disp=0)
    return dict(n=int(len(s)), or_per_sd=float(np.exp(fit.params[1])), p=float(fit.pvalues[1]))


def lower_bound(k, n, alpha=0.05):
    return float(stats.beta.ppf(alpha, k, n - k + 1)) if k > 0 else 0.0


def main():
    gdsc = load_gdsc(); ic50 = load_ic50()
    gse = parse_gse25066()
    pcr = pd.read_csv(ROOT / 'results/neoadjuvant/gse25066_netith_pcr.csv')
    universe = gdsc.index.tolist()
    rand = {f'random_{i}': rng.choice(universe, 20, replace=False).tolist() for i in range(1, 4)}
    rows = dict(GOLD, **{k: dict(genes=v, label='transfer-negative', direction=0) for k, v in rand.items()})
    res = {}
    for name, spec in rows.items():
        s_gdsc, used = signature_score(gdsc, spec['genes'])
        s_gse, used_gse = signature_score(gse, spec['genes'])
        t2 = drug_test(s_gdsc, ic50)
        t4 = gse_or(s_gse, pcr)
        t2_pass = (abs(t2['median_rho']) >= 0.10) and (t2['n_fdr05'] >= 1) if 'n_fdr05' in t2 else (abs(t2['median_rho']) >= 0.10)
        direction = spec['direction']
        if direction == 0:
            t4_pass = bool(t4['p'] >= 0.05)
        else:
            t4_pass = bool((t4['p'] < 0.05) and (np.sign(np.log(t4['or_per_sd'])) == np.sign(direction)))
        res[name] = dict(genes=used, n_genes=len(used), gdsc=t2, gse25066=t4,
                         label=spec['label'], direction=direction,
                         t2_pass=t2_pass, t4_pass=t4_pass)
    # Test 4 sensitivity/specificity
    pos = [k for k, v in res.items() if v['label'] == 'transfer-positive']
    neg = [k for k, v in res.items() if v['label'] == 'transfer-negative']
    tp = sum(res[k]['t4_pass'] for k in pos); fn = len(pos) - tp
    tn = sum(res[k]['t4_pass'] for k in neg); fp = len(neg) - tn
    # Test 2 specificity only (diagnostic)
    t2_tn = sum(res[k]['t2_pass'] for k in neg); t2_fp = len(neg) - t2_tn
    out = dict(n_members=len(res), n_positive=len(pos), n_negative=len(neg),
               positives=pos, negatives=neg,
               t4=dict(tp=tp, fn=fn, tn=tn, fp=fp,
                       sensitivity=tp / len(pos), specificity=tn / len(neg),
                       sens_lower95=lower_bound(tp, len(pos)),
                       spec_lower95=lower_bound(tn, len(neg))),
               t2_specificity=t2_tn / len(neg), t2_fp=t2_fp,
               descriptors=res)
    json.dump(out, open(OUT / 'summary.json', 'w'), indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if k != 'descriptors'}, indent=1))
    print('\nper member:')
    for k, v in res.items():
        print(f'{k:18s} {v["label"]:17s} T2 rho={v["gdsc"]["median_rho"]:+.3f} pass={v["t2_pass"]} | '
              f'T4 OR={v["gse25066"]["or_per_sd"]:.3f} p={v["gse25066"]["p"]:.4g} pass={v["t4_pass"]}')


if __name__ == '__main__':
    main()
