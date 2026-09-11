from pathlib import Path
import os
"""DepMap 26Q1 version audit: recompute differential dependency (high vs low
NetITH GDSC lines) on the 26Q1 Chronos matrix with the identical pipeline
logic as run_depmap_crispr.py, and compare against the manuscript numbers
(14/3,456 FDR<0.05; NCKAP1L d=-1.56)."""
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, ttest_ind
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))

ROOT = Path(__file__).resolve().parent.parent.parent
CRISPR = f'{DATA_ROOT}/data/CRISPRGeneEffect.csv'

crispr = pd.read_csv(CRISPR, index_col=0)
crispr.index = crispr.index.str.upper()
print("26Q1 Chronos:", crispr.shape)

meta = pd.read_csv(f'{ROOT}/data/external/depmap_metadata.csv')
print("metadata cols:", meta.columns.tolist()[:6], len(meta))

netith = pd.read_csv(f'{ROOT}/results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH'].dropna()
# map GDSC cell line -> DepMap model (via metadata name_key)
name_col = [c for c in meta.columns if 'name' in c.lower()]
print("name cols:", name_col)
# use StrippedCellLineName-like mapping
key = None
for c in ['name_key', 'stripped_cell_line_name', 'cell_line_name', 'ModelID']:
    if c in meta.columns:
        key = c; break
print("key:", key)
# Build mapping gdsc_name -> depmap id
mapping = {}
for _, r in meta.iterrows():
    for c in name_col:
        nm = str(r[c]).strip().upper()
        if nm and nm != 'NAN':
            mapping[nm] = r['ModelID'] if 'ModelID' in meta.columns else r['depmap_id']
# GDSC cell names
annot = pd.read_csv(f'{ROOT}/data/gdsc/cell_annot.csv', index_col=0)
cl_map = {cel: str(row.get('Characteristics.cell.line.','')).strip().upper() for cel, row in annot.iterrows()}
netith.index = [cl_map.get(i, i) for i in netith.index]

matched = []
for gdsc_name, v in netith.items():
    depid = mapping.get(gdsc_name)
    if depid is not None and depid in crispr.index:
        matched.append((gdsc_name, depid, v))
print("matched lines:", len(matched))
if len(matched) < 100:
    # fallback: try direct name match on crispr index
    direct = [g for g in netith.index if g in crispr.index]
    print("direct name matches:", len(direct))
    if len(direct) > len(matched):
        matched = [(g, g, netith[g]) for g in direct]

df = pd.DataFrame(matched, columns=['gdsc','depmap','netith'])
hi = df[df['netith'] >= df['netith'].median()]['depmap']
lo = df[df['netith'] < df['netith'].median()]['depmap']
print(f"high: {len(hi)}, low: {len(lo)}")

rows = []
for gene in crispr.columns:
    h = crispr.loc[hi, gene].dropna().astype(float)
    l = crispr.loc[lo, gene].dropna().astype(float)
    if len(h) < 20 or len(l) < 20: continue
    if h.std() == 0 and l.std() == 0: continue
    d = (h.mean() - l.mean()) / np.sqrt((h.var(ddof=1) + l.var(ddof=1)) / 2)
    t, p = ttest_ind(h, l, equal_var=False)
    rows.append({'gene': gene, 'd': d, 'p': p, 'n_high': len(h), 'n_low': len(l)})
res = pd.DataFrame(rows)
res['fdr'] = multipletests(res['p'], method='fdr_bh')[1]
sig = res[res['fdr'] < 0.05].sort_values('fdr')
print(f"\ntested: {len(res)}; FDR<0.05: {len(sig)}")
if len(sig):
    print(sig.head(5).to_string())
    top = sig.loc[sig['d'].abs().idxmax()]
    print(f"max |d|: {top['gene']} d={top['d']:.2f} (FDR={top['fdr']:.2g})")
res.to_csv(f'{ROOT}/results/control/depmap_26q1_audit.csv', index=False)
print("saved results/control/depmap_26q1_audit.csv")
