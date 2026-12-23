#!/usr/bin/env python3
"""GSE20194 reduced-construction sensitivity (top-300 variable genes, as in the GSE25066 legacy variant).
Pre-specified rule: the fixed 239-gene construction is primary; this is a sensitivity analysis.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
Inputs  : Dataset paths resolved through `scripts/netith_paths.py` and the path definitions in this file.
Outputs : Result tables and figures under the repository `results/` tree (paths defined in this file).
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import gzip, json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement'
SM = OUT / 'GSE20194_series_matrix.txt.gz'

def vn_entropy(L):
    ev=np.linalg.eigvalsh(L); ev=ev[ev>1e-12]; s=ev.sum()
    if s<=0: return 0.0
    rho=ev/s
    return float(-np.sum(rho*np.log2(rho)))

def parse_series_matrix(path):
    titles, accessions, char_lines = None, None, []
    with gzip.open(path,'rt') as f:
        in_table=False; header=None; rows=[]
        for line in f:
            line=line.rstrip('\n')
            if line.startswith('!Sample_geo_accession'): accessions=[p.strip().strip('"') for p in line.split('\t')[1:]]
            elif line.startswith('!Sample_characteristics'): char_lines.append([p.strip().strip('"') for p in line.split('\t')[1:]])
            elif line.startswith('!series_matrix_table_begin'): in_table=True
            elif line.startswith('!series_matrix_table_end'): break
            elif in_table:
                cells=[c.strip().strip('"') for c in line.split('\t')]
                if header is None: header=cells
                else: rows.append(cells)
    clin={}
    for cl in char_lines:
        first=cl[0]
        if ':' in first:
            key=first.split(':',1)[0].strip()
            vals=[v.split(':',1)[1].strip() if ':' in v else v for v in cl]
            clin[key]=vals
    expr=pd.DataFrame(rows); expr.columns=header; expr=expr.set_index(expr.columns[0])
    expr=expr.loc[:,[c!='' for c in expr.columns]]
    return clin, expr

# probe->symbol from GPL570
mapping={}
with gzip.open(str(DATA_ROOT / "geo/GPL570.annot.gz"),'rt',errors='replace') as f:
    header=None
    for line in f:
        if line.startswith('#') or line.startswith('!') or line.startswith('^'): continue
        if not line.strip(): continue
        parts=line.rstrip('\n').split('\t')
        if header is None:
            header=parts; i_sym=header.index('Gene symbol') if 'Gene symbol' in header else 2; continue
        if parts and parts[0].strip(): mapping[parts[0].strip()]=parts[i_sym].strip().split('///')[0].strip()

clin, expr = parse_series_matrix(SM)
expr_f=expr.apply(pd.to_numeric,errors='coerce')
expr_f['symbol']=[mapping.get(p,'') for p in expr_f.index]
expr_f=expr_f[expr_f['symbol']!='']
gexpr=expr_f.groupby('symbol').mean()
net=pd.read_csv(ROOT/'data'/'collectri_network.csv')
genes_in=set(gexpr.index)
top300=gexpr.var(axis=1).sort_values(ascending=False).index[:300].tolist()
net_f=net[net.source.isin(top300)&net.target.isin(top300)]
edges=[(r.source,r.target,abs(float(r.weight))) for _,r in net_f.iterrows()]
X=gexpr.loc[top300].values.astype(float)
Z=(X-X.mean(1,keepdims=True))/(X.std(1,keepdims=True)+1e-10); Z=np.clip(Z,-3,3)
gi={g:i for i,g in enumerate(top300)}
netith=np.full(X.shape[1],np.nan)
for s in range(X.shape[1]):
    A=np.zeros((300,300))
    for src,dst,w in edges: A[gi[src],gi[dst]]=w*abs(Z[gi[src],s])*abs(Z[gi[dst],s])
    A=A+A.T; deg=A.sum(1); tr=deg.sum()
    if tr<1e-10: netith[s]=0.0; continue
    netith[s]=vn_entropy(np.diag(deg)-A)
cdf=pd.DataFrame({'accession':[str(c) for c in gexpr.columns],'NetITH':netith})
for k,v in clin.items():
    if k in ('title','accession'): continue
    if len(v)==len(cdf): cdf[k]=v
cdf['pcr_bin']=cdf['pcr_vs_rd'].astype(str).str.lower().map(lambda x: 1 if x=='pcr' else (0 if x=='rd' else np.nan))
cdf=cdf.dropna(subset=['pcr_bin'])
import statsmodels.api as sm
cdf['z']=(cdf.NetITH-cdf.NetITH.mean())/cdf.NetITH.std()
m=sm.Logit(cdf.pcr_bin,sm.add_constant(cdf.z)).fit(disp=0)
mw=mannwhitneyu(cdf.loc[cdf.pcr_bin==1,'NetITH'],cdf.loc[cdf.pcr_bin==0,'NetITH'])
out=dict(construction='top300_variable', n=int(len(cdf)), n_pcr=int(cdf.pcr_bin.sum()),
         n_genes=300, n_edges=len(edges),
         or_per_sd=float(np.exp(m.params.z)), ci=[float(np.exp(m.conf_int().loc['z',0])),float(np.exp(m.conf_int().loc['z',1]))],
         p=float(m.pvalues.z), mw_p=float(mw.pvalue))
print(json.dumps(out,indent=1))
(OUT/'gse20194_reduced_construction_summary.json').write_text(json.dumps(out,indent=1))
