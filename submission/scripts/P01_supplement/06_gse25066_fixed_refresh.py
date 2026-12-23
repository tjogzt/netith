#!/usr/bin/env python3
"""Refresh Supplementary_Table_26 with the fixed 239-gene construction (pre-specified primary).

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
DATA = Path(str(REPO_ROOT / "data/external/gse25066"))
OUT = ROOT / 'results' / 'P01_supplement'

def vn_entropy(L):
    ev=np.linalg.eigvalsh(L); ev=ev[ev>1e-12]; s=ev.sum()
    if s<=0: return 0.0
    rho=ev/s
    return float(-np.sum(rho*np.log2(rho)))

def parse_series_matrix(path):
    titles, accessions, char_lines = None, None, []
    with open(path,'r',errors='replace') as f:
        in_table=False; header=None; rows=[]
        for line in f:
            line=line.rstrip('\n')
            if line.startswith('!Sample_title'): titles=[p.strip().strip('"') for p in line.split('\t')[1:]]
            elif line.startswith('!Sample_geo_accession'): accessions=[p.strip().strip('"') for p in line.split('\t')[1:]]
            elif line.startswith('!Sample_characteristics'): char_lines.append([p.strip().strip('"') for p in line.split('\t')[1:]])
            elif line.startswith('!series_matrix_table_begin'): in_table=True
            elif line.startswith('!series_matrix_table_end'): break
            elif in_table:
                cells=[c.strip().strip('"') for c in line.split('\t')]
                if header is None: header=cells
                else: rows.append(cells)
    clin={'title':titles,'accession':accessions}
    for cl in char_lines:
        first=cl[0]
        if ':' in first:
            key=first.split(':',1)[0].strip()
            vals=[v.split(':',1)[1].strip() if ':' in v else v for v in cl]
            clin[key]=vals
    expr=pd.DataFrame(rows); expr.columns=header; expr=expr.set_index(expr.columns[0])
    expr=expr.loc[:,[c!='' for c in expr.columns]]
    return clin, expr

def parse_gpl96(path):
    mapping={}
    with open(path,'r',errors='replace') as f:
        in_table=False; header=None
        for line in f:
            line=line.rstrip('\n')
            if line.startswith('!platform_table_begin'): in_table=True; continue
            if line.startswith('!platform_table_end'): break
            if in_table:
                parts=line.split('\t')
                if header is None:
                    header=parts
                    sym_idx=header.index('Gene Symbol') if 'Gene Symbol' in header else 1
                    continue
                if len(parts)>sym_idx: mapping[parts[0]]=parts[sym_idx]
    return mapping

clin, expr = parse_series_matrix(DATA/'GSE25066_series_matrix.txt')
mapping = parse_gpl96(DATA/'GPL96_soft.txt')
expr_f=expr.apply(pd.to_numeric,errors='coerce')
expr_f['symbol']=[mapping.get(p,'') for p in expr_f.index]
expr_f=expr_f[expr_f['symbol']!='']
gexpr=expr_f.groupby('symbol').mean()
print('genes',gexpr.shape[0],'samples',gexpr.shape[1])

foc=[g.strip() for g in open(ROOT/'results/focused_genes_collectri.txt').read().splitlines() if g.strip()]
net=pd.read_csv(ROOT/'data/collectri_network.csv')
genes=[g for g in foc if g in gexpr.index]
nf=net[net.source.isin(genes)&net.target.isin(genes)]
edges=[(r.source,r.target,abs(float(r.weight))) for _,r in nf.iterrows()]
print('focused genes detected',len(genes),'edges',len(edges))
X=gexpr.loc[genes].values.astype(float)
Z=(X-X.mean(1,keepdims=True))/(X.std(1,keepdims=True)+1e-10); Z=np.clip(Z,-3,3)
gi={g:i for i,g in enumerate(genes)}
netith=np.full(X.shape[1],np.nan)
for s in range(X.shape[1]):
    A=np.zeros((len(genes),len(genes)))
    for src,dst,w in edges:
        v=w*abs(Z[gi[src],s])*abs(Z[gi[dst],s]); A[gi[src],gi[dst]]=v; A[gi[dst],gi[src]]=v
    deg=A.sum(1); L=np.diag(deg)-A
    ev=np.linalg.eigvalsh(L); ev=ev[ev>1e-12]; tot=ev.sum()
    if tot<=0: netith[s]=0.0; continue
    rho=ev/tot; netith[s]=-float(np.sum(rho*np.log2(rho)))
cdf=pd.DataFrame({'accession':[str(c) for c in gexpr.columns],'NetITH':netith})
for k,v in clin.items():
    if k in ('title','accession'): continue
    if len(v)==len(cdf): cdf[k]=v
cdf['pcr_bin']=cdf['pathologic_response_pcr_rd'].astype(str).str.upper().map(lambda x: 1 if x=='PCR' else (0 if x=='RD' else np.nan))
cdf=cdf.dropna(subset=['pcr_bin'])
cdf['netith_z']=(cdf.NetITH-cdf.NetITH.mean())/cdf.NetITH.std()
import statsmodels.api as sm
m=sm.Logit(cdf.pcr_bin,sm.add_constant(cdf.netith_z)).fit(disp=0)
print('n=%d pCR=%d OR=%.3f [%.3f-%.3f] p=%.3f'%(len(cdf),int(cdf.pcr_bin.sum()),np.exp(m.params.netith_z),np.exp(m.conf_int().loc['netith_z',0]),np.exp(m.conf_int().loc['netith_z',1]),m.pvalues.netith_z))
tert=pd.qcut(cdf.NetITH,3,labels=['low','mid','high'])
rates=cdf.groupby(tert,observed=True)['pcr_bin'].agg(['mean','count'])
print(rates.to_string())
print('tertile pCR %%: %.1f/%.1f/%.1f'%(rates['mean'].iloc[0]*100,rates['mean'].iloc[1]*100,rates['mean'].iloc[2]*100))
cdf.to_csv(OUT/'gse25066_fixed_netith_pcr.csv',index=False)
json.dump(dict(n=int(len(cdf)),n_pcr=int(cdf.pcr_bin.sum()),n_genes=len(genes),n_edges=len(edges),
    or_per_sd=float(np.exp(m.params.netith_z)),
    ci=[float(np.exp(m.conf_int().loc['netith_z',0])),float(np.exp(m.conf_int().loc['netith_z',1]))],
    p=float(m.pvalues.netith_z),
    tertile_pcr_rates=[float(x) for x in rates['mean']],
    tertile_n=[int(x) for x in rates['count']]),
    open(OUT/'gse25066_fixed_summary.json','w'),indent=1)
print('DONE')
