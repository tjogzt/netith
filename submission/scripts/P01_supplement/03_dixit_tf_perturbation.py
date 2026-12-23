#!/usr/bin/env python3
"""Dixit 2016 K562 TF CRISPRi screen (13 days): direct TF-perturbation test of NetITH_cell.
Pre-specified: NetITH_cell on the full focused set (all 239 genes measurable), per-cell |z|·|z'|,
z across all cells clipped +/-3, negative-eigenvalue clipping; per-target vs control Mann-Whitney + pooled-SD d; BH FDR.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
Inputs  : Dataset paths resolved through `scripts/netith_paths.py` and the path definitions in this file.
Outputs : Result tables and figures under the repository `results/` tree (paths defined in this file).
"""
import json, time
import numpy as np
import pandas as pd
import anndata as ad
from pathlib import Path
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement'
t0=time.time()
a=ad.read_h5ad(OUT/'dixit_tf13.h5ad')
print('loaded %.0fs'%(time.time()-t0),flush=True)
foc=[g.strip() for g in open(ROOT/'results/focused_genes_collectri.txt').read().splitlines() if g.strip()]
net=pd.read_csv(ROOT/'data/collectri_network.csv')
var=list(a.var_names)
genes=[g for g in foc if g in var]
nf=net[net.source.isin(genes)&net.target.isin(genes)]
gi={g:i for i,g in enumerate(genes)}
edges=[(gi[r.source],gi[r.target],abs(float(r.weight))) for _,r in nf.iterrows()]
print('genes',len(genes),'edges',len(edges),flush=True)
X=a[:,genes].X
if hasattr(X,'toarray'): X=X.toarray()
X=np.asarray(X,dtype=np.float64); X=np.log1p(X)
Z=(X-X.mean(0))/(X.std(0)+1e-10); Z=np.clip(Z,-3,3)
n_g=len(genes)
netith=np.empty(Z.shape[0])
for s in range(Z.shape[0]):
    z=Z[s]
    A=np.zeros((n_g,n_g))
    for (i,j,w) in edges:
        v=w*abs(z[i])*abs(z[j]); A[i,j]=v; A[j,i]=v
    deg=A.sum(1); L=np.diag(deg)-A
    ev=np.linalg.eigvalsh(L); ev=ev[ev>1e-12]; tot=ev.sum()
    if tot<=0: netith[s]=0.0; continue
    rho=ev/tot; netith[s]=-float(np.sum(rho*np.log2(rho)))
print('netith done %.0fs median=%.4f'%(time.time()-t0,np.median(netith)),flush=True)
obs=a.obs.copy(); obs['netith']=netith
ctrl=obs['perturbation'].astype(str).isin(['control','non-targeting','p-control'])
if ctrl.sum()<30:
    ctrl=obs['perturbation'].astype(str).str.lower().str.startswith('control')
print('controls',int(ctrl.sum()),flush=True)
c0=netith[ctrl.values]
rows=[]
for t,sub in obs.groupby('perturbation',observed=True):
    t=str(t)
    if t.lower().startswith('control'): continue
    if len(sub)<20: continue
    x=sub['netith'].values
    pooled=np.sqrt(((len(x)-1)*x.std()**2+(len(c0)-1)*c0.std()**2)/(len(x)+len(c0)-2))
    d=(x.mean()-c0.mean())/pooled
    u=mannwhitneyu(x,c0)
    rows.append(dict(perturbation=t,target=sub['target'].iloc[0],n=len(x),d=float(d),mw_p=float(u.pvalue)))
df=pd.DataFrame(rows).sort_values('mw_p')
df['fdr']=multipletests(df.mw_p.values,method='fdr_bh')[1]
df=df.sort_values('d',key=abs,ascending=False)
df.to_csv(OUT/'dixit_tf_netith_screen.csv',index=False)
print(df.head(12).to_string(),flush=True)
out=dict(n_cells=len(netith),n_controls=int(ctrl.sum()),n_targets=len(df),
         n_genes_measured=len(genes),n_edges=len(edges),
         max_abs_d=float(df.d.abs().max()), n_fdr005=int((df.fdr<0.05).sum()),
         top=df.head(10)[['perturbation','n','d','fdr']].to_dict('records'))
json.dump(out,open(OUT/'dixit_tf_netith_screen_summary.json','w'),indent=1)
print(json.dumps(out,indent=1))
print('DONE %.0fs'%(time.time()-t0))
