#!/usr/bin/env python3
"""Replogle K562 essential Perturb-seq screen of NetITH_cell. Pre-specified in P01_PROTOCOL.md addendum G.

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
from scipy.stats import spearmanr, mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement'
t0=time.time()
a = ad.read_h5ad(OUT / 'replogle_k562_essential.h5ad')
print('loaded %.0fs' % (time.time()-t0), flush=True)

foc=[g.strip() for g in open(ROOT/'results/focused_genes_collectri.txt').read().splitlines() if g.strip()]
net=pd.read_csv(ROOT/'data/collectri_network.csv')
var=list(a.var_names)
genes=[g for g in foc if g in var]
nf=net[net.source.isin(genes)&net.target.isin(genes)]
gi={g:i for i,g in enumerate(genes)}
edges=[(gi[r.source],gi[r.target],abs(float(r.weight))) for _,r in nf.iterrows()]
print('genes',len(genes),'edges',len(edges),'%.0fs'%(time.time()-t0),flush=True)

X=a[:, genes].X
if hasattr(X,'toarray'): X=X.toarray()
X=np.asarray(X,dtype=np.float64)
# normalize: log1p then z per gene across cells, clip +/-3
X=np.log1p(X)
Z=(X-X.mean(0))/(X.std(0)+1e-10)
Z=np.clip(Z,-3,3)
n_cells=Z.shape[0]
n_g=len(genes)
def entropy_per_cell(Zmat):
    out=np.empty(Zmat.shape[0])
    for s in range(Zmat.shape[0]):
        z=Zmat[s]
        A=np.zeros((n_g,n_g))
        for (i,j,w) in edges:
            v=w*abs(z[i])*abs(z[j])
            A[i,j]=v; A[j,i]=v
        deg=A.sum(1); L=np.diag(deg)-A
        ev=np.linalg.eigvalsh(L); ev=ev[ev>1e-12]
        tot=ev.sum()
        if tot<=0: out[s]=0.0; continue
        rho=ev/tot
        out[s]=-float(np.sum(rho*np.log2(rho)))
    return out
netith=entropy_per_cell(Z)
print('netith done %.0fs median=%.4f'%(time.time()-t0,np.median(netith)),flush=True)

obs=a.obs.copy()
obs['netith_cell']=netith
ctrl=obs['gene']=='non-targeting'
c0=netith[ctrl.values]
res=[]
for g,sub in obs.groupby('gene',observed=True):
    if g=='non-targeting': continue
    if len(sub)<30: continue
    x=sub['netith_cell'].values
    pooled=np.sqrt(((len(x)-1)*x.std()**2+(len(c0)-1)*c0.std()**2)/(len(x)+len(c0)-2))
    d=(x.mean()-c0.mean())/pooled
    u=mannwhitneyu(x,c0)
    res.append(dict(gene=g,n=len(x),d=float(d),mw_p=float(u.pvalue)))
df=pd.DataFrame(res)
df['fdr']=multipletests(df.mw_p.values,method='fdr_bh')[1]
df=df.sort_values('d',key=abs,ascending=False)
df.to_csv(OUT/'replogle_netith_screen.csv',index=False)
print(df.head(10).to_string(),flush=True)
print('max|d|=%.4f  n_fdr<0.05=%d of %d genes (%.0fs)'%(df.d.abs().max(),int((df.fdr<0.05).sum()),len(df),time.time()-t0),flush=True)

# JUN expression vs NetITH across all cells
jidx=var.index('JUN')
jun=Z[:,a[:,genes].var_names.get_loc('JUN')]
r_jun=spearmanr(jun,netith)[0]
# STAT5A-targeted cells
stat5=obs[obs['gene']=='STAT5A']
d5=None
if len(stat5)>=30:
    x5=stat5['netith_cell'].values
    pooled=np.sqrt(((len(x5)-1)*x5.std()**2+(len(c0)-1)*c0.std()**2)/(len(x5)+len(c0)-2))
    d5=float((x5.mean()-c0.mean())/pooled)
out=dict(n_cells=n_cells,n_genes_measured=len(genes),n_edges=len(edges),
         n_controls=int(ctrl.sum()), n_targeted_genes=len(df),
         netith_median=float(np.median(netith)),
         max_abs_d=float(df.d.abs().max()), n_fdr005=int((df.fdr<0.05).sum()),
         top_perturbators=df.head(10)[['gene','n','d','fdr']].to_dict('records'),
         jun_expr_netith_rho=float(r_jun), stat5a_d=d5)
json.dump(out,open(OUT/'replogle_netith_screen_summary.json','w'),indent=1)
print('DONE',json.dumps(out,indent=1))
