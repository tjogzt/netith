#!/usr/bin/env python3
"""Full K562 gwps (40 shards, HF mirror): per-target AP-1 CRISPRi effect on NetITH_cell.
Two-pass streaming; pre-specified in P01_PROTOCOL.md H.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : results/P01_supplement/vocab_9866_names.json; results/focused_genes_collectri.txt; data/collectri_network.csv; results/P01_supplement/gwps_full/k562_shard_*.parquet
Outputs : results/P01_supplement/gwps_full/{gwps_full_ap1_cells.csv, gwps_full_ap1_per_target.csv, gwps_full_ap1_summary.json}
"""
import json, time, glob
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pathlib import Path
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parent.parent.parent
OUT=ROOT/'results'/'P01_supplement'/'gwps_full'
t0=time.time()
vocab=json.load(open(ROOT/'results/P01_supplement/vocab_9866_names.json'))
tok2sym=dict(enumerate(vocab))
foc=[g.strip() for g in open(ROOT/'results/focused_genes_collectri.txt').read().splitlines() if g.strip()]
net=pd.read_csv(ROOT/'data/collectri_network.csv')
genes=[g for g in foc if g in vocab]
sym2tok={g:i for i,g in enumerate(vocab)}
tok=np.array([sym2tok[g] for g in genes])
nf=net[net.source.isin(genes)&net.target.isin(genes)]
gi={g:i for i,g in enumerate(genes)}
edges=[(gi[r.source],gi[r.target],abs(float(r.weight))) for _,r in nf.iterrows()]
print('genes',len(genes),'edges',len(edges),flush=True)

AP1=['JUN','FOS','FOSL1','ATF3','STAT3','JUNB','JUND','FOSB']
CTRL={'non-targeting','nt','control','non-targeting control'}
files=sorted(glob.glob(str(OUT.parent/'gwps_full'/'k562_shard_*.parquet')))
# pass 1: sums
MAXT=40000
S=np.zeros(MAXT); S2=np.zeros(MAXT); C=np.zeros(MAXT)
n_cells=0
for f in files:
    d=pq.read_table(f).to_pandas()
    for row in d.itertuples(index=False):
        ids=np.asarray(row.gene_token_id); ex=np.asarray(row.gene_expression)
        np.add.at(S,ids,ex); np.add.at(S2,ids,ex*ex); C[ids]+=1
        n_cells+=1
print('pass1 done n_cells=%d %.0fs'%(n_cells,time.time()-t0),flush=True)
mu=S/C; sd=np.sqrt(np.maximum(S2/C-mu*mu,0))
mu_t=mu[tok]; sd_t=sd[tok]
np.save(OUT/'gwps_full_stats.npy',{'mu':mu_t,'sd':sd_t,'n_cells':n_cells},allow_pickle=True)

def netith_of(z):
    n_g=len(genes); A=np.zeros((n_g,n_g))
    for (i,j,w) in edges:
        v=w*abs(z[i])*abs(z[j]); A[i,j]=v; A[j,i]=v
    deg=A.sum(1); L=np.diag(deg)-A
    ev=np.linalg.eigvalsh(L); ev=ev[ev>1e-12]; tot=ev.sum()
    if tot<=0: return 0.0
    rho=ev/tot
    return -float(np.sum(rho*np.log2(rho)))

rows=[]
for f in files:
    d=pq.read_table(f).to_pandas()
    d=d[d.gene_target.isin(AP1+list(CTRL))]
    for row in d.itertuples(index=False):
        ids=np.asarray(row.gene_token_id); ex=np.asarray(row.gene_expression)
        idx=np.isin(ids,tok)
        ids=ids[idx]; ex=ex[idx]
        z=np.zeros(len(genes))
        for t,v in zip(ids,ex):
            if int(t)>=len(vocab): continue
            j=gi.get(vocab[t])
            if j is not None:
                z[j]=np.clip((v-mu_t[j])/sd_t[j],-3,3)
        z=np.clip(z,-3,3)
        n=netith_of(z)
        tgt=str(row.gene_target)
        jun_z=z[gi['JUN']] if 'JUN' in gi else np.nan
        rows.append((tgt,n,jun_z))
print('pass2 done %.0fs'%(time.time()-t0),flush=True)
df=pd.DataFrame(rows,columns=['target','netith','jun_z'])
df.to_csv(OUT/'gwps_full_ap1_cells.csv',index=False)
ctrl=df[df.target.isin(CTRL)]
c0=ctrl.netith.values
out={'n_cells_total':n_cells,'n_selected':len(df),'n_controls':len(ctrl),'n_genes':len(genes),'n_edges':len(edges)}
per=[]
for g in AP1:
    x=df[df.target==g].netith.values
    if len(x)==0: continue
    pooled=np.sqrt(((len(x)-1)*x.std()**2+(len(c0)-1)*c0.std()**2)/(len(x)+len(c0)-2)) if len(x)>1 else np.nan
    d=(x.mean()-c0.mean())/pooled if len(x)>1 else np.nan
    u=mannwhitneyu(x,c0) if len(x)>=3 else None
    per.append(dict(target=g,n=len(x),d=float(d) if d==d else None,mw_p=float(u.pvalue) if u else None))
pdf=pd.DataFrame(per)
pdf['fdr']=multipletests(pdf.mw_p.fillna(1).values,method='fdr_bh')[1]
pdf=pdf.sort_values('mw_p')
pdf.to_csv(OUT/'gwps_full_ap1_per_target.csv',index=False)
out['per_target']=pdf.to_dict('records')
# pooled AP-1
x=df[df.target.isin(AP1)].netith.values
pooled=np.sqrt(((len(x)-1)*x.std()**2+(len(c0)-1)*c0.std()**2)/(len(x)+len(c0)-2))
d_ap1=(x.mean()-c0.mean())/pooled
u=mannwhitneyu(x,c0)
rng=np.random.RandomState(42); bs=[]
for _ in range(2000):
    x2=rng.choice(x,len(x),replace=True); c2=rng.choice(c0,len(c0),replace=True)
    p2=np.sqrt(((len(x2)-1)*x2.std()**2+(len(c2)-1)*c2.std()**2)/(len(x2)+len(c2)-2))
    bs.append((x2.mean()-c2.mean())/p2)
bs=np.array(bs)
out['ap1_pooled']=dict(n=int(len(x)),d=float(d_ap1),ci=[float(np.percentile(bs,2.5)),float(np.percentile(bs,97.5))],mw_p=float(u.pvalue))
# JUN KD efficacy
j=df[df.target=='JUN']
if len(j)>=10:
    out['jun_kd']=dict(n=int(len(j)),jun_z_target=float(j.jun_z.mean()),jun_z_ctrl=float(ctrl.jun_z.mean()),
                       mw_p_less=float(mannwhitneyu(j.jun_z.values,ctrl.jun_z.values,alternative='less').pvalue))
json.dump(out,open(OUT/'gwps_full_ap1_summary.json','w'),indent=1)
print(json.dumps(out,indent=1))
print('DONE %.0fs'%(time.time()-t0))
