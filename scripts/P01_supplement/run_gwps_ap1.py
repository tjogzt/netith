#!/usr/bin/env python3
"""Replogle K562 gwps (HF mirror shards): direct AP-1 CRISPRi test of NetITH_cell. Pre-specified in P01_PROTOCOL.md H.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : results/P01_supplement/vocab_9866_names.json; results/P01_supplement/k562_replogle_shard_{0,1}.parquet; results/focused_genes_collectri.txt; data/collectri_network.csv
Outputs : results/P01_supplement/{gwps_ap1_netith.csv, gwps_ap1_summary.json}
"""
import json, time
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pathlib import Path
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT/'results'/'P01_supplement'
t0=time.time()
vocab=json.load(open(OUT/'vocab_9866_names.json'))
tok2sym=dict(enumerate(vocab))
foc=[g.strip() for g in open(ROOT/'results/focused_genes_collectri.txt').read().splitlines() if g.strip()]
net=pd.read_csv(ROOT/'data/collectri_network.csv')
# genes in vocab
genes=[g for g in foc if g in vocab]
sym2tok={g:i for i,g in enumerate(vocab)}
tok=[sym2tok[g] for g in genes]
nf=net[net.source.isin(genes)&net.target.isin(genes)]
gi={g:i for i,g in enumerate(genes)}
edges=[(gi[r.source],gi[r.target],abs(float(r.weight))) for _,r in nf.iterrows()]
print('genes',len(genes),'edges',len(edges),'%.0fs'%(time.time()-t0),flush=True)

def load(shard):
    d=pq.read_table(OUT/shard).to_pandas()
    out=np.zeros((len(d),len(genes)),dtype=np.float32)
    targets=np.empty(len(d),dtype=object)
    for i,row in enumerate(d.itertuples(index=False)):
        ids=np.asarray(row.gene_token_id); ex=np.asarray(row.gene_expression)
        idx=np.isin(ids,tok)
        sub_ids=ids[idx]; sub_ex=ex[idx]
        map_tok={t:gi[vocab[t]] for t in sub_ids if vocab[t] in gi}
        out[i,[map_tok[t] for t in sub_ids]]=sub_ex[[list(sub_ids).index(t) for t in sub_ids]]
        targets[i]=row.gene_target
    return out,targets

X0,t0a=load('k562_replogle_shard_0.parquet')
X1,t1a=load('k562_replogle_shard_1.parquet')
X=np.vstack([X0,X1]); targets=np.concatenate([t0a,t1a])
print('matrix',X.shape,'%.0fs'%(time.time()-t0),flush=True)
# z across cells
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

np.savez_compressed(OUT/'gwps_netith_cells.npz', netith=netith, targets=np.array(targets,dtype=object))
ts=pd.Series(targets)
ctrl_mask=ts.str.lower().isin(['non-targeting','nt','control','non-targeting control'])
if ctrl_mask.sum()<30:
    ctrl_mask=ts.str.lower().str.startswith('non')
print('controls',int(ctrl_mask.sum()),flush=True)
c0=netith[ctrl_mask.values]
AP1=['JUN','FOS','FOSL1','ATF3','STAT3','JUNB','JUND','FOSB']
# per-target descriptive
rows=[]
for g in AP1:
    m=ts==g
    x=netith[m.values]
    if len(x)==0: continue
    pooled=np.sqrt(((len(x)-1)*x.std()**2+(len(c0)-1)*c0.std()**2)/(len(x)+len(c0)-2)) if len(x)>1 else np.nan
    d=(x.mean()-c0.mean())/pooled if len(x)>1 else np.nan
    rows.append(dict(target=g,n=int(m.sum()),d=float(d) if d==d else None))
df=pd.DataFrame(rows)
# pooled AP-1 test (pre-specified given sparse per-target n)
ap1_mask=ts.isin(AP1)
x=netith[ap1_mask.values]
pooled=np.sqrt(((len(x)-1)*x.std()**2+(len(c0)-1)*c0.std()**2)/(len(x)+len(c0)-2))
d_ap1=(x.mean()-c0.mean())/pooled
u=mannwhitneyu(x,c0)
# bootstrap CI (seed 42)
rng=np.random.RandomState(42); bs=[]
for _ in range(2000):
    x2=rng.choice(x,size=len(x),replace=True); c2=rng.choice(c0,size=len(c0),replace=True)
    p2=np.sqrt(((len(x2)-1)*x2.std()**2+(len(c2)-1)*c2.std()**2)/(len(x2)+len(c2)-2))
    bs.append((x2.mean()-c2.mean())/p2)
bs=np.array(bs)
# JUN KD efficacy (direction only, small n)
ji=genes.index('JUN') if 'JUN' in genes else None
kd=None
if ji is not None:
    jz=Z[:,ji]; m=ts=='JUN'
    kd=dict(n=int(m.sum()), jun_z_mean_target=float(jz[m.values].mean()), jun_z_mean_ctrl=float(jz[ctrl_mask.values].mean()),
            mw_p_less=float(mannwhitneyu(jz[m.values],jz[ctrl_mask.values],alternative='less').pvalue))
out=dict(n_cells=len(netith),n_controls=int(ctrl_mask.sum()),n_genes=len(genes),n_edges=len(edges),
         n_ap1_cells=int(ap1_mask.sum()),
         ap1_pooled=dict(d=float(d_ap1), ci=[float(np.percentile(bs,2.5)),float(np.percentile(bs,97.5))], mw_p=float(u.pvalue)),
         per_target=df.to_dict('records'), jun_kd=kd)
df.to_csv(OUT/'gwps_ap1_netith.csv',index=False)
json.dump(out,open(OUT/'gwps_ap1_summary.json','w'),indent=1)
print(json.dumps(out,indent=1))
print('DONE %.0fs'%(time.time()-t0))
