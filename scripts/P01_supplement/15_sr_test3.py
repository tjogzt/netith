#!/usr/bin/env python3
"""SR Test 3 (TCGA depth orthogonality), corrected: EB++ xena is already log2-scale.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; data/external/string_ppi_human_v12_highconf.csv; results/P01_supplement/string_protein_info.gz; data/collectri_network.csv; $NETITH_DATA_ROOT/xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz
Outputs : results/P01_supplement/sr_fourtest/sr_fourtest_summary.json
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import json, time
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent.parent
OUT = ROOT / 'results' / 'P01_supplement' / 'sr_fourtest'
t0=time.time()
# reuse gene list: top-800 by GDSC variance (recompute quickly)
expr = pd.read_csv(str(REPO_ROOT / "data/gdsc/rna_expr.csv"), index_col=0)
annot = pd.read_csv(str(REPO_ROOT / "data/gdsc/cell_annot.csv"), index_col=0)
def norm(x): return ''.join(ch for ch in str(x).upper() if ch.isalnum())
idmap={norm(k):norm(v) for k,v in annot['cellid'].items()}
expr.columns=[idmap.get(norm(c),norm(c)) for c in expr.columns]
smap=pd.read_csv(str(REPO_ROOT / "data/gdsc/ensg_symbol_map.csv"))
smap=smap.set_index(smap.columns[0])[smap.columns[1]].to_dict()
expr.index=[smap.get(g,g) for g in expr.index]
G=np.log2(expr.values.astype(np.float64)+1.0)
std=G.std(1); G=G[std>0.05]; genes=expr.index.tolist()
top800=np.argsort(-G.std(1))[:800]
top_genes=[genes[i] for i in top800]

edges=pd.read_csv(str(REPO_ROOT / "data/external/string_ppi_human_v12_highconf.csv"))
info=pd.read_csv(OUT.parent/'string_protein_info.gz',compression='gzip',sep='\t')
p2s=dict(zip(info['#string_protein_id'],info['preferred_name']))
edges['s1']=edges['protein1'].map(p2s); edges['s2']=edges['protein2'].map(p2s)
edges=edges.dropna(subset=['s1','s2'])

xena=pd.read_csv(str(DATA_ROOT / "xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"),sep='\t',index_col=0)
xena=xena[~xena.index.duplicated(keep='first')]
tg=[g for g in top_genes if g in xena.index]
T=xena.loc[tg].values.astype(np.float64)  # already log2 scale
rowmean=np.nanmean(T,axis=1,keepdims=True)
T=np.where(np.isnan(T),rowmean,T)
Zt=(T-T.mean(1,keepdims=True))/(T.std(1,keepdims=True)+1e-10)
Zt=np.clip(Zt,-4,4)
tgset=set(tg); tgi={g:i for i,g in enumerate(tg)}
e3=edges[edges.s1.isin(tgset)&edges.s2.isin(tgset)]
Ct=np.corrcoef(Zt)
At=np.zeros((len(tg),len(tg)))
for _,r in e3.iterrows():
    i,j=tgi[r.s1],tgi[r.s2]
    w=(r.combined_score/1000.0)*abs(Ct[i,j])
    At[i,j]=max(At[i,j],w)
At=At+At.T
print('TCGA genes',len(tg),'edges',int((At>0).sum()/2),'%.0fs'%(time.time()-t0),flush=True)
mask=Zt>=-2.0
sr=np.zeros(Zt.shape[1])
for s in range(Zt.shape[1]):
    m=mask[:,s]; As=At[np.ix_(m,m)]; rs=As.sum(1)
    if rs.size==0 or rs.sum()<=0: sr[s]=np.nan; continue
    P=As/rs[:,None]
    with np.errstate(divide='ignore',invalid='ignore'):
        ent=-(P*np.log(P)); ent=np.where(np.isfinite(ent),ent,0.0)
    sr[s]=ent.sum(1).mean()
depth=T.sum(0)
ok=np.isfinite(sr)
r,p=spearmanr(sr[ok],depth[ok])
print('n=%d rho=%.4f p=%.3g (%.0fs)'%(ok.sum(),r,p,time.time()-t0),flush=True)
s=json.load(open(OUT/'sr_fourtest_summary.json'))
s['test3']=dict(tcga_n=int(ok.sum()), sr_depth_rho=float(r), p=float(p), genes=len(tg))
json.dump(s,open(OUT/'sr_fourtest_summary.json','w'),indent=1)
print('updated', s['test3'])
