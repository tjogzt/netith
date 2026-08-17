from pathlib import Path
import os
"""P1: decoupleR-style TF activity baseline (ulm / weighted-mean).

Question: does NetITH merely recapitulate TF-activity aggregates that any
decoupleR-style estimator would provide? We compute per-sample TF activity
from the CollecTRI prior by (a) univariate linear model (ulm) and (b) weighted
mean of target expression, then correlate activity aggregates with NetITH and
compare drug-association strength with NetITH's.
"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent.parent
expr = pd.read_csv(f'{ROOT}/data/gdsc/rna_expr.csv', index_col=0)
ensg = pd.read_csv(f'{ROOT}/data/gdsc/ensg_symbol_map.csv'); ensg.columns=['ensg','symbol']
sym = dict(zip(ensg['ensg'], ensg['symbol']))
annot = pd.read_csv(f'{ROOT}/data/gdsc/cell_annot.csv', index_col=0)
cl_map = {cel: str(row.get('Characteristics.cell.line.','')) for cel,row in annot.iterrows()}
common_cels = [c for c in expr.columns if c in cl_map]
en = expr[common_cels].copy(); en.columns = [cl_map[c] for c in common_cels]
en = en.loc[:, ~en.columns.duplicated()]
matched = en.index.isin(ensg['ensg'])
en_sym = en.loc[matched].copy(); en_sym.index = [sym[g] for g in en_sym.index]
en_sym = en_sym[~en_sym.index.duplicated(keep='first')]

net = pd.read_csv(f'{ROOT}/data/collectri_network.csv')
focused = set(l.strip() for l in open(f'{ROOT}/results/focused_genes_collectri.txt') if l.strip())
common = sorted(focused & set(en_sym.index))
gi = {g:i for i,g in enumerate(common)}
edges = [(gi[r['source']], gi[r['target']], float(r['weight'])) for _, r in net.iterrows()
         if r['source'] in gi and r['target'] in gi]
print(f"focused genes: {len(common)}; edges: {len(edges)}")

expr_sub = en_sym.loc[common]  # genes x cells
Z = expr_sub.T.values  # cells x genes
# z-score per gene
Zm = (Z - Z.mean(0)) / (Z.std(0) + 1e-10)

tfs = sorted({r['source'] for _, r in net.iterrows() if r['source'] in gi})
tf_idx = [gi[t] for t in tfs]
tgt_idx = sorted({gi[r['target']] for _, r in net.iterrows() if r['target'] in gi and r['source'] not in gi})
print(f"TFs: {len(tfs)}; target-only genes: {len(tgt_idx)}")

# (a) weighted-mean activity: act_tf = mean over targets of w*target_z
W = np.zeros((len(common), len(common)))
for a,b,w in edges:
    W[a,b] = w
act_wm = np.zeros((Z.shape[0], len(tf_idx)))
for k, ti in enumerate(tf_idx):
    tgt = np.where(W[ti] != 0)[0]
    if len(tgt):
        act_wm[:, k] = (W[ti, tgt] * Zm[:, tgt]).mean(axis=1)

# (b) ulm activity: per TF, regress target expression on all TF activities jointly
# E(targets) = A @ act  ->  act = lstsq(A, E) per sample (A: targets x TFs)
A = W[np.ix_(tgt_idx, tf_idx)]  # targets x TFs
act_ulm = np.zeros((Z.shape[0], len(tf_idx)))
for c in range(Z.shape[0]):
    act_ulm[c] = np.linalg.lstsq(A, Zm[c, tgt_idx], rcond=None)[0]

netith = pd.read_csv(f'{ROOT}/results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH']
netith = netith.reindex(en.columns.tolist()).dropna()
cells = netith.index
ci = [list(en.columns).index(x) for x in cells]

# aggregates
agg = {}
for name, act in [('wm', act_wm), ('ulm', act_ulm)]:
    act_c = act[ci]
    agg[f'act_{name}_mean'] = act_c.mean(axis=1)
    agg[f'act_{name}_mad'] = np.median(np.abs(act_c - act_c.mean(1, keepdims=True)), axis=1)
    agg[f'act_{name}_var'] = act_c.var(axis=1)

res = {'n': len(cells)}
for k, v in agg.items():
    r, p = spearmanr(v, netith.values)
    res[k] = {'rho': float(r), 'p': float(p)}
    print(f"{k} vs NetITH: rho={r:.3f} (p={p:.2e})")

# drug associations: NetITH vs activity-wm var on 286 drugs
ic50 = pd.read_csv(f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv')
ic50_mat = ic50.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')
from scipy.stats import spearmanr as spr
rows = []
for d in ic50_mat.columns:
    y = ic50_mat[d].dropna()
    c = netith.index.intersection(y.index)
    if len(c) < 30: continue
    r0, _ = spr(netith.loc[c], y.loc[c])
    av = pd.Series(agg['act_ulm_var'], index=cells).loc[c]
    r1, _ = spr(av, y.loc[c])
    rows.append({'drug': d, 'n': len(c), 'rho_netith': r0, 'rho_actvar': r1})
df = pd.DataFrame(rows)
print(f"\ndrugs: n={len(df)}; median rho NetITH={df['rho_netith'].median():.3f} "
      f"(pos {(df['rho_netith']>0).sum()}); median rho actvar={df['rho_actvar'].median():.3f} "
      f"(pos {(df['rho_actvar']>0).sum()})")
import json, os
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))
os.makedirs(f'{ROOT}/results/control', exist_ok=True)
json.dump({'aggregates': res, 'n_drugs': int(len(df)),
           'median_rho_netith': float(df['rho_netith'].median()),
           'median_rho_actvar': float(df['rho_actvar'].median()),
           'pos_netith': int((df['rho_netith']>0).sum()),
           'pos_actvar': int((df['rho_actvar']>0).sum())},
          open(f'{ROOT}/results/control/tf_activity_baseline.json','w'), indent=2)
df.to_csv(f'{ROOT}/results/control/tf_activity_baseline_drugs.csv', index=False)
print("saved")
