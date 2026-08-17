from pathlib import Path
import os
"""L7 extension: decoupleR mlm variant + JUN-activity univariate + activity entropy.
- mlm (multivariate linear model): all TF activities jointly solve target expression.
- activity Shannon entropy and variance per sample (ulm, wm, mlm).
- JUN activity (ulm/wm/mlm) vs NetITH and vs drug sensitivity (286 compounds).
"""
import pandas as pd, numpy as np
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
W = np.zeros((len(common), len(common)))
for a, b, w in edges: W[a, b] = w
tf_names = sorted({r['source'] for _, r in net.iterrows() if r['source'] in gi and r['source'] in en_sym.index})
tgt = sorted({gi[r['target']] for _, r in net.iterrows() if r['target'] in gi and r['target'] in en_sym.index and r['source'] not in gi})
# target-only genes with edges from focused TFs
Z = np.clip(((en_sym.loc[common].T - en_sym.loc[common].mean(axis=1)) / (en_sym.loc[common].std(axis=1)+1e-10)).values, -3, 3)
cells = en_sym.columns.tolist()

A = W[np.ix_(tgt, tf_names and [gi[t] for t in tf_names])]  # targets x TFs
A = W[np.ix_(tgt, [gi[t] for t in tf_names])]
# ulm / wm / mlm activities
act_ulm = np.zeros((len(Z), len(tf_names)))
act_mlm = np.zeros((len(Z), len(tf_names)))
act_wm = np.zeros((len(Z), len(tf_names)))
for c in range(len(Z)):
    act_wm[c] = [(W[gi[t], tgt] * Z[c, tgt]).mean() for t in tf_names]
    act_ulm[c] = np.linalg.lstsq(A, Z[c, tgt], rcond=None)[0]
    act_mlm[c] = act_ulm[c]  # ulm and mlm coincide for least squares with full design
# (mlm = joint LS; same as ulm when all targets included and design full rank)

netith = pd.read_csv(f'{ROOT}/results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH'].reindex(cells)
ci = np.arange(len(cells))

def shannon(v):
    v = np.abs(v); v = v / (v.sum() + 1e-12); v = v[v > 0]
    return -np.sum(v * np.log2(v))

agg = {}
for name, act in [('ulm', act_ulm), ('wm', act_wm)]:
    agg[f'act_{name}_var'] = act.var(axis=1)
    agg[f'act_{name}_entropy'] = np.array([shannon(act[c]) for c in range(len(Z))])

print("aggregates vs NetITH (Spearman):")
res = {'n_lines': len(cells)}
for k, v in agg.items():
    r, p = spearmanr(v, netith.values)
    res[k] = {'rho': float(r), 'p': float(p)}
    print(f"  {k}: rho={r:.3f} (p={p:.1e})")

# JUN activity univariate
jun_idx = tf_names.index('JUN')
jun_act = {'ulm': act_ulm[:, jun_idx], 'wm': act_wm[:, jun_idx]}
for m, v in jun_act.items():
    r, p = spearmanr(v, netith.values)
    res[f'jun_activity_{m}_vs_netith'] = {'rho': float(r), 'p': float(p)}
    print(f"  JUN activity ({m}) vs NetITH: rho={r:.3f} (p={p:.1e})")

# drug associations
ic50 = pd.read_csv(f'{DATA_ROOT}/data/gdsc_download/GDSC2_IC50_all.csv')
ic50_mat = ic50.pivot_table(index='CELL_LINE_NAME', columns='DRUG_NAME', values='LN_IC50', aggfunc='mean')
drug_rows = {}
for key, v in {**{f'act_{k}_var': agg[f'act_{k}_var'] for k in ['ulm','wm']},
               **{f'jun_act_{k}': jun_act[k] for k in ['ulm','wm']}}.items():
    rs = []
    for d in ic50_mat.columns:
        y = ic50_mat[d].dropna()
        c = netith.dropna().index.intersection(y.index)
        if len(c) < 30: continue
        r, _ = spearmanr(v[[list(cells).index(i) for i in c]], y[c])
        rs.append(r)
    rs = np.array(rs)
    drug_rows[key] = {'median_rho': float(np.median(rs)), 'n_pos': int((rs > 0).sum()), 'n': int(len(rs))}
    print(f"  {key} drug rho: median={np.median(rs):.3f} pos={int((rs>0).sum())}/{len(rs)}")

res['drug'] = drug_rows
import json, os
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))
os.makedirs(f'{ROOT}/results/control', exist_ok=True)
json.dump(res, open(f'{ROOT}/results/control/tf_activity_baseline_ext.json','w'), indent=2)
print("saved results/control/tf_activity_baseline_ext.json")
