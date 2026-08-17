from pathlib import Path
import os
"""B-2.3: expression permutation — fix topology, shuffle z (gene-wise and sample-wise).
Quantifies how much NetITH responds to expression vs edge-set structure.
GDSC 1,013 lines, focused 239-gene subgraph (613 edges after GDSC intersection).
"""
import pandas as pd, numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import spearmanr
import pickle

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
E = np.array([(a,b) for a,b,_ in edges]); W = np.array([float(w) for _,_,w in edges])  # signed, as main pipeline
n_genes = len(common)
expr_sub = en_sym.loc[common]
Z = np.clip(((expr_sub.T - expr_sub.mean(axis=1)) / (expr_sub.std(axis=1)+1e-10)).values, -3, 3)
cells = expr_sub.columns.tolist()
print(f"genes {n_genes}, edges {len(E)}, cells {len(Z)}")

def netith_from_z(Z):
    out = np.zeros(len(Z))
    src, tgt = E[:,0], E[:,1]
    for c in range(len(Z)):
        z = Z[c]
        wgt = W * np.abs(z[src]) * np.abs(z[tgt])
        A = np.zeros((n_genes, n_genes))
        np.add.at(A, (src, tgt), wgt)
        A = A + A.T
        D = A.sum(axis=1); tr = D.sum()
        if tr < 1e-10: continue
        eigs = np.clip(eigvalsh(np.diag(D) - A), 0, None)
        rho = np.clip(eigs / tr, 1e-12, 1.0)
        out[c] = -np.sum(rho * np.log2(rho))
    return out

real = netith_from_z(Z)
netith_gdsc = pd.read_csv(f'{ROOT}/results/gdsc/gdsc_netith_cell_lines.csv', index_col=0)['NetITH']
r_real, _ = spearmanr(real, netith_gdsc.reindex(cells))
print(f"real vs published NetITH: rho={r_real:.4f}")

RNG = np.random.default_rng(42)
# gene-wise shuffle: permute each gene's z values across samples
N_PERM = 100
rs_gene, rs_sample = [], []
for k in range(N_PERM):
    Zg = Z.copy()
    for j in range(Zg.shape[1]):
        Zg[:, j] = RNG.permutation(Zg[:, j])
    s = netith_from_z(Zg)
    rs_gene.append(spearmanr(s, netith_gdsc.reindex(cells))[0])
    # sample-wise shuffle: permute cells' z vectors
    Zs = Z[RNG.permutation(len(Z))]
    s2 = netith_from_z(Zs)
    rs_sample.append(spearmanr(s2, netith_gdsc.reindex(cells))[0])

rs_gene, rs_sample = np.array(rs_gene), np.array(rs_sample)
print(f"\ngene-wise shuffle: rho vs published: {rs_gene.mean():.3f} ± {rs_gene.std():.3f} (real {r_real:.3f})")
print(f"sample-wise shuffle: {rs_sample.mean():.3f} ± {rs_sample.std():.3f}")
# real rho vs null
p_gene = (np.abs(rs_gene) >= np.abs(r_real)).mean()
p_samp = (np.abs(rs_sample) >= np.abs(r_real)).mean()
print(f"empirical p: gene-wise {p_gene:.3f}, sample-wise {p_samp:.3f}")

import json, os
ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))
os.makedirs(f'{ROOT}/results/control', exist_ok=True)
json.dump({'real_rho': float(r_real), 'gene_shuffle_mean': float(rs_gene.mean()),
           'gene_shuffle_sd': float(rs_gene.std()), 'sample_shuffle_mean': float(rs_sample.mean()),
           'sample_shuffle_sd': float(rs_sample.std()),
           'p_gene': float(p_gene), 'p_sample': float(p_samp)},
          open(f'{ROOT}/results/control/expression_permutation.json','w'), indent=2)
print("saved results/control/expression_permutation.json")
