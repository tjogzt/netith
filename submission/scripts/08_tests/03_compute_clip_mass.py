#!/usr/bin/env python3
"""A1 (v2): mirror the pipeline EXACTLY — dedup first, then z-score, then H and eps.
Verify: Spearman(H_mine, H_cached) should be ~1.0.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
Inputs  : Dataset paths resolved through `scripts/netith_paths.py` and the path definitions in this file.
Outputs : Result tables and figures under the repository `results/` tree (paths defined in this file).
"""
import numpy as np, pandas as pd, os
from pathlib import Path
from scipy.linalg import eigvalsh
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent.parent
GDSC = Path(os.environ.get("NETITH_GDSC_EXPR", str(ROOT / "data" / "gdsc")))

expr_raw = pd.read_csv(GDSC / "rna_expr.csv", index_col=0)
annot = pd.read_csv(GDSC / "cell_annot.csv", index_col=0)
gmap = pd.read_csv(GDSC / "ensg_symbol_map.csv")
sym = dict(zip(gmap.ensg, gmap.symbol))

m = {cel: str(row.get("Characteristics.cell.line.", "")) for cel, row in annot.iterrows()}
expr = expr_raw.rename(columns=m)
expr = expr.loc[:, [c for c in expr.columns if c not in ("", "nan", "NA")]]
expr = expr.loc[:, ~expr.columns.duplicated(keep="first")]          # dedup FIRST
expr.index = [sym.get(g, g) for g in expr_raw.index]
expr = expr.loc[~expr.index.duplicated(keep="first")]

focused = open(ROOT / "results" / "focused_genes_collectri.txt").read().split()
expr_sub = expr.loc[[g for g in focused if g in expr.index]]
print(f"[set] cells={expr_sub.shape[1]} genes={expr_sub.shape[0]}")

net = pd.read_csv(ROOT / "data" / "collectri_network.csv")
net = net[net.source.isin(expr_sub.index) & net.target.isin(expr_sub.index)]
gidx = {g: i for i, g in enumerate(expr_sub.index)}
edges = [(gidx[s], gidx[t], float(w)) for s, t, w in zip(net.source, net.target, net.weight)]
print(f"[edges] {len(edges)}")

expr_vals = expr_sub.values.T                                   # cells x genes
expr_mean = expr_vals.mean(axis=0)
expr_std = expr_vals.std(axis=0) + 1e-10
expr_z = np.clip((expr_vals - expr_mean) / expr_std, -3, 3)

eps, H, H2 = [], [], []
n_genes = expr_sub.shape[0]
for i in range(expr_vals.shape[0]):
    A = np.zeros((n_genes, n_genes))
    for tf, tg, w in edges:
        A[tf, tg] = w * abs(expr_z[i, tf]) * abs(expr_z[i, tg])
    A = A + A.T
    deg = A.sum(axis=1)
    L = np.diag(deg) - A
    trace = deg.sum()
    if trace < 1e-10:
        eps.append(np.nan); H.append(0.0); H2.append(0.0); continue
    eigs = np.clip(eigvalsh(L), 0, None)
    neg_mass = max((eigs.sum() - trace) / trace, 0.0)
    rho = np.clip(eigs / (trace + 1e-10), 1e-12, 1.0)
    H.append(-np.sum(rho * np.log2(rho)))
    rho2 = np.clip(eigs / (eigs.sum() + 1e-12), 1e-12, 1.0)   # renormalized variant
    H2.append(-np.sum(rho2 * np.log2(rho2)))
    eps.append(neg_mass)

eps = np.array(eps); H = np.array(H); H2 = np.array(H2)
cached = pd.read_csv(ROOT / "results" / "gdsc" / "gdsc_netith_cell_lines.csv").set_index("cell_line")["NetITH"]
common = expr_sub.columns.intersection(cached.index)
idx = [list(expr_sub.columns).index(c) for c in common]
r = spearmanr(H[idx], cached.loc[common]).statistic
print(f"[check] Spearman(mine vs cached) = {r:.6f} (n={len(common)})")
pos = eps > 0
print(f"[eps] overall median={np.median(eps):.5f}; zero in {(~pos).mean()*100:.1f}% of samples; "
      f"conditional-on-negative median={np.median(eps[pos]):.5f} "
      f"IQR=[{np.percentile(eps[pos],25):.5f},{np.percentile(eps[pos],75):.5f}] max={np.max(eps):.5f}")
r2 = spearmanr(H2, H).statistic
dH = H2 - H
print(f"[renorm] Spearman(H', H) = {r2:.6f}; median ΔH = {np.median(dH):.5f} "
      f"range=[{dH.min():.5f},{dH.max():.5f}]")
print(f"[H] median={np.median(H):.3f} range=[{H.min():.3f},{H.max():.3f}]  cached median={cached.loc[common].median():.3f}")
out = pd.DataFrame({"eps": eps, "H": H, "H_renorm": H2}, index=expr_sub.columns)
out.to_csv(ROOT / "results" / "control" / "clip_mass_gdsc.csv")
print("[save] results/control/clip_mass_gdsc.csv")
