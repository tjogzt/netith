#!/usr/bin/env python3
"""A2b: signed-permutation null at 1,000 draws (Python, vectorized; mirrors the
pipeline exactly — the real-construction check reproduces cached NetITH with
Spearman=1.0). Per draw: signs flipped on the fixed edge set, NetITH recomputed
for all cell lines via batched numpy eigvalsh, median Spearman rho over 286 drugs.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; data/collectri_network.csv; results/focused_genes_collectri.txt; results/gdsc/gdsc_netith_cell_lines.csv; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv
Outputs : results/control/signed_permutation_null_1000draws.{csv,json}
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import numpy as np, pandas as pd, os, json, time
from pathlib import Path
from scipy.stats import spearmanr

ROOT = Path(str(REPO_ROOT))
GDSC = Path(os.environ.get("NETITH_GDSC_EXPR", str(ROOT / "data" / "gdsc")))
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(DATA_ROOT)))

t0 = time.time()
expr_raw = pd.read_csv(GDSC / "rna_expr.csv", index_col=0)
annot = pd.read_csv(GDSC / "cell_annot.csv", index_col=0)
gmap = pd.read_csv(GDSC / "ensg_symbol_map.csv")
sym = dict(zip(gmap.ensg, gmap.symbol))
m = {cel: str(row.get("Characteristics.cell.line.", "")) for cel, row in annot.iterrows()}
expr = expr_raw.rename(columns=m)
expr = expr.loc[:, [c for c in expr.columns if c not in ("", "nan", "NA")]]
expr = expr.loc[:, ~expr.columns.duplicated(keep="first")]
expr.index = [sym.get(g, g) for g in expr_raw.index]
expr = expr.loc[~expr.index.duplicated(keep="first")]

focused = open(ROOT / "results" / "focused_genes_collectri.txt").read().split()
expr_sub = expr.loc[[g for g in focused if g in expr.index]]
net = pd.read_csv(ROOT / "data" / "collectri_network.csv")
net = net[net.source.isin(expr_sub.index) & net.target.isin(expr_sub.index)]
gidx = {g: i for i, g in enumerate(expr_sub.index)}
tf_idx = np.array([gidx[s] for s in net.source])
tg_idx = np.array([gidx[t] for t in net.target])
w0 = np.array(net.weight, dtype=float)
n_genes, n_cells = expr_sub.shape
print(f"[set] cells={n_cells} genes={n_genes} edges={len(w0)} ({time.time()-t0:.0f}s)")

expr_vals = expr_sub.values.T
expr_z = np.clip((expr_vals - expr_vals.mean(axis=0)) /
                 (expr_vals.std(axis=0) + 1e-10), -3, 3)
ztf = np.abs(expr_z[:, tf_idx])            # (cells, E)
ztg = np.abs(expr_z[:, tg_idx])

def entropy_all(weights):
    """weights (E,) -> per-cell clipped spectral entropy (vectorized)."""
    contrib = weights[None, :] * ztf * ztg             # (cells, E)
    A = np.zeros((n_cells, n_genes, n_genes))
    np.add.at(A, (np.arange(n_cells)[:, None] + 0 * tf_idx[None, :], tf_idx[None, :], tg_idx[None, :]), contrib)
    A = A + A.transpose(0, 2, 1)
    deg = A.sum(axis=2)
    L = np.zeros_like(A)
    di = np.arange(n_genes)
    L[:, di, di] = deg
    L -= A
    trace = deg.sum(axis=1)
    eigs = np.linalg.eigvalsh(L)                       # (cells, genes)
    eigs = np.clip(eigs, 0, None)
    rho = np.clip(eigs / (trace[:, None] + 1e-10), 1e-12, 1.0)
    H = -np.sum(rho * np.log2(rho), axis=1)
    H[trace < 1e-10] = 0.0
    return H

ic = pd.read_csv(DATA_ROOT / "gdsc_download" / "GDSC2_IC50_all.csv")
icm = ic.pivot_table(index="CELL_LINE_NAME", columns="DRUG_NAME",
                     values="LN_IC50", aggfunc="mean")
cells = list(expr_sub.columns)
common = [c for c in cells if c in icm.index]
ci = np.array([cells.index(c) for c in common])
icm_c = icm.loc[common]
drugs = [d for d in icm_c.columns if icm_c[d].notna().sum() >= 60]
icv = icm_c[drugs].values.astype(float)
print(f"[align] {len(common)} cells x {len(drugs)} drugs ({time.time()-t0:.0f}s)")

def med_rho(H):
    s = H[ci]
    rhos = np.empty(len(drugs))
    for j in range(len(drugs)):
        y = icv[:, j]
        ok = ~np.isnan(y)
        rhos[j] = spearmanr(s[ok], y[ok]).statistic
    return float(np.median(rhos))

H_real = entropy_all(w0)
real_rho = med_rho(H_real)
# sanity: compare vs cached
cached = pd.read_csv(ROOT / "results/gdsc/gdsc_netith_cell_lines.csv").set_index("cell_line")["NetITH"]
cc = [c for c in common if c in cached.index]
ci_c = [cells.index(c) for c in cc]
print(f"[check] real rho={real_rho:.4f} | cached Spearman="
      f"{spearmanr(H_real[ci_c], cached.loc[cc]).statistic:.6f} ({time.time()-t0:.0f}s)")

rng = np.random.default_rng(49)
N_PERM = 1000
draws = np.empty(N_PERM)
for k in range(N_PERM):
    w_perm = w0 * rng.choice([-1.0, 1.0], size=len(w0))
    draws[k] = med_rho(entropy_all(w_perm))
    if (k + 1) % 100 == 0:
        print(f"  perm {k+1}/{N_PERM}: median rho={draws[k]:.4f} ({time.time()-t0:.0f}s)")
emp_p = (np.sum(draws >= real_rho) + 1) / (N_PERM + 1)
z = (real_rho - draws.mean()) / (draws.std() + 1e-12)
print(f"[done] real={real_rho:.4f} null_mean={draws.mean():.4f} sd={draws.std():.4f} "
      f"range=[{draws.min():.4f},{draws.max():.4f}] emp_p={emp_p:.4f} z={z:.2f} ({time.time()-t0:.0f}s)")
pd.DataFrame({"perm": np.arange(1, N_PERM + 1), "median_rho": draws}).to_csv(
    ROOT / "results/control/signed_permutation_null_1000draws.csv", index=False)
json.dump(dict(real_median_rho=float(real_rho),
               null_median_rho_mean=float(draws.mean()),
               null_median_rho_sd=float(draws.std()),
               null_median_rho_range=[float(draws.min()), float(draws.max())],
               n_perm=N_PERM, empirical_p=float(emp_p), z=float(z)),
          open(ROOT / "results/control/signed_permutation_null_1000draws.json", "w"), indent=1)
print("[save] signed_permutation_null_1000draws.{csv,json}")
