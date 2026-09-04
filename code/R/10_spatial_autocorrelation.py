# ============================================================================
# Purpose : Spatial orthogonal validation (four-way verdict step 3):
#           (1) Moran's I spatial autocorrelation of Visium BRCA spot-level
#           NetITH and of the radial gradient; (2) block-permutation test of the
#           core-to-margin gradient (10x10 spatial blocks, 999 draws) giving a
#           space-aware empirical p; (3) same gradient check on the ovarian
#           negative control. Spot-level NetITH is strongly spatially
#           autocorrelated, so nominal p-values overstate significance; the
#           block permutation provides the corrected evidence.
# Inputs  : results/depmap/spatial_visium_netith.csv,
#           results/depmap/spatial_visium_OV_netith.csv
# Outputs : results/depmap/spatial_autocorrelation.json
# Usage   : /opt/anaconda3/bin/python code/R/10_spatial_autocorrelation.py
# ============================================================================
import json
import numpy as np
import pandas as pd
from scipy import stats

RNG = np.random.RandomState(49)
OUT = "results/depmap/spatial_autocorrelation.json"

def morans_i(x, coords, k=8):
    from scipy.spatial import cKDTree
    tree = cKDTree(coords)
    _, idx = tree.query(coords, k=min(k + 1, len(x)))
    idx = idx[:, 1:]
    z = x - x.mean()
    n = len(x)
    w_sum = 0.0
    num = 0.0
    for i in range(n):
        for j in idx[i]:
            if j < n:
                w_sum += 1.0
                num += z[i] * z[j]
    denom = np.sum(z ** 2)
    return (n / w_sum) * (num / denom) if denom > 0 else np.nan

def block_perm_rho(df, n_block=10, n_perm=999, seed=49):
    rng = np.random.RandomState(seed)
    x = df["x"].values; y = df["y"].values
    d = df["dist_norm"].values; nt = df["NetITH"].values
    bx = np.digitize(x, np.quantile(x, np.linspace(0, 1, n_block + 1)[1:-1]))
    by = np.digitize(y, np.quantile(y, np.linspace(0, 1, n_block + 1)[1:-1]))
    block = bx * n_block + by
    obs = stats.spearmanr(d, nt)[0]
    nulls = []
    for _ in range(n_perm):
        perm_nt = nt.copy()
        for b in np.unique(block):
            m = block == b
            perm_nt[m] = rng.permutation(perm_nt[m])
        nulls.append(stats.spearmanr(d, perm_nt)[0])
    nulls = np.array(nulls)
    emp_p = (np.sum(np.abs(nulls) >= abs(obs)) + 1) / (n_perm + 1)
    return obs, emp_p, nulls, block

res = {}
for label, path in [("BRCA", "results/depmap/spatial_visium_netith.csv"),
                    ("OV", "results/depmap/spatial_visium_OV_netith.csv")]:
    df = pd.read_csv(path)
    if "spatial_x" in df.columns:
        df = df.rename(columns={"spatial_x": "x", "spatial_y": "y"})
    x = df["x"].values; y = df["y"].values
    nt = df["NetITH"].values
    d = df["dist_norm"].values
    rho_nom, p_nom = stats.spearmanr(d, nt)
    mi = morans_i(nt, np.column_stack([x, y]))
    obs, emp_p, nulls, block = block_perm_rho(df)
    res[label] = {"n_spots": int(len(df)),
                  "gradient_rho_nominal": float(rho_nom),
                  "gradient_p_nominal": float(p_nom),
                  "morans_i_netith": float(mi),
                  "block_perm_empirical_p": float(emp_p),
                  "block_perm_null_mean": float(nulls.mean()),
                  "block_perm_null_sd": float(nulls.std()),
                  "n_blocks": int(len(np.unique(block)))}
    print(f"[{label}] n={len(df)} rho={rho_nom:.3f} p_nom={p_nom:.2e} Moran I={mi:.3f} "
          f"block-perm emp_p={emp_p:.3f} (null {nulls.mean():.3f}+-{nulls.std():.3f})")

with open(OUT, "w") as f:
    json.dump(res, f, indent=2)
print("written:", OUT)
