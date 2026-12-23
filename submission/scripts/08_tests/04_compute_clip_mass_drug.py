#!/usr/bin/env python3
"""A1 follow-up: does the fully renormalized variant (H') change the drug
association? Spearman per drug under H vs H' on the 286-drug panel.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
Inputs  : Dataset paths resolved through `scripts/netith_paths.py` and the path definitions in this file.
Outputs : Result tables and figures under the repository `results/` tree (paths defined in this file).
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr

ROOT = Path(str(REPO_ROOT))
DATA_ROOT = Path(str(DATA_ROOT))

clip = pd.read_csv(ROOT / "results/control/clip_mass_gdsc.csv", index_col=0)
ic = pd.read_csv(DATA_ROOT / "gdsc_download" / "GDSC2_IC50_all.csv")
icm = ic.pivot_table(index="CELL_LINE_NAME", columns="DRUG_NAME",
                     values="LN_IC50", aggfunc="mean")
common = clip.index.intersection(icm.index)
print(f"common: {len(common)}")
H, H2 = clip.loc[common, "H"], clip.loc[common, "H_renorm"]
rows = []
for drug in icm.columns:
    y = icm.loc[common, drug]
    m = y.notna()
    if m.sum() < 60:
        continue
    r1 = spearmanr(H[m], y[m]).statistic
    r2 = spearmanr(H2[m], y[m]).statistic
    rows.append((drug, r1, r2))
df = pd.DataFrame(rows, columns=["drug", "rho_H", "rho_H2"])
print(f"drugs: {len(df)}")
print(f"median rho H={df.rho_H.median():.4f}  H'={df.rho_H2.median():.4f}")
print(f"cor(rho_H, rho_H2) = {np.corrcoef(df.rho_H, df.rho_H2)[0,1]:.4f}")
print(f"|Δ median rho| = {np.median(np.abs(df.rho_H - df.rho_H2)):.4f}")
df.to_csv(ROOT / "results/control/clip_mass_drug_rho_comparison.csv", index=False)
