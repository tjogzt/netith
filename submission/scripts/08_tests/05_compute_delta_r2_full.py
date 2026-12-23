#!/usr/bin/env python3
"""A6 follow-up: FULL 286-drug incremental-R2 distribution, same base as
11_p08_drug_robustness.py section 3 (lineage + expression MAD + PC1 +
proliferation metagene), replacing the 30-drug subsample.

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

import numpy as np, pandas as pd, os, sys
from pathlib import Path
from numpy.linalg import lstsq, svd
from scipy.stats import spearmanr, wilcoxon

ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(DATA_ROOT)))
GDSC = Path(os.environ.get("NETITH_GDSC_EXPR", str(ROOT / "data" / "gdsc")))
OUT = ROOT / "results" / "depmap" / "p08_drug_robustness"

ic50 = pd.read_csv(DATA_ROOT / "gdsc_download" / "GDSC2_IC50_all.csv")
ic50_c = ic50.pivot_table(index="CELL_LINE_NAME", columns="DRUG_NAME",
                          values="LN_IC50", aggfunc="mean")
ic50_c.index = ic50_c.index.astype(str).str.strip()
netith_c = pd.read_csv(ROOT / "results" / "gdsc" / "gdsc_netith_cell_lines.csv").set_index("cell_line")["NetITH"]
meta = ic50[["CELL_LINE_NAME", "CANCER_TYPE"]].drop_duplicates().set_index("CELL_LINE_NAME")

expr_raw = pd.read_csv(GDSC / "rna_expr.csv", index_col=0)
annot = pd.read_csv(GDSC / "cell_annot.csv", index_col=0)
cell_line_map = {}
for cel, row in annot.iterrows():
    cl = str(row.get("Characteristics.cell.line.", ""))
    if cl and cl != "nan" and cl != "NA":
        cell_line_map[cel] = cl
common_cels = [c for c in expr_raw.columns if c in cell_line_map]
expr_named = expr_raw[common_cels].copy()
expr_named.columns = [cell_line_map[c] for c in common_cels]
expr_named = expr_named.loc[:, ~expr_named.columns.duplicated()]
ensg_map = pd.read_csv(GDSC / "ensg_symbol_map.csv")
sym_map = dict(zip(ensg_map.iloc[:, 0], ensg_map.iloc[:, 1]))
expr_named.index = [sym_map.get(g, g) for g in expr_named.index]
expr_t = expr_named.T
common = expr_t.index.intersection(netith_c.index).intersection(ic50_c.index)
expr_t = expr_t.loc[common]
netith_c = netith_c.loc[common]
ic50_c = ic50_c.loc[common]
print(f"[A6] common cell lines: {len(common)}")

top_genes = expr_t.var().sort_values(ascending=False).index[:5000]
base_expr = expr_t[top_genes]
line_mad = base_expr.sub(base_expr.median(axis=1), axis=0).abs().median(axis=1)
Xc = base_expr.sub(base_expr.mean(axis=0)).div(base_expr.std(axis=0) + 1e-10).fillna(0)
U, S, Vt = svd(Xc, full_matrices=False)
pc1 = pd.Series(U[:, 0], index=base_expr.index)
prolif_genes = [g for g in ["MKI67", "PCNA", "MCM2", "TOP2A"] if g in base_expr.columns]
prolif = base_expr[prolif_genes].mean(axis=1) if prolif_genes else pd.Series(0.0, index=base_expr.index)

# lineage dummies from the GDSC2 IC50 metadata (CANCER_TYPE)
meta_c = meta.reindex(common)
lin = meta_c["CANCER_TYPE"].fillna("Unknown")
lin_dummies = pd.get_dummies(lin, drop_first=True).astype(float)

def r2(X, yv):
    Xm = np.column_stack([np.ones(len(yv)), X])
    beta, *_ = lstsq(Xm, yv, rcond=None)
    resid = yv - Xm @ beta
    return 1 - resid.var() / yv.var()

rows = []
for drug in ic50_c.columns:
    d = ic50_c[drug].dropna()
    idx = d.index.intersection(base_expr.index)
    if len(idx) < 60:
        continue
    y = d.loc[idx]
    feats = pd.DataFrame({"MAD": line_mad.loc[idx], "PC1": pc1.loc[idx],
                          "prolif": prolif.loc[idx]})
    feats["NetITH"] = netith_c.loc[idx]
    lind = lin_dummies.loc[idx]
    X_base = pd.concat([feats[["MAD", "PC1", "prolif"]], lind], axis=1).fillna(0).astype(float)
    X_full = pd.concat([feats, lind], axis=1).fillna(0).astype(float)
    r2b, r2f = r2(X_base.values, y.values), r2(X_full.values, y.values)
    rows.append(dict(drug=drug, n=len(idx), r2_base=r2b, r2_full=r2f, delta_r2=r2f - r2b))

df = pd.DataFrame(rows)
d = df["delta_r2"]
print(f"[A6] drugs: {len(df)}")
print(f"[A6] mean ΔR²={d.mean():.4f}  median={d.median():.4f}  "
      f"range=[{d.min():.4f},{d.max():.4f}]")
print(f"[A6] positive: {(d>0).mean()*100:.1f}%  negative: {(d<0).mean()*100:.1f}%  "
      f"zero: {(d==0).mean()*100:.2f}%")
print(f"[A6] Wilcoxon vs 0: p={wilcoxon(d).pvalue:.4g}")
df.to_csv(ROOT / "results" / "control" / "delta_r2_full_286.csv", index=False)
print("[save] results/control/delta_r2_full_286.csv")
