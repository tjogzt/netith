#!/usr/bin/env python3
"""Rebuild the /tmp nullmodel intermediates for run_control_random_graph_null.py
(configuration-model null). Mirrors the verified pipeline construction
(Spearman=1.0 vs cached on the real network; assignment semantics on edges).

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv}; data/collectri_network.csv; results/focused_genes_collectri.txt; $NETITH_DATA_ROOT/gdsc_download/GDSC2_IC50_all.csv
Outputs : /tmp/nullmodel_focused_edges_signed.npy; /tmp/nullmodel_exprz.npy; /tmp/nullmodel_ic50.csv
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import numpy as np, pandas as pd, os
from pathlib import Path

ROOT = Path(str(REPO_ROOT))
GDSC = Path(os.environ.get("NETITH_GDSC_EXPR", str(ROOT / "data" / "gdsc")))
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(DATA_ROOT)))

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
pairs = list(zip(net.source, net.target))
dups = len(pairs) - len(set(pairs))
print(f"[edges] {len(net)} | duplicate (tf,target) pairs: {dups}")

E = np.array([(gidx[s], gidx[t], float(w)) for s, t, w in zip(net.source, net.target, net.weight)])
expr_vals = expr_sub.values.T
expr_z = np.clip((expr_vals - expr_vals.mean(axis=0)) /
                 (expr_vals.std(axis=0) + 1e-10), -3, 3).astype(np.float64)
cells = np.array(expr_sub.columns)

ic = pd.read_csv(DATA_ROOT / "gdsc_download" / "GDSC2_IC50_all.csv")
icm = ic.pivot_table(index="CELL_LINE_NAME", columns="DRUG_NAME",
                     values="LN_IC50", aggfunc="mean")
icm = icm.reindex([c for c in cells if c in icm.index])

np.save("/tmp/nullmodel_focused_edges_signed.npy", E)
np.save("/tmp/nullmodel_exprz.npy", expr_z)
with open("/tmp/nullmodel_cells.txt", "w") as f:
    f.write("\n".join(cells))
icm.to_csv("/tmp/nullmodel_ic50.csv")
print(f"[save] edges {E.shape}, exprz {expr_z.shape}, cells {len(cells)}, ic50 {icm.shape}")
