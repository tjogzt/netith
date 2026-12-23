"""03_ext_d1_directlingam_sensitivity.py — true DirectLiNGAM sensitivity on the same
nine variables used for the exploratory PC-skeleton directionality analysis.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Inputs  : data/gdsc/{rna_expr.csv, cell_annot.csv, ensg_symbol_map.csv};
          results/gdsc/gdsc_netith_cell_lines.csv; GDSC2_IC50_all.csv
          (env GDSC_IC50_PATH; default <data disk>/gdsc_download/GDSC2_IC50_all.csv);
          results/depmap/ext_d1_causal_discovery.csv (PC-skeleton edges for comparison)
Outputs : results/depmap/ext_d1_directlingam_sensitivity.json/.md
Notes   : Same pre-specified variable set and complete-case filter as
          02_ext_d1_causal_validation.py; this runs the actual DirectLiNGAM algorithm
          (lingam package) as a sensitivity analysis for the simplified procedure.

Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402

import json, os
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent.parent
DATA_ROOT = Path(os.environ.get("NETITH_DATA_ROOT", str(ROOT / "data")))
DATA_DIR = DATA_ROOT / "gdsc"
IC50_PATH = Path(os.environ.get(
    "GDSC_IC50_PATH", str(DATA_ROOT / "gdsc_download/GDSC2_IC50_all.csv")))
RES = ROOT / "results" / "depmap"
SEED = 42
rng = np.random.RandomState(SEED)

# --- load expression (symbol-mapped) ----------------------------------------
expr_raw = pd.read_csv(DATA_DIR / "rna_expr.csv", index_col=0)
annot = pd.read_csv(DATA_DIR / "cell_annot.csv", index_col=0)
gene_map = pd.read_csv(DATA_DIR / "ensg_symbol_map.csv")
ensg_to_sym = dict(zip(gene_map["ensg"].astype(str), gene_map["symbol"]))
cell_line_map = {}
for cel, row in annot.iterrows():
    cl = str(row.get("Characteristics.cell.line.", ""))
    if cl and cl not in ("nan", "NA"):
        cell_line_map[cel] = cl
expr_named = expr_raw.copy()
expr_named.columns = [cell_line_map.get(c, c) for c in expr_raw.columns]
expr_named = expr_named.loc[:, ~expr_named.columns.duplicated()]
expr_named.index = expr_named.index.astype(str)
midx = expr_named.index.isin(ensg_to_sym.keys())
expr_sym = expr_named.loc[midx].copy()
expr_sym.index = [ensg_to_sym[g] for g in expr_sym.index]
expr_sym = expr_sym[~expr_sym.index.duplicated(keep="first")]

netith = pd.read_csv(ROOT / "results/gdsc/gdsc_netith_cell_lines.csv", index_col=0)
ic50_raw = pd.read_csv(IC50_PATH)
ic50_mat = ic50_raw.pivot_table(index="CELL_LINE_NAME", columns="DRUG_NAME",
                                values="LN_IC50", aggfunc="mean")

# --- same DepMap-mapped cell-line set as 02_ext_d1_causal_validation.py ---------
CRISPR_PATH = Path(os.environ.get("DEPMAP_CRISPR_PATH",
                                  str(DATA_ROOT / "CRISPRGeneEffect.csv")))
crispr_ids = pd.read_csv(CRISPR_PATH, usecols=[0], index_col=0).index.str.strip()
meta = pd.read_csv(DATA_ROOT / "external/depmap_metadata.csv")
ach_to_stripped, gdsc_stripped_to_orig = {}, {}
for _, row in meta.iterrows():
    aid = str(row.get("depmap_id", ""))
    sname = str(row.get("stripped_cell_line_name", ""))
    if aid and sname and sname != "nan":
        ach_to_stripped[aid] = sname.replace(" ", "").replace("-", "").replace(".", "").upper()
gdsc_names = set(netith.index)
for n in gdsc_names:
    gdsc_stripped_to_orig[n.replace(" ", "").replace("-", "").replace(".", "").upper()] = n
mapper = {}
for dep_idx in crispr_ids:
    dep_stripped = dep_idx.replace(" ", "").replace("-", "").upper()
    if dep_idx in ach_to_stripped:
        stripped_name = ach_to_stripped[dep_idx]
        if stripped_name in gdsc_stripped_to_orig:
            mapper[dep_idx] = gdsc_stripped_to_orig[stripped_name]
            continue
    if dep_stripped in gdsc_stripped_to_orig:
        mapper[dep_idx] = gdsc_stripped_to_orig[dep_stripped]
common_names = sorted(set(mapper.values()) & gdsc_names)
common_all = sorted(set(common_names) & set(ic50_mat.index))
print(f"DepMap-mapped common cell lines: {len(common_all)}")

# --- variables (identical to 02_ext_d1_causal_validation.py) -------------------
TFS = ["JUN", "FOS", "JUNB", "FOSL1", "ATF3", "STAT3"]
causal_vars = {}
for tf in TFS:
    causal_vars[tf] = expr_sym.loc[tf, [c for c in common_all
                                        if c in expr_sym.columns]].values.astype(float)
causal_vars["NetITH"] = netith.loc[common_all, "NetITH"].values
PROLIF = ["MKI67", "PCNA", "MCM2", "TOP2A", "CDK1", "BIRC5", "CDC20",
          "AURKA", "AURKB", "MCM3", "MCM4", "MCM5", "TYMS", "RRM2"]
avail = [g for g in PROLIF if g in expr_sym.index]
pz = expr_sym.loc[avail, [c for c in common_all if c in expr_sym.columns]].astype(float)
pz = pz.subtract(pz.mean(axis=1), axis=0).divide(pz.std(axis=1) + 1e-10, axis=0)
causal_vars["Proliferation"] = pz.mean(axis=0).values
drug_n = ic50_mat.loc[common_all].notna().sum()
top_drugs = drug_n.sort_values(ascending=False).head(50).index
causal_vars["DrugSensitivity"] = ic50_mat.loc[common_all, top_drugs].median(axis=1).values

var_names = list(causal_vars.keys())
X = np.column_stack([causal_vars[v] for v in var_names])
valid = ~np.any(np.isnan(X), axis=1)
X = X[valid]
X = (X - X.mean(axis=0)) / X.std(axis=0)

# --- DirectLiNGAM ------------------------------------------------------------
from lingam import DirectLiNGAM
model = DirectLiNGAM(random_state=SEED)
model.fit(X)
B = model.adjacency_matrix_
order = list(model.causal_order_)

edges = []
for i, j in zip(*np.nonzero(B)):
    edges.append({"from": var_names[i], "to": var_names[j],
                  "coef": float(B[i, j])})

# --- compare with the PC-skeleton edge list ---------------------------------
pc = pd.read_csv(RES / "ext_d1_causal_discovery.csv")
pc["a"] = pc["direction"].str.split("→").str[0].str.strip()
pc["b"] = pc["direction"].str.split("→").str[1].str.strip()
def pairset(df, ca, cb):
    return {frozenset((r[ca], r[cb])) for _, r in df.iterrows()}
pc_pairs = pairset(pc, "a", "b")
ling_pairs = {frozenset((e["from"], e["to"])) for e in edges}
directed_ov = {(e["from"], e["to"]) for e in edges} & {(r["a"], r["b"]) for _, r in pc.iterrows()}
key_pairs = [frozenset(("JUN", "FOS")), frozenset(("JUN", "FOSL1")), frozenset(("JUN", "ATF3")), frozenset(("STAT3", "JUN"))]

def has_pair(p):
    return any(q == p for q in ling_pairs)

out = {
    "method": "DirectLiNGAM (lingam 1.13.0), same nine variables as 02_ext_d1_causal_validation.py",
    "seed": SEED,
    "n_complete_cases": int(X.shape[0]),
    "variables": var_names,
    "causal_order": order,
    "n_lingam_edges": len(edges),
    "lingam_edges": edges,
    "pc_edges": int(len(pc)),
    "overlap_undirected": int(len(ling_pairs & pc_pairs)),
    "overlap_directed": int(len(directed_ov)),
    "undirected_overlap_list": sorted([tuple(sorted(p)) for p in (ling_pairs & pc_pairs)]),
    "key_jun_pairs_present": {"|".join(sorted(p)): bool(has_pair(p)) for p in key_pairs},
    "ap1_family_sources_lingam": int(sum(e["from"] in {"JUN", "FOS", "JUNB", "FOSL1", "ATF3"} for e in edges)),
    "ap1_family_sources_pc": int(pc["a"].isin({"JUN", "FOS", "JUNB", "FOSL1", "ATF3"}).sum()),
}
def _json_default(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return str(o)


(RES / "ext_d1_directlingam_sensitivity.json").write_text(
    json.dumps(out, indent=2, default=_json_default), encoding="utf-8")

md = [f"# DirectLiNGAM sensitivity (same nine variables, n={out['n_complete_cases']})", "",
      f"- DirectLiNGAM edges: {out['n_lingam_edges']}; PC-skeleton edges: {out['pc_edges']}",
      f"- Undirected overlap: {out['overlap_undirected']}; directed overlap: {out['overlap_directed']}",
      f"- AP-1-family sources: DirectLiNGAM {out['ap1_family_sources_lingam']} vs PC {out['ap1_family_sources_pc']}",
      f"- Causal order: {' → '.join(var_names[int(i)] for i in order)}",
      f"- Key AP-1 pairs present (undirected): {out['key_jun_pairs_present']}", "",
      "| from | to | coef |", "|---|---|---|"]
md += [f"| {e['from']} | {e['to']} | {e['coef']:+.3f} |" for e in edges]
(RES / "ext_d1_directlingam_sensitivity.md").write_text("\n".join(md) + "\n", encoding="utf-8")
print(json.dumps({k: out[k] for k in ("n_complete_cases", "n_lingam_edges", "overlap_undirected",
                                       "overlap_directed", "ap1_family_sources_lingam",
                                       "key_jun_pairs_present")}, indent=2))
print("causal order:", order)
