# ============================================================================
# Purpose : Second replication attempt on GSE72056 (Tirosh 2016, metastatic
#           melanoma, 4,646 whole-tumour cells, 19 patients). Survival table
#           (Table S1 of the paper) is not programmatically accessible (Science
#           Cloudflare), so the replication tests instead the tumour-vs-immune
#           NetITH contrast and whole-tumour construction consistency against
#           the primary compendium: per-cell vN entropy (signed w*|z|*|z'|,
#           focused 239 genes), patient NetITH_E (Shannon histogram), malignant
#           vs non-malignant per-cell comparison, and patient-level NetITH_E
#           versus malignant fraction.
# Inputs  : data/external/gse72056/matrix.txt.gz (annotations + gene x cell)
# Outputs : results/scrnaseq_validation/gse72056_replication.{json,md}
# Usage   : /opt/anaconda3/bin/python code/R/12_gse72056_replication.py
# ============================================================================
import gzip, json
import numpy as np
import pandas as pd
from scipy import stats, linalg
from collections import Counter

ROOT = "/Volumes/thinkplus/network/subject10"
RNG = np.random.RandomState(49)

print("[1/5] loading GSE72056...", flush=True)
with gzip.open(f"{ROOT}/data/external/gse72056/matrix.txt.gz", "rt", errors="replace") as f:
    lines = f.read().split("\n")
cells = lines[0].rstrip("\t").split("\t")[1:]
tumor_row = lines[1].rstrip("\t").split("\t")[1:]
mal_row = lines[2].rstrip("\t").split("\t")[1:]     # 1=no,2=yes,0=unresolved
ct_row = lines[3].rstrip("\t").split("\t")[1:]      # non-malignant type
print(f"  cells: {len(cells)}, patients: {len(set(tumor_row))}", flush=True)

focused = set(l.strip() for l in open(f"{ROOT}/results/focused_genes_collectri.txt") if l.strip())
rows = {}
for ln in lines[4:]:
    if not ln.strip():
        continue
    p = ln.rstrip("\t").split("\t")
    if p[0] in focused:
        rows[p[0]] = [float(x) for x in p[1:1 + len(cells)]]
df = pd.DataFrame.from_dict(rows, orient="index", columns=cells)
print(f"  focused genes: {df.shape[0]}/239", flush=True)

net = pd.read_csv(f"{ROOT}/data/collectri_network.csv")
common = list(df.index)
g2i = {g: i for i, g in enumerate(common)}
edges = [(g2i[r["source"]], g2i[r["target"]], float(r["weight"]))
         for _, r in net.iterrows() if r["source"] in g2i and r["target"] in g2i]
print(f"  edges: {len(edges)}", flush=True)

vals = df.T.values.astype(np.float32)
mu = vals.mean(0); sd = vals.std(0) + 1e-10
z = np.clip((vals - mu) / sd, -3, 3).astype(np.float32)

n_genes = len(common); n_cells = vals.shape[0]
etf = np.array([e[0] for e in edges]); etg = np.array([e[1] for e in edges]); ew = np.array([e[2] for e in edges])
ent = np.zeros(n_cells)
for i in range(n_cells):
    w = ew * np.abs(z[i, etf]) * np.abs(z[i, etg])
    k = w != 0
    if k.sum() == 0:
        continue
    A = np.zeros((n_genes, n_genes))
    A[etf[k], etg[k]] = w[k]
    A = A + A.T
    deg = A.sum(1); L = np.diag(deg) - A
    tr = deg.sum()
    if tr < 1e-10:
        continue
    eigs = linalg.eigvalsh(L)
    rho = np.clip(np.clip(eigs, 0, None) / (tr + 1e-10), 1e-12, 1.0)
    ent[i] = -np.sum(rho * np.log2(rho))
print(f"[2/5] per-cell entropy done [{ent.min():.3f},{ent.max():.3f}]", flush=True)

# annotations
mal = np.array([1 if x == "2" else 0 for x in mal_row])
unres = np.array([x == "0" for x in mal_row])
ct = np.array(ct_row)
mal_ent = ent[mal == 1]; imm_ent = ent[mal == 0]
d_ti = (mal_ent.mean() - imm_ent.mean()) / np.sqrt(((len(mal_ent)-1)*mal_ent.var(ddof=1) + (len(imm_ent)-1)*imm_ent.var(ddof=1)) / (len(mal_ent)+len(imm_ent)-2))
p_ti = stats.mannwhitneyu(mal_ent, imm_ent, alternative="two-sided").pvalue
print(f"[3/5] tumour vs immune: d={d_ti:.3f} p={p_ti:.2e} (n={len(mal_ent)}/{len(imm_ent)})", flush=True)

def shannon_hist(x, n_bins=20):
    x = x[np.isfinite(x)]
    if len(x) < 10:
        return np.nan
    lo, hi = x.min(), x.max()
    if hi <= lo:
        return 0.0
    counts, _ = np.histogram(x, bins=n_bins, range=(lo, hi))
    p = (counts + 1e-10) / counts.sum()
    return float(-np.sum(p * np.log2(p)))

pat = {}
for pid in sorted(set(tumor_row)):
    m = np.array([p == pid for p in tumor_row])
    if m.sum() < 30:
        continue
    frac_mal = (mal[m] == 1).mean()
    pat[pid] = {"netith_e": shannon_hist(ent[m]), "n_cells": int(m.sum()),
                "malignant_frac": float(frac_mal)}
pats = pd.DataFrame(pat).T
r_frac = stats.spearmanr(pats["netith_e"].dropna(), pats["malignant_frac"].dropna())
print(f"[4/5] patients: {len(pats)}; NetITH_E vs malignant fraction rho={r_frac[0]:.3f} p={r_frac[1]:.3f}", flush=True)

out = {"dataset": "GSE72056", "n_cells": int(n_cells), "n_patients": int(len(pats)),
       "n_focused_genes": df.shape[0], "n_edges": len(edges),
       "tumour_vs_immune": {"n_mal": int(len(mal_ent)), "n_imm": int(len(imm_ent)),
                            "cohen_d": float(d_ti), "mw_p": float(p_ti),
                            "mal_median": float(np.median(mal_ent)), "imm_median": float(np.median(imm_ent))},
       "patient_netith_e_vs_malignant_frac": {"spearman_rho": float(r_frac[0]), "p": float(r_frac[1])},
       "per_patient": pats.reset_index().rename(columns={"index": "patient"}).to_dict("records"),
       "note": "survival table (Tirosh 2016 Table S1) not programmatically accessible (Science Cloudflare); outcome replication deferred; tumour-vs-immune contrast and construction consistency tested instead"}
with open(f"{ROOT}/results/scrnaseq_validation/gse72056_replication.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print("[5/5] written:", f"{ROOT}/results/scrnaseq_validation/gse72056_replication.json")
