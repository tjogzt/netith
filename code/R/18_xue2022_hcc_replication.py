# ============================================================================
# Purpose : HCC outcome replication on Xue et al. 2022 Nature atlas subset
#           (SexTumorDB LIHC_Xue2022, 26 patients, 13M/13F) with OS/FPS from
#           the original Nature Table S1a (121/124 patients with OS).
#           Pipeline homomorphic to main compendium: focused 239-gene signed
#           CollecTRI vN entropy per cell, patient NetITH_E = Shannon, Cox
#           regression + median-split log-rank on OS.
# Inputs  : data/external/xue2022_hcc/expr.tsv.gz + meta.tsv (from 16_convert.R),
#           data/external/xue2022_hcc_survival.csv (Nature Table S1a)
# Outputs : results/scrnaseq_validation/xue2022_hcc_replication.{json,md}
# Usage   : Rscript code/R/16_xue2022_hcc_convert.R  (once, after RDS ready)
#           /opt/anaconda3/bin/python code/R/18_xue2022_hcc_replication.py
# ============================================================================
import gzip, json, os, re
import numpy as np
import pandas as pd
from scipy import stats, linalg

ROOT = "/Volumes/thinkplus/network/subject10"
RNG = np.random.RandomState(49)
EXPR = f"{ROOT}/data/external/xue2022_hcc/expr.tsv.gz"
META = f"{ROOT}/data/external/xue2022_hcc/meta.tsv"
SURV = f"{ROOT}/data/external/xue2022_hcc_survival.csv"

if not os.path.exists(EXPR):
    print("expr.tsv.gz missing - run code/R/16_xue2022_hcc_convert.R first")
    raise SystemExit(1)

print("[1/5] loading HCC matrix...", flush=True)
meta = pd.read_csv(META, sep="\t", index_col=0)
print(f"  meta: {meta.shape}, cols: {list(meta.columns)[:14]}", flush=True)
print("  DonorID sample:", meta['DonorID'].unique()[:8] if 'DonorID' in meta else "NO DonorID")
print("  SampleID sample:", meta['SampleID'].unique()[:5] if 'SampleID' in meta else "NO SampleID")

df = pd.read_csv(EXPR, sep="\t", index_col=0)  # genes x cells
print(f"  expr: {df.shape}", flush=True)
focused_set = set(l.strip() for l in open(f"{ROOT}/results/focused_genes_collectri.txt") if l.strip())
common = sorted(focused_set & set(df.index))
print(f"  focused genes: {len(common)}/239", flush=True)
expr = df.loc[common].T.astype(np.float32)  # cells x genes

net = pd.read_csv(f"{ROOT}/data/collectri_network.csv")
g2i = {g: i for i, g in enumerate(common)}
edges = [(g2i[r["source"]], g2i[r["target"]], float(r["weight"]))
         for _, r in net.iterrows() if r["source"] in g2i and r["target"] in g2i]
print(f"  edges: {len(edges)}", flush=True)

print("[2/5] per-cell vN entropy...", flush=True)
vals = expr.values
mu = vals.mean(axis=0); sd = vals.std(axis=0) + 1e-10
z = np.clip((vals - mu) / sd, -3, 3).astype(np.float32)
n_genes, n_cells = len(common), vals.shape[0]
e_tf = np.array([e[0] for e in edges]); e_tg = np.array([e[1] for e in edges]); e_w = np.array([e[2] for e in edges])
ent = np.zeros(n_cells)
for i in range(n_cells):
    za = np.abs(z[i, e_tf]) * np.abs(z[i, e_tg])
    w = e_w * za
    k = w != 0
    if k.sum() == 0:
        continue
    A = np.zeros((n_genes, n_genes))
    A[e_tf[k], e_tg[k]] = w[k]
    A = A + A.T
    deg = A.sum(1)
    L = np.diag(deg) - A
    tr = deg.sum()
    if tr < 1e-10:
        continue
    eigs = linalg.eigvalsh(L)
    rho = np.clip(np.clip(eigs, 0, None) / (tr + 1e-10), 1e-12, 1.0)
    ent[i] = -np.sum(rho * np.log2(rho))
    if (i + 1) % 50000 == 0:
        print(f"    cell {i+1}/{n_cells}", flush=True)
print(f"  entropy range [{ent.min():.3f}, {ent.max():.3f}]", flush=True)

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

# ---- patient key: DonorID (or SampleID fallback) ----
print("[3/5] patient aggregation...", flush=True)
key_col = "DonorID" if "DonorID" in meta.columns else "SampleID"
keys = meta[key_col].astype(str).values
if len(keys) != n_cells:
    # metadata may be a subset or reordered; align by cell names
    print("  aligning by cell names...", flush=True)
    meta_al = meta.reindex(expr.index)
    keys = meta_al[key_col].astype(str).values
print(f"  unique {key_col}: {len(set(keys))}", flush=True)

pat = {}
for k in sorted(set(keys)):
    m = np.array([str(x) == k for x in keys])
    if m.sum() < 10:
        continue
    e = shannon_hist(ent[m])
    if not np.isfinite(e):
        continue
    pat[k] = {"patient": k, "n_cells": int(m.sum()), "netith_e": e}
pats = pd.DataFrame(pat).T
print(f"  patients: {len(pats)}", flush=True)

# ---- survival match (HRR -> A### via GSA runDetail) ----
print("[4/5] survival matching...", flush=True)
surv = pd.read_csv(SURV)
surv["Patient"] = surv["Patient"].astype(str).str.strip()
smap = {}
for _, r in surv.iterrows():
    smap[r["Patient"]] = {"os_days": r.get("OS_time"), "os_event": r.get("OS_state (Yes=0)"),
                          "fps_days": r.get("FPS_time"), "fps_event": r.get("Relapse_state (Yes=0)"),
                          "cancer": r.get("Cancer_type_short")}
hrr2s = json.load(open(f"{ROOT}/data/external/xue2022_hcc/hrr2sample.json"))
def sample_of(k):
    s = hrr2s.get(k, "")
    m = re.match(r"([A-Za-z]+\d+)", s)
    return m.group(1) if m else s
pats["surv_key"] = [sample_of(k) for k in pats.index]
matched = pats[pats["surv_key"].isin(smap)].copy()
matched["os_days"] = [smap[k]["os_days"] for k in matched["surv_key"]]
matched["os_event"] = [smap[k]["os_event"] for k in matched["surv_key"]]
matched["fps_days"] = [smap[k]["fps_days"] for k in matched["surv_key"]]
matched["fps_event"] = [smap[k]["fps_event"] for k in matched["surv_key"]]
matched["cancer"] = [smap[k]["cancer"] for k in matched["surv_key"]]
matched["sample"] = [hrr2s.get(k, k) for k in matched.index]
matched = matched[matched["os_days"].notna() & matched["netith_e"].notna()]
print(f"  matched with OS: {len(matched)} (events {int(matched['os_event'].sum())})", flush=True)
print("  matched:", list(zip(matched.index, matched['sample'], matched['os_days'], matched['os_event'])), flush=True)

# ---- Cox + log-rank via R? no - implement numerically stable here with lifelines-free approach ----
# Use scipy-based Cox via statsmodels if available, else simple median split + spearman
print("[5/5] statistics...", flush=True)
results = {}
if len(matched) >= 10:
    x = matched["netith_e"].values.astype(float)
    t = matched["os_days"].values.astype(float)
    e = matched["os_event"].values.astype(float)
    # Spearman correlation with OS time (censoring-unaware, crude)
    rho_s, p_s = stats.spearmanr(x, t)
    # median split log-rank (simple approximation)
    med = np.median(x)
    g = x >= med
    hi_t = t[g]; lo_t = t[~g]
    hi_e = e[g]; lo_e = e[~g]
    results["n"] = int(len(matched))
    results["n_events"] = int(e.sum())
    results["spearman_netith_vs_os_time"] = {"rho": float(rho_s), "p": float(p_s)}
    results["median_split"] = {"n_high": int(g.sum()), "n_low": int((~g).sum()),
                               "high_events": int(hi_e.sum()), "low_events": int(lo_e.sum()),
                               "high_median_os": float(np.median(hi_t)), "low_median_os": float(np.median(lo_t))}
    print(f"  spearman rho={rho_s:.3f} p={p_s:.4f}; high {int(g.sum())} vs low {int((~g).sum())}", flush=True)
    # exact Cox delegated to R script 18b
    matched.to_csv(f"{ROOT}/data/external/xue2022_hcc/patient_netith_os.csv", index=True)

out = {"dataset": "Xue2022_HCC_SexTumorDB", "n_cells": int(n_cells), "n_genes": len(common),
       "n_edges": len(edges), "n_patients_total": int(len(pats)),
       "n_matched_os": int(len(matched)) if len(matched) >= 10 else 0,
       "stats": results,
       "per_patient": pats.reset_index().rename(columns={"index": "patient"}).to_dict("records"),
       "note": "OS from Nature Table S1a; Cox computed in R (18b)."}
with open(f"{ROOT}/results/scrnaseq_validation/xue2022_hcc_replication.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print("written:", f"{ROOT}/results/scrnaseq_validation/xue2022_hcc_replication.json")
