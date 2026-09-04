import replication_common as rc
# ============================================================================
# Purpose : FIRST overall-survival (OS) outcome replication on GSE120575
#           (Sade-Feldman et al. Cell 2018, melanoma checkpoint immunotherapy,
#           16,291 CD45+ immune cells, 48 timepoints / 32 patients). OS table
#           from Cell 2018 Table S1 (supplement-10.xlsx, patient-level OS days
#           + status). Patient-level NetITH_E = Shannon (n_bins=20) of within-
#           patient per-cell vN entropy; Cox regression of NetITH_E on OS
#           (+ median-split log-rank), contrasted with the R/NR comparison.
# Inputs  : data/external/gse120575/focused_expr.npz (239-gene cache),
#           data/external/gse120575/sample_to_os_mapping.tsv
# Outputs : results/scrnaseq_validation/gse120575_os_replication.{json,md}
# Usage   : /opt/anaconda3/bin/python code/R/15_gse120575_os_replication.py
# ============================================================================
import gzip, json, os, csv, io
import numpy as np
import pandas as pd
from scipy import stats, linalg
from collections import Counter

ROOT = rc.ROOT

# ---- [1] per-cell vN entropy from cache (same construction as 11) ----
print("[1/4] per-cell vN entropy...", flush=True)
arr = np.load(f"{ROOT}/data/external/gse120575/focused_expr.npz", allow_pickle=True)
df = pd.DataFrame(arr["expr"], index=arr["genes"], columns=arr["cells"]).T.astype(np.float32)
focused_set = rc.focused_gene_set()
common = sorted(focused_set & set(df.columns))
expr = df[common]
e_tf, e_tg, e_w, n_genes = rc.build_edges(common)
print(f"  edges: {len(e_tf)}", flush=True)
vals = expr.values
z = rc.cohort_zscore(vals)
n_genes, n_cells = len(common), vals.shape[0]
ent = rc.vn_entropy_per_cell(z, e_tf, e_tg, e_w, n_genes)
print(f"  entropy range [{ent.min():.3f}, {ent.max():.3f}]", flush=True)

# ---- [2] patient mapping (cell -> timepoint via pids cache, -> patient via Table S1) ----
print("[2/4] patient mapping + OS...", flush=True)
mapdf = pd.read_csv(f"{ROOT}/data/external/gse120575/sample_to_os_mapping.tsv", sep="\t")
pids_arr = np.array([str(p) for p in arr["pids"]])  # per-cell timepoint label
tp2pid = dict(zip(mapdf.geo_sample_id, mapdf.patient_id))
tp2os = dict(zip(mapdf.geo_sample_id, zip(mapdf.os_days, mapdf.status_alive0_dead1)))
tp2resp = dict(zip(mapdf.geo_sample_id, mapdf.geo_response))

# patient-level: merge ALL timepoints of a patient
pat = {}
for pid in sorted(set(tp2pid.values())):
    tps = [tp for tp in set(pids_arr) if tp2pid.get(tp) == pid]
    m = np.array([pids_arr[i] in tps for i in range(len(pids_arr))])
    if m.sum() < 50:
        continue
    e = rc.shannon_hist(ent[m])
    if not np.isfinite(e):
        continue
    osd = [tp2os[t][0] for t in tps if t in tp2os]
    if not osd:
        continue
    pat[pid] = {"netith_e": e, "n_cells": int(m.sum()), "n_tps": len(tps),
                "os_days": float(np.median(osd)), "status": int(tp2os[tps[0]][1])}
pats = pd.DataFrame(pat).T
print(f"  patients with OS: {len(pats)} (events {pats['status'].sum()})", flush=True)

# timepoint-level (sensitivity, n=48, duplicates patient OS)
tps_pat = []
for t in sorted(set(pids_arr)):
    if t not in tp2os or t not in tp2pid:
        continue
    m = np.array([pids_arr[i] == t for i in range(len(pids_arr))])
    if m.sum() < 50:
        continue
    e = rc.shannon_hist(ent[m])
    if not np.isfinite(e):
        continue
    tps_pat.append({"timepoint": t, "patient": tp2pid[t], "netith_e": e,
                    "n_cells": int(m.sum()), "os_days": tp2os[t][0], "status": tp2os[t][1],
                    "response": tp2resp.get(t, "")})
tpdf = pd.DataFrame(tps_pat)
print(f"  timepoints with OS: {len(tpdf)} (events {tpdf['status'].sum()})", flush=True)

# ---- [3] Cox regression (netith_e -> OS) ----
# ---- [3] exact Cox + log-rank via R survival (authoritative) ----
print("[3/4] Cox + log-rank (R survival)...", flush=True)
lvl = pd.concat([
    pats.assign(level="patient")[["netith_e", "os_days", "status", "level"]].rename(columns={"status": "os_event"}),
    tpdf.assign(level="timepoint")[["netith_e", "os_days", "status", "level"]].rename(columns={"status": "os_event"}),
])
lvl.to_csv(f"{ROOT}/data/external/gse120575/os_netith_levels.csv")
os.system("/opt/homebrew/bin/Rscript {ROOT}/code/R/15_gse120575_os_cox.R".format(ROOT=ROOT))
rres = json.load(open(f"{ROOT}/data/external/gse120575/os_cox_results.json"))
rp = rres["patient"]; rt = rres["timepoint"]
res_cox_pat = {"hr": rp["hr"], "ci95": rp["ci95"], "wald_p": rp["wald_p"]}
res_lr_pat = {"p": rp["logrank_p"]}
res_cox_tp = {"hr": rt["hr"], "ci95": rt["ci95"], "wald_p": rt["wald_p"]}
res_lr_tp = {"p": rt["logrank_p"]}
print(f"  patient Cox: HR={rp['hr']:.3f} CI={tuple(round(v,2) for v in rp['ci95'])} p={rp['wald_p']:.4f}", flush=True)
print(f"  patient log-rank: p={rp['logrank_p']:.4f}", flush=True)
print(f"  timepoint Cox: HR={rt['hr']:.3f} p={rt['wald_p']:.4f}; log-rank p={rt['logrank_p']:.4f}", flush=True)

# R/NR contrast for reference (timepoint level, as in 11)
r = tpdf.loc[tpdf.response == "Responder", "netith_e"].dropna().values
nr = tpdf.loc[tpdf.response == "Non-responder", "netith_e"].dropna().values
d_ref = (r.mean() - nr.mean()) / np.sqrt(((len(r)-1)*r.var(ddof=1) + (len(nr)-1)*nr.var(ddof=1)) / (len(r)+len(nr)-2)) if len(r) >= 3 and len(nr) >= 3 else np.nan
p_ref = stats.mannwhitneyu(r, nr, alternative="two-sided").pvalue if len(r) >= 3 and len(nr) >= 3 else np.nan
print(f"  R/NR reference: d={d_ref:.3f} p={p_ref:.4f}", flush=True)

# ---- [4] output ----
print("[4/4] output...", flush=True)
out = {"dataset": "GSE120575", "level": "patient+timepoint",
       "n_patients": int(len(pats)), "n_patient_events": int(pats.status.sum()),
       "n_timepoints": int(len(tpdf)), "n_tp_events": int(tpdf.status.sum()),
       "cox_patient": res_cox_pat, "logrank_patient": res_lr_pat,
       "cox_timepoint": res_cox_tp, "logrank_timepoint": res_lr_tp,
       "rnr_reference": {"cohen_d": float(d_ref) if np.isfinite(d_ref) else np.nan,
                         "mw_p": float(p_ref) if np.isfinite(p_ref) else np.nan,
                         "n_R": int(len(r)), "n_NR": int(len(nr))},
       "per_patient": pats.reset_index().rename(columns={"index": "patient"}).to_dict("records"),
       "per_timepoint": tpdf.to_dict("records"),
       "note": "OS from Cell 2018 Table S1 (supplement-10); immune-cell cohort; NetITH_E construction identical to main compendium."}
with open(f"{ROOT}/results/scrnaseq_validation/gse120575_os_replication.json", "w") as f:
    json.dump(out, f, indent=2)
print("written:", f"{ROOT}/results/scrnaseq_validation/gse120575_os_replication.json")
