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

ROOT = "/Volumes/thinkplus/network/subject10"
RNG = np.random.RandomState(49)

# ---- [1] per-cell vN entropy from cache (same construction as 11) ----
print("[1/4] per-cell vN entropy...", flush=True)
arr = np.load(f"{ROOT}/data/external/gse120575/focused_expr.npz", allow_pickle=True)
df = pd.DataFrame(arr["expr"], index=arr["genes"], columns=arr["cells"]).T.astype(np.float32)
focused_set = set(l.strip() for l in open(f"{ROOT}/results/focused_genes_collectri.txt") if l.strip())
common = sorted(focused_set & set(df.columns))
expr = df[common]
net = pd.read_csv(f"{ROOT}/data/collectri_network.csv")
g2i = {g: i for i, g in enumerate(common)}
edges = [(g2i[r["source"]], g2i[r["target"]], float(r["weight"]))
         for _, r in net.iterrows() if r["source"] in g2i and r["target"] in g2i]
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
    e = shannon_hist(ent[m])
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
    e = shannon_hist(ent[m])
    if not np.isfinite(e):
        continue
    tps_pat.append({"timepoint": t, "patient": tp2pid[t], "netith_e": e,
                    "n_cells": int(m.sum()), "os_days": tp2os[t][0], "status": tp2os[t][1],
                    "response": tp2resp.get(t, "")})
tpdf = pd.DataFrame(tps_pat)
print(f"  timepoints with OS: {len(tpdf)} (events {tpdf['status'].sum()})", flush=True)

# ---- [3] Cox regression (netith_e -> OS) ----
def cox_hr(x, t, e):
    """Univariable Cox PH via Newton-Raphson on partial likelihood."""
    x = np.asarray(x, float); t = np.asarray(t, float); e = np.asarray(e, float)
    order = np.argsort(-t)
    x, t, e = x[order], t[order], e[order]
    beta = 0.0
    for _ in range(50):
        expxb = np.exp(beta * x)
        # risk set sums
        r0 = np.cumsum(expxb[::-1])[::-1]
        r1 = np.cumsum((x * expxb)[::-1])[::-1]
        r2 = np.cumsum((x ** 2 * expxb)[::-1])[::-1]
        num = e * (x - r1 / r0)
        den = e * (r2 / r0 - (r1 / r0) ** 2)
        den = np.where(den > 1e-12, den, np.nan)
        score = np.nansum(num)
        info = np.nansum(den)
        if info < 1e-12:
            break
        step = score / info
        beta -= step
        if abs(step) < 1e-8:
            break
    se = 1.0 / np.sqrt(max(info, 1e-12))
    hr = float(np.exp(beta)); ci = (float(np.exp(beta - 1.96 * se)), float(np.exp(beta + 1.96 * se)))
    z = beta / se
    p = 2 * stats.norm.sf(abs(z))
    return {"hr": hr, "ci95": ci, "wald_p": float(p), "beta": float(beta), "se": float(se)}

def logrank(x, t, e, split_median=True):
    """Median-split high vs low -> log-rank p (chi2 approximation)."""
    med = np.median(x)
    g = np.array([1 if v >= med else 0 for v in x])
    if len(set(g)) < 2:
        return {"n_high": 0, "n_low": 0, "p": np.nan}
    # log-rank via counting process
    order = np.argsort(-np.asarray(t, float))
    tt = np.asarray(t, float)[order]; ee = np.asarray(e, float)[order]; gg = g[order]
    obs = np.zeros(2); exp = np.zeros(2); var = np.zeros(2)
    n = len(tt)
    for i in range(n):
        if ee[i] == 0:
            continue
        at_risk = np.arange(i, n)
        r0 = len(at_risk)
        r1 = int(gg[at_risk].sum())
        obs[gg[i]] += 1
        exp[gg[i]] += r1 / r0
        var[gg[i]] += (r1 / r0) * (1 - r1 / r0) * (r0 - 1) / max(r0 - 1, 1) if r0 > 1 else 0
    v = var.sum()
    z = (obs[0] - exp[0]) / np.sqrt(v) if v > 1e-12 else np.nan
    p = 2 * stats.norm.sf(abs(z)) if np.isfinite(z) else np.nan
    return {"n_high": int((g == 1).sum()), "n_low": int((g == 0).sum()),
            "obs_high": float(obs[1]), "exp_high": float(exp[1]), "p": float(p)}

print("[3/4] Cox + log-rank (patient level)...", flush=True)
x = pats["netith_e"].values; t = pats["os_days"].values; e = pats["status"].values
res_cox_pat = cox_hr(x, t, e)
res_lr_pat = logrank(x, t, e)
print(f"  patient Cox: HR={res_cox_pat['hr']:.3f} CI={tuple(round(v,2) for v in res_cox_pat['ci95'])} p={res_cox_pat['wald_p']:.4f}", flush=True)
print(f"  patient log-rank: p={res_lr_pat['p']:.4f}", flush=True)

res_cox_tp = cox_hr(tpdf["netith_e"].values, tpdf["os_days"].values, tpdf["status"].values)
res_lr_tp = logrank(tpdf["netith_e"].values, tpdf["os_days"].values, tpdf["status"].values)
print(f"  timepoint Cox: HR={res_cox_tp['hr']:.3f} p={res_cox_tp['wald_p']:.4f}; log-rank p={res_lr_tp['p']:.4f}", flush=True)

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
