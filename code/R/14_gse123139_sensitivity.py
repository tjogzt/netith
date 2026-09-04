# ============================================================================
# Purpose : Sensitivity analysis for GSE123139 replication. MARS-seq dropout is
#           extreme (median 11/239 non-zero genes per cell), so per-cell vN
#           entropy has outliers above the theoretical max log2(236)=7.88.
#           Recomputes per-cell entropy from cache and tests two robustness
#           variants: (A) entropy clipped to [0, 7.9]; (B) cells with <5
#           non-zero focused genes removed. Reports patient-level IT vs N for
#           the main construction and both variants.
# Usage   : /opt/anaconda3/bin/python code/R/14_gse123139_sensitivity.py
# Outputs : results/scrnaseq_validation/gse123139_sensitivity.{json,md}
# ============================================================================
import gzip, json, os, re
import numpy as np
import pandas as pd
from scipy import stats, linalg
from collections import Counter
from multiprocessing import Pool

ROOT = "/Volumes/thinkplus/network/subject10"
RNG = np.random.RandomState(49)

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

def compute_entropy(expr_df, label):
    common = sorted(set(expr_df.index) & set(focused_set))
    expr = expr_df.loc[common].T.astype(np.float32)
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
    print(f"  [{label}] entropy range [{ent.min():.3f}, {ent.max():.3f}]", flush=True)
    return ent, expr.index

def patient_table(ent, cols, mask, label):
    pid_arr = np.array([cell_pid.get(c, "") for c in cols])
    src_arr = np.array([cell_src.get(c, "") for c in cols])
    pat = {}
    for pid in sorted(set(p for p in pid_arr if p)):
        m = (pid_arr == pid) & mask
        if m.sum() < 10:
            continue
        for src in ["Tumor"]:
            mm = m & (src_arr == src)
            if mm.sum() < 10:
                continue
            pat[f"{pid}|{src}"] = {"patient": pid, "source": src, "status": status_of(pid),
                                   "n_cells": int(mm.sum()), "netith_e": shannon_hist(ent[mm])}
    return pd.DataFrame(pat).T

def status_of(pid):
    m = re.search(r"([A-Za-z0-9]+)$", pid)
    if not m:
        return "?"
    last = m.group(1)
    if "IT" in last:
        return "IT"
    if last.startswith("N"):
        return "N"
    if last.startswith("T"):
        return "T"
    return "?"

def contrast(a, b):
    a = a.dropna().astype(float).values; b = b.dropna().astype(float).values
    if len(a) < 3 or len(b) < 3:
        return {"n_a": len(a), "n_b": len(b), "cohen_d": np.nan, "ci95": [np.nan, np.nan], "mw_p": np.nan}
    d = (a.mean() - b.mean()) / np.sqrt(((len(a)-1)*a.var(ddof=1) + (len(b)-1)*b.var(ddof=1)) / (len(a)+len(b)-2))
    p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
    boots = []
    for _ in range(2000):
        ba = RNG.choice(a, len(a), replace=True); bb = RNG.choice(b, len(b), replace=True)
        boots.append((ba.mean() - bb.mean()) / np.sqrt(((len(ba)-1)*ba.var(ddof=1) + (len(bb)-1)*bb.var(ddof=1)) / (len(ba)+len(bb)-2)))
    ci = (np.percentile(boots, 2.5), np.percentile(boots, 97.5))
    return {"n_a": int(len(a)), "n_b": int(len(b)), "cohen_d": float(d),
            "ci95": [float(ci[0]), float(ci[1])], "mw_p": float(p)}

def main():
    global focused_set, cell_pid, cell_src
    focused_set = set(l.strip() for l in open(f"{ROOT}/results/focused_genes_collectri.txt") if l.strip())
    arr = np.load(f"{ROOT}/data/external/gse123139/focused_expr.npz", allow_pickle=True)
    df = pd.DataFrame(arr["expr"], index=arr["genes"], columns=arr["cells"])
    cell_pid = {c: p for c, p in zip(arr["cells"], arr["pids"]) if p}
    cell_src = {c: s for c, s in zip(arr["cells"], arr["srcs"]) if s}
    print(f"loaded cache {df.shape}", flush=True)

    ent, cols = compute_entropy(df, "main")
    nz = (df.loc[list(focused_set & set(df.index))].values > 0).sum(axis=0)
    nz = pd.Series(nz, index=df.columns)

    results = {}
    # variant A: clip entropy at theoretical max
    entA = np.minimum(ent, 7.9)
    # variant B: drop cells with <5 non-zero focused genes
    maskB = (nz.values >= 5)
    print(f"  cells kept by B: {maskB.sum()}/{len(maskB)}", flush=True)

    for label, e, mask in [("main", ent, np.ones(len(ent), bool)),
                           ("clip79", entA, np.ones(len(ent), bool)),
                           ("nz>=5", ent, maskB)]:
        pats = patient_table(e, cols, mask, label)
        tum = pats[pats.source == "Tumor"].dropna(subset=["netith_e"])
        itv = tum.loc[tum.status == "IT", "netith_e"]
        nv = tum.loc[tum.status == "N", "netith_e"]
        c = contrast(itv, nv)
        results[label] = {"n_IT": c["n_a"], "n_N": c["n_b"], "cohen_d": c["cohen_d"],
                          "ci95": c["ci95"], "mw_p": c["mw_p"],
                          "entropy_range": [round(float(e.min()), 3), round(float(e.max()), 3)]}
        print(f"  [{label}] IT vs N: n={c['n_a']}/{c['n_b']} d={c['cohen_d']:.3f} p={c['mw_p']:.4f}", flush=True)

    out = {"dataset": "GSE123139", "variants": results,
           "n_cells_total": int(len(ent)), "n_cells_kept_nz5": int(maskB.sum()),
           "note": "MARS-seq dropout extreme (median 11/239 non-zero genes); entropy outliers above log2(236)=7.88 arise from pseudo-weights on unexpressed genes; variants test robustness."}
    with open(f"{ROOT}/results/scrnaseq_validation/gse123139_sensitivity.json", "w") as f:
        json.dump(out, f, indent=2)
    print("written sensitivity json", flush=True)

if __name__ == "__main__":
    main()
