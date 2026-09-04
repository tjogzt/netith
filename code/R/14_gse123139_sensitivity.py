# ============================================================================
# Purpose : Sensitivity analysis for GSE123139 replication. MARS-seq dropout is
#           extreme (median 11/239 non-zero genes per cell), so per-cell vN
#           entropy has outliers above the theoretical max log2(236)=7.88.
#           Recomputes per-cell entropy from cache and tests two robustness
#           variants: (A) entropy clipped to [0, 7.9]; (B) cells with <5
#           non-zero focused genes removed. Reports patient-level IT vs N for
#           the main construction and both variants.
# Inputs  : data/external/gse123139/focused_expr.npz (239-gene cache),
#           data/external/gse123139/sample_patients.tsv
# Outputs : results/scrnaseq_validation/gse123139_sensitivity.{json,md}
# Usage   : /opt/anaconda3/bin/python code/R/14_gse123139_sensitivity.py
# ============================================================================
import replication_common as rc
import numpy as np
import pandas as pd
from scipy import stats, linalg
from collections import Counter
from multiprocessing import Pool

ROOT = rc.ROOT
RNG = np.random.RandomState(49)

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
                                   "n_cells": int(mm.sum()), "netith_e": rc.shannon_hist(ent[mm])}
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

def main():
    global focused_set, cell_pid, cell_src
    focused_set = rc.focused_gene_set()
    arr = np.load(f"{ROOT}/data/external/gse123139/focused_expr.npz", allow_pickle=True)
    df = pd.DataFrame(arr["expr"], index=arr["genes"], columns=arr["cells"])
    cell_pid = {c: p for c, p in zip(arr["cells"], arr["pids"]) if p}
    cell_src = {c: s for c, s in zip(arr["cells"], arr["srcs"]) if s}
    print(f"loaded cache {df.shape}", flush=True)

    common = sorted(focused_set & set(df.index))
    z = rc.cohort_zscore(df.loc[common].T.astype(np.float32).values)
    e_tf, e_tg, e_w, n_genes = rc.build_edges(common)
    ent = rc.vn_entropy_per_cell(z, e_tf, e_tg, e_w, n_genes)
    cols = df.columns  # cell barcodes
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
        c = rc.contrast(itv, nv)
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
