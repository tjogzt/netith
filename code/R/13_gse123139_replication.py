# ============================================================================
# Purpose : Independent replication on GSE123139 (Li et al. 2019 Nat Med, MGH
#           melanoma, immune cells sorted from tumors, 204 MARS-seq plates).
#           No R/NR response labels exist on GEO; treatment-status groups are
#           parsed from patient IDs (suffix IT = immunotherapy-treated,
#           N = naive/untreated, T = treated-other). Primary contrast: IT vs N
#           at patient level, exactly homomorphic to 11_gse120575_replication:
#           cohort z-clip [-3,3], focused 239-gene signed CollecTRI vN entropy,
#           patient NetITH_E = Shannon (n_bins=20, base 2). Then merges with
#           GSE120575 (recomputed from cache) to characterise the immune-cell
#           boundary across two independent immune-cell cohorts.
# Inputs  : data/external/gse123139/raw/GSM*.txt.gz (gene x cell matrices),
#           data/external/gse123139/sample_patients.tsv (GSM->patient/source),
#           data/external/gse120575/focused_expr.npz (GSE120575 cache)
# Outputs : results/scrnaseq_validation/gse123139_replication.{json,md}
# Usage   : /opt/anaconda3/bin/python code/R/13_gse123139_replication.py
# ============================================================================
import gzip, io, json, os, re, csv
import numpy as np
import pandas as pd
from scipy import stats, linalg
from collections import Counter
from multiprocessing import Pool

ROOT = "/Volumes/thinkplus/network/subject10"
RNG = np.random.RandomState(49)
RAW = f"{ROOT}/data/external/gse123139/raw"
MAP = f"{ROOT}/data/external/gse123139/sample_patients.tsv"
CACHE = f"{ROOT}/data/external/gse123139/focused_expr.npz"

focused = [l.strip() for l in open(f"{ROOT}/results/focused_genes_collectri.txt") if l.strip()]
focused_set = set(focused)

def parse_one(path):
    out = {}
    with gzip.open(path, "rt", errors="replace") as f:
        hdr = f.readline().rstrip("\t").split("\t")
        cells = hdr[1:]
        for ln in f:
            if not ln.strip():
                continue
            p = ln.rstrip("\t").split("\t")
            g = p[0]
            if g in focused_set:
                out[g] = [float(x) for x in p[1:1 + len(cells)]]
    return out, cells

def load_all():
    if os.path.exists(CACHE):
        arr = np.load(CACHE, allow_pickle=True)
        print(f"  cache: {arr['expr'].shape}", flush=True)
        return (pd.DataFrame(arr["expr"], index=arr["genes"], columns=arr["cells"]),
                {c: p for c, p in zip(arr["cells"], arr["pids"]) if p},
                {c: s for c, s in zip(arr["cells"], arr["srcs"]) if s})
    files = sorted(f for f in os.listdir(RAW) if f.endswith(".txt.gz"))
    meta = pd.read_csv(MAP, sep="\t")
    gsm2pid = dict(zip(meta.gsm, meta.patient_id))
    gsm2src = dict(zip(meta.gsm, meta.source))
    rows = {}; cell_meta = {}
    with Pool(8) as pool:
        results = pool.map(parse_one, [os.path.join(RAW, f) for f in files], chunksize=8)
    for f, (parsed, cells) in zip(files, results):
        gsm = f.split("_")[0]
        pid = gsm2pid.get(gsm, "")
        src = gsm2src.get(gsm, "")
        for g, vals in parsed.items():
            d = rows.setdefault(g, {})
            for c, v in zip(cells, vals):
                cid = f"{gsm}:{c}"
                d[cid] = v
                cell_meta[cid] = (pid, src)
    df = pd.DataFrame.from_dict(rows, orient="index")
    pids = {c: m[0] for c, m in cell_meta.items()}
    srcs = {c: m[1] for c, m in cell_meta.items()}
    np.savez(CACHE, expr=df.values.astype(np.float32), genes=np.array(df.index, dtype=object),
             cells=np.array(df.columns, dtype=object), pids=np.array([pids.get(c, "") for c in df.columns], dtype=object),
             srcs=np.array([srcs.get(c, "") for c in df.columns], dtype=object))
    print(f"  parsed {df.shape[1]} cells, cache saved", flush=True)
    return df, pids, srcs


def main():
    print("[1/5] loading GSE123139 matrices...", flush=True)
    df, cell_pid, cell_src = load_all()
    common = sorted(focused_set & set(df.index))
    print(f"  focused genes: {len(common)}/239; cells: {df.shape[1]}", flush=True)
    expr = df.loc[common].T.astype(np.float32)

    net = pd.read_csv(f"{ROOT}/data/collectri_network.csv")
    g2i = {g: i for i, g in enumerate(common)}
    edges = [(g2i[r["source"]], g2i[r["target"]], float(r["weight"]))
             for _, r in net.iterrows() if r["source"] in g2i and r["target"] in g2i]
    print(f"  edges: {len(edges)}", flush=True)

    vals = expr.values
    mu = vals.mean(axis=0); sd = vals.std(axis=0) + 1e-10
    z = np.clip((vals - mu) / sd, -3, 3).astype(np.float32)
    n_genes, n_cells = len(common), vals.shape[0]
    e_tf = np.array([e[0] for e in edges]); e_tg = np.array([e[1] for e in edges]); e_w = np.array([e[2] for e in edges])
    print(f"[2/5] per-cell vN entropy ({n_cells} cells)...", flush=True)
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
        if (i + 1) % 20000 == 0:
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

    print("[3/5] patient aggregation...", flush=True)
    cols = df.columns
    pid_arr = np.array([cell_pid.get(c, "") for c in cols])
    src_arr = np.array([cell_src.get(c, "") for c in cols])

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

    pat = {}
    for pid in sorted(set(p for p in pid_arr if p)):
        m = pid_arr == pid
        for src in ["Tumor", "PBMC"]:
            mm = m & (src_arr == src)
            if mm.sum() < 10:
                continue
            pat[f"{pid}|{src}"] = {"patient": pid, "source": src, "status": status_of(pid),
                                   "n_cells": int(mm.sum()), "netith_e": shannon_hist(ent[mm])}
    pats = pd.DataFrame(pat).T
    tum = pats[pats.source == "Tumor"].dropna(subset=["netith_e"])
    print(f"  tumor patients: {len(tum)} (IT {sum(tum.status=='IT')}, N {sum(tum.status=='N')}, T {sum(tum.status=='T')})", flush=True)

    def contrast(a, b, label_a, label_b):
        a = a.dropna().astype(float).values; b = b.dropna().astype(float).values
        if len(a) < 3 or len(b) < 3:
            return {"label": f"{label_a} vs {label_b}", "n_a": len(a), "n_b": len(b), "cohen_d": np.nan, "ci95": [np.nan, np.nan], "mw_p": np.nan}
        d = (a.mean() - b.mean()) / np.sqrt(((len(a)-1)*a.var(ddof=1) + (len(b)-1)*b.var(ddof=1)) / (len(a)+len(b)-2))
        p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
        boots = []
        for _ in range(2000):
            ba = RNG.choice(a, len(a), replace=True); bb = RNG.choice(b, len(b), replace=True)
            boots.append((ba.mean() - bb.mean()) / np.sqrt(((len(ba)-1)*ba.var(ddof=1) + (len(bb)-1)*bb.var(ddof=1)) / (len(ba)+len(bb)-2)))
        ci = (np.percentile(boots, 2.5), np.percentile(boots, 97.5))
        return {"label": f"{label_a} vs {label_b}", "n_a": int(len(a)), "n_b": int(len(b)),
                "cohen_d": float(d), "ci95": [float(ci[0]), float(ci[1])], "mw_p": float(p)}

    print("[4/5] IT vs N contrast (tumor)...", flush=True)
    itv = tum.loc[tum.status == "IT", "netith_e"]
    nv = tum.loc[tum.status == "N", "netith_e"]
    tv = tum.loc[tum.status == "T", "netith_e"]
    res_itn = contrast(itv, nv, "IT", "N")
    print(f"  IT vs N: n_IT={res_itn['n_a']} n_N={res_itn['n_b']} d={res_itn['cohen_d']:.3f} "
          f"CI={tuple(round(x,3) for x in res_itn['ci95'])} p={res_itn['mw_p']:.4f}", flush=True)
    res_tn = contrast(tv, nv, "T", "N")
    res_itt = contrast(itv, tv, "IT", "T")

    print("[5/5] merge with GSE120575...", flush=True)
    g = {}
    gse120575_cache = f"{ROOT}/data/external/gse120575/focused_expr.npz"
    if os.path.exists(gse120575_cache):
        arr = np.load(gse120575_cache, allow_pickle=True)
        expr2 = pd.DataFrame(arr["expr"], index=arr["genes"], columns=arr["cells"]).T.astype(np.float32)
        common2 = sorted(focused_set & set(expr2.columns))
        expr2 = expr2[common2]
        net2 = pd.read_csv(f"{ROOT}/data/collectri_network.csv")
        g2i2 = {g: i for i, g in enumerate(common2)}
        edges2 = [(g2i2[r["source"]], g2i2[r["target"]], float(r["weight"]))
                  for _, r in net2.iterrows() if r["source"] in g2i2 and r["target"] in g2i2]
        vals2 = expr2.values
        mu2 = vals2.mean(axis=0); sd2 = vals2.std(axis=0) + 1e-10
        z2 = np.clip((vals2 - mu2) / sd2, -3, 3).astype(np.float32)
        e_tf2 = np.array([e[0] for e in edges2]); e_tg2 = np.array([e[1] for e in edges2]); e_w2 = np.array([e[2] for e in edges2])
        n2 = vals2.shape[0]
        ent2 = np.zeros(n2)
        for i in range(n2):
            za = np.abs(z2[i, e_tf2]) * np.abs(z2[i, e_tg2])
            w = e_w2 * za
            k = w != 0
            if k.sum() == 0:
                continue
            A = np.zeros((len(common2), len(common2)))
            A[e_tf2[k], e_tg2[k]] = w[k]
            A = A + A.T
            deg = A.sum(1)
            L = np.diag(deg) - A
            tr = deg.sum()
            if tr < 1e-10:
                continue
            eigs = linalg.eigvalsh(L)
            rho = np.clip(np.clip(eigs, 0, None) / (tr + 1e-10), 1e-12, 1.0)
            ent2[i] = -np.sum(rho * np.log2(rho))
        pids2 = np.array([str(p) for p in arr["pids"]])
        j2 = json.load(open(f"{ROOT}/results/scrnaseq_validation/gse120575_replication.json"))
        resp_of = {p["patient"]: p["response"] for p in j2["per_patient"]}
        pat2 = {}
        for pid in sorted(set(p for p in pids2 if p)):
            m = pids2 == pid
            if m.sum() < 50:
                continue
            e = shannon_hist(ent2[m])
            if not np.isfinite(e):
                continue
            pat2[pid] = {"patient": pid, "source": "Tumor", "status": resp_of.get(pid, "?"),
                         "n_cells": int(m.sum()), "netith_e": e}
        pats2 = pd.DataFrame(pat2).T
        r2 = pats2.loc[pats2.status == "Responder", "netith_e"]
        nr2 = pats2.loc[pats2.status == "Non-responder", "netith_e"]
        res_120575 = contrast(r2, nr2, "Responder", "Non-responder")
        print(f"  GSE120575: n_R={res_120575['n_a']} n_NR={res_120575['n_b']} "
              f"d={res_120575['cohen_d']:.3f} p={res_120575['mw_p']:.4f}", flush=True)
        g = {"gse120575": res_120575,
             "gse120575_entropy_range": [round(float(ent2.min()), 3), round(float(ent2.max()), 3)],
             "gse123139_entropy_range": [round(float(ent.min()), 3), round(float(ent.max()), 3)]}
        g["merged_immune_contrasts"] = {
            "GSE120575 R vs NR": res_120575,
            "GSE123139 IT vs N": res_itn,
            "GSE123139 T vs N": res_tn,
            "GSE123139 IT vs T": res_itt,
        }

    out = {"dataset": "GSE123139", "n_cells": int(n_cells), "n_genes": len(common), "n_edges": len(edges),
           "n_tumor_samples": int((src_arr == "Tumor").sum()), "n_pbmc_samples": int((src_arr == "PBMC").sum()),
           "n_tumor_patients": int(len(tum)), "contrast_IT_vs_N": res_itn, "contrast_T_vs_N": res_tn,
           "contrast_IT_vs_T": res_itt, "status_counts": dict(Counter(tum.status)),
           "per_patient": pats.reset_index().rename(columns={"index": "key"}).to_dict("records"),
           "merged": g}
    with open(f"{ROOT}/results/scrnaseq_validation/gse123139_replication.json", "w") as f:
        json.dump(out, f, indent=2)
    print("written:", f"{ROOT}/results/scrnaseq_validation/gse123139_replication.json")



if __name__ == "__main__":
    main()
