# ============================================================================
# Purpose : Independent replication on GSE115978 (Jerby-Arnon et al. Cell 2018,
#           melanoma whole-tumour scRNA-seq, 7,186 cells / 32 samples, 10 cell
#           types incl. malignant). Contrast: Post-ICI resistant vs Untreated
#           (Table S1A; only 1 OR sample). Homomorphic pipeline: cohort
#           z-clip [-3,3], focused 239-gene signed CollecTRI vN entropy,
#           sample/patient NetITH_E = Shannon (n_bins=20). Also malignant vs
#           non-malignant stratification (tumour-cell hypothesis).
# Inputs  : data/external/gse115978/GSE115978_counts.csv.gz + cell.annotations,
#           sample_response.tsv (Table S1A)
# Outputs : results/scrnaseq_validation/gse115978_replication.{json,md}
# Usage   : /opt/anaconda3/bin/python code/R/17_gse115978_replication.py
# ============================================================================
import gzip, json, io
import numpy as np
import pandas as pd
from scipy import stats, linalg
from collections import Counter

ROOT = "/Volumes/thinkplus/network/subject10"
RNG = np.random.RandomState(49)

print("[1/5] loading GSE115978...", flush=True)
ann = pd.read_csv(f"{ROOT}/data/external/gse115978/GSE115978_cell.annotations.csv.gz")
ann["samples"] = ann["samples"].str.strip('"')
# counts: CSV with quoted headers
with gzip.open(f"{ROOT}/data/external/gse115978/GSE115978_counts.csv.gz", "rt") as f:
    hdr = f.readline().strip().split(",")
    cells = [c.strip('"') for c in hdr[1:]]
    focused0 = [l.strip() for l in open(f"{ROOT}/results/focused_genes_collectri.txt") if l.strip()]
    focused_set = set(focused0)
    rows = {}
    for ln in f:
        p = ln.rstrip("\n").split(",")
        g = p[0].strip('"')
        if g in focused_set:
            rows[g] = [float(x) for x in p[1:1 + len(cells)]]
df = pd.DataFrame.from_dict(rows, orient="index", columns=cells)
print(f"  cells: {len(cells)}, focused genes: {df.shape[0]}/239", flush=True)
assert len(cells) == len(ann), f"cell mismatch {len(cells)} vs {len(ann)}"

# align annotation order to matrix columns
ann = ann.set_index("cells").loc[cells]
common = sorted(focused_set & set(df.index))
expr = df.loc[common].T.astype(np.float32)

# ---- edges ----
net = pd.read_csv(f"{ROOT}/data/collectri_network.csv")
g2i = {g: i for i, g in enumerate(common)}
edges = [(g2i[r["source"]], g2i[r["target"]], float(r["weight"]))
         for _, r in net.iterrows() if r["source"] in g2i and r["target"] in g2i]
print(f"  edges: {len(edges)}", flush=True)

# ---- per-cell z + vN entropy ----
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

# ---- sample/patient response ----
print("[3/5] response mapping...", flush=True)
resp = pd.read_csv(f"{ROOT}/data/external/gse115978/sample_response.tsv", sep="\t")
s2g = dict(zip(resp.Sample, resp["Treatment group"]))
# map each cell's sample -> group; patient = sample base (Mel75.1 -> Mel75)
def patient_of(s):
    import re
    m = re.match(r"(Mel\d+)", s)
    return m.group(1) if m else s
sample_arr = ann["samples"].values
cell_group = np.array([s2g.get(s, "") for s in sample_arr])
cell_pat = np.array([patient_of(s) for s in sample_arr])
cell_mal = np.array([1 if ct == "Mal" else 0 for ct in ann["cell.types"].values])
print(f"  group counts: {dict(Counter(cell_group))}", flush=True)

# sample-level NetITH_E
samples = sorted(set(sample_arr))
samp = {}
for s in samples:
    m = sample_arr == s
    if m.sum() < 10:
        continue
    samp[s] = {"sample": s, "patient": patient_of(s), "group": s2g.get(s, ""),
               "n_cells": int(m.sum()), "netith_e": shannon_hist(ent[m])}
sdf = pd.DataFrame(samp).T
print(f"  samples: {len(sdf)} (resistant {sum(sdf.group=='Post-ICI (resistant)')}, untreated {sum(sdf.group=='Untreated')})", flush=True)

# patient-level (pool samples of same patient)
pats = {}
for p in sorted(set(patient_of(s) for s in samples)):
    m = np.array([patient_of(s) == p for s in sample_arr])
    if m.sum() < 10:
        continue
    g = [s2g.get(s, "") for s in set(sample_arr[m])]
    g = [x for x in g if x]
    grp = Counter(g).most_common(1)[0][0] if g else ""
    mal_cells_frac = float((cell_mal[m]).mean())
    pats[p] = {"patient": p, "group": grp, "n_cells": int(m.sum()),
               "netith_e": shannon_hist(ent[m]), "mal_frac": mal_cells_frac}
pdf = pd.DataFrame(pats).T
print(f"  patients: {len(pdf)} (resistant {sum(pdf.group=='Post-ICI (resistant)')}, untreated {sum(pdf.group=='Untreated')})", flush=True)

def contrast(a, b, la, lb):
    a = a.dropna().astype(float).values; b = b.dropna().astype(float).values
    if len(a) < 3 or len(b) < 3:
        return {"label": f"{la} vs {lb}", "n_a": len(a), "n_b": len(b),
                "cohen_d": np.nan, "ci95": [np.nan, np.nan], "mw_p": np.nan}
    d = (a.mean() - b.mean()) / np.sqrt(((len(a)-1)*a.var(ddof=1) + (len(b)-1)*b.var(ddof=1)) / (len(a)+len(b)-2))
    p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
    boots = []
    for _ in range(2000):
        ba = RNG.choice(a, len(a), replace=True); bb = RNG.choice(b, len(b), replace=True)
        boots.append((ba.mean() - bb.mean()) / np.sqrt(((len(ba)-1)*ba.var(ddof=1) + (len(bb)-1)*bb.var(ddof=1)) / (len(ba)+len(bb)-2)))
    ci = (np.percentile(boots, 2.5), np.percentile(boots, 97.5))
    return {"label": f"{la} vs {lb}", "n_a": int(len(a)), "n_b": int(len(b)),
            "cohen_d": float(d), "ci95": [float(ci[0]), float(ci[1])], "mw_p": float(p)}

print("[4/5] contrasts...", flush=True)
rs = sdf.loc[sdf.group == "Post-ICI (resistant)", "netith_e"]
ut = sdf.loc[sdf.group == "Untreated", "netith_e"]
res_samp = contrast(rs, ut, "Resistant", "Untreated")
print(f"  sample-level: n_R={res_samp['n_a']} n_U={res_samp['n_b']} d={res_samp['cohen_d']:.3f} p={res_samp['mw_p']:.4f}", flush=True)
rp = pdf.loc[pdf.group == "Post-ICI (resistant)", "netith_e"]
up = pdf.loc[pdf.group == "Untreated", "netith_e"]
res_pat = contrast(rp, up, "Resistant", "Untreated")
print(f"  patient-level: n_R={res_pat['n_a']} n_U={res_pat['n_b']} d={res_pat['cohen_d']:.3f} p={res_pat['mw_p']:.4f}", flush=True)

# malignant-only vs non-malignant-only contrasts (tumour-cell hypothesis)
res_mal_s, res_nmal_s = {}, {}
for label, mask in [("malignant", cell_mal == 1), ("non-malignant", cell_mal == 0)]:
    smp = {}
    for s in samples:
        m = (sample_arr == s) & mask
        if m.sum() < 10:
            continue
        smp[s] = {"sample": s, "group": s2g.get(s, ""), "n_cells": int(m.sum()),
                  "netith_e": shannon_hist(ent[m])}
    s2 = pd.DataFrame(smp).T
    r = s2.loc[s2.group == "Post-ICI (resistant)", "netith_e"]
    u = s2.loc[s2.group == "Untreated", "netith_e"]
    res_mal_s[label] = contrast(r, u, "Resistant", "Untreated")
    print(f"  [{label}] sample-level: d={res_mal_s[label]['cohen_d']:.3f} p={res_mal_s[label]['mw_p']:.4f} (n={res_mal_s[label]['n_a']}/{res_mal_s[label]['n_b']})", flush=True)

print("[5/5] output...", flush=True)
out = {"dataset": "GSE115978", "n_cells": int(n_cells), "n_genes": len(common), "n_edges": len(edges),
       "n_samples": int(len(sdf)), "n_patients": int(len(pdf)),
       "entropy_range": [round(float(ent.min()), 3), round(float(ent.max()), 3)],
       "contrast_sample_res_vs_untreated": res_samp,
       "contrast_patient_res_vs_untreated": res_pat,
       "contrast_sample_malignant": res_mal_s["malignant"],
       "contrast_sample_nonmalignant": res_mal_s["non-malignant"],
       "per_sample": sdf.reset_index().rename(columns={"index": "key"}).to_dict("records"),
       "per_patient": pdf.reset_index().rename(columns={"index": "key"}).to_dict("records"),
       "note": "Whole-tumour cohort; Post-ICI resistant vs Untreated (only 1 OR sample excluded); construction identical to main compendium."}
with open(f"{ROOT}/results/scrnaseq_validation/gse115978_replication.json", "w") as f:
    json.dump(out, f, indent=2)
print("written:", f"{ROOT}/results/scrnaseq_validation/gse115978_replication.json")
