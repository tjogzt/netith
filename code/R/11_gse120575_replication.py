import replication_common as rc
# ============================================================================
# Purpose : Independent replication of the single-cell NetITH_E outcome signal
#           on GSE120575 (Sade-Feldman 2018, melanoma checkpoint-immunotherapy,
#           16,312 immune cells, Responder/Non-responder labels). Per-cell
#           von-Neumann entropy (239-gene CollecTRI focused set, signed weights,
#           cohort z-score clip [-3,3], L=D-A), per-patient NetITH_E = Shannon
#           entropy (histogram, n_bins=20, base 2) of the within-patient
#           per-cell entropy distribution; responder vs non-responder comparison
#           with Mann-Whitney, pooled-SD Cohen d and bootstrap CI.
# Inputs  : data/external/gse120575/TPM.txt.gz (gene x cell TPM),
#           patient_ids.txt.gz (cell metadata with patient ID + response)
# Outputs : results/scrnaseq_validation/gse120575_replication.{json,md}
# Usage   : /opt/anaconda3/bin/python code/R/11_gse120575_replication.py
# ============================================================================
import gzip, io, json, csv
import numpy as np
import pandas as pd
from scipy import stats, linalg
from collections import Counter

ROOT = rc.ROOT

# ---- load expression (gene x cell TPM) ----
tpm_path = f"{ROOT}/data/external/gse120575/TPM.txt.gz"
print("[1/5] loading TPM...", flush=True)
# robust parse: some rows have ragged fields
import gzip, os as _os
_cache = f"{ROOT}/data/external/gse120575/focused_expr.npz"
if _os.path.exists(_cache):
    arr = np.load(_cache, allow_pickle=True)
    df = pd.DataFrame(arr["expr"], index=arr["genes"], columns=arr["cells"])
    cell_pid = {c: p for c, p in zip(arr["cells"], arr["pids"]) if p}
    print(f"  TPM cache: {df.shape}", flush=True)
else:
    import gzip as _gz
    focused0 = sorted(rc.focused_gene_set())
    with _gz.open(tpm_path, "rt", errors="replace") as f:
        hdr = f.readline().rstrip("\t").split("\t")
        pid_line = f.readline().rstrip("\t").split("\t")
    cells = [c for c in hdr if c.strip()]
    n_cells = len(cells)
    pid_vals = [x for x in pid_line if x.strip() or True][1:1 + n_cells]
    cell_pid = {}
    for c, pid in zip(cells, pid_vals):
        if pid and pid.strip():
            cell_pid[c] = pid.strip()
    # streaming: keep only focused-gene rows (55,737 -> 239), each row split ~16.3k fields
    rows = {}
    with _gz.open(tpm_path, "rt", errors="replace") as f:
        f.readline(); f.readline()
        for ln in f:
            if not ln.strip():
                continue
            parts = ln.rstrip("\t").split("\t")
            g = parts[0]
            if g in focused0:
                rows[g] = [float(x) for x in parts[1:1 + n_cells]]
    df = pd.DataFrame.from_dict(rows, orient="index", columns=cells)
    print(f"  TPM: {df.shape} (patient row: {len(cell_pid)} cells)", flush=True)
    np.savez(_cache, expr=df.values.astype(np.float32), genes=np.array(df.index, dtype=object),
             cells=np.array(df.columns, dtype=object), pids=np.array([cell_pid.get(c, "") for c in df.columns], dtype=object))
    print("  cache saved", flush=True)

# ---- focused 239 genes ----
focused = sorted(rc.focused_gene_set())
common = sorted(set(focused) & set(df.index))
print(f"[2/5] focused genes present: {len(common)}/239", flush=True)
expr = df.loc[common].T.astype(np.float32)  # cells x genes

# ---- CollecTRI edges within focused set ----
e_tf, e_tg, e_w, n_genes = rc.build_edges(common)
print(f"  edges: {len(e_tf)}", flush=True)

# ---- per-cell z-score (cohort-level, clip) ----
vals = expr.values
z = rc.cohort_zscore(vals)

# ---- per-cell vN entropy ----
n_cells = vals.shape[0]
print(f"[3/5] per-cell vN entropy ({n_cells} cells)...", flush=True)
ent = rc.vn_entropy_per_cell(z, e_tf, e_tg, e_w, n_genes)
print(f"  entropy range [{ent.min():.3f}, {ent.max():.3f}]", flush=True)

# ---- patient mapping + response ----
print("[4/5] patient mapping...", flush=True)
with gzip.open(f"{ROOT}/data/external/gse120575/patient_ids.txt.gz", "rt", errors="replace") as f:
    raw = f.read()
rows = [r for r in csv.reader(io.StringIO(raw), delimiter="\t") if r and not r[0].startswith("#")]
hdr = next(r for r in rows if any("Sample name" in x for x in r))
data_rows = [r for r in rows[rows.index(hdr) + 1:] if r and r[0].strip()]
pid_col = next(i for i, h in enumerate(hdr) if "patinet" in h or "patient" in h)
resp_col = next(i for i, h in enumerate(hdr) if "response" in h)
cell2pid = {}; cell2resp = {}
for r in data_rows:
    sname = r[0].strip()
    if sname:
        cell2pid[sname] = r[pid_col].strip()
        cell2resp[sname] = r[resp_col].strip()
# TPM columns -> patient via the embedded patient-ID row (Pre_P1, Post_P1_2, ...)
print(f"  metadata samples: {len(cell2pid)}; TPM cols: {n_cells}", flush=True)
tpm_cols = df.columns
pid_from_col = [cell_pid.get(c, "") for c in tpm_cols]
print("  pid example:", dict(zip(list(tpm_cols[:3]), pid_from_col[:3])), flush=True)

# ---- patient-level NetITH_E (Shannon of within-patient entropy histogram) ----
# patient-level response: metadata maps each Pre_Px/Post_Px label to a response
meta_resp = {}
for r in data_rows:
    lbl = r[pid_col].strip()
    if lbl and r[resp_col].strip() in ("Responder", "Non-responder"):
        meta_resp.setdefault(lbl, []).append(r[resp_col].strip())
resp_of = {k: Counter(v).most_common(1)[0][0] for k, v in meta_resp.items()}
pat = {}
for pid in sorted(set(p for p in pid_from_col if p)):
    m = np.array([p == pid for p in pid_from_col])
    if m.sum() < 50:
        continue
    e = rc.shannon_hist(ent[m])
    resp = resp_of.get(pid, "")
    if not resp:
        continue
    pat[pid] = {"netith_e": e, "response": resp, "n_cells": int(m.sum())}
pats = pd.DataFrame(pat).T
print(f"[5/5] patients: {len(pats)} (R {sum(pats.response=='Responder')}, NR {sum(pats.response=='Non-responder')})", flush=True)

# ---- responder vs non-responder ----
r = pats.loc[pats["response"] == "Responder", "netith_e"].dropna().astype(float).values
nr = pats.loc[pats["response"] == "Non-responder", "netith_e"].dropna().astype(float).values
if len(r) >= 5 and len(nr) >= 5:
    c = rc.contrast(r, nr, "Responder", "Non-responder")
    d, p = c["cohen_d"], c["mw_p"]
    ci = (c["ci95"][0], c["ci95"][1])
else:
    d, p, ci = np.nan, np.nan, (np.nan, np.nan)
print(f"RESULT: n_R={len(r)} n_NR={len(nr)} d={d:.3f} CI={tuple(round(x,3) for x in ci)} p={p:.4f}")

out = {"dataset": "GSE120575", "n_cells": int(n_cells), "n_genes": len(common), "n_edges": int(len(e_tf)),
       "n_patients": int(len(pats)), "n_R": int(len(r)), "n_NR": int(len(nr)),
       "cohen_d": float(d), "ci95": [float(ci[0]), float(ci[1])], "mw_p": float(p),
       "per_patient": pats.reset_index().rename(columns={"index": "patient"}).to_dict("records")}
with open(f"{ROOT}/results/scrnaseq_validation/gse120575_replication.json", "w") as f:
    json.dump(out, f, indent=2)
print("written:", f"{ROOT}/results/scrnaseq_validation/gse120575_replication.json")
