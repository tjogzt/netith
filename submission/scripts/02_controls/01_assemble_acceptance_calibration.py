#!/usr/bin/env python3
"""
01_assemble_acceptance_calibration.py — Sensitivity/specificity and ROC of the
four-test protocol against the gold-standard panel (acceptance-direction calibration).

Inputs  : results/control/acceptance_calibration/scores.json
Outputs : results/control/acceptance_calibration/calibration.json + report.md

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
"""

# --- portable paths: repo root is relative to this file; external data root via NETITH_DATA_ROOT ---
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[2]))
from scripts.netith_paths import REPO_ROOT, DATA_ROOT  # noqa: E402


import json
from pathlib import Path

import numpy as np

ROOT = Path(str(REPO_ROOT))
D = ROOT / "results/control/acceptance_calibration"
scores = json.load(open(D / "scores.json"))

# ---- per-test pass criteria (protocol definitions, applied to scalars) ----
# Test 1 (topology null): not applicable to scalar signatures (documented).
# Test 2 (association strength vs null expectation): |median rho| >= 0.10 AND at
#       least one drug FDR-significant (guards against global-expression-level
#       artifacts that random mean-z signatures inherit); direction consistency
#       is reported but not part of the criterion.
# Test 3 (confounding): max |purity rho| <= 0.30 (pass), > 0.30 (fail).
# Test 4 (transfer): GSE25066 pCR association significant (p<0.05) in the
#       descriptor's literature-established direction (log-OR sign).

def test_outcomes(r):
    o = {}
    g = r["gdsc"]
    rho = abs(g["median_rho"]) if g["median_rho"] is not None else 0
    dc = g["n_pos"] / max(g["n_drugs"], 1)
    o["t2_pass"] = bool(rho >= 0.10 and g["n_fdr05"] >= 1)
    o["t2_strength"] = round(float(g["median_rho"]), 3)
    o["t2_fdr"] = int(g["n_fdr05"])
    o["t2_direction_consistency"] = round(dc, 3)
    pur = r.get("purity", {})
    mx = abs(pur.get("max_abs", 1.0) or 1.0)
    o["t3_pass"] = bool(mx <= 0.30)
    o["t3_max_purity_rho"] = round(mx, 3)
    t = r.get("gse25066", {})
    p = t.get("p")
    orv = t.get("or_per_sd")
    if p is None or (isinstance(p, float) and np.isnan(p)):
        o["t4_pass"] = False
        o["t4_note"] = "no GSE25066 signal"
    else:
        direction = r.get("direction", 0)
        sig = p < 0.05
        if direction == 0:
            passed = sig
        else:
            passed = sig and (np.sign(np.log(orv)) == np.sign(direction))
        o["t4_pass"] = bool(passed)
    o["t4_or"] = round(float(orv), 3) if orv is not None and not np.isnan(orv) else None
    o["t4_p"] = round(float(p), 4) if p is not None and not np.isnan(p) else None
    # composite score over scalar-applicable tests (2, 3, 4)
    o["score"] = int(o["t2_pass"]) + int(o["t3_pass"]) + int(o["t4_pass"])
    return o

rows = {}
for name, r in scores.items():
    o = test_outcomes(r)
    o["label"] = r["label"]
    o["direction"] = r["direction"]
    rows[name] = o

# ---- sensitivity/specificity per test ----
def sens_spec(test_key):
    tp = fp = tn = fn = 0
    for name, o in rows.items():
        pos = o["label"] == "transfer-positive"
        passed = o[test_key]
        if pos and passed: tp += 1
        if pos and not passed: fn += 1
        if not pos and passed: fp += 1
        if not pos and not passed: tn += 1
    sens = tp / max(tp + fn, 1)
    spec = tn / max(tn + fp, 1)
    return dict(tp=tp, fn=fn, fp=fp, tn=tn, sensitivity=round(sens, 3),
                specificity=round(spec, 3))

cal = {}
for t in ("t2_pass", "t3_pass", "t4_pass"):
    cal[t] = sens_spec(t)

# ---- ROC of the composite score ----
labels = np.array([1 if rows[n]["label"] == "transfer-positive" else 0
                   for n in sorted(rows)])
scores_arr = np.array([rows[n]["score"] for n in sorted(rows)])
thr = sorted(set(scores_arr), reverse=True)
roc = []
for t in thr + [min(thr) - 1]:
    pred = (scores_arr >= t).astype(int)
    tp = int(np.sum((pred == 1) & (labels == 1)))
    fp = int(np.sum((pred == 1) & (labels == 0)))
    fn = int(np.sum((pred == 0) & (labels == 1)))
    tn = int(np.sum((pred == 0) & (labels == 0)))
    tpr = tp / max(tp + fn, 1)
    fpr = fp / max(fp + tn, 1)
    roc.append(dict(threshold=t, tpr=round(tpr, 3), fpr=round(fpr, 3)))
# AUC (trapezoid, count-based n small — report exact)
auc = 0.0
pts = sorted(roc, key=lambda r: r["fpr"])
for a, b in zip(pts, pts[1:]):
    auc += (b["fpr"] - a["fpr"]) * (a["tpr"] + b["tpr"]) / 2
cal["roc"] = roc
cal["auc"] = round(auc, 3)
cal["n_positive"] = int(labels.sum())
cal["n_negative"] = int((labels == 0).sum())

json.dump({"per_descriptor": rows, "calibration": cal},
          open(D / "calibration.json", "w"), indent=1, default=str)

# ---- report.md ----
lines = [
    "# Acceptance-direction calibration of the four-test protocol",
    "",
    "Gold-standard panel (n=7): transfer-positive = proliferation (Ki-67 family, + direction)",
    "and ER signature (− direction), both literature-established pCR determinants in",
    "neoadjuvant breast cancer; transfer-negative = melanocyte lineage, hepatocyte lineage,",
    "3 random 20-gene sets (seed 42). Arenas: GDSC 286-drug panel (Test 2), TCGA purity",
    "(Test 3), GSE25066 pCR (Test 4). Test 1 (topology null) is not applicable to scalar",
    "signatures and is documented as network-descriptor-only.",
    "",
    "| Descriptor | T2 ρ (FDR) | T3 max|ρ| | T4 OR (p) | Score | Label |",
    "|---|---|---|---|---|---|---|",
]
for n in sorted(rows):
    o = rows[n]
    lines.append(
        f"| {n} | {o['t2_strength']} ({o['t2_fdr']} FDR) "
        f"| {o['t3_max_purity_rho']} | {o['t4_or']} ({o['t4_p']}) | {o['score']} | {o['label']} |")
lines += [
    "",
    "| Test | Sensitivity | Specificity |",
    "|---|---|---|",
]
for t in ("t2_pass", "t3_pass", "t4_pass"):
    c = cal[t]
    lines.append(f"| {t} | {c['sensitivity']} | {c['specificity']} |")
lines += [
    "",
    f"Composite-score ROC AUC = {cal['auc']} (n={cal['n_positive']} positive /",
    f"{cal['n_negative']} negative).",
]
open(D / "report.md", "w").write("\n".join(lines) + "\n")
print(json.dumps(cal, indent=1, default=str))
print("written:", D / "report.md")
