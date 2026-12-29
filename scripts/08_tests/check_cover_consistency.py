#!/usr/bin/env python3
"""Compare Cover_Letter.tex against MANUSCRIPT_DRAFT.md on fixed fields.

Checks: title, clinical HRs, main display items, supplementary counts,
Summary word count, and release tag. Exits 1 on any mismatch and prints a
machine-readable mismatch list.

Usage: python3 scripts/08_tests/check_cover_consistency.py
"""
from pathlib import Path
import re, json, sys

ROOT = Path(__file__).resolve().parents[2]
MS = (ROOT / "results/MANUSCRIPT_DRAFT.md").read_text()
CV = (ROOT / "results/submission/Cover_Letter.tex").read_text()


def norm(s):
    s = s.replace("–", "-").replace("—", "-").replace("−", "-").replace("--", "-")
    s = re.sub(r"\\emph\{([^}]*)\}", r"\1", s)
    s = s.replace("``", "").replace("''", "")
    s = re.sub(r"\\[a-zA-Z]+\{([^}]*)\}", r"\1", s)
    return re.sub(r"\s+", " ", s).strip()


mismatches = []
checks = {}

# title
ms_title = norm(MS.splitlines()[0].lstrip("# "))
m = re.search(r"We submit our manuscript,\s*``(.*?)''\s*,?\s*for consideration", CV, re.S)
cv_title = norm(m.group(1)).rstrip(",") if m else ""
checks["title"] = {"manuscript": ms_title, "cover": cv_title}
if ms_title != cv_title:
    mismatches.append("title")

# HRs
for label, pattern in [
    ("primary HR 1.029", r"HR\s*=\s*1\.029\s*\[0\.987[-–]1\.072\]"),
    ("original HR 1.158", r"HR\s*=\s*1\.158\s*\[0\.917[-–]1\.462\]"),
]:
    ok_ms = re.search(pattern, norm(MS)) is not None
    ok_cv = re.search(pattern, norm(CV)) is not None
    checks[label] = {"manuscript": ok_ms, "cover": ok_cv}
    if not (ok_ms and ok_cv):
        mismatches.append(label)

# counts
ms_counts = re.search(r"Document S1\. Supplementary Information\.\*\*\s*(\d+) notes, (\d+) numbered (?:supplementary )?tables, and (\d+) supplementary figures", MS)
cv_counts = re.search(r"contains three main figures, two main tables, (\d+) supplementary figures, (\d+) numbered supplementary tables and (\d+) supplementary notes", norm(CV))
checks["counts"] = {"manuscript": list(ms_counts.groups()) if ms_counts else None,
                    "cover": list(cv_counts.groups()) if cv_counts else None}
if not ms_counts or not cv_counts or (ms_counts.group(1), ms_counts.group(2), ms_counts.group(3)) != (cv_counts.group(3), cv_counts.group(2), cv_counts.group(1)):
    mismatches.append("supplementary counts")
if "3 main figures" not in norm(MS) and "three main figures" not in norm(CV):
    mismatches.append("main figure count")

# summary word count
summary = re.search(r"## Summary\n\n(.*?)\n\n## Data science maturity", MS, re.S).group(1)
summary_n = len(summary.split())
cv_summary_nums = [int(x) for x in re.findall(r"(\d+)-word summary|summary is (\d+) words", CV) for x in x if x]
if not cv_summary_nums or any(x != summary_n for x in cv_summary_nums):
    mismatches.append("summary word count")
checks["summary_words"] = {"manuscript": summary_n, "cover": cv_summary_nums}

# tag
ms_tags = set(re.findall(r"\bv5\.\d+(?:\.\d+)?\b", MS))
cv_tags = set(re.findall(r"\bv5\.\d+(?:\.\d+)?\b", CV))
checks["tags"] = {"manuscript": sorted(ms_tags), "cover": sorted(cv_tags)}
if not ms_tags or not cv_tags or ms_tags != cv_tags:
    mismatches.append("release tag")

print(json.dumps({"mismatches": mismatches, "checks": checks, "status": "PASS" if not mismatches else "FAIL"}, ensure_ascii=False, indent=2))
sys.exit(1 if mismatches else 0)
