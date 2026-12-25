#!/usr/bin/env python3
"""export_submission.py — deterministic dry-run exporter from the canonical root tree.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-24
Inputs  : canonical root code (code/, scripts/, src/, tests/), result assets
          (results/), canonical package metadata/docs under
          docs/submission_package/ (including FILE_RENAMING_MAP.md)
Outputs : a timestamped export directory containing a complete submission/ tree
          plus MANIFEST.md (path, bytes, sha256), and a JSON summary on stdout
Notes   : This tool is packaging-only and is excluded from the exported package.
          It never writes into submission/ unless --out points there; existing
          output directories are refused.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SUB = ROOT / "submission"
CODE_DIRS = ("code", "scripts", "src", "tests")
CODE_EXTS = (".py", ".R", ".sh")
EXCLUDED_CODE = {
    "scripts/08_tests/export_submission.py",
    # Review-only TCGA subgroup analysis retained outside the release snapshot.
    "code/R/25_tcga_persd_subgroup.R",
}
PACKAGE_DOCS = (
    "CODE_COMMENT_AUDIT.md",
    "CONFIGURATION_INVENTORY.md",
    "FILE_RENAMING_MAP.md",
    "INCLUSION_EXCLUSION.md",
    "VALIDATION_LOG.md",
    "WORKFLOW.md",
)
PKG_DOC_SRC = ROOT / "docs/submission_package"
NEW_DOCS = (
    "SYNTHETIC_PROCEDURES.md",
    "DATASET_CLAIM_DEPENDENCY_2026-12-24.md",
)
HELPER_FILES = (
    "code/R/README.md",
    "code/R/environment_R.txt",
    "code/R/figures/TEMPLATE.md",
    "scripts/08_tests/tex/newunicodechar.sty",
    "scripts/08_tests/tex/README.md",
    "scripts/02_controls/scent_external/README.md",
)
FIGURE_SRC = ROOT / "results/figures/manuscript"
MANUSCRIPT_SRC = ROOT / "results/submission"
MANUSCRIPT_NAMES = (
    "Author_Biosketches.md",
    "Cover_Letter.pdf",
    "MANUSCRIPT_DRAFT.pdf",
    "REPORTING_SUMMARY.md",
    "Supplementary_Information.pdf",
    "eTOC_blurb.md",
    "graphical_abstract.pdf",
    "graphical_abstract.png",
)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_mapping() -> dict[str, str]:
    text = (PKG_DOC_SRC / "FILE_RENAMING_MAP.md").read_text(encoding="utf-8")
    rows = re.findall(r"^\| `([^`]+)` \| `([^`]+)` \|$", text, re.M)
    new2old = {new: old for old, new in rows}
    return new2old


def list_code() -> list[str]:
    out = []
    for base in CODE_DIRS:
        for p in (ROOT / base).rglob("*"):
            if not p.is_file() or p.suffix not in CODE_EXTS:
                continue
            if "__pycache__" in p.parts or ".pytest_cache" in p.parts:
                continue
            rel = p.relative_to(ROOT).as_posix()
            if rel.startswith("scripts/archive/") or rel in EXCLUDED_CODE:
                continue
            out.append(rel)
    return sorted(out)


def copy(src: Path, dst: Path):
    if not src.exists():
        raise FileNotFoundError(src)
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def build(out: Path):
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {out}")
    out.mkdir(parents=True)

    mapping = load_mapping()
    code = list_code()
    # Every canonical code file must have a target name; unchanged names are identity.
    old2new = {old: new for new, old in mapping.items()}
    written = []
    for old in code:
        new = old2new.get(old, old)
        # skip archived/excluded; verified by list_code
        copy(ROOT / old, out / new)
        written.append(new)

    for p in sorted(FIGURE_SRC.iterdir()):
        if p.is_file():
            copy(p, out / "figures" / p.name)
            written.append(f"figures/{p.name}")
    for name in MANUSCRIPT_NAMES:
        copy(MANUSCRIPT_SRC / name, out / "manuscript" / name)
        written.append(f"manuscript/{name}")
    for rel in (
        "data/collectri_network.csv",
        "data/dataset_registry.json",
        "data/README.md",
        "data/processed/tcga_immune_genes_tpm.csv",
        "results/master_results.yaml",
        "results/focused_genes_collectri.txt",
        "LICENSE",
        "environment.yml",
    ):
        copy(ROOT / rel, out / rel)
        written.append(rel)
    for rel in HELPER_FILES:
        copy(ROOT / rel, out / rel)
        written.append(rel)
    for rel in ("README.md", "CITATION.cff"):
        copy(PKG_DOC_SRC / rel, out / rel)
        written.append(rel)
    for rel in PACKAGE_DOCS:
        copy(PKG_DOC_SRC / rel, out / "docs" / rel)
        written.append(f"docs/{rel}")
    for rel in NEW_DOCS:
        copy(ROOT / "docs" / rel, out / "docs" / rel)
        written.append(f"docs/{rel}")

    # Manifest (excludes itself), stable sorted order and fixed format.
    files = sorted(p for p in out.rglob("*") if p.is_file())
    files = [p for p in files if p.name != "MANIFEST.md" or p.parent != out]
    lines = ["# MANIFEST", "", f"Files: {len(files)} (excluding this manifest). SHA-256 of each file at package build time.", "", "| Path | Bytes | SHA-256 |", "|---|---:|---|"]
    for p in files:
        rel = p.relative_to(out).as_posix()
        lines.append(f"| `{rel}` | {p.stat().st_size} | `{sha256(p)}` |")
    (out / "MANIFEST.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    return {
        "out": str(out),
        "code_files": len(code),
        "total_files": len(files) + 1,
        "manifest_entries": len(files),
        "package_docs_source": str(PKG_DOC_SRC),
        "new_docs": [f"docs/{x}" for x in NEW_DOCS],
    }


def compare(out: Path):
    cur = {}
    for p in SUB.rglob("*"):
        if p.is_file():
            rel = p.relative_to(SUB).as_posix()
            if rel == "MANIFEST.md":
                continue
            cur[rel] = sha256(p)
    new = {}
    for p in out.rglob("*"):
        if p.is_file():
            rel = p.relative_to(out).as_posix()
            if rel == "MANIFEST.md":
                continue
            new[rel] = sha256(p)
    added = sorted(set(new) - set(cur))
    removed = sorted(set(cur) - set(new))
    changed = sorted(k for k in set(cur) & set(new) if cur[k] != new[k])
    same = sorted(k for k in set(cur) & set(new) if cur[k] == new[k])
    return {
        "current_files": len(cur),
        "dryrun_files": len(new),
        "added": added,
        "removed": removed,
        "changed_count": len(changed),
        "same_count": len(same),
        "changed": changed,
        "same": same,
    }


def main():
    ap = argparse.ArgumentParser(description="Export canonical root tree into a dry-run submission snapshot")
    ap.add_argument("--out", required=True, help="new timestamped output directory (must not exist)")
    ap.add_argument("--compare", action="store_true", help="compare output against current submission/")
    args = ap.parse_args()
    out = Path(args.out).resolve()
    info = build(out)
    print(json.dumps(info, ensure_ascii=False, indent=1))
    if args.compare:
        cmp = compare(out)
        print("COMPARE_JSON")
        print(json.dumps({k: cmp[k] for k in ("current_files", "dryrun_files", "changed_count", "same_count")}, ensure_ascii=False))
        print("ADDED", json.dumps(cmp["added"], ensure_ascii=False))
        print("REMOVED", json.dumps(cmp["removed"], ensure_ascii=False))
        print("CHANGED_COUNT", len(cmp["changed"]))
        print("CHANGED_SAMPLE", json.dumps(cmp["changed"][:15], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
