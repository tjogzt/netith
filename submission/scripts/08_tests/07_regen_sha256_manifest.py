#!/usr/bin/env python3
"""Regenerate SHA256_MANIFEST.txt for the submission package.

Hashes every file under results/submission/ (excluding aux/log/cache files) plus
the top-level manuscript/SI markdown sources, using paths relative to
results/submission/ where applicable (same convention as the previous manifest).

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
Created : 2026-12-23
Inputs  : Dataset paths resolved through `scripts/netith_paths.py` and the path definitions in this file.
Outputs : Result tables and figures under the repository `results/` tree (paths defined in this file).
"""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SUB = ROOT / "results" / "submission"
OUT = SUB / "SHA256_MANIFEST.txt"
SKIP_SUFFIX = {".aux", ".log", ".out", ".fls", ".fdb_latexmk", ".synctex.gz", ".toc"}
SKIP_NAMES = {"SHA256_MANIFEST.txt"}
EXTRA = {
    "MANUSCRIPT_DRAFT.md": ROOT / "results" / "MANUSCRIPT_DRAFT.md",
    "Supplementary_Information.md": SUB / "Supplementary_Information.md",
}

def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

lines = []
for p in sorted(SUB.rglob("*")):
    if not p.is_file():
        continue
    if p.name in SKIP_NAMES or p.suffix in SKIP_SUFFIX or p.name.startswith("._"):
        continue
    lines.append(f"{sha(p)}  {p.relative_to(SUB)}")
for name, p in EXTRA.items():
    lines.append(f"{sha(p)}  {name}")
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"wrote {OUT} ({len(lines)} entries)")
