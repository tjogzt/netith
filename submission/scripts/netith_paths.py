"""Portable path resolution for the NetITH repository.

The repository (code, results, small inputs) may be moved or mounted anywhere.
Raw external datasets (GDSC, TCGA, GEO, DepMap, CTRPv2 ...) are not committed
and normally live on an external disk, e.g. ``/Volumes/<disk>/data``.

Resolution order for the external data root:

1. ``NETITH_DATA_ROOT`` environment variable, if set;
2. a mounted ``data`` directory that actually contains known raw inputs
   (a known mount, or any ``/Volumes/*/data`` volume, checked by sentinel files);
3. ``<repo>/data`` (the committed small inputs).

The repository root is found by walking up from this file until
``data/collectri_network.csv`` is found.

Project : NetITH — spectral-entropy descriptor of transcription-factor networks
Author  : NetITH Project Team
Created : 2026-12-23
Inputs  : Environment variables (NETITH_DATA_ROOT, NETITH_DATA_DISK) and sentinel files under candidate data roots
Outputs : Module constants REPO_ROOT and DATA_ROOT (imported by analysis scripts; no files written)
"""
from __future__ import annotations

import os
from pathlib import Path

_RAW_SENTINELS = (
    "gdsc_download/GDSC2_IC50_all.csv",
    "xena/tcgapancan/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz",
    "PSet_CTRPv2.rds",
    "CRISPRGeneEffect.csv",
)


def find_repo_root(start: Path | None = None) -> Path:
    """Return the repository root (directory containing data/collectri_network.csv)."""
    p = (start or Path(__file__)).resolve()
    for q in (p, *p.parents):
        if (q / "data" / "collectri_network.csv").exists():
            return q
    return Path(__file__).resolve().parents[1]


def _default_data_root(repo_root: Path) -> Path:
    env = os.environ.get("NETITH_DATA_ROOT")
    if env:
        return Path(env)
    candidates = [Path("/Volumes/Mac DS/data")]
    volumes = Path("/Volumes")
    if volumes.is_dir():
        try:
            candidates.extend(sorted(p for p in volumes.glob("*/data") if p.is_dir()))
        except OSError:
            pass
    candidates.append(repo_root / "data")
    for cand in candidates:
        if any((cand / s).exists() for s in _RAW_SENTINELS):
            return cand
    return repo_root / "data"


REPO_ROOT = find_repo_root()
DATA_ROOT = _default_data_root(REPO_ROOT)

__all__ = ["REPO_ROOT", "DATA_ROOT", "find_repo_root"]
