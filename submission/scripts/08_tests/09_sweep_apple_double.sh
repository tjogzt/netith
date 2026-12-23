#!/bin/bash
# ============================================================================
# 09_sweep_apple_double.sh — shell workflow helper.
# Project : NetITH — spectral-entropy descriptor of transcription-factor networks
# Author  : Tao Zhu, Tongji Hospital, Tongji Medical College, HUST
# Created : 2026-12-23
# Inputs  : External datasets/downloads described in the script; no bundled raw data
# Outputs : Files downloaded/created under data/ (see script)
# ============================================================================
# Sweep AppleDouble (._*) sidecar junk generated on this exFAT volume.
#
# Why this exists: the project previously lived on an exFAT volume, which cannot store extended
# attributes. When any process (including git itself) writes files with xattrs
# into .git/objects/pack/, macOS materializes a ._pack-*.idx/.pack/.rev
# sidecar next to the real pack file. Git then tries to parse those sidecars
# as pack indexes and prints "error: non-monotonic index" spam, and `git gc`
# fails during its prune phase ("unable to mark recent objects").
#
# Sidecars regenerate on every pack write, so sweep immediately BEFORE any
# gc/repack, and again after. `git prune` alone is always safe (writes no
# packs). Delete only ._* files: they are 4KB metadata, never real data.
set -e
cd "$(dirname "$0")/../.."   # repo root
find .git -name '._*' -delete 2>/dev/null || true
find . -name '._*' -not -path './.git/*' -delete 2>/dev/null || true
echo "swept: $(find .git -name '._*' 2>/dev/null | wc -l | tr -d ' ') AppleDouble files remain in .git"
