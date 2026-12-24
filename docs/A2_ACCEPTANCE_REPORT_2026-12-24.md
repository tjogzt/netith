# A2 acceptance report — difference audit, export design and dry-run

Date: 2026-12-24. Branch: `a1-identity-and-config-2026-12-24` (A2 work continues on it unless a separate branch is approved). This A2 step modified only canonical root docs/tooling/data-registry; `submission/` was **not overwritten** (git diff `a0-accepted-2026-12-24..HEAD -- submission` remains empty). No project analysis code was run.

## 1. 130-pair normalized difference audit

- Baseline `25c8597` vs current submission: 169 pairs; **39 byte-identical**, **130 non-byte-identical**.
- Of the 130: **124 normalized-equal** after stripping module/header blocks and declared rename references; **6** declared exceptions after manual hunk review; **0 NON-DECLARED**.
- Full per-pair classification table: `docs/A2_PAIR_CLASSIFICATION_2026-12-24.csv` (169 rows).
- Detailed audit report: `docs/A2_DIFFERENCE_AUDIT_2026-12-24.md`.
- Post-A1 canonical vs current submission: 11 normalized diffs = the 6 declared baseline exceptions + 5 declared A1 changes (`00_global_config.R`, `netith_paths.py`, `06_crispr_causality.py`, `01_build_submission_pdfs.py`, `02_compare_manuscript_numbers.py`). No non-declared transformation found; no audit stop triggered.

## 2. Export rules and manifest schema

- Rules/schema: `docs/EXPORT_RULES_AND_MANIFEST_SCHEMA_2026-12-24.md`.
- Exporter: `scripts/08_tests/export_submission.py` (root-only packaging tool; excluded from package code; refuses existing `--out`; deterministic).
- Canonical package-doc copies created under `docs/submission_package/` (README, CITATION, 6 docs) so the exporter no longer reads package-owned docs from `submission/`; personal disk names removed from README/CONFIGURATION_INVENTORY and registry scan dates updated to 2026-12-24. Two helper docs (`code/R/figures/TEMPLATE.md`, `scripts/02_controls/scent_external/README.md`) were synced from the previous submission copies to canonical root to avoid export regression (doc-only; no code).
- New docs added to export allowlist: `docs/SYNTHETIC_PROCEDURES.md`, `docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md`.

## 3. Dry-run export and comparison

Dry-run directory (kept as A2 evidence; not committed):

`results/a2_dry_run_20261224_085848/submission/`

Command:

```bash
python3 scripts/08_tests/export_submission.py \
  --out results/a2_dry_run_20261224_085848/submission --compare
```

| Metric | Current `submission/` | Dry-run | Difference |
|---|---:|---:|---|
| Code files | 169 | 169 | all 169 differ (A1 header/name/path fixes) |
| Files excluding `MANIFEST.md` | 251 | 253 | **+2 added, 0 removed** |
| Changed files | — | — | **175** (169 code + 2 helper docs + 4 docs/data) |
| Identical files | — | — | **76** |
| Manifest entries | 251 | 253 | +2 |
| Total files incl. `MANIFEST.md` | 252 | 254 | +2 |

### Added / changed breakdown

- Added (2): `docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md`, `docs/SYNTHETIC_PROCEDURES.md`.
- Changed code: 169/169 (all receive `NetITH Project Team` author line in A1; 5 have additional A1 changes listed in audit report). No unplanned code files.
- Changed helpers (2): `code/R/README.md`, `scripts/08_tests/tex/README.md` (A1 personal-disk-path/README text fixes).
- Changed package docs (1): `docs/CONFIGURATION_INVENTORY.md` (generic `/Volumes/*` path + scan date).
- Changed top-level/data (3): `README.md` (canonical package README path/date edits), `data/README.md` (generic path + availability/location note), `data/dataset_registry.json` (scan_time 2026-12-24T08:58:13+08:00 + `by_category_note` + categories complete).
- Removed: 0.
- Identical: 52 figures + 8 manuscript deliverables + 5 docs + 2 data files + 2 results anchors + 3 root files + 4 helper files = 76.

### Manifest and determinism checks

- `MANIFEST.md`: 253 entries; path set exactly matches actual non-manifest files; bytes and SHA-256 recomputed for all 253 rows = **0 mismatches**; 254 files including manifest.
- Determinism: second export to a fresh scratch directory produced byte-identical tree (`diff -rq` exit 0); scratch copy removed.
- Dry-run identity/CJK scan over exported code: **0 hits**.

## 4. Registry fixes (A2 side task)

- `data/dataset_registry.json`: `scan_time` updated to `2026-12-24T08:58:13+08:00`; added `by_category_note` clarifying categories are expected **storage location**, not availability; `all_found` unchanged (11/17).
- `data/README.md`, `docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md`: explicitly state that `local_external` does not imply availability and that availability is `datasets[].exists` / `all_found` (DrugComb is `local_external` but absent).

## 5. Blocking finding before formal overwrite

- Dry-run from canonical root has **49/169 code files missing the five required header fields** (Project/Author/Created/Inputs/Outputs); current submission copies have 169/169 complete because the previous round completed headers in `submission/` only (`CODE_COMMENT_AUDIT.md`). A formal overwrite now would regress header coverage from 169/169 to 120/169.
- This is an A3 header-completion item in canonical root, not a non-declared code transformation. **Do not overwrite `submission/` until A3 restores the header fields in canonical root (or an explicitly approved export rule handles them).**
- No other export blocker found: file set is complete (+2 new docs), manifest validates, exporter is deterministic, and no non-declared code diff exists.

## 6. Gate status

**A2 stops here.** 130-pair audit complete (0 non-declared); export rules + manifest schema designed; dry-run produced and compared; registry semantics fixed. `submission/` remains untouched. Awaiting user decision on (a) confirming A2 audit/dry-run and (b) whether to restore the 49 canonical headers in A3 before any formal overwrite.
