# Export rules and manifest schema — NetITH submission package

Date: 2026-12-24. Tool: `scripts/08_tests/export_submission.py` (canonical root only; excluded from exported code). Dry-run output: `results/a2_dry_run_20261224_085848/submission/` (timestamped; current `submission/` untouched).

## 1. Export model

- **Canonical editing source:** root working tree (`code/`, `scripts/`, `src/`, `tests/`, `docs/`, `results/`, `data/`).
- **Target snapshot:** `submission/` only when a later approval explicitly authorizes replacement. This A2 step only writes to a fresh timestamped `--out` directory and refuses to overwrite an existing directory.
- **Determinism:** fixed sorted ordering; content/hash only; no timestamps, mtimes or random fields written into the manifest. Re-running the exporter to a second empty directory produces byte-identical output (verified: `diff -rq` exit 0).

## 2. Source allowlist / mapping rules

| Target area | Canonical source | Rule |
|---|---|---|
| 169 code files under `code/`, `scripts/`, `src/`, `tests/` | canonical root code files | Apply `docs/submission_package/FILE_RENAMING_MAP.md` (120 renamed files); 49 unchanged relative paths. Exclude `scripts/archive/` and `scripts/08_tests/export_submission.py` (packaging tool, not package content). |
| 6 helper files under `code/`/`scripts/` | root same relative path | `code/R/README.md`, `code/R/environment_R.txt`, `code/R/figures/TEMPLATE.md`, `scripts/08_tests/tex/newunicodechar.sty`, `scripts/08_tests/tex/README.md`, `scripts/02_controls/scent_external/README.md` |
| `figures/` (52 files) | `results/figures/manuscript/` | Same filenames; byte-copy. |
| `manuscript/` (8 files) | `results/submission/` | Explicit 8-file allowlist (`Author_Biosketches.md`, `Cover_Letter.pdf`, `MANUSCRIPT_DRAFT.pdf`, `REPORTING_SUMMARY.md`, `Supplementary_Information.pdf`, `eTOC_blurb.md`, `graphical_abstract.pdf`, `graphical_abstract.png`). |
| `data/` (4 files) | `data/` root | `collectri_network.csv`, `dataset_registry.json`, `README.md`, `processed/tcga_immune_genes_tpm.csv`. |
| `results/` (2 files) | `results/` root | `master_results.yaml`, `focused_genes_collectri.txt`. |
| `LICENSE`, `environment.yml` | root same path | Byte-copy. |
| `README.md`, `CITATION.cff`, `docs/*.md` (6 package docs) | `docs/submission_package/` | Canonical package-owned copies created in A2 (previously only in `submission/`): README, CITATION, CODE_COMMENT_AUDIT, CONFIGURATION_INVENTORY, FILE_RENAMING_MAP, INCLUSION_EXCLUSION, VALIDATION_LOG, WORKFLOW. Identity author metadata retained per D3; personal disk names removed from README/CONFIGURATION_INVENTORY and scan date updated to 2026-12-24. |
| `docs/SYNTHETIC_PROCEDURES.md`, `docs/DATASET_CLAIM_DEPENDENCY_2026-12-24.md` | root `docs/` | New package docs from A1; added to export allowlist. |
| `MANIFEST.md` | generated | Not copied; regenerated from output tree. |

Excluded from package: `scripts/archive/`, `release/`, large/raw `results/` and `data/` trees, `src/network_entropy/simulate.py` (already archived), `reviews/`, exploratory notebooks, caches/logs, and the packaging tool itself. Current package metadata/README are retained in `docs/submission_package/` so both `submission/` and future exports derive from canonical root copies; manual edits must go to the canonical copies.

## 3. Manifest schema (`MANIFEST.md`)

- Plain Markdown, UTF-8; first line `# MANIFEST`.
- Summary line: `Files: N (excluding this manifest). SHA-256 of each file at package build time.`
- Table header exactly:

```markdown
| Path | Bytes | SHA-256 |
|---|---:|---|
```

- One row per file except `MANIFEST.md`: `| \`path\` | bytes | \`64-hex-sha256\` |`.
- `Path` is POSIX relative to package root, sorted lexicographically (byte/codepoint order); no leading `./`, no absolute paths.
- `Bytes` is the on-disk file size (decimal); `SHA-256` is lowercase 64-hex of file bytes.
- Manifest does not list itself; `total_files` in the exporter summary = manifest entries + 1.
- Export stdout emits JSON with: `out`, `code_files`, `total_files`, `manifest_entries`, `package_docs_source`, `new_docs`.

## 4. Dry-run command

```bash
cd /Volumes/Mac DS/subject10
python3 scripts/08_tests/export_submission.py \
  --out results/a2_dry_run_<YYYYMMDD_HHMMSS>/submission \
  --compare
```

- If `--out` exists, the exporter raises `FileExistsError` and writes nothing.
- `--compare` compares file sets and SHA-256 against current `submission/` (excluding `MANIFEST.md`).
- A2 does **not** write into `submission/`; formal replacement requires the next user approval gate.
