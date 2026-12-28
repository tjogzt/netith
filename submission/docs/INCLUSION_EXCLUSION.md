# Inclusion and exclusion list

Version: v5.9 (2026-12-28) · Supplementary Figures S1–S17 · 29 SI notes · 30 numbered SI tables · DOI placeholder pending release.

## Included in `submission/`

| Item | Content | Reason |
|---|---|---|
| `code/R/` | 24 R scripts (`00_global_config.R`, `01`–`23`, `24_run_all.R`) + 19 numbered figure scripts + README | Valid analysis code; headers already present in English |
| `code/python/01_graphical_abstract.py` | Graphical-abstract generator | Code that produced a formal deliverable |
| `scripts/00_data` … `07_clinical`, `P01_supplement` | 106 numbered Python workflow scripts + 2 R scripts in `scent_external` | Valid pipeline code; each script implements a manuscript analysis |
| `scripts/08_tests/` | 12 build/QA utilities (incl. consistency checks) + LaTeX support files | Reproducibility and validation utilities |
| `scripts/netith_paths.py`, `scripts/05_replications/replication_common.py` | Shared path/utility modules | Imported by name; must keep legal module names |
| `src/` | `network_entropy` (minus `simulate.py`), `benchmarking`, `grn_inference`, `visualization` | Importable library used by tests/scripts |
| `tests/` | 32 unit tests | Package test suite |
| `data/` | `collectri_network.csv`, `dataset_registry.json`, `README.md`, `processed/tcga_immune_genes_tpm.csv` | Small, essential public inputs |
| `figures/` | 42 files: main Fig. 1–4 and Supplementary Fig. S1–S17, PDF + PNG | Formal code-generated figures |
| `manuscript/` | Main PDF, SI PDF, cover letter PDF, graphical abstract, eTOC blurb, reporting summary, author biosketches | Must-upload outputs |
| `results/` | `master_results.yaml`, `focused_genes_collectri.txt` | Small canonical result anchors referenced by scripts |
| `docs/` | Workflow, configuration inventory, renaming map, comment audit, validation log, inclusion/exclusion | Process documentation |
| `README.md`, `LICENSE`, `CITATION.cff`, `environment.yml`, `MANIFEST.md` | Package-level documentation and metadata | Standard repository files |

## Excluded from `submission/`

| Item | Size / count | Reason |
|---|---|---|
| `scripts/archive/` | 64 scripts | Exploratory/legacy code, not part of the published pipeline |
| `release/` | 165 MB | Superseded 2026-09 snapshot; kept at repository root for historical comparison |
| `results/` (bulk) | ~17 GB | Raw/intermediate analysis outputs, not redistributed; manuscript numbers are anchored in `results/submission/` and `master_results.yaml` |
| `data/gdsc/`, `data/external/`, `data/imvigor210/`, `data/xena/` | ~774 MB | External raw datasets; obtain from sources listed in `data/README.md` / `dataset_registry.json` |
| `src/network_entropy/simulate.py` | 427 lines | Random-GRN simulation utility; not imported by the final pipeline and conflicts with the “no simulated data” rule |
| `.aider-desk/`, `.aider.input.history`, `.codegraph/`, `.jspace/`, `.pytest_cache/`, `__pycache__/`, `Cover_Letter.aux`, `Cover_Letter.log` | small | Local tool state, caches and build logs (removed from repository root after checkpoint) |
| `results/vivid_demo/` | 13 MB | Figure-tool demonstration/scratch output |
| `reviews/`, `docs/archive/`, `docs/00_...` planning notes, `netITH` review PDF/MD | — | Internal review and planning records; not needed for GitHub submission |
| `notebooks/exploratory/00_quickstart_validate.ipynb` | 12 KB | Exploratory notebook; not part of the validated pipeline |
| `manuscript/` (root, style report), `results/submission` except listed files | — | Historical/working artefacts; final deliverables copied to `submission/manuscript/` |

## Notes

- Every Python script copied into `submission/` was syntax-compiled; the 32 unit tests pass from the package root (see `docs/VALIDATION_LOG.md`).
- `scripts/08_tests/*` renamed to numbered names; their docstrings and usage lines were updated by the global rename map.
- No files outside the repository root were modified.
