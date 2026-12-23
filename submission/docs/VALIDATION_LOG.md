# Validation log (submission package)

Run from `/Volumes/Mac DS/subject10/submission` on 2026-12-23.

| Command | Result |
|---|---|
| `python3 -m pytest tests/ -q` | `32 passed, 12 warnings` |
| `python3 -m compileall -q code scripts src tests` | exit 0 (all Python files compile) |
| `python3 -c "from src.network_entropy.netith import netith_bulk_entropy; print(round(float(netith_bulk_entropy(A)),6))"` (3-node cycle) | `1.0` |
| `Rscript -e 'source("code/R/00_global_config.R"); cat("R_CONFIG_OK", PROJECT_ROOT, DATA_DISK, "\n")'` | `R_CONFIG_OK /Volumes/Mac DS/subject10/submission /Volumes/Mac DS` |
| `Rscript -e '... parse all R scripts ...'` | `R_PARSE_OK 42` (23 analysis + 19 figure scripts) |
| `python3 -c "from scripts.netith_paths import REPO_ROOT, DATA_ROOT; print(REPO_ROOT, DATA_ROOT)"` | `REPO_ROOT=/Volumes/Mac DS/subject10/submission`; `DATA_ROOT=/Volumes/Mac DS/data` (external data disk present) |

## Path findings

1. `scripts/netith_paths.py` resolves `REPO_ROOT` from the package anchor `data/collectri_network.csv`; it returned the submission root correctly. `DATA_ROOT` selects the external disk when its sentinel files exist, otherwise `<repo>/data` — no change needed.
2. `code/R/00_global_config.R` also resolved the submission root; `DATA_DISK` selected `/Volumes/Mac DS` because the external raw files are mounted. It is designed to fall back to the repository when the mount is absent.
3. `code/R/24_run_all.R` figure discovery was updated to the new numbered figure names (`^[0-9]{2}_fig.*\.R$`); all 42 R scripts parse.
4. The only remaining absolute-path strings in code are the documented **candidate mount list** inside the two path-resolution modules (auto-detection fallback, overridable by `NETITH_DATA_ROOT` / `NETITH_DATA_DISK`); no project path is baked into analysis scripts.
5. Full pipeline execution beyond unit tests was not attempted here because the package intentionally excludes the large raw datasets and intermediate `results/` tree (see `docs/INCLUSION_EXCLUSION.md`); those runs require `NETITH_DATA_ROOT` pointing at the data disk.
