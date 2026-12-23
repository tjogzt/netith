# Synthetic procedures and test fixtures

Date: 2026-12-24. Scope: canonical root code tree. This note records every module/procedure in the repository that uses simulated or synthetic constructs, so they are not confused with observed data.

| Location | Type | Status / label |
|---|---|---|
| `scripts/archive/simulate.py` (moved from `src/network_entropy/simulate.py`) | Random GRN population simulator | Archived; no active imports (reverse-reference check); excluded from `submission/`; not used by the manuscript pipeline |
| `scripts/03_drugs_ner/run_crispr_causality.py`, Q2 expression-perturbation stage | **SYNTHETIC** in-silico CRISPRi model (50% transcript reduction) | Header note, printed log marker `[SYNTHETIC]`, output column `perturbation_type = SYNTHETIC_in_silico_CRISPRi_50pct`; not an experimental observation |
| `scripts/03_drugs_ner/run_crispr_causality.py`, GRN ablation stage | In-silico structural perturbation (zero TF rows/columns) | Computational perturbation of network structure, not a synthetic dataset; reported as such in SI |
| `tests/test_netith.py`, `tests/test_von_neumann.py` | **SYNTHETIC** in-memory test fixtures | Headers mark inputs as SYNTHETIC fixtures; no empirical data |
| `src/network_entropy/therapy_optimizer.py` | **SYNTHETIC** in-silico knockdown optimisation | Header note; optimisation utility, not an experimental measurement |

Rules:

- No simulated value is substituted for a missing empirical dataset. The six unavailable datasets are tracked separately and marked `BLOCKED_DATA_UNAVAILABLE` in `docs/DATASET_CLAIM_DEPENDENCY.md`.
- Random seeds remain fixed constants where permitted: R `SEED = 49`, Python `SEED = 42`.
- `scripts/archive/simulate.py` is retained for provenance and is not part of the active analysis or release package.
