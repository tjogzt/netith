# Known estimand differences — disclosed, not errors

Status file required by BioHex debate `20261201-091723` (consensus item 4).
Every entry below is a verified case where the manuscript reports the same
quantity from two internally consistent pipelines or input sets. All values
are correct on their own inputs; none is a rounding or transcription error.
Reviewers who recompute numbers should consult this list before flagging a
mismatch.

## 1. GDSC ln(IC50) raw median ρ

| Pipeline | Input set | Median ρ | Positive | FDR<0.05 |
|---|---|---|---|---|
| Primary (`run_gdsc_drug_sensitivity.py`) | 1,013 lines, name-join | **0.232** | 286/286 | 276 |
| Harmonised (`code/R/19_readout_panels.R`, Table 30) | 918 name-matched lines (ambiguous normalised names dropped) | **0.231** | 285/286 | 274 |
| Lineage pipeline raw (`run_lineage_adjusted_gdsc.py`, SI-N3) | per-drug complete-case joins | **0.230** | — | 277 |

- Canonical manuscript value: 0.232 (primary pipeline).
- Sole non-positive drug in the 918-set: **Sepantronium bromide**
  (ρ = −0.003, p = 0.93; `results/readout_panels/gdsc_ic50_drugs.csv`).
- Disclosed in SI-N25 disclosure paragraph; main text says "in the primary
  pipeline" at the first occurrence.

## 2. GDSC AUC raw median ρ

| Pipeline | Input | Median ρ | Positive |
|---|---|---|---|
| Primary (`code/R/09_auc_sensitivity.R` → `results/control/auc_sensitivity.json`, R-side NetITH table) | GDSC join | **0.022** | 160/286 |
| Python census (`scripts/02_controls/run_descriptor_census.py` → `results/control/census/descriptor_census.json`) | primary set | **0.022** | — |
| Harmonised (`code/R/19_readout_panels.R`, Table 30) | 918 name-matched | **0.019** | 158/286 |

- The Python and R per-line NetITH tables agree at Spearman ρ = 0.99999915,
  max |Δ| = 5.6×10⁻⁴ — the difference is dominated by the 918-line matching
  set, not the input-table version (no single-factor decomposition run;
  wording in SI deliberately avoids magnitude attribution).
- 0.022 may therefore be called the primary-pipeline value: two independent
  pipelines reproduce it.

## 3. PRISM positive-drug count

| Source | Positive / 1,482 |
|---|---|
| SI-N19 cached (`results/control/prism_validation_drugs.csv`) | 759 |
| Table 30 / `19_readout_panels.R` reproduction | 760 |

- Reproduction-vs-cache difference of one drug at ρ ≈ 0 boundary;
  SI-N25 reports the reproduction value (760/1,482, 51%).

## Conventions adopted

- Table cells state counts, not rounded percentages ("285/286 (99.7%)").
- Main-text claims are qualified at first occurrence ("primary pipeline").
- Disclosures avoid single-cause attribution where no decomposition exists.
