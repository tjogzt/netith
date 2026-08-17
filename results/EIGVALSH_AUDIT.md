# NetITH Eigenvalue Computation Audit (eigvalsh on Asymmetric Laplacian)

**Date**: 2026-08-16 · **Auditor**: AI (fact-check on reviewer claim) · **Verdict**: ⚠️ **CONFIRMED — fundamental mathematical bug in the bulk and single-cell NetITH pipelines**

## 1. The claim under audit

> NetITH 的线性代数定义可能存在根本性错误：主分析中的 TF→target 邻接矩阵是有向、非对称矩阵，却使用 `scipy.linalg.eigvalsh` 计算特征值；该函数适用于对称/Hermitian 矩阵。如果实际代码未显式对称化，则全部 bulk NetITH 结果需要重新核查。

## 2. Code evidence (no symmetrization anywhere)

| Script | Line | Code |
|---|---|---|
| `scripts/run_gdsc_drug_sensitivity.py` | ~155 | `A[e['tf_idx'], e['target_idx']] = e['weight'] * tf_a * tgt_a` |
| `scripts/run_gdsc_drug_sensitivity.py` | ~159–162 | `L = np.diag(deg) - A` → `eigs = eigvalsh(L)` |
| `scripts/run_tcga_validation.py` | 206–218 | `A[e['tf_idx'], e['target_idx']] = e['weight'] * abs(tf_act) * abs(target_act)` → `L = np.diag(degrees) - A` → `eigvalsh(L)` |
| `scripts/run_collectri_pipeline.py` | 313–317 | `L_data = -adj.data` … → `eigvalsh(L_dense)` (per-cell / single-cell) |
| `scripts/run_crispr_causality.py` | 168, 352 | same pattern |
| `scripts/run_chemo_subset_analysis.py`, `run_imvigor210_validation.py`, `run_icgc_pcawg_validation.py`, `run_full_analysis.py` | — | same pattern (grep) |

`grep 'A.T|symmetr|(A + '` across all bulk pipelines: **zero hits** — no explicit symmetrization exists.

## 3. Why eigvalsh is invalid here

`scipy.linalg.eigvalsh` (default `lower=True`) dispatches to LAPACK `syevd`, which reads **only one triangle** of the input and silently ignores the other. For a directed adjacency (edges only at `(TF, target)` positions), `L = D − A` is non-symmetric; `eigvalsh` therefore diagonalizes a **truncated matrix containing only those edges whose TF index happens to be greater than the target index** (for `lower=True`). No warning is raised.

## 4. Numerical demonstration (5-gene toy graph, edges (0→2, 0→3, 1→2, 1→4))

| Configuration | Result |
|---|---|
| Current pipeline, natural index order (all edges in upper triangle) | **0.996317** (= weighted out-degree distribution entropy, not graph spectral entropy) |
| Current pipeline, reversed index order (all edges in lower triangle) | **0.733385** |
| **Same graph, only the gene list order changed** | **Δ = 0.263** ← index-order arbitrariness, empirically confirmed |
| Correct symmetrized adjacency `(A + Aᵀ)/2`, any index order | **1.639260** (order-invariant) |

`eigvalsh` on a non-symmetric input: 0 warnings (silent).

## 5. Scope of impact

**Affected (must be recomputed after fix):** all bulk NetITH values and every downstream result derived from them:
- GDSC 1,013 cell lines (median 4.53 etc.), TCGA 11,069 samples (median 2.54 etc.)
- 286-drug sensitivity correlations, thresholds, NER-1/3/4, DrugComb validation
- 26-cancer survival meta-analysis (HRs, I²), TMB comparison
- IMvigor210, GSE25066 (pCR OR), TCGA treatment-stratified, chemo_subset
- Single-cell per-cell entropy (GSE131907 pseudotime, compendium NetITH_E), GRN ablation, virtual perturbation, CRISPR mediation, Phospho-NetITH
- Cross-platform calibration, nomograms, DCA, module conservation, AP-1 analyses

**Not affected (symmetric by construction):**
- Spatial Visium/Xenium (adjacency via `W = AAᵀ`, symmetric) — §9, SI-N12
- Co-expression formulation sensitivity analysis (`W = A2 @ A2.T`, symmetric) — SI-M2, Table S25

## 6. Proposed fix (option A, recommended)

Symmetrize the per-sample adjacency before building the Laplacian, in **every** bulk/single-cell pipeline:

```python
A = A + A.T          # or (A + A.T)/2; both are order-invariant, undirected, weight-preserving
L = np.diag(A.sum(axis=1)) - A
eigs = eigvalsh(L)   # now valid
```

- Keeps the manuscript's stated framework ("von Neumann entropy of the non-normalized Laplacian of a TF–target weighted graph") — mathematically well-defined for undirected graphs.
- All numeric results must be **recomputed from raw data** (scripts are fail-fast, real-data driven; ~3 h full pipeline).
- Alternative (option B): directed-graph spectral theory (e.g., Hermitian Laplacian / singular values) — more complex, manuscript definition would need rewriting; not recommended unless a reviewer demands directed semantics.

## 7. What happens next (if author approves option A)

1. Patch all affected scripts (add `A = A + A.T` before Laplacian construction; verify with the toy-order-invariance test).
2. Re-run the full pipeline; regenerate every result file and figure (fail-fast).
3. Update manuscript/SI/cover letter numbers throughout (single-source consistency pass), bump version.
4. Re-run this audit's numerical test as a regression check (order invariance must hold).

---
*Facts above are directly verifiable: script lines quoted, numerical experiment reproducible (code in audit log). No value judgment beyond the mathematical validity of the computation.*
