# Manuscript–SI–Code–Data Mapping (historical internal pre-review table, 2026-08-16)

> **Historical document.** This table records an early internal mapping and is retained for provenance only. Current mappings are in `SI_MAPPING_TABLE.md` (SI item → main-text citation), `INVENTORY_OF_SUPPORTING_INFORMATION.md` (display items) and `DATA_PACKAGE_MANIFEST.md` (data files and checksums).

| Manuscript location | Claim | Supplementary | Script(s) | Source data |
|---|---|---|---|---|
| Results · A Regulatory-Network Entropy Score | NetITH 数学定义/性质/命名体系 | SI-M1, Table S2 | run_gdsc_drug_sensitivity.py, run_tcga_validation.py | gdsc_netith_cell_lines.csv, tcga_netith.csv |
| Results · Context-dependent associations (meta) | 26 癌生存 RE/FE/HK/LOO | SI-N6, Table S18 | run_tcga_validation.py, run_multicancer_validation.py | tcga_survival_results.csv, multicancer_meta_analysis.csv |
| Results · Drug sensitivity | 286 药方向/FDR/lineage 调整 | SI-N3, Table S3 | run_gdsc_drug_sensitivity.py, run_p08_drug_robustness.py | gdsc_drug_netith_correlations.csv, p08_drug_robustness/* |
| Results · GSE25066 | 新辅助 pCR OR | SI-N6, Table S26, main Fig. 2C | run_neoadjuvant_validation.py | gse25066_summary.json, gse25066_netith_pcr.csv |
| Results · IMvigor210 | 免疫响应 OR/HR | Table S21 | run_imvigor210_validation.py | imvigor210_netith_results.csv |
| Results · Reconstructability | CRISPR/表达分层/GRN 消融/基准/面板 | SI-N7–N8, Table S4, S11–S14 | run_crispr_dependency_netith.py, run_crispr_perturbation_landscape.py, run_ith_benchmark.py | crispr_dependency_netith.csv, virtual_perturbation_genome_wide.csv, grn_ablation_results.csv, benchmark/* |
| Discussion · Four-test protocol + descriptor census | 普查校准/规范Test-1 null | SI-N20, Supplementary Fig. 6 | run_descriptor_census.py, run_control_netith_census_rewire_null.py | results/control/census/* |
| Results · Cell-line determinants | JUN 四层/模块守恒 | SI-N10, Table S8 | run_module_conservation.py | module_conservation_summary.csv, module_conservation_tf_coefs.csv |
| Results · NER | 五模块/组合搜索/DrugComb 一致性 | SI-N10, Table S5–S6, S16–S17 | run_ner_strategy.py | ner/*, drug_combination_validation_detailed.csv |
| Results · Calibration/DCA/nomogram | 分布协调/净获益/C-index | SI-N4–N5, N13, Table S19–S20, S9 | run_crossplatform_calibration.py, run_dca_analysis.py, run_nomogram.py | crossplatform_calibration_stats.csv, dca_summary.csv, nomogram_cox_results.csv |
| Results · Single-cell | 伪时间/NetITH_E/共表达公式化 | SI-N11, Table S25 | run_gse131907_validation_v3.py, run_scrnaseq_netith_validation.py, run_coexpr_formulation_validation.py | patient_netith.csv, coexpr_formulation_summary.json |
| Results · Spatial (case studies) | Visium/Xenium/OV 单切片 | SI-N12, Fig S12 | run_spatial_visium_netith.py, run_xenium_spatial_netith.py | spatial_visium_radial_profile.csv, spatial_xenium_netith.csv, spatial_visium_OV_netith.csv |
| Experimental procedures | 构造/统计/样本流 | SI-Methods, Table S2, Fig S14 | scripts/ (82 modules) | master_results.yaml, SHA256_MANIFEST.txt |

## Verification

- `scripts/verify_consistency.py`: 23 automated checks (master_results reproducibility, manuscript/SI/cover cross-numbers, figure-legend n vs source rows, manifest file existence) — all PASS on 2026-09-09 (round-4 gatekeeper batch).
- `results/master_results.yaml`: 33 result ids with sources.
- `results/submission/SHA256_MANIFEST.txt`: checksums for 106 submission outputs.
- Every figure has source data in `results/submission/source_data/` (31 files).