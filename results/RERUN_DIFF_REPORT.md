# Rerun Diff Report (eigvalsh symmetrization fix, 2026-08-16)

> 全部 bulk/单细胞 NetITH 重算（A = A + Aᵀ 对称化修复）。旧 = results_backup_pre_rerun/，新 = results/。

| **GDSC NetITH** | n=1013 med=4.535 [2.543,9.478] | n=1013 med=5.699 [5.046,6.725] |
| **TCGA NetITH** | n=11069 med=2.543 [0.667,3.562] | n=11069 med=2.962 [1.705,3.625] |
| **GDSC 286-drug ρ** | n=286 pos=286 neg=0 FDR<0.05=118 med_rho=0.1288 | n=286 pos=286 neg=0 FDR<0.05=247 med_rho=0.2317 |
| **26-cancer survival meta** | FE HR=0.869 p=0.0090 | RE HR=0.886 [0.74-1.06] p=0.1865 | I²=58.7% better=14/26 | FE HR=0.852 p=0.0229 | RE HR=0.827 [0.65-1.05] p=0.1209 | I²=60.0% better=14/26 |
| **GSE25066 pCR** | OR=1.278 [0.946-1.726] p=0.1100 tertile=[] | OR=1.271 [0.931-1.736] p=0.1309 tertile=[] |
| **TMB-NetITH orthogonality** | shape=(8655, 44) | shape=(8655, 44) |
| **Cross-platform calibration** | shape=(3, 15) | shape=(3, 15) |
| **Co-expression formulation (SI-M2)** | {"n_patients": 113, "rho_coexpr_vs_netith_e": 0.2990135737574024, "p_coexpr_vs_netith_e": 0.0012946944359546817, "rho_coexpr_vs_mean_vn": 0.12823541153769383, " | {"n_patients": 113, "rho_coexpr_vs_netith_e": 0.2990135737574024, "p_coexpr_vs_netith_e": 0.0012946944359546817, "rho_coexpr_vs_mean_vn": 0.12823541153769383, " |
| **NER-5 DrugComb validation** | shape=(154, 5) | shape=(154, 5) |

## Notes
- 旧数字基于非对称 L 的 eigvalsh（下三角残缺谱）；新数字基于对称化 A+Aᵀ 后的无向 Laplacian。
- GDSC/TCGA 排序保持（Spearman 0.66/0.77），单细胞 0.98；绝对值和效应量变化。
- 26 癌 meta：方向 14/26 保护保持；BRCA/OV/PAAD 转为高风险需重新表述。
- 空间 Visium/Xenium（W=AAᵀ）与共表达公式化（W=AAᵀ）不受影响，未重算。