# Acceptance-direction calibration of the four-test protocol

Gold-standard panel (n=7): transfer-positive = proliferation (Ki-67 family, + direction)
and ER signature (− direction), both literature-established pCR determinants in
neoadjuvant breast cancer; transfer-negative = melanocyte lineage, hepatocyte lineage,
3 random 20-gene sets (seed 42). Arenas: GDSC 286-drug panel (Test 2), TCGA purity
(Test 3), GSE25066 pCR (Test 4). Test 1 (topology null) is not applicable to scalar
signatures and is documented as network-descriptor-only.

| Descriptor | T2 ρ (FDR) | T3 max|ρ| | T4 OR (p) | Score | Label |
|---|---|---|---|---|---|---|
| ER_signature | -0.002 (45 FDR) | 0.222 | 0.341 (0.0) | 2 | transfer-positive |
| hepatocyte | -0.077 (120 FDR) | 0.104 | 0.854 (0.2804) | 1 | transfer-negative |
| melanocyte | 0.159 (244 FDR) | 0.22 | 0.804 (0.1352) | 2 | transfer-negative |
| proliferation | -0.194 (256 FDR) | 0.396 | 2.865 (0.0) | 2 | transfer-positive |
| random_1 | -0.05 (46 FDR) | 0.427 | 0.746 (0.0519) | 0 | transfer-negative |
| random_2 | -0.268 (273 FDR) | 0.198 | 1.16 (0.3225) | 2 | transfer-negative |
| random_3 | -0.132 (228 FDR) | 0.223 | 0.792 (0.1191) | 2 | transfer-negative |

| Test | Sensitivity | Specificity |
|---|---|---|
| t2_pass | 0.5 | 0.4 |
| t3_pass | 0.5 | 0.2 |
| t4_pass | 1.0 | 1.0 |

Composite-score ROC AUC = 0.4 (n=2 positive /
5 negative).
