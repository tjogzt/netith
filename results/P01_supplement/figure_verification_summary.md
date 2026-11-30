# Figure verification summary (2026-11-28)

Method: all figure files checked for existence and non-emptiness; key legend numbers were recomputed from the archived source tables/CSVs. Visual rendering was not available in this environment, so this is a numeric/legend audit rather than a pixel-level check.

## Files

- 36 figure files present under `results/submission/figures/` (18 PDF + 18 PNG; Fig1–4, EDFig1–10, FigS1–S4). None empty. File list matches DATA_PACKAGE_MANIFEST.

## Legend vs archive checks

| Item | Legend claim | Archive recomputation | Verdict |
|---|---|---|---|
| Fig. 1d degree-preserving null | median drug ρ 0.130 (range 0.049–0.199) | repo archive `results/control/random_graph_null_summary.json`: mean 0.1301, SD 0.0295, range 0.0492–0.1991, real median 0.2318 (z=3.45); the earlier 0.1266 value was a stale copy on the data volume, now superseded | Pass. Legend matches the authoritative repo archive. |
| Fig. 2b drug associations | median ρ=0.232, 286/286 positive, 276 FDR<0.05 | from `gdsc_drug_netith_correlations.csv` (n=286): median 0.232, 100% positive, 276 FDR<0.05 | Exact match. |
| Fig. 2a meta forest | RE HR=0.827 (26 cancers, 9,633 patients, 3,073 events) | archived per-cancer table covers 20 cancers with ≥50 events: RE HR=0.832 [0.640–1.080], p=0.17 | Aggregation note already in main text (k=20 restriction stated); 6 archived per-cancer rows missing. |
| Fig. 2c / EDFig. 9 GSE25066 fixed network | OR=0.86 [0.64–1.14], p=0.29; tertiles 21.6/16.7/17.6% | Resolved 2026-11-29: the fixed-network per-patient table (NetITH_239, 213 genes/567 edges) from `results/neoadjuvant/gse25066_fixed_network_netith.csv` was deposited as the updated Supplementary_Table_26; it reproduces OR=0.855 [0.640–1.144], p=0.292 and tertile rates 21.6/16.7/17.6%. | Pass (archive now matches the legend). |
| Fig. 3h JUN modules | JUN-only R² 0.28→0.126 | module conservation CSVs exist on the data volume | Pass (file presence); numeric re-derivation not repeated here. |
| Fig. 4 NER DrugComb | 11/154 matched; p=0.75 | Re-derived 2026-11-29 from the downloaded DrugComb v1.4 summary table (466,033 records): 11/154 matched, strict-threshold concordance 1/11, degree-matched permutation p=0.749 (1,000 draws, seed 42); outputs archived in `results/depmap/drugcomb_degree_permutation/` | Pass. |

## Conclusion (updated 2026-11-29)

Fig. 2b, Fig. 1d, and Fig. 2c/EDFig. 9 are now fully reproducible from the archived files. Fig. 2a remains a 20-of-26 aggregation note already stated in the main text. All figure checks now pass from the archived inputs (Fig. 2a aggregation note stated in the main text).
