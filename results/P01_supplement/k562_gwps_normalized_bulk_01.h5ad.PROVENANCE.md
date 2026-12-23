# K562_gwps_normalized_bulk_01.h5ad — provenance

- Original source: Replogle et al., Cell 2022, figshare DOI 10.6084/m9.figshare.20029387,
  file id 35773217, `K562_gwps_normalized_bulk_01.h5ad` (374,587,922 bytes).
- Retrieval route: figshare direct + proxies return HTTP 403 from this host (blocked);
  obtained instead from Zenodo mirror record 14237197 (`source_data.zip`, 3.83 GB),
  member `source_data/processed_data/K562_gwps_normalized_bulk_01.h5ad`
  (central-directory offset 1,687,724,689, compressed 346,155,605 bytes, deflate).
  Downloaded 2026-12-06 via parallel HTTP Range requests through proxy 127.0.0.1:10812.
- Integrity: CRC32 of extracted file = 0x50b55c72, identical to CRC32 stored in the
  zip central directory entry. Size matches the figshare-declared 374,587,922 bytes.
- Content: 11,258 guide-level pseudobulk rows x 8,248 genes (float32, no layers).
  obs: UMI_count_unfiltered, num_cells_unfiltered/filtered, control_expr, fold_expr,
  pct_expr, leverage/energy/AD/MW QC stats, z_gemgroup_UMI, mitopercent, TE_ratio, cnv_score_z.
  var: gene_name, mean, std, cv, in_matrix, gini, clean_mean, clean_std, clean_cv.
- Key knockdown-efficiency check (vs non-targeting control):
  JUN guide (4266_JUN_P1P2) fold_expr = 0.2257 (77% KD)
  JUNB (4264_JUNB_P1P2) fold_expr = 0.1060 (89% KD)
  JUND (4265_JUND_P1P2) fold_expr = 0.5320 (47% KD)
  FOS P1 (3140_FOS_P1) fold_expr = 0.0 (100% KD); FOS P2 = 1.4193
  FOSL1 = 0.2672; FOSL2 = 0.0
- JUN expression column in JUN guide row = -0.233 (all-guide mean 0.0458, sd 0.157):
  consistent with effective JUN knockdown, resolving the HF-mirror limitation where
  JUN expression was invariant.
