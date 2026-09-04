# GSE115978 (Jerby-Arnon et al. 2018, Cell) — Verified Data Sources

Paper: "A Cancer Cell Program Promotes T Cell Exclusion and Resistance to Checkpoint Blockade"
Cell 175(4):984-997.e24 (2018). PMID 30388455. DOI 10.1016/j.cell.2018.09.006.
GEO: GSE115978 (updated 2025-08-13 — processed matrices now on GEO). PMC: PMC6410377.

All URLs below were probed with curl (status/size verified) on 2025-08-24.

---

## 1. PRIMARY — Processed expression matrix + cell annotations (anonymous, no login)

GEO supplementary dir (was empty before; record updated 2025-08-13):
https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115978/suppl/

| File | HTTP | Size | Format / Content |
|---|---|---|---|
| `GSE115978_counts.csv.gz` | 200 | 51,508,919 B | gzipped CSV, **genes(23,686) x cells(7,186)** integer counts; row=gene symbol, col=cell name |
| `GSE115978_tpm.csv.gz` | 200 | 238,431,804 B | gzipped CSV, **genes(23,686) x cells(7,186)** TPM |
| `GSE115978_cell.annotations.csv.gz` | 200 | 101,286 B | per-cell: `cells, samples(MelXX), cell.types(Mal/T.CD8/T.CD4/B.cell/T.cell/Macrophage/?/CAF/Endo./NK), treatment.group(treatment.naive/post.treatment), Cohort(Tirosh/New), no.of.genes, no.of.reads` |

Direct URLs:
- https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115978/suppl/GSE115978_counts.csv.gz
- https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115978/suppl/GSE115978_tpm.csv.gz
- https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115978/suppl/GSE115978_cell.annotations.csv.gz

Read directly in Python/R: `pd.read_csv(url, index_col=0)` / `read.csv(gzfile(...), row.names=1)`. No dbGaP, no login.

## 2. ICI response (R/NR) + survival annotation tables

### 2a. Canonical published Table S1 (sample-keyed; matches GEO sample IDs)
Canonical PII (from DOI): S0092867418311784. File:
`https://ars.els-cdn.com/content/image/1-s2.0-S0092867418311784-mmc1.xlsx` — HTTP 200, 22,879 B.
Sheets:
- **TableS1A_scCohort**: discovery scRNA cohort, 32 samples. Columns: `Cohort | Sample | Patient | Age | Sex | Treatment | Treatment group | Lesion type | Site`.
  Treatment group = clinical annotation: `OR` (responder) / `Post-ICI (resistant)` (non-responder) / `Untreated`.
  Sample IDs (Mel53, Mel58, ..., Mel04.3, ..., Mel129PA, Mel129PB) = the same IDs in the GEO matrix/annotations ("samples" column). 16 "Tirosh et al. 2016" + 16 "Additional".
- **TableS1B_ValCo1**: Hugo 2016 cohort (bulk RNA-seq), per-sample therapy flags.
- **TableS1C_ValCo2**: 112-patient validation cohort — `Sample, Sex, RECIST, PFS (years), PFS (status, 1=event)`.

### 2b. Patient-level R/NR + survival (P#-keyed)
Alt-PII S0092867418313941 (also live on Elsevier CDN):
`https://ars.els-cdn.com/content/image/1-s2.0-S0092867418313941-mmc1.xlsx` — HTTP 200, 1,352,332 B.
Sheets:
- `Patient-scRNA data`: 32 patients P1–P35 (gaps P9/P32/P34): `Patient ID, Gender, Age, Therapy, Clinical response (R/NR/Resistance; RECIST R=CR,PR; NR=SD,PD), biopsy dates/sites, WES, Overall survival (days), Status (Alive=0; Dead=1), Mutations`.
- `Lesion-scRNAseq data`: per-lesion response (48 rows): `Patient, Sample name (Pre_P#/Post_P#), Response status`.
- Same-PII mmc3.xlsx = Fig3 cohort clinical (P36+); mmc5.xlsx = Fig5/6 validation-cohort clinical.

NOTE (caveat): P#-keyed table and Mel#-keyed Table S1A are two representations of the same discovery cohort; no published single sheet maps P#<->Mel#. For joining to the GEO matrix use Table S1A keyed on `Sample` (=Mel#). If OS/status from 2b is needed, resolve P#<->Mel# (e.g. via SCP109 metadata_all.txt below, or manual curation).

## 3. Broad Single Cell Portal — SCP109 (canonical portal; files exist, download gated)

Study: https://singlecell.broadinstitute.org/single_cell/study/SCP109/melanoma-immunotherapy-resistance (HTTP 200; redirects from portals.broadinstitute.org/...)
Study JSON (anonymous): https://singlecell.broadinstitute.org/single_cell/api/v1/site/studies/SCP109 (HTTP 200) lists files:

| File | Size | Type |
|---|---|---|
| `tumors_tpm.txt` | 238,323,871 B | Expression Matrix (same 7,186-cell tumor matrix as GEO TPM) |
| `metadata_all.txt` | 531,327 B | Metadata (per-cell; likely incl. sample/patient/response columns) |
| `ImmRes_Rfiles.zip` | 801,409,023 B | R workspace with Data dir (needed to run the paper's code) |
| `CDKexp.*_tpm.txt` (x3), `MouseCellLines_tpm.txt`, `coculture_tpm.txt` | 135–225 MB | cell-line/co-culture matrices (CDK4/6 experiments) |
| `tumors.mal_tsne_anno.txt` / non-mal tSNE | 90/382 KB | tSNE coordinates |

Download endpoints require sign-in (verified HTTP 401 anonymously; SCP source code: "You must be signed in to download data"). A free SCP/Google account suffices. Download URL pattern:
`https://singlecell.broadinstitute.org/single_cell/api/v1/site/studies/SCP109/download?filename=<file>`
(streaming uses an anonymous read-only token, but file download does not).

## 4. GitHub (code + derived results; no full matrix)

- https://github.com/livnatje/ImmuneResistance — official code repo (README points to SCP for data).
  - `Results/Predictors/*.rds` (e.g. `ValCoh2.prf.rds`, `public.ICB.prf.rds`) — per-patient resistance-program scores (useful for outcome replication).
  - `Results/Signatures/resistance.program.RData` — the resistance program gene set.
  - Raw files: https://raw.githubusercontent.com/livnatje/ImmuneResistance/master/Results/...
- BHKLAB ICB curation: https://github.com/BHKLAB-DataProcessing/ICB_Jerby_Arnon-dvc (DVC-tracked `ICB_Jerby_Arnon.rds`, 470 KB, clinical; remote not anonymous) and `-snakemake` pipeline (references S3 + canonical mmc1/mmc6 URLs). Not needed given GEO.

## 5. Checked and NOT available

| Candidate | Result |
|---|---|
| cell.com fulltext S0092-8674(18)31394-1 | HTTP 403 (Cloudflare); PII is NOT the DOI-canonical one — use DOI->S0092867418311784 |
| pySCENIC tutorial data | full-pipeline tutorial uses GSE60361 (mouse brain), not GSE115978 |
| scanpy tutorials | no GSE115978 |
| Hugging Face datasets API (search=GSE115978/melanoma) | 0 hits |
| Zenodo API (q=GSE115978 / jerby-arnon) | no record; unrelated hits only |
| cellxgene / CZI | no GSE115978 collection found |
| dbGaP raw reads | controlled access (unchanged) |
| TCF4 paper (Cell 2024; PMID 38181739; PII S0092-8674(23)01322-3) | supplements are its own cohort; does not re-host GSE115978 |

## 6. Recommended workflow

1. `GSE115978_counts.csv.gz` (or TPM) + `GSE115978_cell.annotations.csv.gz` from GEO -> build AnnData/Seurat (genes x cells, cell -> Mel# sample, cell type).
2. Join sample-level outcome via canonical `mmc1.xlsx` TableS1A (`Sample` <-> `Treatment group`: OR / Post-ICI (resistant) / Untreated).
3. For survival on the discovery cohort: `S0092867418313941-mmc1.xlsx` Patient-scRNA data (OS days, status) after resolving P#<->Mel#; for validation cohorts use TableS1B (Hugo) / TableS1C (ValCo2, RECIST+PFS) and `mmc6.xlsx` TableS6B (ValCo2 gene x sample TPM).
