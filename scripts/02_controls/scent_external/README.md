# Published SCENT pipeline (external signaling-entropy comparator)

This directory runs the published SCENT signaling-entropy pipeline on the GDSC panel, as an
external comparator for the manuscript. SCENT is GPL-3 third-party code and is **not** vendored in
this repository; the script expects a local checkout.

Pinned source: https://github.com/aet21/SCENT, commit
`149687320240c34d5b4818e1d598730b1634e854` (SCENT v1.2, 2026-12-04).

```bash
curl -L https://codeload.github.com/aet21/SCENT/zip/149687320240c34d5b4818e1d598730b1634e854 \
  -o /tmp/SCENT.zip
unzip -q /tmp/SCENT.zip -d /tmp/          # extracts /tmp/SCENT-1496873...
SCENT_DIR=/tmp/SCENT-1496873... /opt/homebrew/bin/Rscript \
  scripts/02_controls/scent_external/02_scent_external_pipeline.R
/opt/anaconda3/bin/python scripts/02_controls/scent_external/01_analyze_scent_external.py
```

Outputs: `results/control/scent_sr_gdsc.csv`, `scent_sr_drugs.csv`,
`scent_external_pipeline.json`.

Result (2026-12-06): 1,013 GDSC lines, 7,744-gene HPRD maximal connected subnetwork; SR range
0.9029–0.9170; median drug rho=-0.263 (13/286 positive; 268/286 FDR<0.05); SR vs NetITH Spearman
-0.19. This external pipeline detects a strong association of opposite sign to NetITH on its own
PPI scaffold; the sign depends on the network scaffold. See SI-N20H.
