# Focused-gene-set expression-MAD baseline (GDSC)

Reviewer R3 / item 4: like-for-like scalar baseline on the **same 239-gene focused
CollecTRI set** that defines NetITH (as opposed to the full-transcriptome MAD
reported in SI-N14). Per-sample MAD = median absolute deviation across the
focused genes expressed in GDSC; 286-drug Spearman associations with ln(IC50)
(n >= 30 cell lines per drug; BH FDR), computed by
`Rscript code/R/05_focused_mad_baseline.R` (seed 49; R re-implementation).

## Numbers

- Focused genes expressed in GDSC: **224** of 239
- Cell lines with focused-MAD + NetITH + IC50: **911**
- focused-MAD vs NetITH: Spearman **rho = 0.201** (p = 9.7e-11, n = 1013)
- Drugs tested: **286** (median rho = **0.274**; rho>0 in 270; **264 FDR<0.05**)
- NetITH reference on the same drugs: median rho = **0.232**; rho>0 in 286; **276 FDR<0.05** (raw BH)

## Interpretation

The focused-gene MAD is a scalar dispersion baseline on exactly the gene set
used by the network construction. Its drug associations are compared with
NetITH's on the same 286 GDSC compounds.

**Result (same 286 drugs, identical per-drug n):** focused-MAD median
rho = 0.274 (270/286 positive, 264 FDR<0.05) vs NetITH median rho = 0.232
(286/286 positive, 276 FDR<0.05). The raw correlation strength of the
scalar baseline is therefore comparable to (slightly above) NetITH's on
the same gene set, while NetITH retains higher directional consistency
and the topology-dependent increment shown by the degree-preserving null
model (SI-N14). The network construction adds interpretability and
directional consistency, not raw association strength, over dispersion
of the same focused genes.

Source tables: `results/control/focused_mad_baseline_drugs.csv`,
`results/control/focused_mad_baseline.json`.
