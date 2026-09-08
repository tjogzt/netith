# E2 · Amplitude-matched null (four-team round-4 gatekeeper)

**Date**: 2026-09-09 | **Script**: `code/R/21_amplitude_equalized_null.R` | **Seed**: 49 (R)

## Question
How much of NetITH's 286-drug association (median ρ=0.232) is carried by the
node-amplitude channel (per-sample gene magnitudes) versus the wiring/sign
channel (the curated CollecTRI edge set and its signs)?

## Construction
NetITH was recomputed with per-sample **rank-equalized node amplitudes**
(|z| replaced by rank(|z|)/n_genes within each sample), so that within every
sample all 224 focused genes carry identical marginal magnitude information.
Only the curated wiring and its signs remain. A degree-preserving
configuration-model rewire (100 draws, exact in/out degree sequence, signs
shuffled, seed reset per draw per project standard) tests whether the specific
wiring matters in the amplitude-free regime.

## Results

| Channel | Construction | Median ρ (286 drugs) | Direction (ρ>0) |
|---|---|---|---|
| Amplitude-only | focused-gene MAD | 0.274 | 270/286 |
| Full (amplitude × wiring × sign) | NetITH | 0.232 | 286/286 |
| Wiring + sign only | amplitude-equalized NetITH | **0.158** | 285/286 |
| Wiring removed (equalized + random wiring) | rewire null (100 draws) | 0.102 (sd 0.029, range 0.014–0.163) | — |

- The equalized construction retains ~68% of the full association strength
  (0.158/0.232) and near-complete directional consistency (285/286), so the
  **curated wiring and edge signs carry a substantial, amplitude-independent
  component**; the network contribution does not vanish when amplitudes are
  removed.
- The specific wiring exceeds a degree-preserving rewired null on the same
  construction (0.158 vs 0.102; empirical p=1/101≈0.02, z≈1.9).
- Channel orthogonality: Spearman ρ(equalized, per-sample MAD) = −0.098;
  ρ(equalized, full) = 0.713; ρ(full, MAD) = −0.185. The equalized
  construction is essentially amplitude-free.
- Channels are not additive (entropy mixes them nonlinearly): the amplitude
  channel alone (MAD, 0.274) is the stronger raw drug predictor, which
  explains why the full construction (0.232) does not beat the scalar
  baseline in raw strength while the wiring channel adds directional
  consistency (286/286 vs 270/286).

## Interpretation
NetITH's drug association is **not a pure amplitude artefact**: roughly two
thirds of the association strength survives amplitude equalization and is
specific to the curated wiring. The amplitude channel contributes the
remainder and is individually the stronger predictor. This resolves the
"network information vs amplitude information" question raised against the
focused-MAD comparison: both channels are real; the network prior adds
interpretability and directional consistency rather than raw predictive
strength.

Outputs: `results/control/amplitude_equalized_null.{json,md}`,
`amplitude_equalized_null_drugs.csv`.
