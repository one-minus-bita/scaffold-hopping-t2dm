# Supplementary File 3 (part): replication with the PyRx affinities of the earlier run

Status: not blind, unconfirmed. Moved here from the main text of the manuscript.

The first docking of the 103 compounds was done in PyRx 1.1 and the affinities were typed in by hand. No pose files were kept. The mean affinities of the two arms in that run had been seen before the analysis plan (`ANALYSIS_PLAN_LOCKED.md`) was fixed, so the comparisons below are not blind. They are two of six uncorrected secondary analyses (S1-S6).

## Calibration of the PyRx run against the earlier study (kcal/mol)

| Reference drug | Earlier study [11] | PyRx run (typed) | Vina 1.2.5 (this study) |
| --- | --- | --- | --- |
| Rosiglitazone | -6.9 | -8.2 | -7.36 |
| Pioglitazone | -8.5 | -8.6 | -8.04 |
| Troglitazone | -7.9 | -10.6 | -8.76 |

The PyRx run did not reproduce the earlier study's calibration (troglitazone -10.6 against -7.9).

## Secondary analyses that use the PyRx values

| Analysis | Similar | Control | Difference (95% CI) | p |
| --- | --- | --- | --- | --- |
| S4: PyRx typed affinity <= -8.2 | 24/50 (48%) | 13/50 (26%) | +0.22 (+0.04 to +0.40) | 0.038 |
| S5: hit in both pipelines (PyRx <= -8.2 and Vina <= -7.36) | 22/50 (44%) | 12/50 (24%) | +0.20 (+0.02 to +0.38) | 0.057 |

Continuous comparison (more negative is better): PyRx mean -7.94 (SD 1.10) for similar compounds and -7.59 (SD 1.03) for controls, difference -0.35, P(similar better) = 0.59, Mann-Whitney p = 0.113.

## Reading

The hit-rate difference at -8.2 was not reproduced by Vina 1.2.5 (primary analysis: 30/50 against 28/50, p = 0.84), the continuous PyRx comparison was not significant, and the PyRx run is not calibrated to the earlier study. We therefore treat S4 and S5 as unconfirmed.
