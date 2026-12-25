# PPARG re-screen: analysis plan, fixed before the arm key was opened
Written: 2026-11-30 13:10 UTC. Key (arm labels) not opened at this point.

Data. Primary: AutoDock Vina 1.2.5, receptor 3U9Q chain A (user's PDBQT), box from conf.txt, exhaustiveness 8, seed 42, best pose (MODEL 1). Replication: affinities typed by the user from PyRx 1.1 (single run).
Threshold. Affinity of the re-docked rosiglitazone (RS021) in the same pipeline.
Primary endpoint. Hit = affinity <= threshold, any site. Fisher exact test, similarity vs control, plus bootstrap 95% CI of the difference in hit rate (5000 resamples, seed 42). Unpaired, because the key carries no pair index.
Secondary (descriptive, no multiplicity correction): (S1) hit AND in-site; (S2) affinity <= -6.9 (Sci Rep value); (S3) affinity <= re-docked reference rosiglitazone (REF_rosi); (S4) same as primary using the PyRx values with the PyRx RS021 value as threshold; (S5) hit in both pipelines; (S6) Mann-Whitney on continuous affinity.
In-site rule (fixed from the three reference poses only): at least 50% of a pose's contact residues (heavy atoms within 4.5 A of MODEL 1) belong to the union of contact residues of the three PyRx reference poses (pioglitazone, rosiglitazone, troglitazone). This is NOT the paper's pocket B.
Reporting. Calibration (re-docked drugs vs the Sci Rep values) is reported as a limitation. Result is framed as a negative-control case study.
