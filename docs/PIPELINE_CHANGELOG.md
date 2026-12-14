# Pipeline Evolution & Audit Remediation Changelog

## v1.0 — Pilot Screen (`scripts/legacy/04_trial_check_and_matrix.py`)
- **Scope:** 5 diverse approved Arm A sensitizers (`SILTUXIMAB`, `MOBOCERTINIB`, `CAPIVASERTIB`, `ETHOXZOLAMIDE`, `NITROGLYCERIN`) × 8 Arm B oral mucositis protectors = **40 pairs**.
- **Scoring:** Unweighted 85-point pilot ranking (`outputs/pilot_therapeutic_ratio_matrix.csv`).
- **Known Gaps:** Included withdrawn `MOBOCERTINIB`; lacked DepMap PRISM viability verification, HPV-stratified survival, and PK/DDI auditing.

## v2.0 — Manuscript Expansion (`07_ddi_and_ctri.py`, `scripts/legacy/08_score_and_plot.py`, `09_tighten_depmap_and_score.py` v2)
- **Scope:** Excluded withdrawn `MOBOCERTINIB`; expanded to 6 active approved sensitizers (`AFATINIB`, `CETUXIMAB`, `SILTUXIMAB`, `CAPIVASERTIB`, `ETHOXZOLAMIDE`, `NITROGLYCERIN`) × 8 Arm B protectors = **48 pairs**.
- **Additions:** Added HPV-stratified TCGA-HNSC survival, DepMap PRISM HNSCC viability (`n = 28` cell lines), CYP450/P-gp DDI screen, and tightened 100-point scoring (`outputs/final_scored_matrix_v2.csv`).

## v3.0 — Phase 1 & 2 Audit Remediation
- Added citation overwrite guard (`11_resolve_citations.py`), full raw shape audit (`00_inspect_raw.py`), BH-FDR across 23 genes, continuous Cox + PH diagnostics, HPV-missingness sensitivity (`n = 121` vs `n = 398`), initial frozen API snapshots, regulatory reclassification (`Amifostine` 0/25, `Palifermin` 0/25, `Avasopasem`/`BMX-001` 15/25, `Melatonin` 12/25), and `outputs/final_scored_matrix_v3.csv`.

## v4.0 — Part A Deep Statistical, Registry & Scoring Remediation (Current)
- **Paired TCGA Reanalysis (`01_arm_a_targets.py`):** Separated `n = 43` matched-pair tumors/normals (two-sided Wilcoxon signed-rank + BH-FDR) from `n = 477` unmatched tumors vs `n = 44` normals; added explicit PH-violation flags (`os_ph_violated`, `pfi_ph_violated`).
- **HPV Concordance (`05_hpv_stratified_tcga.py`):** Replaced OR-rule with `Concordant_HPV_Positive`, `Concordant_HPV_Negative`, and `Discordant_p16_ISH` (`n = 3` p16+/ISH−), exporting `processed/hpv_concordance_sensitivity_v4.csv`.
- **Full Paginated CT.gov v2 & `--offline` Replay (`02_arm_a_drugs.py`, `07_ddi_and_ctri.py`):** Followed `nextPageToken` (`pageSize=100`) to retrieve all records (`ctgov_v2_full_<ts>.json`), adjudicated HNSCC + RT + both active drugs (`processed/trial_adjudication_ctgov_v4.csv`, rejecting false positive `NCT02630004`), and replaced generic DDI text with 5 structured DDI columns.
- **Canonical Registry & v4 Scoring (`config/arm_a_b_regulatory_registry_v4.json`, `03 -> 06 -> 09`):** Unified Arm B chain, separated PRISM viability (`10 pts`, `0 pts` for unscreened) from safety gating (`20 pts`), removed trial-novelty and unverified LMIC points, and replaced them with verifiable regulatory availability & formulation feasibility (`15 pts`).
- **Expanded Sensitivity Suite (`09b_sensitivity_analysis.py`):** Added 2D PRISM threshold grid and 4 categorical/missing-data perturbation scenarios (`processed/sensitivity_suite_v4.csv`).
- **Provenance & Legacy Archiving:** Added `docs/DATA_PROVENANCE_MANIFEST.json` (SHA-256 checksums) and archived legacy scripts (`04`, `08`, `10`) into `scripts/legacy/`.
