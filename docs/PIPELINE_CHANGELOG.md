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

## v4.1 — Model-Matched PH, Subsite HPV, Arm-Level CT.gov & Recomputed Sensitivity (Current)
- **Model-Matched Survival & PH (`01_arm_a_targets.py`):** Added separate Cox + Schoenfeld PH diagnostics for all four models (`os_med`, `os_cont`, `pfi_med`, `pfi_cont`) with 23-gene BH-FDR (`processed/arm_a_validated_targets_v41.csv`).
- **Subsite-Stratified 8-Category HPV & Multivariable Missingness (`05_hpv_stratified_tcga.py`):** Added Oropharyngeal (`n = 79`) vs Non-Oropharyngeal (`n = 441`) subsite parsing, 8-category dual/single/discordant HPV classification (`processed/hpv_subsite_concordance_v41.csv`), and multivariable Cox OS adjustment (`processed/hpv_missingness_multivariable_v41.csv`).
- **100% Offline Replay & Unified Registry (`config/arm_a_b_regulatory_registry_v41.json`, `02`, `03`, `06`):** Separated 5 active US-marketed Arm A compounds (`40` primary pairs) from discontinued `ETHOXZOLAMIDE` (`48`-pair historical extension); added `--offline` replay to `03_arm_b_filter.py` (`dgidb_arm_b_protectors_*.json`); eliminated hardcoded seed lists in `06_expand_arm_b_depmap.py`.
- **Arm-Level CT.gov Adjudication & Pairwise DDI (`07_ddi_and_ctri.py`):** Adjudicated `290` CT.gov records (`286` unique NCTs) at the `armGroups` level (`processed/arm_b_ctgov_summary_v41.csv`, `processed/trial_adjudication_ctgov_v41.csv`) and generated DailyMed-backed pairwise DDI assessments (`processed/ddi_pairwise_v41.csv`).
- **Non-Redundant Scoring & Recomputed Sensitivity (`09`, `09b`):** Factored `compute_v41_scores()` so `09b_sensitivity_analysis.py` genuinely recomputes Monte Carlo (`rho = 0.9928`), LODO (`0.9111–0.9878`), binary/tiered PRISM (`0.9811–1.0000`), categorical/DDI (`0.9698–0.9939`), and 48-pair historical-extension (`top5 = 0.800`) sensitivities (`processed/sensitivity_suite_v41.csv`).

## v4.2 — Negation-Aware ROS, Subsite ASCO/CAP HPV, Manual CT.gov & Exact .5 Scoring (Current)
- **Canonical v4.2 Registry & Manual CT.gov Configs (`config/arm_a_b_regulatory_registry_v42.json`, `config/manual_trial_adjudication_v42.json`):** Separated approved indications, cross-jurisdictional approvals, pan-target caveats, `<10%` benzydamine absorption (`Baldock1991`), and `NCT06532279` nitrate exclusion.
- **ROS Regex Fix & Integrity Assertions (`02`, `03`, `06`, `09`):** Fixed negation-aware ROS regex so `pentoxifylline` clears `CAUTION_ANTIOXIDANT_ROS`; added `--offline` snapshot query-compatibility assertions and `03`-to-`42.json` integrity assertions.
- **ASCO/CAP Subsite HPV (`05_hpv_stratified_tcga.py`):** Separated non-oropharyngeal `p16`-only (`n = 17`) from direct `ISH`-verified (`n = 60`) and oropharyngeal (`n = 42`) cohorts (`processed/hpv_subsite_ascocap_v42.csv`).
- **CT.gov Multi-Stage Adjudication & 5-Tier DDI (`07_ddi_and_ctri.py`):** Excluded oesophageal (`NCT04839471`, `NCT01034189`, `NCT04229459`) and post-CRT maintenance (`NCT01427478`, `NCT01345669`, `NCT01824823`) trials; captured `NCT02397486` via manual linkage to `Sayed2019`; assigned `0.0/10` to unstudied DDI pairs and flagged `NITROGLYCERIN + BMX-001` as `Protocol_Specific_Exclusion`.
- **Exact `.5` Scoring & Evidence-Assumption Sensitivities (`09`, `09b`):** Retained exact `.5` precision (`13.0–90.0` primary, `79.5` historical `ETHOXZOLAMIDE + Benzydamine`) and added `E1–E6` evidence-assumption perturbations (`processed/sensitivity_suite_v42.csv`).
