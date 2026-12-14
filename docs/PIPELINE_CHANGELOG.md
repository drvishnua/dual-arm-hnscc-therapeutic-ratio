# Pipeline Evolution & Audit Remediation Changelog

## v1.0 — Pilot Screen (`04_trial_check_and_matrix.py`)
- **Scope:** 5 diverse approved Arm A sensitizers (`SILTUXIMAB`, `MOBOCERTINIB`, `CAPIVASERTIB`, `ETHOXZOLAMIDE`, `NITROGLYCERIN`) × 8 Arm B oral mucositis protectors = **40 pairs**.
- **Scoring:** Unweighted 85-point pilot ranking (`outputs/pilot_therapeutic_ratio_matrix.csv`).
- **Known Gaps:** Included withdrawn `MOBOCERTINIB`; lacked DepMap PRISM viability verification, HPV-stratified survival, and PK/DDI auditing.

## v2.0 — Manuscript Expansion (`07_ddi_and_ctri.py`, `08_score_and_plot.py`, `09_tighten_depmap_and_score.py` v2)
- **Scope:** Excluded withdrawn `MOBOCERTINIB`; expanded to 6 active approved sensitizers (`AFATINIB`, `CETUXIMAB`, `SILTUXIMAB`, `CAPIVASERTIB`, `ETHOXZOLAMIDE`, `NITROGLYCERIN`) × 8 Arm B protectors = **48 pairs**.
- **Additions:** Added HPV-stratified TCGA-HNSC survival (`05_hpv_stratified_tcga.py`), DepMap PRISM HNSCC viability (`n = 28` cell lines), CYP450/P-gp DDI screen, and tightened 100-point scoring (`outputs/final_scored_matrix_v2.csv`) to eliminate 100/100 ceiling saturation.

## v3.0 — Phase 1 Audit Remediation (Current)
- **Citation Guard (`11_resolve_citations.py`):** Added guard preventing overwrite of `outputs/references.bib` when zero `[CITE: ...]` tags remain.
- **Full Raw Shape Audit (`00_inspect_raw.py`):** Replaced 5-row preview with full row/column counts in `processed/column_shapes_summary.md`.
- **Arm A Statistical Rigor (`01_arm_a_targets.py`, `05_hpv_stratified_tcga.py`):** Added Benjamini–Hochberg FDR (`q`-values) across all 23 genes, continuous-expression Cox models, proportional-hazards diagnostics, and HPV-missingness sensitivity (`processed/hpv_missingness_sensitivity.csv`).
- **Frozen API Snapshots & CTRI Transparency (`02_arm_a_drugs.py`, `07_ddi_and_ctri.py`):** Saved timestamped DGIdb 5.0 and ClinicalTrials.gov v2 JSON snapshots to `raw/api_snapshots/`, exported study-level `processed/trial_adjudication_ctgov.csv`, added `DDI_Evidence_Source`, and replaced hard-coded CTRI zeros with `CTRI_Programmatic_Query = "NOT_PERFORMED"`.
- **Arm B Regulatory & Unscreened PRISM Calibration (`09_tighten_depmap_and_score.py`):** Reclassified `Amifostine` (`REGULATORY_CONTRAINDICATED_DEF_RT`, 0/25) and `Palifermin` (`REGULATORY_OFFLABEL_HIGH_RISK`, 0/25); penalized unscreened PRISM agents (`Avasopasem`, `BMX-001` -> `PASS_UNSCREENED_PRISM`, 15/25); flagged `Melatonin` (`CAUTION_ANTIOXIDANT_ROS`, 12/25); replaced raw trial counts with Clinical Evidence Quality Tiers; renamed score to `Exploratory_Prioritization_Index` (`outputs/final_scored_matrix_v3.csv`).
- **Sensitivity Analyses (`09b_sensitivity_analysis.py`):** Added ±25% Monte Carlo weight perturbation (1,000 draws), Leave-One-Domain-Out (LODO), and PRISM threshold sensitivity (`+0.10`, `+0.20`, `+0.30`).
