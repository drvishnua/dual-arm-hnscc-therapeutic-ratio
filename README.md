# Dual-Arm Therapeutic Ratio Drug Screen in HNSCC

A reproducible computational prioritization pipeline coupling **Arm A (tumor radiosensitization)** with **Arm B (normal-tissue oral mucositis protection)** in head and neck squamous cell carcinoma (HNSCC).

## Pipeline Overview

| Script | Stage | Key Output(s) |
|---|---|---|
| `scripts/00_inspect_raw.py` | Raw data schema inspection | Terminal preview |
| `scripts/01_arm_a_targets.py` | TCGA-HNSC bulk differential expression & OS/PFI survival validation ($n=520$ tumor, $n=44$ normal) | `processed/arm_a_validated_targets.csv` |
| `scripts/02_arm_a_drugs.py` | DGIdb 5.0 inhibitory drug–gene mapping | `processed/arm_a_sensitizer_drugs.csv` |
| `scripts/03_arm_b_filter.py` | Initial Arm B anti-tumor-shielding filter (RadBioNet + DGIdb + ROS guardrails) | `processed/arm_b_protectors_vetted.csv`, `processed/arm_b_protectors_excluded_log.csv` |
| `scripts/04_trial_check_and_matrix.py` | Pilot ClinicalTrials.gov v2 gap check ($5 \times 8$ matrix) | `outputs/pilot_therapeutic_ratio_matrix.csv` |
| `scripts/05_hpv_stratified_tcga.py` | HPV-stratified TCGA-HNSC survival ($n=80$ HPV-negative, $n=41$ HPV-positive) | `processed/arm_a_hpv_stratified.csv` |
| `scripts/06_expand_arm_b_depmap.py` | Arm B Tier 1/Tier 2 expansion & DepMap check | `processed/arm_b_expanded_vetted.csv` |
| `scripts/07_ddi_and_ctri.py` | Regulatory audit (excluding withdrawn mobocertinib), PK/CYP450 DDI screen & CTRI check ($6 \times 8$ matrix) | `outputs/manuscript_therapeutic_ratio_matrix.csv` |
| `scripts/08_score_and_plot.py` | Initial 0–100 composite score & heatmap | `outputs/final_scored_matrix.csv`, `outputs/fig1_therapeutic_ratio_heatmap.png` |
| `scripts/09_tighten_depmap_and_score.py` | DepMap PRISM HNSCC viability screen ($n=28$ lines) + tightened 0–100 score & Heatmap v2 | `outputs/final_scored_matrix_v2.csv`, `outputs/fig1_therapeutic_ratio_heatmap_v2.png` |
| `scripts/10_plot_fig2_validation.py` | Dual-arm validation Figure 2 (Arm A OS forest plot + Arm B PRISM boxplots) | `processed/fig2a_arm_a_forest_data.csv`, `outputs/fig2_dual_arm_validation.png` |
| `scripts/11_resolve_citations.py` | Automated PubMed E-utilities + Crossref BibTeX citation resolver | `outputs/references.bib`, `processed/citation_resolution_map.csv` |

## Raw Data Sources (Download Separately)

Large raw files are excluded in `.gitignore`. Place the following free public datasets in `raw/` before running:

1. **RadBioNet** (`radbionet_hnscc_radioresistance.csv`, `radbionet_mucositis.csv`, `radbionet_protectors.csv`) — included in `raw/`.
2. **TCGA-HNSC (UCSC Xena)**: `HiSeqV2.gz`, `HNSC_survival.txt`, `HNSC_clinicalMatrix.tsv` from [UCSC Xena TCGA-HNSC](https://xenabrowser.net/datapages/?cohort=TCGA%20Head%20and%20Neck%20Cancer%20(HNSC)).
3. **DepMap PRISM Repurposing Primary Screen**: `Model.csv`, `PortalCompounds.csv`, `primary-screen-replicate-collapsed-logfold-change.csv` from [DepMap Portal](https://depmap.org/portal/download/all/).

## Reproduction

```bash
python -m venv .venv
source .venv/bin/activate  # On Windows: .venv\Scripts\activate
pip install -r requirements.txt

python scripts/01_arm_a_targets.py
python scripts/02_arm_a_drugs.py
python scripts/03_arm_b_filter.py
python scripts/04_trial_check_and_matrix.py
python scripts/05_hpv_stratified_tcga.py
python scripts/06_expand_arm_b_depmap.py
python scripts/07_ddi_and_ctri.py
python scripts/09_tighten_depmap_and_score.py
python scripts/10_plot_fig2_validation.py
python scripts/11_resolve_citations.py
```

To render the manuscript (`outputs/manuscript_draft.qmd`) to Word (`.docx`) using Quarto:

```bash
quarto render outputs/manuscript_draft.qmd --to docx
```
