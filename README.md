# Dual-Arm HNSCC Therapeutic Ratio Screen (v4.8)

A reproducible, offline-replayable computational prioritisation pipeline pairing candidate head and neck squamous cell carcinoma (HNSCC) radiosensitisation targets (Arm A) with oral mucositis mitigators (Arm B) across separated protector-level and pair-level Risk Gates and a five-component `0.0–80.0` Exploratory Prioritisation Index (nominal unadjusted OS = `0.0` default; differentiated PRISM `10/6/0`; investigator-defined Arm B evidence-priority weights `0–20`; complete 14-value official ClinicalTrials.gov `overallStatus` / 16 mutually exclusive literal `Registry_Status_Category` taxonomy with decoupled `Eligibility_Exclusion_Reason`, explicit universal-RT backbone verification, automated `pytest` verification, and `.gitattributes` LF portability).

## Complete Offline-Replayable v4.8 Pipeline & Rendering

Once raw datasets, frozen API snapshots (`raw/api_snapshots/`), and locked dependencies (`requirements-lock.txt`) are present, the entire pipeline replays offline:

```bash
python -m venv .venv
.venv\Scripts\activate  # Linux/macOS: source .venv/bin/activate
pip install -r requirements-lock.txt  # or pip install -r requirements.txt

python scripts/00_inspect_raw.py
python scripts/01_arm_a_targets.py
python scripts/02_arm_a_drugs.py --offline
python scripts/03_arm_b_filter.py --offline
python scripts/05_hpv_stratified_tcga.py
python scripts/06_expand_arm_b_depmap.py
python scripts/07_ddi_and_ctri.py --offline
python scripts/09_tighten_depmap_and_score.py
python scripts/09b_sensitivity_analysis.py
python -m pytest -v tests/test_v48_pipeline_integrity.py
python scripts/10k_plot_v48_figures.py
python scripts/11_resolve_citations.py --verify-only
quarto render outputs/manuscript_blinded_v48.qmd --to docx
quarto render outputs/title_page_v48.qmd --to docx
python scripts/12_format_docx_tables.py
```

*(Pass `--refresh` on `07_ddi_and_ctri.py` or omit `--offline` on `02_arm_a_drugs.py` / `03_arm_b_filter.py` to refresh frozen JSON snapshots in `raw/api_snapshots/`. Legacy scripts are archived in `scripts/legacy/`. `10k_plot_v48_figures.py` generates Figures 1–3: `outputs/fig1_scoring_framework_v48.png`, `outputs/fig2_exploratory_prioritization_heatmap_v48.png`, and `outputs/fig3_exploratory_evidence_summary_v48.png`.)*

## Raw Datasets & Exact Download Sources

Large raw data files are excluded from Git via `.gitignore` (SHA-256 checksums for tracked and local artifacts are recorded in `docs/DATA_PROVENANCE_MANIFEST.json`):

| Expected Path in `raw/` | Dataset / Release Identifier | Direct Source / File URL |
| --- | --- | --- |
| `radbionet_hnscc_radioresistance.csv`, `radbionet_mucositis.csv`, `radbionet_protectors.csv` | RadBioNet Curated Radiobiology Database (Wu et al. 2025, `10.1016/j.ctrv.2025.102883`) | https://radbionet.org/ |
| `HiSeqV2.gz` | UCSC Xena TCGA-HNSC IlluminaHiSeq pancan-normalized RNA-seq (`TCGA.HNSC.sampleMap/HiSeqV2`) | https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.HNSC.sampleMap%2FHiSeqV2.gz |
| `HNSC_survival.txt` | UCSC Xena TCGA-HNSC Curated Survival Data (`survival/HNSC_survival.txt`) | https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/survival%2FHNSC_survival.txt |
| `HNSC_clinicalMatrix.tsv` | UCSC Xena TCGA-HNSC Clinical Matrix (`TCGA.HNSC.sampleMap/HNSC_clinicalMatrix`) | https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.HNSC.sampleMap%2FHNSC_clinicalMatrix |
| `Model.csv`, `PortalCompounds.csv`, `primary-screen-replicate-collapsed-logfold-change.csv` | DepMap PRISM Repurposing Primary Screen (`19Q4`, 2.5 µM, 5-day assay; Corsello et al. 2020) | https://depmap.org/portal/download/all/ (select PRISM Repurposing 19Q4 + DepMap Public Model.csv) |
| `raw/api_snapshots/dgidb_arm_a_genes_*.json`, `dgidb_arm_b_protectors_*.json` | DGIdb 5.0 GraphQL API (frozen offline snapshots) | https://dgidb.org/api/graphql |
| `raw/api_snapshots/ctgov_v2_synonym_full_*.json` | ClinicalTrials.gov REST API v2 (frozen synonym-expanded paginated snapshot) | https://clinicaltrials.gov/api/v2/studies |

- **Quarto CLI:** `1.11.9` (external dependency for rendering `.qmd` manuscripts to `.docx`/`.pdf`).

## Documentation

- Pipeline evolution and v1–v4.8 audit remediation history: `docs/PIPELINE_CHANGELOG.md`
- Canonical regulatory, evidence-priority weights, PK/DDI, US-FDA-strict availability, CT.gov synonyms & Risk-Gate registry: `config/arm_a_b_regulatory_registry_v48.json`
- Binding manual clinical-trial adjudication log: `config/manual_trial_adjudication_v48.json`
- Automated pipeline integrity & status taxonomy test suite: `tests/test_v48_pipeline_integrity.py`
- Data provenance & SHA-256 manifest: `docs/DATA_PROVENANCE_MANIFEST.json`
