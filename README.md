# Dual-Arm HNSCC Therapeutic Ratio Screen (v4.4)

A reproducible, 100% offline-replayable computational prioritisation pipeline pairing candidate head and neck squamous cell carcinoma (HNSCC) radiosensitisation targets (Arm A) with oral mucositis mitigators (Arm B) across a separated three-tier categorical Risk Gate and a five-component `0.0–80.0` Exploratory Prioritisation Index.

## Complete Offline-Replayable v4.4 Pipeline & Rendering

```bash
python -m venv .venv
.venv\Scripts\activate  # Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt

python scripts/00_inspect_raw.py
python scripts/01_arm_a_targets.py
python scripts/02_arm_a_drugs.py --offline
python scripts/03_arm_b_filter.py --offline
python scripts/05_hpv_stratified_tcga.py
python scripts/06_expand_arm_b_depmap.py
python scripts/07_ddi_and_ctri.py --offline
python scripts/09_tighten_depmap_and_score.py
python scripts/09b_sensitivity_analysis.py
python scripts/10g_plot_v44_figures.py
python scripts/11_resolve_citations.py --verify-only
quarto render outputs/manuscript_blinded_v44.qmd --to docx
quarto render outputs/title_page_v44.qmd --to docx
python scripts/12_format_docx_tables.py
```

*(Pass `--refresh` on `07_ddi_and_ctri.py` or omit `--offline` on `02_arm_a_drugs.py` / `03_arm_b_filter.py` to refresh frozen JSON snapshots in `raw/api_snapshots/`. Legacy pilot/v2/v3/v4/v4.1/v4.2/v4.3 scripts are archived in `scripts/legacy/`.)*

## Raw Datasets & Download Sources

Large raw data files are excluded from Git via `.gitignore` (SHA-256 checksums for tracked and local artifacts are recorded in `docs/DATA_PROVENANCE_MANIFEST.json`):

| Expected Path in `raw/` | Dataset / Release | Source URL |
| --- | --- | --- |
| `radbionet_hnscc_radioresistance.csv`, `radbionet_mucositis.csv`, `radbionet_protectors.csv` | RadBioNet Curated Radiobiology Database (Wu et al. 2025) | https://radbionet.org/ |
| `HiSeqV2.gz` | TCGA-HNSC IlluminaHiSeq pancan-normalized RNA-seq (UCSC Xena) | https://xenabrowser.net/datapages/?cohort=TCGA%20Head%20and%20Neck%20Cancer%20(HNSC) |
| `HNSC_survival.txt` | TCGA-HNSC Curated Survival Endpoints (`OS`, `PFI`, UCSC Xena) | https://xenabrowser.net/datapages/?cohort=TCGA%20Head%20and%20Neck%20Cancer%20(HNSC) |
| `HNSC_clinicalMatrix.tsv` | TCGA-HNSC Clinical Matrix (p16, ISH, subsite, stage, smoking, UCSC Xena) | https://xenabrowser.net/datapages/?cohort=TCGA%20Head%20and%20Neck%20Cancer%20(HNSC) |
| `Model.csv`, `PortalCompounds.csv`, `primary-screen-replicate-collapsed-logfold-change.csv` | DepMap PRISM Repurposing Primary Screen (19Q4, 2.5 µM, 5-day assay) | https://depmap.org/portal/download/all/ |
| `raw/api_snapshots/dgidb_*.json` | DGIdb 5.0 GraphQL API (frozen offline snapshots) | https://dgidb.org/api/graphql |
| `raw/api_snapshots/ctgov_v2_synonym_full_*.json` | ClinicalTrials.gov REST API v2 (frozen synonym-expanded paginated snapshot) | https://clinicaltrials.gov/api/v2/studies |

- **Quarto CLI:** `1.11.9` (external dependency for rendering `.qmd` manuscripts to `.docx`/`.pdf`).

## Documentation

- Pipeline evolution and v1–v4.4 audit remediation history: `docs/PIPELINE_CHANGELOG.md`
- Canonical regulatory, PK/DDI, US-FDA-strict availability, CT.gov synonyms & Risk-Gate registry: `config/arm_a_b_regulatory_registry_v44.json`
- Manual clinical-trial adjudication log: `config/manual_trial_adjudication_v44.json`
- Data provenance & SHA-256 manifest: `docs/DATA_PROVENANCE_MANIFEST.json`
