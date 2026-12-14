# Dual-Arm HNSCC Therapeutic Ratio Screen (v4.3)

A reproducible, 100% offline-replayable computational prioritisation pipeline pairing candidate head and neck squamous cell carcinoma (HNSCC) radiosensitisation targets (Arm A) with oral mucositis mitigators (Arm B).

## Complete Offline-Replayable v4.3 Pipeline & Rendering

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
python scripts/10f_plot_v43_figures.py
python scripts/11_resolve_citations.py --verify-only
quarto render outputs/manuscript_blinded_v43.qmd --to docx
quarto render outputs/title_page_v43.qmd --to docx
python scripts/12_format_docx_tables.py
```

*(Omit `--offline` on `02_arm_a_drugs.py`, `03_arm_b_filter.py`, or `07_ddi_and_ctri.py` to refresh frozen JSON snapshots in `raw/api_snapshots/`. Legacy pilot/v2/v3/v4/v4.1/v4.2 scripts are archived in `scripts/legacy/`.)*

## External Dependencies & Raw Datasets

- **Quarto CLI:** `1.11.9` (external dependency for rendering `.qmd` manuscripts to `.docx`/`.pdf`).
- **Raw Datasets** (large files excluded via `.gitignore`; checksums recorded in `docs/DATA_PROVENANCE_MANIFEST.json`):
  - RadBioNet (`radbionet_hnscc_radioresistance.csv`, `radbionet_mucositis.csv`, `radbionet_protectors.csv`)
  - TCGA-HNSC via UCSC Xena (`HiSeqV2.gz`, `HNSC_survival.txt`, `HNSC_clinicalMatrix.tsv`)
  - DepMap PRISM Repurposing (`Model.csv`, `PortalCompounds.csv`, `primary-screen-replicate-collapsed-logfold-change.csv`)

## Documentation

- Pipeline evolution and v1–v4.3 audit remediation history: `docs/PIPELINE_CHANGELOG.md`
- Canonical regulatory, PK/DDI & formulation registry: `config/arm_a_b_regulatory_registry_v43.json`
- Manual clinical-trial adjudication log: `config/manual_trial_adjudication_v43.json`
- Data provenance & SHA-256 manifest: `docs/DATA_PROVENANCE_MANIFEST.json`
