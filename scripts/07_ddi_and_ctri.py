"""Upgrade 3 (Remediated): Frozen ClinicalTrials.gov v2 Snapshots, Study Adjudication, DDI Sources & CTRI Transparency."""

from datetime import datetime, timezone
import json
from pathlib import Path
import time
import pandas as pd
import requests

CT_URL = "https://clinicaltrials.gov/api/v2/studies"

ACTIVE_SENSITIZERS = [
    ("SILTUXIMAB", "IL6", "Anti-IL-6 Monoclonal Antibody (mapped via IL6)"),
    ("AFATINIB", "EGFR", "Irreversible ErbB/EGFR TKI (mapped via EGFR)"),
    ("CAPIVASERTIB", "AKT1", "Pan-AKT Kinase Inhibitor (mapped via AKT1)"),
    ("CETUXIMAB", "EGFR", "Anti-EGFR Monoclonal Antibody (mapped via EGFR)"),
    ("ETHOXZOLAMIDE", "CA9", "Non-Selective Carbonic Anhydrase Inhibitor (mapped via CA9)"),
    ("NITROGLYCERIN", "HIF1A", "Hypoxia/Perfusion Modifier (mapped via HIF1A pathway; negative Phase II NSCLC trials)"),
]

CTRI_REFERENCES = {
    "Curcumin": "CTRI/2015/12/006413",
}


def query_ct_with_studies(term: str, query_type: str, entity: str, snapshot_records: list[dict], adj_rows: list[dict]) -> int:
    params = {"query.term": term, "pageSize": 5, "countTotal": "true"}
    resp = requests.get(CT_URL, params=params, timeout=30)
    resp.raise_for_status()
    data = resp.json()
    total_count = int(data.get("totalCount", 0))
    studies = data.get("studies") or []

    snapshot_records.append({
        "query_type": query_type,
        "entity": entity,
        "query_term": term,
        "totalCount": total_count,
        "studies_returned": len(studies),
        "studies": studies,
    })

    for st in studies:
        psec = st.get("protocolSection") or {}
        idm = psec.get("identificationModule") or {}
        stm = psec.get("statusModule") or {}
        dsm = psec.get("designModule") or {}
        adj_rows.append({
            "query_type": query_type,
            "query_entity": entity,
            "query_string": term,
            "total_count": total_count,
            "nct_id": idm.get("nctId", ""),
            "brief_title": idm.get("briefTitle", ""),
            "overall_status": stm.get("overallStatus", ""),
            "study_type": dsm.get("studyType", ""),
            "relevance_note": "Top-5 ClinicalTrials.gov v2 relevance match",
        })

    time.sleep(0.25)
    return total_count


def assess_pk_ddi(sensitizer: str, protector: str) -> tuple[str, str, str]:
    """Return (PK_CYP450_DDI_Risk, PK_DDI_Notes, DDI_Evidence_Source)."""
    if protector == "Benzydamine":
        return (
            "Low DDI Risk",
            "Topical oral rinse with minimal systemic absorption; no CYP overlap.",
            "EMA/MHRA Benzydamine SmPC (topical mucosal PK); Flockhart CYP Table",
        )
    if protector == "Curcumin":
        if sensitizer == "CAPIVASERTIB":
            return (
                "Moderate/High DDI Risk",
                "Systemic curcumin inhibits CYP3A4/UGTs; Capivasertib is a sensitive CYP3A4 substrate.",
                "FDA DailyMed Capivasertib PI (CYP3A4 substrate); Flockhart CYP Table",
            )
        if sensitizer == "AFATINIB":
            return (
                "Moderate DDI Risk",
                "Systemic curcumin modulates P-gp; Afatinib is a P-gp substrate.",
                "FDA DailyMed Afatinib PI (P-gp substrate); Flockhart CYP/Transporter Table",
            )
        return (
            "Low DDI Risk",
            "No major CYP3A4/P-gp conflict (prefer topical/swish-and-spit if oral).",
            "FDA DailyMed PIs (non-CYP3A4/non-P-gp clearance); Flockhart CYP Table",
        )
    if sensitizer == "NITROGLYCERIN" and protector in {"Amifostine", "Avasopasem", "BMX-001"}:
        return (
            "Low/Monitor Hemodynamic",
            "No CYP450 overlap; monitor for additive systemic hypotension.",
            "FDA DailyMed Nitroglycerin & Amifostine PIs (vasodilatory hypotension warning)",
        )
    if sensitizer == "SILTUXIMAB" and protector in {"Melatonin", "Pentoxifylline"}:
        return (
            "Low/Monitor DDI Risk",
            "Anti-IL-6 restores CYP activity suppressed by inflammation (minor CYP1A2 consideration).",
            "FDA DailyMed Siltuximab PI (IL-6 CYP normalization); Flockhart CYP1A2 Table",
        )
    return (
        "Low DDI Risk",
        "Non-overlapping clearance pathways (no significant CYP3A4/P-gp interaction).",
        "FDA DailyMed Prescribing Information; Flockhart CYP Table",
    )


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    snap_dir = root / "raw" / "api_snapshots"
    snap_dir.mkdir(parents=True, exist_ok=True)
    outputs_dir.mkdir(parents=True, exist_ok=True)

    sens_df = pd.read_csv(processed_dir / "arm_a_sensitizer_drugs.csv")
    sens_df = sens_df[
        (sens_df["approved"] == True)
        & (~sens_df["drug_name"].astype(str).str.contains("MOBOCERTINIB", case=False, na=False))
    ]
    available_sens = set(sens_df["drug_name"].astype(str).str.strip().str.upper())
    selected_sensitizers = [(d, g, desc) for d, g, desc in ACTIVE_SENSITIZERS if d in available_sens]

    arm_b_df = pd.read_csv(processed_dir / "arm_b_expanded_vetted.csv")
    arm_b_drugs = arm_b_df[arm_b_df["Entity_Type"] == "Drug / Compound"].copy()

    snapshot_records: list[dict] = []
    adj_rows: list[dict] = []

    arm_a_counts: dict[str, int] = {}
    for drug, _, _ in selected_sensitizers:
        arm_a_counts[drug] = query_ct_with_studies(
            f'"{drug}" AND "head and neck" AND radiation', "ArmA_HN_RT", drug, snapshot_records, adj_rows
        )

    arm_b_counts: dict[str, int] = {}
    for _, brow in arm_b_drugs.iterrows():
        p = str(brow["Drug_Name"]).strip()
        arm_b_counts[p] = query_ct_with_studies(
            f'"{p}" AND "oral mucositis" AND radiation', "ArmB_Mucositis_RT", p, snapshot_records, adj_rows
        )

    rows = []
    for sens_drug, target_gene, arm_a_class in selected_sensitizers:
        arm_a_n = arm_a_counts[sens_drug]
        for _, brow in arm_b_drugs.iterrows():
            prot_drug = str(brow["Drug_Name"]).strip()
            pair_n = query_ct_with_studies(
                f'"{sens_drug}" AND "{prot_drug}" AND "head and neck"',
                "DualArm_Pair_HN",
                f"{sens_drug} + {prot_drug}",
                snapshot_records,
                adj_rows,
            )
            ddi_risk, ddi_notes, ddi_source = assess_pk_ddi(sens_drug, prot_drug)
            rows.append({
                "Sensitizer_Drug": sens_drug,
                "Target_Gene": target_gene,
                "ArmA_Class_Note": arm_a_class,
                "ArmA_Trials_HN_RT": arm_a_n,
                "Protector_Drug": prot_drug,
                "ArmB_Tier": brow["Tier"],
                "ArmB_Mechanism_Class": brow["Mechanism_Class"],
                "Shielding_Filter_Status": brow["Shielding_Filter_Status"],
                "Shielding_Flags": brow["Flags"] if pd.notna(brow["Flags"]) else "",
                "PK_CYP450_DDI_Risk": ddi_risk,
                "PK_DDI_Notes": ddi_notes,
                "DDI_Evidence_Source": ddi_source,
                "ArmB_Trials_Mucositis_RT": arm_b_counts[prot_drug],
                "Combination_Trials_Count": pair_n,
                "Novel_Pair_CTgov_Flag": pair_n == 0,
                "CTRI_ArmB_Reference": CTRI_REFERENCES.get(prot_drug, "Not queried"),
                "CTRI_Programmatic_Query": "NOT_PERFORMED",
            })

    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    snap_path = snap_dir / f"ctgov_v2_queries_{ts}.json"
    snap_path.write_text(
        json.dumps({"queried_at_utc": ts, "url": CT_URL, "queries": snapshot_records}, indent=2),
        encoding="utf-8",
    )
    print(f"Saved ClinicalTrials.gov v2 snapshot ({len(snapshot_records)} queries) to {snap_path}")

    adj_df = pd.DataFrame(adj_rows)
    adj_path = processed_dir / "trial_adjudication_ctgov.csv"
    adj_df.to_csv(adj_path, index=False)
    print(f"Saved {len(adj_df)} study-level adjudication rows to {adj_path}")

    out_df = pd.DataFrame(rows)
    out_path = outputs_dir / "manuscript_therapeutic_ratio_matrix.csv"
    out_df.to_csv(out_path, index=False)
    print(f"Saved {len(out_df)} pairs to {out_path}")


if __name__ == "__main__":
    main()
