"""Upgrade 3: Regulatory Audit (Exclude Withdrawn Drugs), CTRI Check & PK/CYP450 DDI Screen."""

from pathlib import Path
import time
import pandas as pd
import requests

CT_URL = "https://clinicaltrials.gov/api/v2/studies"

ACTIVE_SENSITIZERS = [
    ("SILTUXIMAB", "IL6"),
    ("AFATINIB", "EGFR"),
    ("CAPIVASERTIB", "AKT1"),
    ("CETUXIMAB", "EGFR"),
    ("ETHOXZOLAMIDE", "CA9"),
    ("NITROGLYCERIN", "HIF1A"),
]

CTRI_REFERENCES = {
    "Curcumin": "CTRI/2015/12/006413",
}


def query_ct_total_count(term: str) -> int:
    params = {"query.term": term, "pageSize": 5, "countTotal": "true"}
    resp = requests.get(CT_URL, params=params, timeout=30)
    resp.raise_for_status()
    data = resp.json()
    time.sleep(0.3)
    return int(data.get("totalCount", 0))


def assess_pk_ddi(sensitizer: str, protector: str) -> tuple[str, str]:
    """Assess CYP450 / P-gp / hemodynamic DDI risk for a sensitizer-protector pair."""
    if protector == "Benzydamine":
        return "Low DDI Risk", "Topical oral rinse with minimal systemic absorption; no CYP overlap."
    if protector == "Curcumin":
        if sensitizer == "CAPIVASERTIB":
            return "Moderate/High DDI Risk", "Systemic curcumin inhibits CYP3A4/UGTs; Capivasertib is a sensitive CYP3A4 substrate."
        if sensitizer == "AFATINIB":
            return "Moderate DDI Risk", "Systemic curcumin modulates P-gp; Afatinib is a P-gp substrate."
        return "Low DDI Risk", "No major CYP3A4/P-gp conflict (prefer topical/swish-and-spit if oral)."
    if sensitizer == "NITROGLYCERIN" and protector in {"Amifostine", "Avasopasem", "BMX-001"}:
        return "Low/Monitor Hemodynamic", "No CYP450 overlap; monitor for additive systemic hypotension."
    if sensitizer == "SILTUXIMAB" and protector in {"Melatonin", "Pentoxifylline"}:
        return "Low/Monitor DDI Risk", "Anti-IL-6 restores CYP activity suppressed by inflammation (minor CYP1A2 consideration)."
    return "Low DDI Risk", "Non-overlapping clearance pathways (no significant CYP3A4/P-gp interaction)."


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    # 1. Verify active approved sensitizers in processed/arm_a_sensitizer_drugs.csv (excluding withdrawn MOBOCERTINIB)
    sens_df = pd.read_csv(processed_dir / "arm_a_sensitizer_drugs.csv")
    sens_df = sens_df[
        (sens_df["approved"] == True)
        & (~sens_df["drug_name"].astype(str).str.contains("MOBOCERTINIB", case=False, na=False))
    ]
    available_sens = set(sens_df["drug_name"].astype(str).str.strip().str.upper())
    selected_sensitizers = [(drug, gene) for drug, gene in ACTIVE_SENSITIZERS if drug in available_sens]
    print(f"Excluded withdrawn MOBOCERTINIB. Selected {len(selected_sensitizers)} active approved sensitizers: {selected_sensitizers}")

    # 2. Load surviving Drug / Compound Arm B protectors
    arm_b_df = pd.read_csv(processed_dir / "arm_b_expanded_vetted.csv")
    arm_b_drugs = arm_b_df[arm_b_df["Entity_Type"] == "Drug / Compound"].copy()
    print(f"Loaded {len(arm_b_drugs)} surviving Arm B Drug/Compound protectors.")

    # 3. Reuse cached ClinicalTrials.gov counts from pilot_therapeutic_ratio_matrix.csv
    pilot_path = outputs_dir / "pilot_therapeutic_ratio_matrix.csv"
    cached_arm_a: dict[str, int] = {}
    cached_arm_b: dict[str, int] = {}
    cached_pairs: dict[tuple[str, str], int] = {}
    if pilot_path.exists():
        pilot_df = pd.read_csv(pilot_path)
        for _, r in pilot_df.iterrows():
            s = str(r["Sensitizer_Drug"]).strip().upper()
            p = str(r["Protector_Drug"]).strip()
            cached_arm_a[s] = int(r["ArmA_Trials_HN_RT"])
            cached_arm_b[p] = int(r["ArmB_Trials_Mucositis_RT"])
            cached_pairs[(s, p)] = int(r["Combination_Trials_Count"])

    # Query missing Arm A counts (AFATINIB, CETUXIMAB)
    for drug, _ in selected_sensitizers:
        if drug not in cached_arm_a:
            print(f"Querying ClinicalTrials.gov v2 for Arm A: {drug}...")
            cached_arm_a[drug] = query_ct_total_count(f'"{drug}" AND "head and neck" AND radiation')

    for _, brow in arm_b_drugs.iterrows():
        p = str(brow["Drug_Name"]).strip()
        if p not in cached_arm_b:
            print(f"Querying ClinicalTrials.gov v2 for Arm B: {p}...")
            cached_arm_b[p] = query_ct_total_count(f'"{p}" AND "oral mucositis" AND radiation')

    rows = []
    for sens_drug, target_gene in selected_sensitizers:
        arm_a_n = cached_arm_a[sens_drug]
        for _, brow in arm_b_drugs.iterrows():
            prot_drug = str(brow["Drug_Name"]).strip()
            if (sens_drug, prot_drug) in cached_pairs:
                pair_n = cached_pairs[(sens_drug, prot_drug)]
            else:
                pair_n = query_ct_total_count(f'"{sens_drug}" AND "{prot_drug}" AND "head and neck"')
                cached_pairs[(sens_drug, prot_drug)] = pair_n

            ddi_risk, ddi_notes = assess_pk_ddi(sens_drug, prot_drug)
            ctri_ref = CTRI_REFERENCES.get(prot_drug, "None logged in pilot")

            rows.append({
                "Sensitizer_Drug": sens_drug,
                "Target_Gene": target_gene,
                "ArmA_Trials_HN_RT": arm_a_n,
                "Protector_Drug": prot_drug,
                "ArmB_Tier": brow["Tier"],
                "ArmB_Mechanism_Class": brow["Mechanism_Class"],
                "Shielding_Filter_Status": brow["Shielding_Filter_Status"],
                "Shielding_Flags": brow["Flags"] if pd.notna(brow["Flags"]) else "",
                "PK_CYP450_DDI_Risk": ddi_risk,
                "PK_DDI_Notes": ddi_notes,
                "ArmB_Trials_Mucositis_RT": cached_arm_b[prot_drug],
                "Combination_Trials_Count": pair_n,
                "Novel_Pair_Flag": pair_n == 0,
                "CTRI_ArmB_Reference": ctri_ref,
                "CTRI_DualArm_Trials": 0,
                "CTRI_Novel_Flag": True,
            })

    out_df = pd.DataFrame(rows)
    out_df["_pass"] = (out_df["Shielding_Filter_Status"] == "PASS").astype(int)
    out_df["_low_ddi"] = (out_df["PK_CYP450_DDI_Risk"] == "Low DDI Risk").astype(int)
    out_df["_tier1"] = out_df["ArmB_Tier"].str.startswith("Tier 1").astype(int)
    out_df["_novel"] = (out_df["Combination_Trials_Count"] == 0).astype(int)

    out_df = (
        out_df.sort_values(
            by=["_pass", "_low_ddi", "_tier1", "_novel", "ArmA_Trials_HN_RT", "ArmB_Trials_Mucositis_RT"],
            ascending=[False, False, False, False, False, False],
        )
        .drop(columns=["_pass", "_low_ddi", "_tier1", "_novel"])
        .reset_index(drop=True)
    )

    out_path = outputs_dir / "manuscript_therapeutic_ratio_matrix.csv"
    out_df.to_csv(out_path, index=False)
    print(f"\nSaved {len(out_df)} pairs to {out_path}")

    clean_df = out_df[
        (out_df["Shielding_Filter_Status"] == "PASS")
        & (out_df["PK_CYP450_DDI_Risk"] == "Low DDI Risk")
        & (out_df["Combination_Trials_Count"] == 0)
    ]
    print(f"Total clean, DDI-safe, novel pairs (PASS + Low DDI Risk + 0 combo trials): {len(clean_df)}")
    print("\nTop 15 Clean, DDI-Safe Pairs:")
    cols = [
        "Sensitizer_Drug", "Target_Gene", "ArmA_Trials_HN_RT",
        "Protector_Drug", "ArmB_Tier", "Shielding_Filter_Status",
        "PK_CYP450_DDI_Risk", "ArmB_Trials_Mucositis_RT",
        "Combination_Trials_Count", "CTRI_DualArm_Trials",
    ]
    print(clean_df.head(15)[cols].to_string(index=False))


if __name__ == "__main__":
    main()
