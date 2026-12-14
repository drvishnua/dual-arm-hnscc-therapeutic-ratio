"""Remediated v3 Scoring: DepMap/PRISM HNSCC Check, Regulatory Reclassification & Exploratory Prioritization Index."""

from pathlib import Path
import re
import numpy as np
import pandas as pd

ARM_B_DRUGS = [
    "Benzydamine",
    "Melatonin",
    "Pentoxifylline",
    "Amifostine",
    "Palifermin",
    "Avasopasem",
    "BMX-001",
    "Curcumin",
]

# Verified regulatory & mechanistic classifications
ARM_B_REGULATORY_CLASS = {
    "Benzydamine": ("PASS_PRISM_SCREENED", 25),
    "Pentoxifylline": ("PASS_PRISM_SCREENED", 25),
    "Avasopasem": ("PASS_UNSCREENED_PRISM", 15),
    "BMX-001": ("PASS_UNSCREENED_PRISM", 15),
    "Melatonin": ("CAUTION_ANTIOXIDANT_ROS", 12),
    "Curcumin": ("CAUTION_ROS_SCAVENGER", 12),
    "Amifostine": ("REGULATORY_CONTRAINDICATED_DEF_RT", 0),
    "Palifermin": ("REGULATORY_OFFLABEL_HIGH_RISK", 0),
}

# Clinical Evidence Quality Tiers (replacing raw ClinicalTrials.gov counts)
ARM_B_EVIDENCE_TIER = {
    "Benzydamine": ("MASCC/ISOO_Guideline_Recommended", 15),
    "Avasopasem": ("Phase_II_III_HNSCC_RCT", 10),
    "Amifostine": ("Phase_II_III_HNSCC_RCT", 10),
    "Palifermin": ("Phase_II_III_HNSCC_RCT", 10),
    "BMX-001": ("Early_Phase_Small_RCT", 6),
    "Melatonin": ("Early_Phase_Small_RCT", 6),
    "Curcumin": ("Early_Phase_Small_RCT", 6),
    "Pentoxifylline": ("Early_Phase_Small_RCT", 6),
}


def split_tokens(val: object) -> list[str]:
    if pd.isna(val):
        return []
    return [t.strip() for t in re.split(r"[;,|]", str(val)) if t.strip()]


def run_prism_hnscc_check(raw_dir: Path) -> pd.DataFrame:
    model_df = pd.read_csv(raw_dir / "Model.csv")
    hnsc_mask = (
        model_df["OncotreeLineage"].astype(str).str.contains("Head and Neck", case=False, na=False)
        | model_df["OncotreePrimaryDisease"].astype(str).str.contains("Head and Neck", case=False, na=False)
    )
    hnsc_model_ids = set(model_df.loc[hnsc_mask, "ModelID"].dropna().astype(str).str.strip())

    portal_df = pd.read_csv(raw_dir / "PortalCompounds.csv")
    portal_df["_cname_low"] = portal_df["CompoundName"].astype(str).str.strip().str.lower()
    portal_df["_syn_list"] = portal_df["Synonyms"].apply(lambda x: [t.lower() for t in split_tokens(x)])

    drug_sample_ids: dict[str, set[str]] = {}
    for drug in ARM_B_DRUGS:
        dlow = drug.lower()
        match_mask = (portal_df["_cname_low"] == dlow) | portal_df["_syn_list"].apply(lambda syns: dlow in syns)
        sids: set[str] = set()
        for raw_sids in portal_df.loc[match_mask, "SampleIDs"]:
            for tok in split_tokens(raw_sids):
                clean_tok = tok.split(":", 1)[1].strip() if ":" in tok else tok
                sids.add(clean_tok)
        drug_sample_ids[drug] = sids

    prism_df = pd.read_csv(raw_dir / "primary-screen-replicate-collapsed-logfold-change.csv", index_col=0)
    prism_hnsc = prism_df.loc[prism_df.index.isin(hnsc_model_ids)]
    col_prefixes = {col: str(col).split("::")[0].strip() for col in prism_hnsc.columns}

    rows = []
    for drug in ARM_B_DRUGS:
        sids = drug_sample_ids[drug]
        matched_cols = [col for col, pref in col_prefixes.items() if pref in sids] if sids else []
        if not matched_cols:
            rows.append({
                "Protector_Drug": drug,
                "n_HNSCC_lines": 0,
                "median_LFC": np.nan,
                "iqr_LFC": np.nan,
                "PRISM_Flag": "NOT_IN_PRISM",
            })
            continue

        line_medians = prism_hnsc[matched_cols].median(axis=1, skipna=True).dropna()
        n_lines = int(len(line_medians))
        med_lfc = float(line_medians.median()) if n_lines > 0 else np.nan
        iqr_lfc = float(line_medians.quantile(0.75) - line_medians.quantile(0.25)) if n_lines > 0 else np.nan

        if np.isnan(med_lfc):
            flag = "NOT_IN_PRISM"
        elif med_lfc > 0.20:
            flag = "PRO_SURVIVAL_RISK"
        elif med_lfc < -0.50:
            flag = "CYTOTOXIC_BENEFICIAL"
        else:
            flag = "NEUTRAL_SAFE"

        rows.append({
            "Protector_Drug": drug,
            "n_HNSCC_lines": n_lines,
            "median_LFC": round(med_lfc, 4),
            "iqr_LFC": round(iqr_lfc, 4),
            "PRISM_Flag": flag,
        })

    return pd.DataFrame(rows)


def score_arm_a(row: pd.Series) -> int:
    pts = 0
    bulk_sig = (
        (pd.notna(row["os_logrank_p"]) and row["os_logrank_p"] < 0.05 and pd.notna(row["os_cox_hr"]) and row["os_cox_hr"] > 1.0)
        or (pd.notna(row["pfi_logrank_p"]) and row["pfi_logrank_p"] < 0.05 and pd.notna(row["pfi_cox_hr"]) and row["pfi_cox_hr"] > 1.0)
    )
    bulk_dir = (
        (pd.notna(row["os_cox_hr"]) and row["os_cox_hr"] > 1.0)
        or (pd.notna(row["pfi_cox_hr"]) and row["pfi_cox_hr"] > 1.0)
    )
    if bulk_sig:
        pts += 10
    elif bulk_dir:
        pts += 5

    hpv_sig = (
        (pd.notna(row["hpv_neg_os_lr_p"]) and row["hpv_neg_os_lr_p"] < 0.05 and pd.notna(row["hpv_neg_os_hr"]) and row["hpv_neg_os_hr"] > 1.0)
        or (pd.notna(row["hpv_neg_pfi_lr_p"]) and row["hpv_neg_pfi_lr_p"] < 0.05 and pd.notna(row["hpv_neg_pfi_hr"]) and row["hpv_neg_pfi_hr"] > 1.0)
    )
    hpv_dir = (
        (pd.notna(row["hpv_neg_os_hr"]) and row["hpv_neg_os_hr"] > 1.0)
        or (pd.notna(row["hpv_neg_pfi_hr"]) and row["hpv_neg_pfi_hr"] > 1.0)
    )
    if hpv_sig:
        pts += 10
    elif hpv_dir:
        pts += 5

    if pd.notna(row["tumor_minus_normal"]) and row["tumor_minus_normal"] > 0.25 and pd.notna(row["mw_p"]) and row["mw_p"] < 0.05:
        pts += 5

    return pts


def score_who_nlem_access(row: pd.Series) -> int:
    """WHO EML / NLEM India / Oral-Topical Generic Accessibility rubric (max 15 pts)."""
    oral_generic_arm_a = {"AFATINIB", "ETHOXZOLAMIDE", "NITROGLYCERIN", "CAPIVASERTIB"}
    oral_topical_arm_b = {"Benzydamine", "Pentoxifylline", "Melatonin", "Curcumin"}

    arm_a_pts = 7.5 if str(row["Sensitizer_Drug"]).strip().upper() in oral_generic_arm_a else 5.0
    if str(row["Protector_Drug"]).strip() in oral_topical_arm_b:
        arm_b_pts = 7.5
    elif str(row["ArmB_Tier"]).startswith("Tier 1"):
        arm_b_pts = 5.0
    else:
        arm_b_pts = 4.0
    return int(round(arm_a_pts + arm_b_pts))


def score_ddi(risk: str) -> int:
    r = str(risk)
    if r == "Low DDI Risk":
        return 10
    if "High" in r:
        return 0
    return 5


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    prism_table = run_prism_hnscc_check(raw_dir)
    matrix_df = pd.read_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix.csv")
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets.csv")[
        ["symbol", "tumor_minus_normal", "mw_p", "os_logrank_p", "os_cox_hr", "pfi_logrank_p", "pfi_cox_hr"]
    ]
    hpv_df = pd.read_csv(processed_dir / "arm_a_hpv_stratified.csv")[
        ["symbol", "hpv_neg_os_lr_p", "hpv_neg_os_hr", "hpv_neg_pfi_lr_p", "hpv_neg_pfi_hr"]
    ]

    df = (
        matrix_df
        .merge(targets_df, left_on="Target_Gene", right_on="symbol", how="left")
        .merge(hpv_df, left_on="Target_Gene", right_on="symbol", how="left", suffixes=("", "_hpv"))
        .merge(prism_table, on="Protector_Drug", how="left")
    )

    df["ArmB_Regulatory_Class"] = df["Protector_Drug"].map(lambda d: ARM_B_REGULATORY_CLASS[d][0])
    df["Score_Shielding_Safety"] = df.apply(
        lambda r: 0 if r["PRISM_Flag"] == "PRO_SURVIVAL_RISK" else ARM_B_REGULATORY_CLASS[r["Protector_Drug"]][1],
        axis=1,
    )
    df["ArmB_Evidence_Quality_Tier"] = df["Protector_Drug"].map(lambda d: ARM_B_EVIDENCE_TIER[d][0])
    df["Score_ArmB_Evidence"] = df["Protector_Drug"].map(lambda d: ARM_B_EVIDENCE_TIER[d][1])
    df["Score_ArmA_Evidence"] = df.apply(score_arm_a, axis=1)
    df["Score_LMIC_Access"] = df.apply(score_who_nlem_access, axis=1)
    df["Score_DDI_Compat"] = df["PK_CYP450_DDI_Risk"].apply(score_ddi)
    df["Score_Trial_Novelty"] = df["Novel_Pair_CTgov_Flag"].astype(int) * 10

    df["Exploratory_Prioritization_Index"] = (
        df["Score_ArmA_Evidence"]
        + df["Score_ArmB_Evidence"]
        + df["Score_Shielding_Safety"]
        + df["Score_LMIC_Access"]
        + df["Score_DDI_Compat"]
        + df["Score_Trial_Novelty"]
    )

    df = df.sort_values(
        by=["Exploratory_Prioritization_Index", "Score_Shielding_Safety", "ArmA_Trials_HN_RT", "ArmB_Trials_Mucositis_RT"],
        ascending=[False, False, False, False],
    ).reset_index(drop=True)

    out_csv = outputs_dir / "final_scored_matrix_v3.csv"
    df.to_csv(out_csv, index=False)
    print(f"Saved {len(df)} rows to {out_csv}")


if __name__ == "__main__":
    main()
