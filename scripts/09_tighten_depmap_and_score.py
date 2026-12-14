"""v4 Exploratory Prioritization Index (0-100) + PRISM HNSCC Missingness Audit."""

import json
from pathlib import Path
import re
import numpy as np
import pandas as pd


def split_tokens(val: object) -> list[str]:
    if pd.isna(val):
        return []
    return [t.strip() for t in re.split(r"[;,|]", str(val)) if t.strip()]


def run_prism_hnscc_audit(raw_dir: Path, prot_names: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    model_df = pd.read_csv(raw_dir / "Model.csv")
    hnsc_mask = (
        model_df["OncotreeLineage"].astype(str).str.contains("Head and Neck", case=False, na=False)
        | model_df["OncotreePrimaryDisease"].astype(str).str.contains("Head and Neck", case=False, na=False)
    )
    hnsc_model_ids = set(model_df.loc[hnsc_mask, "ModelID"].dropna().astype(str).str.strip())

    portal_df = pd.read_csv(raw_dir / "PortalCompounds.csv")
    portal_df["_cname_low"] = portal_df["CompoundName"].astype(str).str.strip().str.lower()
    portal_df["_syn_list"] = portal_df["Synonyms"].apply(lambda x: [t.lower() for t in split_tokens(x)])

    prism_df = pd.read_csv(raw_dir / "primary-screen-replicate-collapsed-logfold-change.csv", index_col=0)
    prism_hnsc = prism_df.loc[prism_df.index.isin(hnsc_model_ids)]
    n_total_hnsc = len(prism_hnsc)
    col_prefixes = {col: str(col).split("::")[0].strip() for col in prism_hnsc.columns}

    rows = []
    miss_rows = []
    for drug in prot_names:
        dlow = drug.lower()
        match_mask = (portal_df["_cname_low"] == dlow) | portal_df["_syn_list"].apply(lambda syns: dlow in syns)
        sids = set()
        for raw_sids in portal_df.loc[match_mask, "SampleIDs"]:
            for tok in split_tokens(raw_sids):
                sids.add(tok.split(":", 1)[1].strip() if ":" in tok else tok)

        matched_cols = [col for col, pref in col_prefixes.items() if pref in sids] if sids else []
        if not matched_cols:
            rows.append({
                "Protector_Drug": drug, "n_HNSCC_lines": 0, "median_LFC": np.nan, "iqr_LFC": np.nan,
                "PRISM_Evaluable": False, "PRISM_Result_Label": "No_Evaluable_Matched_HNSCC_PRISM_Result",
            })
            miss_rows.append({
                "Protector_Drug": drug, "Matched_PRISM_Cols": 0, "Total_PRISM_HNSCC_Lines": n_total_hnsc,
                "n_non_missing": 0, "n_missing": n_total_hnsc, "completeness_pct": 0.0,
            })
            continue

        line_medians = prism_hnsc[matched_cols].median(axis=1, skipna=True)
        non_miss = line_medians.dropna()
        n_non_miss = int(len(non_miss))
        med_lfc = float(non_miss.median())
        iqr_lfc = float(non_miss.quantile(0.75) - non_miss.quantile(0.25))

        if med_lfc > 0.20:
            label = "Pro_Survival_Signal_2.5uM"
        elif med_lfc < -0.50:
            label = "No_Single_Agent_Pro_Survival_Signal_Cytotoxic"
        else:
            label = "No_Single_Agent_Pro_Survival_Signal_Neutral"

        rows.append({
            "Protector_Drug": drug, "n_HNSCC_lines": n_non_miss,
            "median_LFC": round(med_lfc, 4), "iqr_LFC": round(iqr_lfc, 4),
            "PRISM_Evaluable": True, "PRISM_Result_Label": label,
        })
        miss_rows.append({
            "Protector_Drug": drug, "Matched_PRISM_Cols": len(matched_cols), "Total_PRISM_HNSCC_Lines": n_total_hnsc,
            "n_non_missing": n_non_miss, "n_missing": n_total_hnsc - n_non_miss,
            "completeness_pct": round(100.0 * n_non_miss / n_total_hnsc, 2),
        })

    return pd.DataFrame(rows), pd.DataFrame(miss_rows)


def score_arm_a_v4(row: pd.Series) -> tuple[int, str]:
    pts = 0
    # 1. Paired Tumor vs Normal (10 pts)
    if pd.notna(row["paired_wilcoxon_q_bh"]) and row["paired_wilcoxon_q_bh"] < 0.05 and pd.notna(row["paired_median_diff"]) and row["paired_median_diff"] > 0.25:
        pts += 10

    # 2. FDR-Adjusted Bulk Survival (10 pts) or Nominal without PH violation (3 pts)
    ph_ok = not bool(row["os_ph_violated"])
    hr_pos = pd.notna(row["os_cox_hr"]) and row["os_cox_hr"] > 1.0
    fdr_sig = (pd.notna(row["os_cox_q_bh"]) and row["os_cox_q_bh"] < 0.05) or (pd.notna(row["os_cont_q_bh"]) and row["os_cont_q_bh"] < 0.05)
    nom_sig = (pd.notna(row["os_cox_p"]) and row["os_cox_p"] < 0.05) or (pd.notna(row["os_cont_p"]) and row["os_cont_p"] < 0.05)
    if fdr_sig and ph_ok and hr_pos:
        pts += 10
        surv_tag = "FDR_Significant"
    elif nom_sig and ph_ok and hr_pos:
        pts += 3
        surv_tag = "Exploratory_Nominal_Only"
    else:
        surv_tag = "PH_Violated_Or_NS"

    # 3. Concordant HPV-Negative Survival (5 pts / 2 pts)
    hpv_ph_ok = not bool(row["hpv_neg_concordant_os_ph_violated"])
    hpv_hr_pos = pd.notna(row["hpv_neg_concordant_os_hr"]) and row["hpv_neg_concordant_os_hr"] > 1.0
    hpv_fdr = pd.notna(row["hpv_neg_concordant_os_q_bh"]) and row["hpv_neg_concordant_os_q_bh"] < 0.05
    if hpv_fdr and hpv_ph_ok and hpv_hr_pos:
        pts += 5
    elif hpv_hr_pos and hpv_ph_ok:
        pts += 2

    return pts, surv_tag


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v4.json").read_text(encoding="utf-8"))

    prot_names = list(reg["arm_b_protectors"].keys())
    prism_df, miss_df = run_prism_hnscc_audit(raw_dir, prot_names)
    miss_df.to_csv(processed_dir / "arm_b_prism_missingness_v4.csv", index=False)

    matrix_df = pd.read_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v4.csv")
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v4.csv")
    hpv_df = pd.read_csv(processed_dir / "arm_a_hpv_stratified_v4.csv")

    df = (
        matrix_df
        .merge(targets_df, left_on="Target_Gene", right_on="symbol", how="left")
        .merge(hpv_df, left_on="Target_Gene", right_on="symbol", how="left", suffixes=("", "_hpv"))
        .merge(prism_df, on="Protector_Drug", how="left")
    )

    arm_a_res = df.apply(score_arm_a_v4, axis=1)
    df["Score_ArmA_Evidence"] = [r[0] for r in arm_a_res]
    df["ArmA_Survival_Evidence_Tag"] = [r[1] for r in arm_a_res]

    df["Score_ArmB_Evidence"] = df["Protector_Drug"].map(lambda p: reg["arm_b_protectors"][p]["evidence_pts"])
    df["Score_Safety_Gating"] = df["Protector_Drug"].map(lambda p: reg["arm_b_protectors"][p]["safety_tier_v4_pts"])
    df["Score_PRISM_Viability"] = df.apply(
        lambda r: 0 if not r["PRISM_Evaluable"] else (-10 if r["median_LFC"] > 0.20 else 10),
        axis=1,
    )
    df["Score_Regulatory_Availability"] = df.apply(
        lambda r: int(round(
            reg["arm_a_candidates"][r["Sensitizer_Drug"]]["availability_pts"]
            + reg["arm_b_protectors"][r["Protector_Drug"]]["availability_pts"]
        )),
        axis=1,
    )
    df["Score_DDI_Compat"] = df["DDI_Pts_v4"]

    df["Exploratory_Prioritization_Index_v4"] = (
        df["Score_ArmA_Evidence"]
        + df["Score_ArmB_Evidence"]
        + df["Score_Safety_Gating"]
        + df["Score_PRISM_Viability"]
        + df["Score_Regulatory_Availability"]
        + df["Score_DDI_Compat"]
    )

    df = df.sort_values(
        by=["Exploratory_Prioritization_Index_v4", "Score_Safety_Gating", "Score_ArmB_Evidence", "Score_PRISM_Viability"],
        ascending=[False, False, False, False],
    ).reset_index(drop=True)

    out_path = outputs_dir / "final_scored_matrix_v4.csv"
    df.to_csv(out_path, index=False)
    print(f"Saved {len(df)} rows to {out_path}")


if __name__ == "__main__":
    main()
