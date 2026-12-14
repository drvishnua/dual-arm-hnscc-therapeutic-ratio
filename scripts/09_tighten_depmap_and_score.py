"""v4.4 Separated-Gate Exploratory Prioritisation Scoring Engine (0.0-80.0 Numeric Index)."""

import json
from pathlib import Path
import numpy as np
import pandas as pd

DEFAULT_WEIGHTS = {
    "arm_a": 25.0,
    "arm_b_evid": 20.0,
    "prism": 10.0,
    "avail": 15.0,
    "ddi": 10.0,
}


def assert_filter_registry_integrity(root: Path) -> None:
    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v44.json").read_text(encoding="utf-8"))
    vetted_03 = pd.read_csv(root / "processed" / "arm_b_protectors_vetted_v44.csv")
    clin_03 = vetted_03[vetted_03["in_clinical_pool"] == True].set_index("factor")
    for name, meta in reg["arm_b_protectors"].items():
        assert name in clin_03.index, f"Missing {name} in 03 output"
        auto_st = str(clin_03.loc[name, "Automated_Pathway_Filter_Status"])
        reg_st = meta["regulatory_triage_status"]
        if reg_st == "NO_CONFIGURED_EXCLUSION_FLAG":
            assert auto_st == "CLEARED_AUTOMATED_FILTER", f"Integrity fail for {name}: 03={auto_st} vs reg={reg_st}"
        elif reg_st == "ANTIOXIDANT_ROS_CAUTION":
            assert auto_st == "CAUTION_ANTIOXIDANT_ROS", f"Integrity fail for {name}: 03={auto_st} vs reg={reg_st}"


def _test_ddi_precedence(ddi_df: pd.DataFrame) -> None:
    idx = ddi_df.set_index(["Sensitizer_Drug", "Protector_Drug"])
    assert float(idx.loc[("NITROGLYCERIN", "BMX-001"), "Score_DDI"]) == 0.0
    assert bool(idx.loc[("NITROGLYCERIN", "BMX-001"), "Protocol_Exclusion_Flag"]) is True
    assert float(idx.loc[("CAPIVASERTIB", "Curcumin"), "Score_DDI"]) == 0.0
    assert bool(idx.loc[("CAPIVASERTIB", "Curcumin"), "Mechanistic_PK_Caution_Flag"]) is True
    assert float(idx.loc[("AFATINIB", "Benzydamine"), "Score_DDI"]) == 7.0


def load_v44_inputs(root: Path | None = None) -> pd.DataFrame:
    if root is None:
        root = Path(__file__).resolve().parent.parent
    assert_filter_registry_integrity(root)
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"

    matrix_df = pd.read_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v44.csv")
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v44.csv")
    ddi_df = pd.read_csv(processed_dir / "ddi_pairwise_v44.csv")
    _test_ddi_precedence(ddi_df)

    t_cols = [
        "symbol", "n_paired", "paired_median_diff", "paired_wilcoxon_p", "paired_wilcoxon_q_bh",
        "os_med_hr", "os_med_p", "os_med_q_bh", "os_med_ph_p", "os_med_ph_violated",
        "os_cont_hr", "os_cont_p", "os_cont_q_bh", "os_cont_ph_p", "os_cont_ph_violated",
        "pfi_cont_hr", "pfi_cont_p", "pfi_cont_q_bh", "pfi_cont_ph_p", "pfi_cont_ph_violated",
    ]
    merged = matrix_df.merge(targets_df[t_cols], left_on="Target_Gene", right_on="symbol", how="left")
    ddi_sub = ddi_df[[
        "Sensitizer_Drug", "Protector_Drug", "DDI_Category", "DDI_Confidence",
        "DDI_Mechanism_Summary", "DDI_Evidence_Source", "Score_DDI",
        "Protocol_Exclusion_Flag", "Label_PD_Caution_Flag", "Mechanistic_PK_Caution_Flag",
    ]]
    merged = merged.drop(
        columns=[
            "DDI_Category", "DDI_Confidence", "DDI_Mechanism_Summary", "DDI_Evidence_Source",
            "Score_DDI", "Protocol_Exclusion_Flag", "Label_PD_Caution_Flag", "Mechanistic_PK_Caution_Flag",
        ],
        errors="ignore",
    ).merge(ddi_sub, on=["Sensitizer_Drug", "Protector_Drug"], how="left")
    merged["Any_DDI_Caution_Flag"] = (
        merged["Protocol_Exclusion_Flag"].fillna(False).astype(bool)
        | merged["Label_PD_Caution_Flag"].fillna(False).astype(bool)
        | merged["Mechanistic_PK_Caution_Flag"].fillna(False).astype(bool)
    )
    return merged


def compute_v44_scores(
    df_inputs: pd.DataFrame,
    weights: dict[str, float] | None = None,
    prism_pos_cutoff: float = 0.20,
    prism_neg_bonus: bool = False,
    prism_neg_cutoff: float = -0.50,
    unscreened_prism_pts: float = 0.0,
    benzydamine_ddi_override: float | None = None,
    hard_ddi_penalty_pts: float = 0.0,
    pentoxifylline_evid_pts: float | None = None,
    penalize_pan_target_arma: bool = False,
    us_fda_only_avail: bool = False,
) -> pd.DataFrame:
    w = dict(DEFAULT_WEIGHTS if weights is None else weights)
    df = df_inputs.copy()

    arm_a_list, arm_a_notes = [], []
    arm_b_evid_list, prism_list, avail_list, ddi_list, total_list = [], [], [], [], []

    for _, r in df.iterrows():
        a_pts = 0.0
        a_note = []
        if pd.notna(r["paired_wilcoxon_q_bh"]) and r["paired_wilcoxon_q_bh"] < 0.05 and pd.notna(r["paired_median_diff"]) and r["paired_median_diff"] > 0.25:
            a_pts += 15.0
            a_note.append("Paired_Overexpr_15")
        else:
            a_note.append("No_Paired_Overexpr_0")

        ph_ok = not bool(r["os_cont_ph_violated"])
        hr_pos = pd.notna(r["os_cont_hr"]) and r["os_cont_hr"] > 1.0
        if ph_ok and hr_pos and pd.notna(r["os_cont_q_bh"]) and r["os_cont_q_bh"] < 0.05:
            a_pts += 10.0
            a_note.append("ContOS_FDR_10")
        elif ph_ok and hr_pos and pd.notna(r["os_cont_p"]) and r["os_cont_p"] < 0.05:
            a_pts += 3.0
            a_note.append("Nominal_Unadjusted_Only_3")
        else:
            a_note.append("No_ContOS_0")

        if penalize_pan_target_arma and bool(r.get("is_pan_target", False)):
            a_pts = a_pts * 0.5
            a_note.append("PanTarget_Halved")

        if pentoxifylline_evid_pts is not None and r["Protector_Drug"] == "Pentoxifylline":
            b_evid = float(pentoxifylline_evid_pts)
        else:
            b_evid = float(r["ArmB_Evidence_Pts"])

        if bool(r["ArmB_PRISM_Evaluable"]):
            lfc = float(r["ArmB_median_LFC"])
            if lfc > prism_pos_cutoff:
                p_pts = -10.0
            elif prism_neg_bonus:
                p_pts = 10.0 if lfc < prism_neg_cutoff else 6.0
            else:
                p_pts = 10.0
        else:
            p_pts = float(unscreened_prism_pts)

        if us_fda_only_avail:
            avail = float(r["ArmA_US_FDA_Strict_Availability_Pts"]) + float(r["ArmB_US_FDA_Strict_Availability_Pts"])
        else:
            avail = float(r["ArmA_Availability_Pts"]) + float(r["ArmB_Availability_Pts"])

        if benzydamine_ddi_override is not None and r["Protector_Drug"] == "Benzydamine":
            ddi_p = float(benzydamine_ddi_override)
        elif bool(r.get("Any_DDI_Caution_Flag", False)) and hard_ddi_penalty_pts != 0.0:
            ddi_p = float(hard_ddi_penalty_pts)
        else:
            ddi_p = float(r["Score_DDI"])

        raw_weighted = (
            a_pts * (w["arm_a"] / 25.0)
            + b_evid * (w["arm_b_evid"] / 20.0)
            + p_pts * (w["prism"] / 10.0)
            + avail * (w["avail"] / 15.0)
            + ddi_p * (w["ddi"] / 10.0)
        )
        w_sum = sum(w.values())
        raw_tot = raw_weighted * (80.0 / w_sum) if w_sum > 0 else 0.0
        tot = round(max(0.0, raw_tot), 1)

        arm_a_list.append(round(a_pts, 1))
        arm_a_notes.append("; ".join(a_note))
        arm_b_evid_list.append(round(b_evid, 1))
        prism_list.append(round(p_pts, 1))
        avail_list.append(round(avail, 1))
        ddi_list.append(round(ddi_p, 1))
        total_list.append(tot)

    df["Risk_Gate_Tier"] = df["ArmB_Risk_Gate_Tier"]
    df["Score_ArmA_Biology"] = arm_a_list
    df["ArmA_Score_Breakdown"] = arm_a_notes
    df["Score_ArmB_Clinical_Evidence"] = arm_b_evid_list
    df["Score_PRISM_SingleAgent_Signal"] = prism_list
    df["Score_Reg_Formulation_Proxy"] = avail_list
    df["Score_DDI_Compatibility"] = ddi_list
    df["Exploratory_Prioritization_Index_v44"] = total_list

    df = df.sort_values(
        by=[
            "Risk_Gate_Tier", "Exploratory_Prioritization_Index_v44",
            "Score_ArmB_Clinical_Evidence", "Score_DDI_Compatibility", "Sensitizer_Drug"
        ],
        ascending=[True, False, False, False, True],
    ).reset_index(drop=True)
    df["Rank"] = np.arange(1, len(df) + 1)
    return df


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    df_inputs = load_v44_inputs(root)
    ext_df = compute_v44_scores(df_inputs)
    prim_df = compute_v44_scores(df_inputs[df_inputs["Cohort_Tier"] == "Primary_Active_Market"].copy())

    prim_path = outputs_dir / "primary_active_matrix_v44.csv"
    ext_path = outputs_dir / "extended_matrix_with_historical_v44.csv"
    s1_path = outputs_dir / "supplementary_table_s1_v44.csv"
    s2_path = outputs_dir / "supplementary_table_s2_ctgov_adjudication_v44.csv"

    prim_df.to_csv(prim_path, index=False)
    ext_df.to_csv(ext_path, index=False)
    ext_df.to_csv(s1_path, index=False)
    pd.read_csv(processed_dir / "trial_adjudication_ctgov_v44.csv").to_csv(s2_path, index=False)
    print(f"Saved v4.4 matrices (0-80 index): primary={len(prim_df)}, extended={len(ext_df)}")


if __name__ == "__main__":
    main()
