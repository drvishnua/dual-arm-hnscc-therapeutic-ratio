"""v4.8 Pair-Level Risk-Gate Dominance + Differentiated PRISM (10/6/0) Exploratory Prioritisation Scoring Engine."""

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

GATE_SORT_ORDER = {
    "Gate_1_No_Configured_Exclusion_Flag": 1,
    "Gate_1_With_Pair_Protocol_Exclusion": 2,
    "Gate_2_Antioxidant_ROS_Caution": 3,
    "Gate_2_Antioxidant_ROS_Caution_With_Pair_Protocol_Exclusion": 4,
    "Gate_3_Regulatory_Avoid_or_OffLabel_High_Risk": 5,
    "Gate_3_Regulatory_Avoid_or_OffLabel_High_Risk_With_Pair_Protocol_Exclusion": 6,
}


def assert_filter_registry_integrity(root: Path) -> None:
    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v48.json").read_text(encoding="utf-8"))
    vetted_03 = pd.read_csv(root / "processed" / "arm_b_protectors_vetted_v48.csv")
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


def load_v48_inputs(root: Path | None = None) -> pd.DataFrame:
    if root is None:
        root = Path(__file__).resolve().parent.parent
    assert_filter_registry_integrity(root)
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"

    matrix_df = pd.read_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v48.csv")
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v48.csv")
    ddi_df = pd.read_csv(processed_dir / "ddi_pairwise_v48.csv")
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


def compute_v48_scores(
    df_inputs: pd.DataFrame,
    weights: dict[str, float] | None = None,
    nominal_os_pts: float = 0.0,
    prism_pos_cutoff: float = 0.20,
    prism_tiered_default: bool = True,
    prism_neg_cutoff: float = -0.50,
    unscreened_prism_pts: float = 0.0,
    benzydamine_ddi_override: float | None = None,
    benzydamine_evid_override: float | None = None,
    strict_rc_outcomes_only: bool = False,
    hard_ddi_penalty_pts: float = 0.0,
    penalize_pan_target_arma: bool = False,
    us_fda_only_avail: bool = False,
) -> pd.DataFrame:
    w = dict(DEFAULT_WEIGHTS if weights is None else weights)
    df = df_inputs.copy()

    arm_a_list, arm_a_notes = [], []
    arm_b_evid_list, prism_list, prism_cat_list, avail_list, ddi_list, total_list = [], [], [], [], [], []
    pair_ddi_flag_list, combined_gate_list = [], []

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
            a_pts += float(nominal_os_pts)
            a_note.append(f"Nominal_Unadjusted_OS_{nominal_os_pts:g}")
        else:
            a_note.append("No_ContOS_0")

        if penalize_pan_target_arma and bool(r.get("is_pan_target", False)):
            a_pts = a_pts * 0.5
            a_note.append("PanTarget_Halved")

        p_drug = r["Protector_Drug"]
        b_evid = float(r["ArmB_Evidence_Pts"])
        if benzydamine_evid_override is not None and p_drug == "Benzydamine":
            b_evid = float(benzydamine_evid_override)
        if strict_rc_outcomes_only and p_drug in {"BMX-001", "Pentoxifylline"}:
            b_evid = 0.0

        if bool(r["ArmB_PRISM_Evaluable"]) and pd.notna(r["ArmB_median_LFC"]):
            lfc = float(r["ArmB_median_LFC"])
            if lfc > prism_pos_cutoff:
                p_pts = -10.0
                p_cat = "Pro_Survival_Signal"
            elif lfc <= prism_neg_cutoff:
                p_pts = 10.0
                p_cat = "Reduced_Viability_Cytotoxic"
            else:
                p_pts = 6.0 if prism_tiered_default else 10.0
                p_cat = "Neutral_Viability"
        else:
            p_pts = float(unscreened_prism_pts)
            p_cat = "No_Evaluable_Matched_HNSCC_PRISM_Result"

        if us_fda_only_avail:
            avail = float(r["ArmA_US_FDA_Strict_Availability_Pts"]) + float(r["ArmB_US_FDA_Strict_Availability_Pts"])
        else:
            avail = float(r["ArmA_Availability_Pts"]) + float(r["ArmB_Availability_Pts"])

        if benzydamine_ddi_override is not None and p_drug == "Benzydamine":
            ddi_p = float(benzydamine_ddi_override)
        elif bool(r.get("Any_DDI_Caution_Flag", False)) and hard_ddi_penalty_pts != 0.0:
            ddi_p = float(hard_ddi_penalty_pts)
        else:
            ddi_p = float(r["Score_DDI"])

        if bool(r.get("Protocol_Exclusion_Flag", False)):
            p_ddi_flag = "Protocol_Exclusion"
        elif bool(r.get("Label_PD_Caution_Flag", False)):
            p_ddi_flag = "Label_PD_Caution"
        elif bool(r.get("Mechanistic_PK_Caution_Flag", False)):
            p_ddi_flag = "Mechanistic_PK_Caution"
        else:
            p_ddi_flag = "None_Identified"

        armb_gate = str(r["ArmB_Risk_Gate_Tier"])
        if p_ddi_flag == "Protocol_Exclusion":
            if armb_gate == "Gate_1_No_Configured_Exclusion_Flag":
                comb_gate = "Gate_1_With_Pair_Protocol_Exclusion"
            else:
                comb_gate = f"{armb_gate}_With_Pair_Protocol_Exclusion"
        else:
            comb_gate = armb_gate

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
        prism_cat_list.append(p_cat)
        avail_list.append(round(avail, 1))
        ddi_list.append(round(ddi_p, 1))
        pair_ddi_flag_list.append(p_ddi_flag)
        combined_gate_list.append(comb_gate)
        total_list.append(tot)

    df["Risk_Gate_Tier"] = df["ArmB_Risk_Gate_Tier"]
    df["Pair_DDI_Risk_Flag"] = pair_ddi_flag_list
    df["Combined_Pair_Risk_Gate"] = combined_gate_list
    df["_Gate_Sort_Order"] = [GATE_SORT_ORDER[g] for g in combined_gate_list]
    df["PRISM_Biological_Category"] = prism_cat_list
    df["Score_ArmA_Biology"] = arm_a_list
    df["ArmA_Score_Breakdown"] = arm_a_notes
    df["Score_ArmB_Clinical_Evidence"] = arm_b_evid_list
    df["Score_PRISM_SingleAgent_Signal"] = prism_list
    df["Score_Reg_Formulation_Proxy"] = avail_list
    df["Score_DDI_Compatibility"] = ddi_list
    df["Exploratory_Prioritization_Index_v48"] = total_list

    df = df.sort_values(
        by=[
            "_Gate_Sort_Order", "Exploratory_Prioritization_Index_v48",
            "Score_ArmB_Clinical_Evidence", "Score_DDI_Compatibility", "Sensitizer_Drug"
        ],
        ascending=[True, False, False, False, True],
    ).reset_index(drop=True)
    df = df.drop(columns=["_Gate_Sort_Order"])

    # Unit assertion: Nitroglycerin + BMX-001 must NEVER display as unflagged Gate 1
    nb = df[(df["Sensitizer_Drug"] == "NITROGLYCERIN") & (df["Protector_Drug"] == "BMX-001")]
    if not nb.empty:
        assert nb.iloc[0]["Combined_Pair_Risk_Gate"] == "Gate_1_With_Pair_Protocol_Exclusion"
        assert nb.iloc[0]["Pair_DDI_Risk_Flag"] == "Protocol_Exclusion"

    tie_keys = list(zip(df["Combined_Pair_Risk_Gate"], df["Exploratory_Prioritization_Index_v48"]))
    first_pos: dict[tuple, int] = {}
    counts: dict[tuple, int] = {}
    for idx, k in enumerate(tie_keys):
        if k not in first_pos:
            first_pos[k] = idx + 1
        counts[k] = counts.get(k, 0) + 1
    df["Rank"] = [first_pos[k] for k in tie_keys]
    df["Rank_Display"] = [f"{first_pos[k]}=" if counts[k] > 1 else f"{first_pos[k]}" for k in tie_keys]
    return df


def _test_pair_gate_dominance(df_inputs: pd.DataFrame) -> None:
    syn_g2 = df_inputs.iloc[[0]].copy()
    syn_g2["ArmB_Risk_Gate_Tier"] = "Gate_2_Antioxidant_ROS_Caution"
    syn_g2["Protocol_Exclusion_Flag"] = True
    syn_g3 = df_inputs.iloc[[0]].copy()
    syn_g3["ArmB_Risk_Gate_Tier"] = "Gate_3_Regulatory_Avoid_or_OffLabel_High_Risk"
    syn_g3["Protocol_Exclusion_Flag"] = True
    res_g2 = compute_v48_scores(syn_g2)
    res_g3 = compute_v48_scores(syn_g3)
    assert res_g2.iloc[0]["Combined_Pair_Risk_Gate"] == "Gate_2_Antioxidant_ROS_Caution_With_Pair_Protocol_Exclusion"
    assert res_g3.iloc[0]["Combined_Pair_Risk_Gate"] == "Gate_3_Regulatory_Avoid_or_OffLabel_High_Risk_With_Pair_Protocol_Exclusion"
    print("Pair-gate dominance unit test PASS (Gate_2 and Gate_3 synthetic Protocol_Exclusion_Flag rows promoted).")


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    df_inputs = load_v48_inputs(root)
    _test_pair_gate_dominance(df_inputs)
    ext_df = compute_v48_scores(df_inputs)
    prim_df = compute_v48_scores(df_inputs[df_inputs["Cohort_Tier"] == "Primary_Active_Market"].copy())

    prim_path = outputs_dir / "primary_active_matrix_v48.csv"
    ext_path = outputs_dir / "extended_matrix_with_historical_v48.csv"
    s1_path = outputs_dir / "supplementary_table_s1_v48.csv"
    s2_path = outputs_dir / "supplementary_table_s2_ctgov_adjudication_v48.csv"

    prim_df.to_csv(prim_path, index=False, lineterminator="\n")
    ext_df.to_csv(ext_path, index=False, lineterminator="\n")
    ext_df.to_csv(s1_path, index=False, lineterminator="\n")
    pd.read_csv(processed_dir / "trial_adjudication_ctgov_v48.csv").to_csv(s2_path, index=False, lineterminator="\n")
    print(f"Saved v4.8 matrices (pair-gate dominance + 10/6/0 PRISM, nominal_os=0.0): primary={len(prim_df)}, extended={len(ext_df)}")


if __name__ == "__main__":
    main()
