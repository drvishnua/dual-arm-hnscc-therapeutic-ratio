"""v4.1 Non-Redundant Exploratory Prioritization Scoring Engine."""

from pathlib import Path
import numpy as np
import pandas as pd

DEFAULT_WEIGHTS = {
    "arm_a": 25.0,
    "arm_b_evid": 20.0,
    "safety": 20.0,
    "prism": 10.0,
    "avail": 15.0,
    "ddi": 10.0,
}


def load_v41_inputs(root: Path | None = None) -> pd.DataFrame:
    if root is None:
        root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"

    matrix_df = pd.read_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v41.csv")
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v41.csv")
    ddi_df = pd.read_csv(processed_dir / "ddi_pairwise_v41.csv")

    t_cols = [
        "symbol", "n_paired", "paired_median_diff", "paired_wilcoxon_p", "paired_wilcoxon_q_bh",
        "os_med_hr", "os_med_p", "os_med_q_bh", "os_med_ph_p", "os_med_ph_violated",
        "os_cont_hr", "os_cont_p", "os_cont_q_bh", "os_cont_ph_p", "os_cont_ph_violated",
        "pfi_cont_hr", "pfi_cont_p", "pfi_cont_q_bh", "pfi_cont_ph_p", "pfi_cont_ph_violated",
    ]
    merged = matrix_df.merge(targets_df[t_cols], left_on="Target_Gene", right_on="symbol", how="left")
    # Ensure DDI_Score and DDI_Category come cleanly from ddi_pairwise_v41.csv
    ddi_sub = ddi_df[["Sensitizer_Drug", "Protector_Drug", "DDI_Category", "DDI_Score"]].rename(
        columns={"DDI_Category": "_ddi_cat", "DDI_Score": "_ddi_score"}
    )
    merged = merged.merge(ddi_sub, on=["Sensitizer_Drug", "Protector_Drug"], how="left")
    merged["DDI_Category"] = merged["_ddi_cat"].fillna(merged["DDI_Category"])
    merged["DDI_Score"] = merged["_ddi_score"].fillna(merged["DDI_Score"])
    return merged.drop(columns=["_ddi_cat", "_ddi_score"], errors="ignore")


def compute_v41_scores(
    df_inputs: pd.DataFrame,
    weights: dict[str, float] | None = None,
    prism_pos_cutoff: float = 0.20,
    prism_neg_bonus: bool = False,
    prism_neg_cutoff: float = -0.50,
    unscreened_prism_pts: float = 0.0,
    missing_ddi_pts: float = 4.0,
    melatonin_safety_pts: float = 10.0,
    avasopasem_evid_pts: float = 12.0,
) -> pd.DataFrame:
    w = dict(DEFAULT_WEIGHTS if weights is None else weights)
    df = df_inputs.copy()

    arm_a_pts_list = []
    arm_a_notes = []
    arm_b_evid_list = []
    safety_list = []
    prism_list = []
    avail_list = []
    ddi_list = []
    total_list = []

    for _, r in df.iterrows():
        # 1. Arm A Paired Expression (15) + Model-Matched Continuous OS (10 or 3 nominal)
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

        # 2. Arm B Clinical Evidence (20)
        b_evid = float(avasopasem_evid_pts if r["Protector_Drug"] == "Avasopasem" else r["ArmB_Evidence_Pts"])

        # 3. Independent Regulatory & Mechanistic Risk Gating (20)
        saf = float(melatonin_safety_pts if r["Protector_Drug"] == "Melatonin" else r["ArmB_Safety_Tier_v41_Pts"])

        # 4. Single-Agent PRISM Viability Check (10)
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

        # 5. Regulatory & Formulation Status Proxy (15)
        avail = float(round(float(r["ArmA_Availability_Pts"]) + float(r["ArmB_Availability_Pts"])))

        # 6. Structured Pairwise DDI Screen (10)
        if r["DDI_Category"] == "Individual_Agent_Pathway_Screen_No_Predicted_Major_Clash_Unstudied_Pair":
            ddi_p = float(missing_ddi_pts)
        else:
            ddi_p = float(r["DDI_Score"])

        # Weighted total (normalized if weights != DEFAULT_WEIGHTS)
        raw_weighted = (
            a_pts * (w["arm_a"] / 25.0)
            + b_evid * (w["arm_b_evid"] / 20.0)
            + saf * (w["safety"] / 20.0)
            + p_pts * (w["prism"] / 10.0)
            + avail * (w["avail"] / 15.0)
            + ddi_p * (w["ddi"] / 10.0)
        )
        w_sum = sum(w.values())
        tot = raw_weighted * (100.0 / w_sum) if w_sum > 0 else 0.0

        arm_a_pts_list.append(round(a_pts, 2))
        arm_a_notes.append("; ".join(a_note))
        arm_b_evid_list.append(round(b_evid, 2))
        safety_list.append(round(saf, 2))
        prism_list.append(round(p_pts, 2))
        avail_list.append(round(avail, 2))
        ddi_list.append(round(ddi_p, 2))
        total_list.append(round(tot, 2))

    df["ArmA_Score_25"] = arm_a_pts_list
    df["ArmA_Score_Breakdown"] = arm_a_notes
    df["ArmB_Evid_Score_20"] = arm_b_evid_list
    df["Safety_Gating_Score_20"] = safety_list
    df["PRISM_Viability_Score_10"] = prism_list
    df["Regulatory_Availability_Proxy_15"] = avail_list
    df["DDI_Screen_Score_10"] = ddi_list
    df["Exploratory_Prioritization_Index_v41"] = total_list

    df = df.sort_values(
        by=["Exploratory_Prioritization_Index_v41", "Safety_Gating_Score_20", "ArmB_Evid_Score_20", "DDI_Screen_Score_10", "Sensitizer_Drug"],
        ascending=[False, False, False, False, True],
    ).reset_index(drop=True)
    df["Rank"] = np.arange(1, len(df) + 1)
    return df


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    outputs_dir = root / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    df_inputs = load_v41_inputs(root)
    ext_df = compute_v41_scores(df_inputs)
    prim_df = compute_v41_scores(df_inputs[df_inputs["Cohort_Tier"] == "Primary_Active_Market"].copy())

    prim_path = outputs_dir / "primary_active_matrix_v41.csv"
    ext_path = outputs_dir / "extended_matrix_with_historical_v41.csv"
    prim_df.to_csv(prim_path, index=False)
    ext_df.to_csv(ext_path, index=False)

    print(f"Saved {len(prim_df)} primary active pairs to {prim_path}")
    print(f"Saved {len(ext_df)} extended pairs (with historical Ethoxzolamide) to {ext_path}")


if __name__ == "__main__":
    main()
