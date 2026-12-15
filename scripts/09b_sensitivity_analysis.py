"""v4.8 Recomputed Structural + Evidence-Validity + Status/Eligibility Sensitivity Suite (E0-E8, S_Status1-S_Status5)."""

import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

_MOD_PATH = Path(__file__).resolve().parent / "09_tighten_depmap_and_score.py"
_SPEC = importlib.util.spec_from_file_location("score_v46", _MOD_PATH)
_SCORE_MOD = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_SCORE_MOD)

DEFAULT_WEIGHTS = _SCORE_MOD.DEFAULT_WEIGHTS
load_v48_inputs = _SCORE_MOD.load_v48_inputs
compute_v48_scores = _SCORE_MOD.compute_v48_scores


def _pair_key(df: pd.DataFrame) -> pd.Series:
    return df["Sensitizer_Drug"] + " + " + df["Protector_Drug"]


def compare_to_baseline(base_df: pd.DataFrame, alt_df: pd.DataFrame) -> tuple[float, float, str, int]:
    b = base_df.copy()
    a = alt_df.copy()
    b["pair"] = _pair_key(b)
    a["pair"] = _pair_key(a)
    col_b = "Exploratory_Prioritization_Index_v48" if "Exploratory_Prioritization_Index_v48" in b.columns else "Exploratory_Prioritization_Index_v46"
    col_a = "Exploratory_Prioritization_Index_v48" if "Exploratory_Prioritization_Index_v48" in a.columns else "Exploratory_Prioritization_Index_v46"
    m = b[["pair", col_b]].rename(columns={col_b: "score_base"}).merge(
        a[["pair", col_a]].rename(columns={col_a: "score_alt"}), on="pair"
    )
    rho = float(spearmanr(m["score_base"], m["score_alt"]).statistic)
    top5_base = set(b.head(5)["pair"])
    top5_alt = set(a.head(5)["pair"])
    top5_overlap = len(top5_base & top5_alt) / 5.0
    t1_pairs = a[a["Rank"] == 1]["pair"].tolist()
    if len(t1_pairs) > 1:
        prots = list(dict.fromkeys(p.split(" + ")[1] for p in t1_pairs))
        if len(prots) == 1:
            sens_str = "/".join(p.split(" + ")[0] for p in t1_pairs)
            top1_alt = f"{sens_str} + {prots[0]} ({len(t1_pairs)}-way tie)"
        else:
            top1_alt = "; ".join(t1_pairs) + f" ({len(t1_pairs)}-way tie)"
    else:
        top1_alt = str(t1_pairs[0])
    return round(rho, 4), round(top5_overlap, 4), top1_alt, len(m)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    df_all = load_v48_inputs(root)
    df_prim = df_all[df_all["Cohort_Tier"] == "Primary_Active_Market"].copy()
    base_prim = compute_v48_scores(df_prim)

    rows = []

    # 1. Monte Carlo +/-25% weight perturbation (1,000 draws)
    rng = np.random.default_rng(42)
    mc_rhos, mc_top5, mc_top1 = [], [], []
    for _ in range(1000):
        w_mc = {k: float(v * rng.uniform(0.75, 1.25)) for k, v in DEFAULT_WEIGHTS.items()}
        alt = compute_v48_scores(df_prim, weights=w_mc)
        rho, t5, t1, _ = compare_to_baseline(base_prim, alt)
        mc_rhos.append(rho)
        mc_top5.append(t5)
        mc_top1.append(t1)
    rows.append({
        "Analysis_Group": "Monte_Carlo_25pct_1000draws",
        "Sensitivity_Type": "Index_Weight_Perturbation",
        "Scenario": "Median (Min-Max)",
        "Spearman_Rho": round(float(np.median(mc_rhos)), 4),
        "Rho_Range_Or_Note": f"{min(mc_rhos):.4f}-{max(mc_rhos):.4f}",
        "Top5_Overlap": round(float(np.mean(mc_top5)), 4),
        "Top1_Pair": max(set(mc_top1), key=mc_top1.count),
        "N_Shared_Pairs": len(base_prim),
    })

    # 2. Leave-One-Domain-Out (5 numeric domains)
    for dom in DEFAULT_WEIGHTS:
        w_lodo = dict(DEFAULT_WEIGHTS)
        w_lodo[dom] = 0.0
        alt = compute_v48_scores(df_prim, weights=w_lodo)
        rho, t5, t1, n_sh = compare_to_baseline(base_prim, alt)
        rows.append({
            "Analysis_Group": "LODO_Domain_Drop",
            "Sensitivity_Type": "Index_Structural_Drop",
            "Scenario": f"Drop_{dom}",
            "Spearman_Rho": rho,
            "Rho_Range_Or_Note": f"Dropped {dom}",
            "Top5_Overlap": t5,
            "Top1_Pair": t1,
            "N_Shared_Pairs": n_sh,
        })

    # 3a. Equal-Weight Binary PRISM Sensitivity (10/10 for cytotoxic & neutral across 0.00..+0.30)
    for p_cut in (0.00, 0.10, 0.20, 0.30):
        alt = compute_v48_scores(df_prim, prism_pos_cutoff=p_cut, prism_tiered_default=False)
        rho, t5, t1, n_sh = compare_to_baseline(base_prim, alt)
        rows.append({
            "Analysis_Group": "PRISM_Equal_Weight_Binary_10_10",
            "Sensitivity_Type": "PRISM_Model_Comparison",
            "Scenario": f"pos_cutoff={p_cut:+.2f}",
            "Spearman_Rho": rho,
            "Rho_Range_Or_Note": "Equal-weight 10/10 binary vs differentiated 10/6 baseline",
            "Top5_Overlap": t5,
            "Top1_Pair": t1,
            "N_Shared_Pairs": n_sh,
        })

    # 3b. Differentiated PRISM Tiered Cutoff Grid (3x3)
    for n_cut in (-0.30, -0.50, -0.70):
        for p_cut in (0.10, 0.20, 0.30):
            alt = compute_v48_scores(df_prim, prism_pos_cutoff=p_cut, prism_tiered_default=True, prism_neg_cutoff=n_cut)
            rho, t5, t1, n_sh = compare_to_baseline(base_prim, alt)
            rows.append({
                "Analysis_Group": "PRISM_Tiered_Viability_Grid",
                "Sensitivity_Type": "PRISM_Cutoff_Sensitivity",
                "Scenario": f"neg={n_cut:+.2f}, pos={p_cut:+.2f}",
                "Spearman_Rho": rho,
                "Rho_Range_Or_Note": "10 pts if <= neg_cut (cytotoxic), 6 pts (neutral)",
                "Top5_Overlap": t5,
                "Top1_Pair": t1,
                "N_Shared_Pairs": n_sh,
            })

    # 4. Historical Ethoxzolamide inclusion (48 vs 40)
    ext_48 = compute_v48_scores(df_all)
    rho_48, t5_48, t1_48, n_sh_48 = compare_to_baseline(base_prim, ext_48)
    rows.append({
        "Analysis_Group": "Historical_Inclusion_Sensitivity",
        "Sensitivity_Type": "Cohort_Extension",
        "Scenario": "S_Include_Historical_Ethoxzolamide_48pairs",
        "Spearman_Rho": rho_48,
        "Rho_Range_Or_Note": "48-pair vs 40-pair shared-pair Spearman rho & true top-5 overlap",
        "Top5_Overlap": t5_48,
        "Top1_Pair": t1_48,
        "N_Shared_Pairs": n_sh_48,
    })

    # 5. Evidence-Validity Perturbation Scenarios (E0-E7)
    evid_specs = [
        ("E0_Allow_Nominal_OS_3pt", df_prim, dict(nominal_os_pts=3.0), "Award +3.0 pts for nominal unadjusted OS p<0.05 (vs 0.0 default)"),
        ("E1_Zero_Benzydamine_Topical_DDI", df_prim, dict(benzydamine_ddi_override=0.0), "Set Benzydamine topical DDI bonus 7.0 -> 0.0"),
        ("E2_Benzydamine_CRT_Suggestion_Downgrade", df_prim, dict(benzydamine_evid_override=14.0), "Downgrade Benzydamine 20.0 -> 14.0 reflecting MASCC/ISOO CRT suggestion vs mod-dose RT recommendation"),
        ("E3_Strict_Randomized_Controlled_Outcomes_Only", df_prim, dict(strict_rc_outcomes_only=True), "Set non-randomized BMX-001 (3.0->0.0) & co-intervention Pentoxifylline (4.0->0.0)"),
        ("E4_Indirect_NSCLC_Evidence_Exclude_Nitroglycerin", df_prim[df_prim["Sensitizer_Drug"] != "NITROGLYCERIN"].copy(), dict(), "Exclude Nitroglycerin (32 pairs vs 40 baseline)"),
        ("E5_Penalize_PanTarget_ArmA", df_prim, dict(penalize_pan_target_arma=True), "Halve Arm A biology points for non-selective pan-inhibitors"),
        ("E6_Strict_US_FDA_Only_All_Drugs", df_prim, dict(us_fda_only_avail=True), "Uniform US FDA-only availability across all 14 drugs (Benzydamine/Melatonin/Curcumin/Ethoxzolamide=0)"),
        ("E7_HardPenalty_DDI_ProtocolExcl_Minus10", df_prim, dict(hard_ddi_penalty_pts=-10.0), "Assign -10.0 penalty to Any_DDI_Caution_Flag pairs"),
    ]
    for name, sub_df, kw, note in evid_specs:
        alt = compute_v48_scores(sub_df, **kw)
        rho, t5, t1, n_sh = compare_to_baseline(base_prim, alt)
        rows.append({
            "Analysis_Group": "Evidence_Validity_Sensitivity",
            "Sensitivity_Type": "Evidence_Assumption_Perturbation",
            "Scenario": name,
            "Spearman_Rho": rho,
            "Rho_Range_Or_Note": note,
            "Top5_Overlap": t5,
            "Top1_Pair": t1,
            "N_Shared_Pairs": n_sh,
        })

    # E8: Descriptive Registry Display Only (explicitly NOT an index rank-robustness test)
    arm_a_sum = pd.read_csv(processed_dir / "arm_a_ctgov_summary_v48.csv").set_index("Sensitizer_Drug")
    df_e8 = df_prim.copy()
    df_e8["ArmA_Adjudicated_Trials_HN_RT"] = df_e8["Sensitizer_Drug"].map(arm_a_sum["Standard_Concurrent"].to_dict())
    alt_e8 = compute_v48_scores(df_e8)
    rho_e8, t5_e8, t1_e8, n_sh_e8 = compare_to_baseline(base_prim, alt_e8)
    rows.append({
        "Analysis_Group": "Descriptive_Registry_Sensitivity",
        "Sensitivity_Type": "Descriptive_Registry_Display_Only",
        "Scenario": "E8_Descriptive_Registry_Display_Sensitivity_Exclude_Conditional_ArmA",
        "Spearman_Rho": rho_e8,
        "Rho_Range_Or_Note": "Descriptive registry display only (Arm A scoring does not consume registry counts)",
        "Top5_Overlap": t5_e8,
        "Top1_Pair": t1_e8,
        "N_Shared_Pairs": n_sh_e8,
    })

    # 6. v4.8 Status & Eligibility Sensitivities (S_Status1 - S_Status5)
    adj_df = pd.read_csv(processed_dir / "trial_adjudication_ctgov_v48.csv")
    elig_ab = adj_df[(adj_df["Query_Type"].isin(["ArmA_HNSCC_Concurrent_RT", "ArmB_Mucositis_RT"])) & (adj_df["Arm_Level_Eligibility_Adjudicated"] == True)]
    n_elig_all = len(elig_ab)
    n_no_term = int((~elig_ab["Registry_Status_Category"].isin(["Terminated_With_Results", "Terminated_No_Results"])).sum())
    n_no_unk = int((elig_ab["Registry_Status_Category"] != "Unknown").sum())
    elig_b = adj_df[(adj_df["Query_Type"] == "ArmB_Mucositis_RT") & (adj_df["Arm_Level_Eligibility_Adjudicated"] == True)]
    n_b_all = len(elig_b)
    n_b_no_unspec = int((elig_b["Anatomical_Site_Category"] != "HN_Cancer_Histology_Unspecified").sum())

    rows.append({
        "Analysis_Group": "Status_Eligibility_Sensitivity",
        "Sensitivity_Type": "Descriptive_Registry_Display_Only",
        "Scenario": "S_Status1_Exclude_Terminated_Registry_Display",
        "Spearman_Rho": 1.0,
        "Rho_Range_Or_Note": f"Adjudicated Arm A+B records: {n_no_term}/{n_elig_all} after excluding Terminated (index unchanged)",
        "Top5_Overlap": 1.0,
        "Top1_Pair": compare_to_baseline(base_prim, base_prim)[2],
        "N_Shared_Pairs": len(base_prim),
    })
    rows.append({
        "Analysis_Group": "Status_Eligibility_Sensitivity",
        "Sensitivity_Type": "Descriptive_Registry_Display_Only",
        "Scenario": "S_Status2_Exclude_Unknown_Status_Registry_Display",
        "Spearman_Rho": 1.0,
        "Rho_Range_Or_Note": f"Adjudicated Arm A+B records: {n_no_unk}/{n_elig_all} after excluding Unknown status (index unchanged)",
        "Top5_Overlap": 1.0,
        "Top1_Pair": compare_to_baseline(base_prim, base_prim)[2],
        "N_Shared_Pairs": len(base_prim),
    })

    df_s3 = df_prim.copy()
    s3_evid_map = {"Avasopasem": 12.0, "BMX-001": 6.0}
    df_s3["ArmB_Evidence_Pts"] = df_s3["Protector_Drug"].map(lambda x: s3_evid_map.get(x, 0.0))
    alt_s3 = compute_v48_scores(df_s3)
    rho_s3, t5_s3, t1_s3, n_sh_s3 = compare_to_baseline(base_prim, alt_s3)
    rows.append({
        "Analysis_Group": "Status_Eligibility_Sensitivity",
        "Sensitivity_Type": "Index_Ranking_Perturbation",
        "Scenario": "S_Status3_Completed_With_Posted_Results_Only_Evidence",
        "Spearman_Rho": rho_s3,
        "Rho_Range_Or_Note": "Arm B evidence scored strictly from Completed_With_Results CT.gov records (Avasopasem=12.0, BMX-001=6.0, others=0.0)",
        "Top5_Overlap": t5_s3,
        "Top1_Pair": t1_s3,
        "N_Shared_Pairs": n_sh_s3,
    })

    rows.append({
        "Analysis_Group": "Status_Eligibility_Sensitivity",
        "Sensitivity_Type": "Descriptive_Registry_Display_Only",
        "Scenario": "S_Status4_Exclude_Histology_Unspecified_ArmB_Display",
        "Spearman_Rho": 1.0,
        "Rho_Range_Or_Note": f"Adjudicated Arm B records: {n_b_no_unspec}/{n_b_all} after excluding HN_Cancer_Histology_Unspecified (index unchanged)",
        "Top5_Overlap": 1.0,
        "Top1_Pair": compare_to_baseline(base_prim, base_prim)[2],
        "N_Shared_Pairs": len(base_prim),
    })

    v46_path = root / "outputs" / "primary_active_matrix_v46.csv"
    if not v46_path.exists():
        v46_path = root / "outputs" / "archive_v1_v46" / "primary_active_matrix_v46.csv"
    v46_prim = pd.read_csv(v46_path)
    rho_s5, t5_s5, t1_s5, n_sh_s5 = compare_to_baseline(v46_prim, base_prim)
    rows.append({
        "Analysis_Group": "Status_Eligibility_Sensitivity",
        "Sensitivity_Type": "Index_Ranking_Perturbation",
        "Scenario": "S_Status5_Post_Status_Corrected_Vs_v46_Baseline",
        "Spearman_Rho": rho_s5,
        "Rho_Range_Or_Note": "v4.8 status-corrected baseline vs v4.6 baseline",
        "Top5_Overlap": t5_s5,
        "Top1_Pair": t1_s5,
        "N_Shared_Pairs": n_sh_s5,
    })

    n_enrol_inv = int((adj_df["Registry_Status_Category"] == "Enrolling_By_Invitation").sum())
    n_zero_term_susp = int((adj_df["Eligibility_Exclusion_Reason"] == "Excluded_Zero_Enrolment_Terminated_Or_Suspended").sum())
    n_wd = int((adj_df["Eligibility_Exclusion_Reason"] == "Excluded_Withdrawn").sum())
    rows.append({
        "Analysis_Group": "Status_Eligibility_Sensitivity",
        "Sensitivity_Type": "Descriptive_Registry_Display_Only",
        "Scenario": "S_Status6_14Value_Status_Handler_ZeroEnrol_Separate",
        "Spearman_Rho": 1.0,
        "Rho_Range_Or_Note": f"14-value status handler: Enrolling_By_Invitation={n_enrol_inv}, Excluded_Zero_Enrolment_Terminated_Or_Suspended={n_zero_term_susp}, Excluded_Withdrawn={n_wd} (weights unchanged)",
        "Top5_Overlap": 1.0,
        "Top1_Pair": compare_to_baseline(base_prim, base_prim)[2],
        "N_Shared_Pairs": len(base_prim),
    })

    out_df = pd.DataFrame(rows)
    out_path = processed_dir / "sensitivity_suite_v48.csv"
    out_df.to_csv(out_path, index=False, lineterminator="\n")
    print(f"Saved {len(out_df)} computed v4.8 sensitivity rows to {out_path}")


if __name__ == "__main__":
    main()
