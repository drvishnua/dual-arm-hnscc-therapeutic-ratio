"""Upgrade 4: Composite Therapeutic Ratio Score (0-100) & Publication Heatmap."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def score_arm_a(row: pd.Series) -> int:
    score = 0
    t_minus_n = row.get("tumor_minus_normal")
    mw_p = row.get("mw_p")
    if pd.notna(t_minus_n) and float(t_minus_n) > 0:
        score += 10
        if pd.notna(mw_p) and float(mw_p) < 0.01:
            score += 5

    os_hr = row.get("hpv_neg_os_hr")
    pfi_hr = row.get("hpv_neg_pfi_hr")
    os_gt1 = pd.notna(os_hr) and float(os_hr) > 1.0
    pfi_gt1 = pd.notna(pfi_hr) and float(pfi_hr) > 1.0
    if os_gt1 or pfi_gt1:
        score += 10
    if os_gt1 and pfi_gt1:
        score += 5
    return score


def score_lmic(row: pd.Series) -> int:
    tier_pts = 10 if str(row["ArmB_Tier"]).startswith("Tier 1") else 4
    oral_topical_sens = {"AFATINIB", "ETHOXZOLAMIDE", "NITROGLYCERIN", "CAPIVASERTIB"}
    sens_pts = 10 if str(row["Sensitizer_Drug"]).strip().upper() in oral_topical_sens else 5
    return tier_pts + sens_pts


def score_shielding(status: str) -> int:
    if status == "PASS":
        return 25
    if status == "CAUTION":
        return 12
    return 0


def score_ddi(risk: str) -> int:
    r = str(risk)
    if r == "Low DDI Risk":
        return 15
    if "Low/Monitor" in r:
        return 10
    if "Moderate DDI" in r:
        return 6
    if "Moderate/High" in r:
        return 2
    return 5


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    matrix_df = pd.read_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix.csv")
    hpv_df = pd.read_csv(processed_dir / "arm_a_hpv_stratified.csv")[
        ["symbol", "hpv_neg_os_hr", "hpv_neg_pfi_hr", "hpv_neg_os_lr_p", "hpv_neg_pfi_lr_p"]
    ]
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets.csv")[
        ["symbol", "tumor_minus_normal", "mw_p"]
    ]

    df = (
        matrix_df
        .merge(targets_df, left_on="Target_Gene", right_on="symbol", how="left")
        .merge(hpv_df, left_on="Target_Gene", right_on="symbol", how="left", suffixes=("", "_hpv"))
    )

    df["Score_ArmA_Evidence"] = df.apply(score_arm_a, axis=1)
    df["Score_LMIC_Access"] = df.apply(score_lmic, axis=1)
    df["Score_Shielding_Safety"] = df["Shielding_Filter_Status"].apply(score_shielding)
    df["Score_DDI_Compat"] = df["PK_CYP450_DDI_Risk"].apply(score_ddi)
    df["Score_Trial_Novelty"] = (
        (df["Combination_Trials_Count"] == 0) & (df["CTRI_DualArm_Trials"] == 0)
    ).astype(int) * 10

    df["Composite_Therapeutic_Ratio_Score"] = (
        df["Score_ArmA_Evidence"]
        + df["Score_LMIC_Access"]
        + df["Score_Shielding_Safety"]
        + df["Score_DDI_Compat"]
        + df["Score_Trial_Novelty"]
    )

    df = df.sort_values(
        by=["Composite_Therapeutic_Ratio_Score", "Score_Shielding_Safety", "ArmA_Trials_HN_RT", "ArmB_Trials_Mucositis_RT"],
        ascending=[False, False, False, False],
    ).reset_index(drop=True)

    out_csv = outputs_dir / "final_scored_matrix.csv"
    df.to_csv(out_csv, index=False)
    print(f"Saved {len(df)} scored pairs to {out_csv}")
    print("\nTop 15 Composite Therapeutic Ratio Scored Pairs:")
    cols = [
        "Sensitizer_Drug", "Target_Gene", "Protector_Drug",
        "Shielding_Filter_Status", "PK_CYP450_DDI_Risk",
        "Score_ArmA_Evidence", "Score_LMIC_Access", "Score_Shielding_Safety",
        "Score_DDI_Compat", "Score_Trial_Novelty", "Composite_Therapeutic_Ratio_Score",
    ]
    print(df.head(15)[cols].to_string(index=False))

    # Build heatmap matrices ordered by mean composite score
    df["Sensitizer_Label"] = df["Sensitizer_Drug"] + " (" + df["Target_Gene"] + ")"
    df["Cell_Annot"] = df.apply(
        lambda r: f"{int(r['Composite_Therapeutic_Ratio_Score'])}\n({'PASS' if r['Shielding_Filter_Status'] == 'PASS' else 'CAUT'})",
        axis=1,
    )

    row_order = (
        df.groupby("Sensitizer_Label")["Composite_Therapeutic_Ratio_Score"]
        .mean()
        .sort_values(ascending=False)
        .index.tolist()
    )
    col_order = (
        df.groupby("Protector_Drug")["Composite_Therapeutic_Ratio_Score"]
        .mean()
        .sort_values(ascending=False)
        .index.tolist()
    )

    score_piv = df.pivot(index="Sensitizer_Label", columns="Protector_Drug", values="Composite_Therapeutic_Ratio_Score").loc[row_order, col_order]
    annot_piv = df.pivot(index="Sensitizer_Label", columns="Protector_Drug", values="Cell_Annot").loc[row_order, col_order]

    sns.set_theme(style="white", font_scale=1.0)
    fig, ax = plt.subplots(figsize=(13, 6.8))
    sns.heatmap(
        score_piv,
        annot=annot_piv,
        fmt="",
        cmap="YlGnBu",
        vmin=35,
        vmax=100,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "Composite Therapeutic Ratio Score (0–100)"},
        annot_kws={"size": 9.5, "weight": "bold"},
        ax=ax,
    )
    ax.set_title(
        "Dual-Arm HNSCC Therapeutic Ratio Matrix (Radiosensitizer × Normal-Tissue Protector)",
        fontsize=13,
        fontweight="bold",
        pad=24,
    )
    fig.text(
        0.5,
        0.92,
        "Cell labels: Composite Score (0–100) | PASS = Cleared Anti-Tumor-Shielding Filter | CAUT = Scheduling Caution (Post-RT / Topical)",
        ha="center",
        fontsize=9.5,
        color="#444444",
    )
    ax.set_xlabel("Arm B: Normal-Tissue Protector / Mitigator", fontsize=11, fontweight="bold", labelpad=10)
    ax.set_ylabel("Arm A: HNSCC Radiosensitizer (Target)", fontsize=11, fontweight="bold", labelpad=10)
    plt.xticks(rotation=25, ha="right", fontsize=10)
    plt.yticks(rotation=0, fontsize=10)
    plt.tight_layout(rect=[0, 0, 1, 0.90])

    fig_path = outputs_dir / "fig1_therapeutic_ratio_heatmap.png"
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved 300-DPI heatmap to {fig_path}")


if __name__ == "__main__":
    main()
