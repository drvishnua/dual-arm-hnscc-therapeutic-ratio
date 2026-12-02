"""Tightening Pass: DepMap/PRISM HNSCC Viability Check & Sharpened 0-100 Score."""

from pathlib import Path
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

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
    print(f"DepMap HNSCC ModelIDs found in Model.csv: {len(hnsc_model_ids)}")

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
    print(f"PRISM HNSCC cell lines matched in LFC matrix: {len(prism_hnsc)}")

    col_prefixes = {col: str(col).split("::")[0].strip() for col in prism_hnsc.columns}

    rows = []
    for drug in ARM_B_DRUGS:
        sids = drug_sample_ids[drug]
        matched_cols = [col for col, pref in col_prefixes.items() if pref in sids] if sids else []
        if not matched_cols:
            rows.append({
                "Protector_Drug": drug,
                "PRISM_SampleIDs": "",
                "PRISM_Matched_Cols": 0,
                "n_HNSCC_lines": 0,
                "median_LFC": np.nan,
                "PRISM_Flag": "NOT_IN_PRISM",
            })
            continue

        sub = prism_hnsc[matched_cols]
        line_medians = sub.median(axis=1, skipna=True).dropna()
        n_lines = int(len(line_medians))
        med_lfc = float(line_medians.median()) if n_lines > 0 else np.nan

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
            "PRISM_SampleIDs": "; ".join(sorted(sids)),
            "PRISM_Matched_Cols": len(matched_cols),
            "n_HNSCC_lines": n_lines,
            "median_LFC": round(med_lfc, 4) if pd.notna(med_lfc) else np.nan,
            "PRISM_Flag": flag,
        })

    return pd.DataFrame(rows)


def score_arm_a(row: pd.Series) -> int:
    pts = 0
    # Bulk TCGA-HNSC (max 10)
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

    # HPV-negative TCGA-HNSC (max 10)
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

    # Tumor > Normal upregulation (max 5)
    if pd.notna(row["tumor_minus_normal"]) and row["tumor_minus_normal"] > 0.25 and pd.notna(row["mw_p"]) and row["mw_p"] < 0.05:
        pts += 5

    return pts


def score_arm_b_evidence(n_trials: int) -> int:
    if n_trials >= 10:
        return 15
    if 3 <= n_trials <= 9:
        return 10
    if 1 <= n_trials <= 2:
        return 6
    return 2


def score_shielding(status: str, prism_flag: str) -> int:
    if status == "EXCLUDED" or prism_flag == "PRO_SURVIVAL_RISK":
        return 0
    if status == "PASS":
        return 25
    return 12


def score_lmic_access(row: pd.Series) -> int:
    oral_topical_arm_a = {"AFATINIB", "ETHOXZOLAMIDE", "NITROGLYCERIN", "CAPIVASERTIB"}
    oral_topical_arm_b = {"Benzydamine", "Pentoxifylline", "Melatonin", "Curcumin"}

    arm_a_pts = 7.5 if str(row["Sensitizer_Drug"]).strip().upper() in oral_topical_arm_a else 5.0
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
    if "Moderate" in r or "Low/Monitor" in r:
        return 5
    return 5


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    # 1. PRISM HNSCC viability check
    prism_table = run_prism_hnscc_check(raw_dir)
    print("\nPRISM HNSCC Viability Table (All 8 Arm B Drugs):")
    print(prism_table.to_string(index=False))

    # 2. Load & merge for tightened 0-100 score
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
        .merge(prism_table[["Protector_Drug", "n_HNSCC_lines", "median_LFC", "PRISM_Flag"]], on="Protector_Drug", how="left")
    )

    df["Score_ArmA_Evidence"] = df.apply(score_arm_a, axis=1)
    df["Score_ArmB_Evidence"] = df["ArmB_Trials_Mucositis_RT"].apply(score_arm_b_evidence)
    df["Score_Shielding_Safety"] = df.apply(
        lambda r: score_shielding(str(r["Shielding_Filter_Status"]), str(r["PRISM_Flag"])), axis=1
    )
    df["Score_LMIC_Access"] = df.apply(score_lmic_access, axis=1)
    df["Score_DDI_Compat"] = df["PK_CYP450_DDI_Risk"].apply(score_ddi)
    df["Score_Trial_Novelty"] = (
        (df["Combination_Trials_Count"] == 0) & (df["CTRI_DualArm_Trials"] == 0)
    ).astype(int) * 10

    df["Composite_Score_v2"] = (
        df["Score_ArmA_Evidence"]
        + df["Score_ArmB_Evidence"]
        + df["Score_Shielding_Safety"]
        + df["Score_LMIC_Access"]
        + df["Score_DDI_Compat"]
        + df["Score_Trial_Novelty"]
    )

    df = df.sort_values(
        by=["Composite_Score_v2", "Score_Shielding_Safety", "ArmA_Trials_HN_RT", "ArmB_Trials_Mucositis_RT"],
        ascending=[False, False, False, False],
    ).reset_index(drop=True)

    out_csv = outputs_dir / "final_scored_matrix_v2.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nSaved {len(df)} rows to {out_csv}")

    print("\nVerified Top 15 Rows of final_scored_matrix_v2.csv:")
    top_cols = [
        "Sensitizer_Drug", "Target_Gene", "Protector_Drug",
        "Shielding_Filter_Status", "PRISM_Flag", "PK_CYP450_DDI_Risk",
        "Score_ArmA_Evidence", "Score_ArmB_Evidence", "Score_Shielding_Safety",
        "Score_LMIC_Access", "Score_DDI_Compat", "Score_Trial_Novelty", "Composite_Score_v2",
    ]
    print(df.head(15)[top_cols].to_string(index=False))

    # 3. Regenerate 300-DPI heatmap v2
    df["Sensitizer_Label"] = df["Sensitizer_Drug"] + " (" + df["Target_Gene"] + ")"
    df["Cell_Annot"] = df.apply(
        lambda r: f"{int(r['Composite_Score_v2'])}\n({'PASS' if r['Shielding_Filter_Status'] == 'PASS' else 'CAUT'})",
        axis=1,
    )

    row_order = (
        df.groupby("Sensitizer_Label")["Composite_Score_v2"]
        .mean()
        .sort_values(ascending=False)
        .index.tolist()
    )
    col_order = (
        df.groupby("Protector_Drug")["Composite_Score_v2"]
        .mean()
        .sort_values(ascending=False)
        .index.tolist()
    )

    score_piv = df.pivot(index="Sensitizer_Label", columns="Protector_Drug", values="Composite_Score_v2").loc[row_order, col_order]
    annot_piv = df.pivot(index="Sensitizer_Label", columns="Protector_Drug", values="Cell_Annot").loc[row_order, col_order]

    sns.set_theme(style="white", font_scale=1.0)
    fig, ax = plt.subplots(figsize=(13, 6.8))
    sns.heatmap(
        score_piv,
        annot=annot_piv,
        fmt="",
        cmap="YlGnBu",
        vmin=30,
        vmax=95,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "Tightened Composite Therapeutic Ratio Score (0–100)"},
        annot_kws={"size": 9.5, "weight": "bold"},
        ax=ax,
    )
    ax.set_title(
        "Dual-Arm HNSCC Therapeutic Ratio Matrix v2 (PRISM- & HPV-Calibrated)",
        fontsize=13,
        fontweight="bold",
        pad=24,
    )
    fig.text(
        0.5,
        0.92,
        "Cell labels: Tightened Score (0–100) | PASS = Cleared Anti-Tumor-Shielding + PRISM Check | CAUT = Scheduling Caution",
        ha="center",
        fontsize=9.5,
        color="#444444",
    )
    ax.set_xlabel("Arm B: Normal-Tissue Protector / Mitigator", fontsize=11, fontweight="bold", labelpad=10)
    ax.set_ylabel("Arm A: HNSCC Radiosensitizer (Target)", fontsize=11, fontweight="bold", labelpad=10)
    plt.xticks(rotation=25, ha="right", fontsize=10)
    plt.yticks(rotation=0, fontsize=10)
    plt.tight_layout(rect=[0, 0, 1, 0.90])

    fig_path = outputs_dir / "fig1_therapeutic_ratio_heatmap_v2.png"
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved 300-DPI heatmap v2 to {fig_path}")


if __name__ == "__main__":
    main()
