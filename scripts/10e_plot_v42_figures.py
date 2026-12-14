"""v4.2 Honest 300-DPI British-English Publication Figures."""

from pathlib import Path
import re
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
plt.rcParams["axes.unicode_minus"] = False


def cell_code(row: pd.Series) -> str:
    saf = float(row["Score_Reg_Mech_Gating"])
    prism_eval = bool(row["ArmB_PRISM_Evaluable"])
    if saf == 20.0 and prism_eval:
        return "REG-OK | P-NP"
    if saf == 20.0 and not prism_eval:
        return "REG-OK | NO-P"
    if saf == 10.0 and prism_eval:
        return "ROS-C | P-NP"
    return "REG-X | NO-P"


def fmt_score(val: float, hard_flag: bool) -> str:
    s = f"{val:.1f}" if abs(val - round(val)) > 1e-6 else f"{val:.1f}"
    return f"{s}*" if hard_flag else s


def plot_fig1(outputs_dir: Path) -> None:
    ext_df = pd.read_csv(outputs_dir / "extended_matrix_with_historical_v42.csv")
    prim_df = pd.read_csv(outputs_dir / "primary_active_matrix_v42.csv")

    prim_sens_order = (
        prim_df.groupby("Sensitizer_INN")["Exploratory_Prioritization_Index_v42"]
        .mean()
        .sort_values(ascending=False)
        .index.tolist()
    )
    hist_sens = [s for s in ext_df["Sensitizer_INN"].unique() if s not in prim_sens_order]
    sens_order = prim_sens_order + hist_sens

    prot_order = (
        prim_df.groupby("Protector_Drug")["Exploratory_Prioritization_Index_v42"]
        .mean()
        .sort_values(ascending=False)
        .index.tolist()
    )

    sens_labels = {}
    for _, r in ext_df.drop_duplicates("Sensitizer_INN").iterrows():
        suffix = " [Hist./Discont.]" if r["Cohort_Tier"] == "Historical_Sensitivity_Extension" else ""
        sens_labels[r["Sensitizer_INN"]] = f"{r['Sensitizer_INN']} ({r['Target_Gene']}){suffix}"

    ext_df["Cell_Code"] = ext_df.apply(cell_code, axis=1)
    piv_score = ext_df.pivot(index="Sensitizer_INN", columns="Protector_Drug", values="Exploratory_Prioritization_Index_v42").loc[sens_order, prot_order]
    piv_code = ext_df.pivot(index="Sensitizer_INN", columns="Protector_Drug", values="Cell_Code").loc[sens_order, prot_order]
    piv_hard = ext_df.pivot(index="Sensitizer_INN", columns="Protector_Drug", values="Hard_DDI_or_Protocol_Caution_Flag").loc[sens_order, prot_order]

    annot = pd.DataFrame(index=sens_order, columns=prot_order, dtype=object)
    for s in sens_order:
        for p in prot_order:
            sc_str = fmt_score(float(piv_score.loc[s, p]), bool(piv_hard.loc[s, p]))
            annot.loc[s, p] = f"{sc_str}\n{piv_code.loc[s, p]}"

    fig, ax = plt.subplots(figsize=(13.8, 7.4))
    sns.heatmap(
        piv_score,
        annot=annot,
        fmt="",
        cmap="YlGnBu",
        vmin=10,
        vmax=95,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "Exploratory Prioritisation Index v4.2 (0.0–100.0)"},
        annot_kws={"fontsize": 8.3, "fontweight": "bold"},
        ax=ax,
    )

    ax.axhline(5.0, color="#B22222", linewidth=2.5, linestyle="--")
    ax.text(
        len(prot_order) / 2.0,
        5.04,
        "Below: Historical / US-Discontinued Sensitivity Extension (Ethoxzolamide)",
        ha="center",
        va="bottom",
        fontsize=8.5,
        fontweight="bold",
        color="#B22222",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#B22222", alpha=0.92),
    )

    ax.set_yticklabels([sens_labels[s] for s in sens_order], rotation=0, fontsize=9.5)
    ax.set_xticklabels(prot_order, rotation=22, ha="right", fontsize=9.5)
    ax.set_xlabel("Arm B: Oral Mucositis Mitigator / Protector Candidate", fontsize=10.5, fontweight="bold", labelpad=8)
    ax.set_ylabel("Arm A: Candidate Compound (Putative Target)", fontsize=10.5, fontweight="bold", labelpad=8)
    ax.set_title("Exploratory Dual-Arm HNSCC Prioritisation Matrix (v4.2)", fontsize=13, fontweight="bold", pad=28)

    legend_txt = (
        "REG-OK | P-NP: No FDA def.-RT avoidance/ROS flag (20/20) + PRISM no pro-survival (10/10; unirradiated 2.5 uM)   |   "
        "REG-OK | NO-P: No FDA def.-RT/ROS flag (20/20) + no PRISM result (0/10)\n"
        "ROS-C | P-NP: Antioxidant/ROS caution (10/20) + PRISM no pro-survival (10/10)   |   "
        "REG-X | NO-P: FDA def.-RT avoidance / tumour-growth warning (0/20) + no PRISM (0/10)   |   * Hard DDI / protocol exclusion (0/10 DDI)"
    )
    fig.text(0.47, 0.915, legend_txt, ha="center", va="center", fontsize=7.6, color="#222222")

    plt.tight_layout(rect=[0, 0, 1, 0.89])
    out_path = outputs_dir / "fig1_exploratory_prioritization_heatmap_v42.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path}")


def _split_tokens(val: object) -> list[str]:
    if pd.isna(val):
        return []
    return [t.strip() for t in re.split(r"[;,|]", str(val)) if t.strip()]


def plot_fig2(root: Path, processed_dir: Path, outputs_dir: Path) -> None:
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v42.csv")
    hpv_df = pd.read_csv(processed_dir / "arm_a_hpv_stratified_v42.csv")
    vetted_b = pd.read_csv(processed_dir / "arm_b_expanded_vetted_v42.csv")

    genes = ["AKT1", "IL6", "EGFR", "CA9", "HIF1A"]
    bulk_sub = targets_df.set_index("symbol").loc[genes]
    asco_sub = hpv_df[hpv_df["cohort"] == "ASCO_CAP_Verified_HPV_Negative"].set_index("symbol").loc[genes]
    p16inc_sub = hpv_df[hpv_df["cohort"] == "Including_NonOropharyngeal_p16_Only_Neg"].set_index("symbol").loc[genes]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.8, 6.4))

    y_pos = np.arange(len(genes))[::-1]
    offsets = [0.22, 0.0, -0.22]
    series_specs = [
        ("Bulk TCGA-HNSC (n = 519)", bulk_sub, "#1f77b4", "o", offsets[0]),
        ("ASCO/CAP Verified HPV-Neg (n = 66)", asco_sub, "#d95f02", "s", offsets[1]),
        ("Incl. Non-Orophar. p16-Only Neg (n = 83)", p16inc_sub, "#7570b3", "^", offsets[2]),
    ]

    ax1.axvline(1.0, color="#444444", linestyle="--", linewidth=1.2)
    for label, sdf, color, marker, off in series_specs:
        hrs = sdf["os_cont_hr"].to_numpy(dtype=float)
        lo_col = "os_cont_hr_ci_low" if "os_cont_hr_ci_low" in sdf.columns else "os_cont_ci_low"
        hi_col = "os_cont_hr_ci_high" if "os_cont_hr_ci_high" in sdf.columns else "os_cont_ci_high"
        los = sdf[lo_col].to_numpy(dtype=float)
        his = sdf[hi_col].to_numpy(dtype=float)
        xerr = np.vstack([np.maximum(hrs - los, 0.0), np.maximum(his - hrs, 0.0)])
        ax1.errorbar(
            hrs, y_pos + off, xerr=xerr, fmt=marker, color=color, ecolor=color,
            elinewidth=1.4, capsize=3, markersize=6, label=label,
        )
        for yi, hr, lo, hi in zip(y_pos + off, hrs, los, his):
            ax1.text(hi * 1.05, yi, f"{hr:.2f} ({lo:.2f}–{hi:.2f})", va="center", ha="left", fontsize=7.5, color=color)

    ax1.set_xscale("log")
    ax1.set_xlim(0.25, 7.0)
    ax1.set_ylim(-1.15, 4.55)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(genes, fontsize=10, fontweight="bold")
    ax1.set_xlabel("Continuous OS Hazard Ratio (Log Scale, 95% CI)", fontsize=10, fontweight="bold")
    ax1.set_title("Unadjusted continuous OS Cox HRs; no target survives BH-FDR\n(bulk q >= 0.153); CA9 PFI PH violated (cont p = 0.0046)", fontsize=9.3, pad=10)
    ax1.legend(loc="lower left", fontsize=7.8, frameon=True, ncol=1)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.text(-0.10, 1.06, "A", transform=ax1.transAxes, fontsize=14, fontweight="bold")

    raw_dir = root / "raw"
    model_df = pd.read_csv(raw_dir / "Model.csv")
    hnsc_mask = (
        model_df["OncotreeLineage"].astype(str).str.contains("Head and Neck", case=False, na=False)
        | model_df["OncotreePrimaryDisease"].astype(str).str.contains("Head and Neck", case=False, na=False)
    )
    hnsc_ids = set(model_df.loc[hnsc_mask, "ModelID"].dropna().astype(str).str.strip())
    portal_df = pd.read_csv(raw_dir / "PortalCompounds.csv")
    portal_df["_cname_low"] = portal_df["CompoundName"].astype(str).str.strip().str.lower()
    portal_df["_syn_list"] = portal_df["Synonyms"].apply(lambda x: [t.lower() for t in _split_tokens(x)])
    prism_df = pd.read_csv(raw_dir / "primary-screen-replicate-collapsed-logfold-change.csv", index_col=0)
    prism_hnsc = prism_df.loc[prism_df.index.isin(hnsc_ids)]
    col_prefixes = {col: str(col).split("::")[0].strip() for col in prism_hnsc.columns}

    eval_drugs = (
        vetted_b[(vetted_b["In_Clinical_Pool"] == True) & (vetted_b["PRISM_Evaluable"] == True)]
        .sort_values("median_LFC")["Drug_Name"]
        .tolist()
    )
    long_rows = []
    for d in eval_drugs:
        dl = d.lower()
        mm = (portal_df["_cname_low"] == dl) | portal_df["_syn_list"].apply(lambda sy: dl in sy)
        sids = set()
        for rsid in portal_df.loc[mm, "SampleIDs"]:
            for tok in _split_tokens(rsid):
                sids.add(tok.split(":", 1)[1].strip() if ":" in tok else tok)
        mcols = [c for c, p in col_prefixes.items() if p in sids]
        vals = prism_hnsc[mcols].median(axis=1, skipna=True).dropna()
        for v in vals:
            long_rows.append({"Drug": d, "LFC": float(v)})
    long_df = pd.DataFrame(long_rows)

    sns.boxplot(data=long_df, x="Drug", y="LFC", order=eval_drugs, color="#d9eaf7", width=0.5, showfliers=False, ax=ax2)
    sns.stripplot(data=long_df, x="Drug", y="LFC", order=eval_drugs, color="#1b4f72", size=4.5, alpha=0.75, jitter=0.18, ax=ax2)

    ax2.axhline(0.20, color="#c0392b", linestyle="--", linewidth=1.4, label="Primary Binary Cutoff (+0.20)")
    ax2.axhline(0.00, color="#7f8c8d", linestyle=":", linewidth=1.1, label="Neutral Viability (0.00)")
    ax2.axhline(-0.50, color="#117a65", linestyle="--", linewidth=1.4, label="Tiered Sensitivity Cutoff (-0.50)")

    for idx, d in enumerate(eval_drugs):
        sub_v = long_df[long_df["Drug"] == d]["LFC"]
        y_txt = max(float(sub_v.max()) + 0.20, 0.36)
        ax2.text(idx, y_txt, f"Med: {sub_v.median():.2f}\n(n={len(sub_v)})", ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    ax2.set_ylim(long_df["LFC"].min() - 0.35, long_df["LFC"].max() + 0.85)
    ax2.set_xlabel("Evaluable Arm B Candidates (4 of 8 in PRISM)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Single-Agent Viability LFC (2.5 uM; Unirradiated Screen Only)", fontsize=9.3, fontweight="bold")
    ax2.set_title("DepMap PRISM Single-Agent HNSCC Screen (n = 28 Lines)", fontsize=9.5, pad=10)
    ax2.legend(loc="lower right", fontsize=7.8, frameon=True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.text(-0.10, 1.06, "B", transform=ax2.transAxes, fontsize=14, fontweight="bold")

    fig.suptitle("Arm A Unadjusted Continuous OS Associations and Arm B Single-Agent PRISM Viability (v4.2)", fontsize=12.3, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_path = outputs_dir / "fig2_exploratory_evidence_summary_v42.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path}")


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    plot_fig1(root / "outputs")
    plot_fig2(root, root / "processed", root / "outputs")


if __name__ == "__main__":
    main()
