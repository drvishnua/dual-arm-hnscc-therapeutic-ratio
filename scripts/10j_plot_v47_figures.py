"""v4.7 Honest 300-DPI British-English Publication Figures (Pair-Level [EXCL] Highlight, Differentiated PRISM 10/6/0, 0-80 Index)."""

from pathlib import Path
import re
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
plt.rcParams["axes.unicode_minus"] = False

GATE_ORDER = [
    "Gate_1_No_Configured_Exclusion_Flag",
    "Gate_2_Antioxidant_ROS_Caution",
    "Gate_3_Regulatory_Avoid_or_OffLabel_High_Risk",
]


def prism_tag(row: pd.Series) -> str:
    cat = str(row.get("PRISM_Biological_Category", ""))
    if cat == "Reduced_Viability_Cytotoxic":
        return "P-CYT"
    if cat == "Neutral_Viability":
        return "P-NEU"
    if cat == "Pro_Survival_Signal":
        return "P-PRO"
    return "NO-P"


def fmt_score(val: float, pair_flag: str) -> str:
    s = f"{val:.1f}"
    if pair_flag == "Protocol_Exclusion":
        return f"{s} [EXCL]"
    if pair_flag in {"Label_PD_Caution", "Mechanistic_PK_Caution"}:
        return f"{s}*"
    return s


def plot_fig1(outputs_dir: Path) -> None:
    ext_df = pd.read_csv(outputs_dir / "extended_matrix_with_historical_v47.csv")
    prim_df = pd.read_csv(outputs_dir / "primary_active_matrix_v47.csv")

    prim_sens_order = (
        prim_df.groupby("Sensitizer_INN")["Exploratory_Prioritization_Index_v47"]
        .mean()
        .sort_values(ascending=False)
        .index.tolist()
    )
    hist_sens = [s for s in ext_df["Sensitizer_INN"].unique() if s not in prim_sens_order]
    sens_order = prim_sens_order + hist_sens

    prot_order = []
    tier_counts = []
    for g in GATE_ORDER:
        sub = prim_df[prim_df["Risk_Gate_Tier"] == g]
        ordered = (
            sub.groupby("Protector_Drug")["Exploratory_Prioritization_Index_v47"]
            .mean()
            .sort_values(ascending=False)
            .index.tolist()
        )
        prot_order.extend(ordered)
        tier_counts.append(len(ordered))

    sens_labels = {}
    for _, r in ext_df.drop_duplicates("Sensitizer_INN").iterrows():
        suffix = " [Hist./Discont.]" if r["Cohort_Tier"] == "Historical_Sensitivity_Extension" else ""
        sens_labels[r["Sensitizer_INN"]] = f"{r['Sensitizer_INN']} ({r['Target_Gene']}){suffix}"

    ext_df["PRISM_Tag"] = ext_df.apply(prism_tag, axis=1)
    piv_score = ext_df.pivot(index="Sensitizer_INN", columns="Protector_Drug", values="Exploratory_Prioritization_Index_v47").loc[sens_order, prot_order]
    piv_ptag = ext_df.pivot(index="Sensitizer_INN", columns="Protector_Drug", values="PRISM_Tag").loc[sens_order, prot_order]
    piv_flag = ext_df.pivot(index="Sensitizer_INN", columns="Protector_Drug", values="Pair_DDI_Risk_Flag").loc[sens_order, prot_order]

    annot = pd.DataFrame(index=sens_order, columns=prot_order, dtype=object)
    excl_coords = []
    for r_i, s in enumerate(sens_order):
        for c_i, p in enumerate(prot_order):
            pflag = str(piv_flag.loc[s, p])
            sc_str = fmt_score(float(piv_score.loc[s, p]), pflag)
            annot.loc[s, p] = f"{sc_str}\n{piv_ptag.loc[s, p]}"
            if pflag == "Protocol_Exclusion":
                excl_coords.append((c_i, r_i))

    fig, ax = plt.subplots(figsize=(14.5, 8.0))
    sns.heatmap(
        piv_score,
        annot=annot,
        fmt="",
        cmap="YlGnBu",
        vmin=0,
        vmax=80,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "Exploratory Prioritisation Index (0–80, floored at 0.0; Risk Gate Separate)"},
        annot_kws={"fontsize": 8.3, "fontweight": "bold"},
        ax=ax,
    )

    # Bold contrasting border box around pair-level Protocol Exclusion cell (Nitroglycerin + BMX-001)
    for cx, ry in excl_coords:
        rect = patches.Rectangle(
            (cx + 0.03, ry + 0.03), 0.94, 0.94,
            linewidth=3.0, edgecolor="#C0392B", facecolor="none", zorder=5,
        )
        ax.add_patch(rect)

    b1 = tier_counts[0]
    b2 = tier_counts[0] + tier_counts[1]
    ax.axvline(b1, color="#2C3E50", linewidth=2.4, linestyle="-")
    ax.axvline(b2, color="#2C3E50", linewidth=2.4, linestyle="-")

    tier_headers = [
        (b1 / 2.0, "Gate 1: No Configured Exclusion Flag\n(Protector Tier; RT Safety Untested)", "#1B4F72"),
        ((b1 + b2) / 2.0, "Gate 2: Antioxidant / ROS Caution", "#7D6608"),
        ((b2 + len(prot_order)) / 2.0, "Gate 3: Regulatory Avoid /\nOff-Label High Risk", "#78281F"),
    ]
    for x_c, txt, col in tier_headers:
        ax.text(
            x_c, -0.28, txt, ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=col,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#F8F9F9", edgecolor=col, alpha=0.95),
        )

    ax.axhline(5.0, color="#B22222", linewidth=2.4, linestyle="--")
    ax.text(
        len(prot_order) / 2.0, 5.04,
        "Below: Historical / US-Discontinued Sensitivity Extension (Ethoxzolamide)",
        ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#B22222",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#B22222", alpha=0.94),
    )

    ax.set_yticklabels([sens_labels[s] for s in sens_order], rotation=0, fontsize=9.5)
    ax.set_xticklabels(prot_order, rotation=20, ha="right", fontsize=9.5)
    ax.set_xlabel("Arm B: Oral Mucositis Mitigator / Protector Candidate (Stratified by Protector Risk-Gate Tier)", fontsize=10.2, fontweight="bold", labelpad=8)
    ax.set_ylabel("Arm A: Candidate Compound (Putative Target)", fontsize=10.2, fontweight="bold", labelpad=8)
    ax.set_title("Exploratory Dual-Arm HNSCC Prioritisation Matrix (v4.7)", fontsize=13.2, fontweight="bold", pad=52)

    legend_txt = (
        "P-CYT: Reduced viability (<= -0.50; 10 pts)  |  P-NEU: Neutral viability (-0.50 to +0.20; 6 pts)  |  NO-P: No evaluable HNSCC PRISM result (0 pts)\n"
        "[EXCL] = Pair-specific protocol exclusion (NCT06532279 excludes concurrent nitrates; dominates independently across all protector gates (Gate 1/2/3))  |  * Label-PD / mechanistic-PK DDI caution (0.0/10 DDI)"
    )
    fig.text(0.47, 0.905, legend_txt, ha="center", va="center", fontsize=7.4, color="#222222")

    plt.tight_layout(rect=[0, 0, 1, 0.88])
    out_path = outputs_dir / "fig1_exploratory_prioritization_heatmap_v47.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path}")


def _split_tokens(val: object) -> list[str]:
    if pd.isna(val):
        return []
    return [t.strip() for t in re.split(r"[;,|]", str(val)) if t.strip()]


def plot_fig2(root: Path, processed_dir: Path, outputs_dir: Path) -> None:
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v47.csv")
    hpv_df = pd.read_csv(processed_dir / "arm_a_hpv_stratified_v47.csv")
    vetted_b = pd.read_csv(processed_dir / "arm_b_expanded_vetted_v47.csv")

    genes = ["AKT1", "IL6", "EGFR", "CA9", "HIF1A"]
    bulk_sub = targets_df.set_index("symbol").loc[genes]
    non_oroph_sub = hpv_df[hpv_df["cohort"] == "Non_Oropharyngeal_ISH_Verified_Negative"].set_index("symbol").loc[genes]
    sens_sub = hpv_df[hpv_df["cohort"] == "All_Non_Discordant_HPV_Negative_Sensitivity"].set_index("symbol").loc[genes]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.7))

    y_pos = np.arange(len(genes))[::-1]
    offsets = [0.22, 0.0, -0.22]
    series_specs = [
        ("Bulk TCGA-HNSC (n = 519, 220 events)", bulk_sub, "#1f77b4", "o", offsets[0]),
        ("Non-Oropharyngeal ISH-Verified Neg (n = 58, 21 events)", non_oroph_sub, "#d95f02", "s", offsets[1]),
        ("All Non-Discordant HPV-Neg Sens. (n = 80, 26 events)", sens_sub, "#7570b3", "^", offsets[2]),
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
    ax1.set_xlim(0.28, 6.5)
    ax1.set_ylim(-1.25, 4.55)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(genes, fontsize=10, fontweight="bold")
    ax1.set_xlabel("Continuous OS Hazard Ratio (Log Scale, 95% CI)", fontsize=10, fontweight="bold")
    ax1.set_title(
        "Oropharyngeal HPV-neg (n = 8, 1 event) not Cox-estimated; no target survives BH-FDR\n"
        "(bulk q >= 0.153; nominal OS points = 0.0; CA9 PFI PH violated, cont p = 0.0046)",
        fontsize=8.3,
        pad=10,
    )
    ax1.legend(loc="lower left", fontsize=7.3, frameon=True, ncol=1)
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

    y_min = long_df["LFC"].min() - 0.35
    y_max = long_df["LFC"].max() + 0.85

    ax2.axhspan(0.20, y_max, color="#fadbd8", alpha=0.35, zorder=0)
    ax2.axhspan(-0.50, 0.20, color="#f4f6f7", alpha=0.55, zorder=0)
    ax2.axhspan(y_min, -0.50, color="#d4efdf", alpha=0.30, zorder=0)

    sns.boxplot(data=long_df, x="Drug", y="LFC", order=eval_drugs, color="#d9eaf7", width=0.48, showfliers=False, ax=ax2)
    sns.stripplot(data=long_df, x="Drug", y="LFC", order=eval_drugs, color="#1b4f72", size=4.5, alpha=0.75, jitter=0.18, ax=ax2)

    ax2.axhline(0.20, color="#c0392b", linestyle="--", linewidth=1.4, label="Pro-Survival (> +0.20; -10 pts)")
    ax2.axhline(0.00, color="#7f8c8d", linestyle=":", linewidth=1.1, label="Neutral Viability (-0.50 to +0.20; 6 pts)")
    ax2.axhline(-0.50, color="#117a65", linestyle="--", linewidth=1.4, label="Reduced Viability / Cytotoxic (<= -0.50; 10 pts)")

    for idx, d in enumerate(eval_drugs):
        sub_v = long_df[long_df["Drug"] == d]["LFC"]
        y_txt = max(float(sub_v.max()) + 0.20, 0.36)
        ax2.text(idx, y_txt, f"Med: {sub_v.median():.2f}\n(n={len(sub_v)})", ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    ax2.set_ylim(y_min, y_max)
    ax2.set_xlabel("Evaluable Arm B Candidates (4 of 8 in PRISM; 28/28 HNSCC Squamous Lines)", fontsize=9.3, fontweight="bold")
    ax2.set_ylabel("Single-Agent Tumour-Cell Viability Signal (2.5 uM LFC; Unirradiated)", fontsize=8.8, fontweight="bold")
    ax2.set_title("DepMap PRISM Single-Agent HNSCC Screen (n = 28 Lines)", fontsize=9.5, pad=10)
    ax2.legend(loc="lower right", fontsize=7.4, frameon=True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.text(-0.10, 1.06, "B", transform=ax2.transAxes, fontsize=14, fontweight="bold")

    fig.suptitle("Arm A Unadjusted Continuous OS Associations and Arm B Single-Agent PRISM Viability (v4.7)", fontsize=12.3, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_path = outputs_dir / "fig2_exploratory_evidence_summary_v47.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path}")


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    plot_fig1(root / "outputs")
    plot_fig2(root, root / "processed", root / "outputs")


if __name__ == "__main__":
    main()
