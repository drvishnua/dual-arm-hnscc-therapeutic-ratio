"""v4.8 Honest 300-DPI British-English Publication Figures (Framework Diagram + Heatmap + Evidence Summary)."""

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


def _draw_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    body: str,
    fc: str,
    ec: str,
    title_col: str = "#1B2631",
    body_col: str = "#2C3E50",
    title_fs: float = 9.0,
    body_fs: float = 7.6,
    lw: float = 1.6,
) -> None:
    box = patches.FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.005,rounding_size=0.012",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        zorder=2,
    )
    ax.add_patch(box)
    if body:
        ax.text(
            x + w / 2.0,
            y + h * 0.72,
            title,
            ha="center",
            va="center",
            fontsize=title_fs,
            fontweight="bold",
            color=title_col,
            zorder=3,
        )
        ax.text(
            x + w / 2.0,
            y + h * 0.34,
            body,
            ha="center",
            va="center",
            fontsize=body_fs,
            color=body_col,
            linespacing=1.28,
            zorder=3,
        )
    else:
        ax.text(
            x + w / 2.0,
            y + h / 2.0,
            title,
            ha="center",
            va="center",
            fontsize=title_fs,
            fontweight="bold",
            color=title_col,
            linespacing=1.25,
            zorder=3,
        )


def plot_fig1_framework(outputs_dir: Path) -> None:
    fig, ax = plt.subplots(figsize=(12.0, 7.5))
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Main Title
    ax.text(
        0.50,
        0.965,
        "Dual-Arm Workflow, Categorical Risk Gates, and 80-Point Exploratory Prioritisation Framework",
        ha="center",
        va="center",
        fontsize=12.4,
        fontweight="bold",
        color="#1B2631",
    )

    # --- BAND 1: Dual-Arm Intake (y: 0.73 to 0.92) ---
    ax.text(0.02, 0.915, "1. Dual-Arm Candidate Intake", ha="left", va="center", fontsize=9.2, fontweight="bold", color="#1B4F72")
    _draw_box(
        ax, 0.03, 0.785, 0.42, 0.105,
        "Arm A: Candidate Radiosensitisers",
        "TCGA-HNSC 43 matched tumour–normal pairs + survival\n+ DGIdb druggability → 5 active + 1 historical drug",
        fc="#EBF5FB", ec="#2874A6", title_col="#1B4F72", title_fs=9.3, body_fs=7.7,
    )
    _draw_box(
        ax, 0.55, 0.785, 0.42, 0.105,
        "Arm B: Oral Mucositis Protectors",
        "RadBioNet + clinical literature + DepMap PRISM\n28 HNSCC squamous lines → 8 protector candidates",
        fc="#E8F8F5", ec="#117A65", title_col="#0E6251", title_fs=9.3, body_fs=7.7,
    )

    # Converging arrows to 40 Active Pairs (+ 8 Historical Extension)
    _draw_box(
        ax, 0.30, 0.700, 0.40, 0.052,
        "40 Active Pairs (+ 8 Historical Extension)",
        "",
        fc="#F4F6F7", ec="#34495E", title_col="#1B2631", title_fs=9.1, lw=1.8,
    )
    ax.annotate("", xy=(0.39, 0.754), xytext=(0.24, 0.783), arrowprops=dict(arrowstyle="->", color="#2874A6", lw=1.8))
    ax.annotate("", xy=(0.61, 0.754), xytext=(0.76, 0.783), arrowprops=dict(arrowstyle="->", color="#117A65", lw=1.8))

    # --- BAND 2: Categorical Safety & Risk Gates (y: 0.49 to 0.67) ---
    ax.text(
        0.02, 0.662,
        "2. Categorical Safety & Risk Gates (Kept Outside Numeric Score)",
        ha="left", va="center", fontsize=9.2, fontweight="bold", color="#7D6608",
    )
    ax.annotate("", xy=(0.50, 0.635), xytext=(0.50, 0.698), arrowprops=dict(arrowstyle="->", color="#34495E", lw=1.8))

    _draw_box(
        ax, 0.03, 0.515, 0.215, 0.115,
        "Gate 1: No Configured\nExclusion Flag",
        "Benzydamine, Pentoxifylline,\nAvasopasem, BMX-001",
        fc="#EBF5FB", ec="#1B4F72", title_col="#1B4F72", title_fs=8.2, body_fs=7.2,
    )
    _draw_box(
        ax, 0.262, 0.515, 0.205, 0.115,
        "Gate 2: Antioxidant /\nROS Caution",
        "Curcumin,\nMelatonin",
        fc="#FEF9E7", ec="#9A7D0A", title_col="#7D6608", title_fs=8.2, body_fs=7.4,
    )
    _draw_box(
        ax, 0.484, 0.515, 0.215, 0.115,
        "Gate 3: Regulatory Avoid\n/ Off-Label High Risk",
        "Amifostine,\nPalifermin",
        fc="#FDEDEC", ec="#922B21", title_col="#78281F", title_fs=8.2, body_fs=7.4,
    )
    _draw_box(
        ax, 0.718, 0.515, 0.252, 0.115,
        "Independent Pair-Level Override",
        "Protocol Exclusion (Nitroglycerin +\nBMX-001, NCT06532279) dominates\nacross all protector gates",
        fc="#FADBD8", ec="#C0392B", title_col="#922B21", body_col="#641E16", title_fs=8.4, body_fs=7.2, lw=2.3,
    )

    # --- BAND 3: 5-Component Exploratory Prioritisation Index (y: 0.07 to 0.46) ---
    ax.text(
        0.02, 0.455,
        "3. Five-Component Exploratory Prioritisation Index (0–80 Points, Floored at 0.0)",
        ha="left", va="center", fontsize=9.2, fontweight="bold", color="#1B2631",
    )

    # Proportional horizontal stacked bar: 25 + 20 + 10 + 15 + 10 = 80
    bar_x0 = 0.03
    bar_w = 0.94
    bar_y = 0.365
    bar_h = 0.062
    segments = [
        (25, "Arm A Target\nBiology (25)", "#2874A6", "white"),
        (20, "Arm B Clinical\nEvidence (20)", "#117A65", "white"),
        (10, "PRISM\n(±10)", "#D4AC0D", "#1B2631"),
        (15, "Regulatory &\nFormulation (15)", "#7D3C98", "white"),
        (10, "DDI\n(10)", "#CA6F1E", "white"),
    ]
    seg_centers = []
    cur_x = bar_x0
    for pts, lbl, col, tcol in segments:
        sw = bar_w * (pts / 80.0)
        rect = patches.Rectangle((cur_x, bar_y), sw, bar_h, facecolor=col, edgecolor="white", linewidth=1.8, zorder=2)
        ax.add_patch(rect)
        ax.text(cur_x + sw / 2.0, bar_y + bar_h / 2.0, lbl, ha="center", va="center", fontsize=7.8, fontweight="bold", color=tcol, zorder=3)
        seg_centers.append((cur_x + sw / 2.0, col))
        cur_x += sw

    # 5 aligned breakdown boxes below the bar
    box_w = 0.176
    box_gap = 0.015
    box_y = 0.105
    box_h = 0.215
    breakdowns = [
        (
            "1. Arm A Target Biology\n(0 to 25 pts)",
            "Paired overexpression (15)\n+ FDR-significant OS (10;\n0 default for nominal-only\nsurvival trends)",
            "#EBF5FB", "#2874A6",
        ),
        (
            "2. Arm B Clinical Evidence\n(0 to 20 pts)",
            "Guideline (20), Qualified\nPhase III (12), Small RCT (6),\nCo-intervention RCT (4),\nPhase I/II + RCT (3), Avoid (0)",
            "#E8F8F5", "#117A65",
        ),
        (
            "3. PRISM Single-Agent\nViability (-10 to +10 pts)",
            "Unirradiated 2.5 μM screen:\nReduced viability (+10),\nNeutral (+6), Not screened (0),\nPro-survival (-10)",
            "#FEF9E7", "#B7950B",
        ),
        (
            "4. Regulatory & Form.\nProxy (0 to 15 pts)",
            "Oral/topical approved\n(7.5/drug), IV/biologic (5.0),\nInvestigational (3.0),\nDiscontinued (0.0)",
            "#F5EEF8", "#7D3C98",
        ),
        (
            "5. Drug–Drug Interaction\nScreen (0 to 10 pts)",
            "Topical low-absorption\nproxy (7.0) vs. insufficient\npair data / caution /\nexclusion (0.0)",
            "#FDF2E9", "#CA6F1E",
        ),
    ]
    for i, ((btitle, bbody, bfc, bec), (scx, scol)) in enumerate(zip(breakdowns, seg_centers)):
        bx = bar_x0 + i * (box_w + box_gap)
        _draw_box(ax, bx, box_y, box_w, box_h, btitle, bbody, fc=bfc, ec=bec, title_fs=7.9, body_fs=7.0)
        # Connector from segment bottom centre to box top centre
        ax.plot([scx, bx + box_w / 2.0], [bar_y, box_y + box_h], color=scol, linewidth=1.3, linestyle="--", zorder=1)

    # Footer Note
    ax.text(
        0.50,
        0.040,
        "Exploratory prioritisation index (0–80) for ranking experimental hypotheses only — does not establish clinical efficacy, pharmacological synergy, or absence of tumour radioprotection.",
        ha="center",
        va="center",
        fontsize=7.8,
        style="italic",
        color="#2C3E50",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9F9", edgecolor="#BDC3C7", linewidth=1.0),
    )

    plt.tight_layout(pad=0.4)
    out_path = outputs_dir / "fig1_scoring_framework_v48.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path}")


def plot_fig2_heatmap(outputs_dir: Path) -> None:
    ext_df = pd.read_csv(outputs_dir / "extended_matrix_with_historical_v48.csv")
    prim_df = pd.read_csv(outputs_dir / "primary_active_matrix_v48.csv")

    prim_sens_order = (
        prim_df.groupby("Sensitizer_INN")["Exploratory_Prioritization_Index_v48"]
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
            sub.groupby("Protector_Drug")["Exploratory_Prioritization_Index_v48"]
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
    piv_score = ext_df.pivot(index="Sensitizer_INN", columns="Protector_Drug", values="Exploratory_Prioritization_Index_v48").loc[sens_order, prot_order]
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
    ax.set_title("Figure 2. Exploratory Dual-Arm HNSCC Prioritisation Matrix (v4.8)", fontsize=13.2, fontweight="bold", pad=52)

    legend_txt = (
        "P-CYT: Reduced viability (<= -0.50; 10 pts)  |  P-NEU: Neutral viability (-0.50 to +0.20; 6 pts)  |  NO-P: No evaluable HNSCC PRISM result (0 pts)\n"
        "[EXCL] = Pair-specific protocol exclusion (NCT06532279 excludes concurrent nitrates; dominates independently across all protector gates (Gate 1/2/3))  |  * Label-PD / mechanistic-PK DDI caution (0.0/10 DDI)"
    )
    fig.text(0.47, 0.905, legend_txt, ha="center", va="center", fontsize=7.4, color="#222222")

    plt.tight_layout(rect=[0, 0, 1, 0.88])
    out_path = outputs_dir / "fig2_exploratory_prioritization_heatmap_v48.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path}")


def _split_tokens(val: object) -> list[str]:
    if pd.isna(val):
        return []
    return [t.strip() for t in re.split(r"[;,|]", str(val)) if t.strip()]


def plot_fig3_evidence(root: Path, processed_dir: Path, outputs_dir: Path) -> None:
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v48.csv")
    hpv_df = pd.read_csv(processed_dir / "arm_a_hpv_stratified_v48.csv")
    vetted_b = pd.read_csv(processed_dir / "arm_b_expanded_vetted_v48.csv")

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

    fig.suptitle("Figure 3. Arm A Unadjusted Continuous OS Associations and Arm B Single-Agent PRISM Viability (v4.8)", fontsize=12.3, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_path = outputs_dir / "fig3_exploratory_evidence_summary_v48.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved {out_path}")


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    outputs_dir = root / "outputs"
    plot_fig1_framework(outputs_dir)
    plot_fig2_heatmap(outputs_dir)
    plot_fig3_evidence(root, root / "processed", outputs_dir)


if __name__ == "__main__":
    main()
