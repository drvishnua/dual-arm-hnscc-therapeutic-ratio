"""Generate honest 300-DPI v4 publication figures."""

from pathlib import Path
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from lifelines import CoxPHFitter

PROT_CODE_MAP = {
    "Benzydamine": "SCR-NP",
    "Pentoxifylline": "SCR-NP",
    "Avasopasem": "NO-PRISM",
    "BMX-001": "NO-PRISM",
    "Melatonin": "ROS-CAUT",
    "Curcumin": "ROS-CAUT",
    "Amifostine": "REG-X",
    "Palifermin": "REG-X",
}

PANEL_A_GENES = ["AKT1", "EGFR", "IL6", "CA9", "HIF1A"]
PANEL_B_DRUGS = ["Benzydamine", "Curcumin", "Pentoxifylline", "Melatonin"]


def classify_hpv_concordance(row: pd.Series) -> str | None:
    p16 = str(row.get("hpv_status_by_p16_testing") or "").strip()
    ish = str(row.get("hpv_status_by_ish_testing") or "").strip()
    p16_pos, p16_neg = p16 == "Positive", p16 == "Negative"
    ish_pos, ish_neg = ish == "Positive", ish == "Negative"
    if (p16_pos and ish_neg) or (p16_neg and ish_pos):
        return "Discordant_p16_ISH"
    if p16_pos or ish_pos:
        return "Concordant_HPV_Positive"
    if p16_neg or ish_neg:
        return "Concordant_HPV_Negative"
    return None


def fit_os_cox(df: pd.DataFrame, gene: str) -> dict:
    sub = df[[gene, "OS", "OS.time"]].copy()
    sub[gene] = pd.to_numeric(sub[gene], errors="coerce")
    sub["OS"] = pd.to_numeric(sub["OS"], errors="coerce")
    sub["OS.time"] = pd.to_numeric(sub["OS.time"], errors="coerce")
    sub = sub.dropna()
    sub = sub[sub["OS.time"] > 0]
    med = sub[gene].median()
    sub["high"] = (sub[gene] >= med).astype(int)
    cph = CoxPHFitter()
    cph.fit(sub[["OS.time", "OS", "high"]], duration_col="OS.time", event_col="OS")
    return {
        "n": int(len(sub)),
        "hr": float(np.exp(cph.params_["high"])),
        "ci_low": float(cph.summary.loc["high", "exp(coef) lower 95%"]),
        "ci_high": float(cph.summary.loc["high", "exp(coef) upper 95%"]),
    }


def plot_fig1(outputs_dir: Path) -> None:
    df = pd.read_csv(outputs_dir / "final_scored_matrix_v4.csv")
    df["Sensitizer_INN"] = df["Sensitizer_Drug"].astype(str).str.strip().str.title()
    df["Sensitizer_Label"] = df["Sensitizer_INN"] + " (" + df["Target_Gene"] + ")"
    df["Code"] = df["Protector_Drug"].map(lambda p: PROT_CODE_MAP.get(p, "ROS-CAUT"))
    df["Cell_Annot"] = df.apply(lambda r: f"{int(r['Exploratory_Prioritization_Index_v4'])}\n{r['Code']}", axis=1)

    row_order = df.groupby("Sensitizer_Label")["Exploratory_Prioritization_Index_v4"].mean().sort_values(ascending=False).index.tolist()
    col_order = df.groupby("Protector_Drug")["Exploratory_Prioritization_Index_v4"].mean().sort_values(ascending=False).index.tolist()

    score_piv = df.pivot(index="Sensitizer_Label", columns="Protector_Drug", values="Exploratory_Prioritization_Index_v4").loc[row_order, col_order]
    annot_piv = df.pivot(index="Sensitizer_Label", columns="Protector_Drug", values="Cell_Annot").loc[row_order, col_order]

    sns.set_theme(style="white", font_scale=1.0)
    fig, ax = plt.subplots(figsize=(13.5, 6.8))
    sns.heatmap(
        score_piv, annot=annot_piv, fmt="", cmap="YlGnBu", vmin=20, vmax=92,
        linewidths=0.8, linecolor="white",
        cbar_kws={"label": "Exploratory Prioritization Index v4 (0–100)"},
        annot_kws={"size": 9.0, "weight": "bold"}, ax=ax,
    )
    ax.set_title("Exploratory Dual-Arm HNSCC Prioritization Matrix (v4)", fontsize=13, fontweight="bold", pad=26)
    fig.text(
        0.5, 0.92,
        "SCR-NP: Mechanistic Pass + PRISM 2.5 uM | NO-PRISM: Absent from PRISM | ROS-CAUT: Antioxidant/ROS Caution | REG-X: Regulatory Contraindication/High Risk",
        ha="center", fontsize=8.8, color="#333333",
    )
    ax.set_xlabel("Arm B: Oral Mucositis Protector / Mitigator", fontsize=11, fontweight="bold", labelpad=10)
    ax.set_ylabel("Arm A: Radiosensitizer Candidate (Putative Target)", fontsize=11, fontweight="bold", labelpad=10)
    plt.xticks(rotation=25, ha="right", fontsize=10)
    plt.yticks(rotation=0, fontsize=10)
    plt.tight_layout(rect=[0, 0, 1, 0.90])

    fig_path = outputs_dir / "fig1_exploratory_prioritization_heatmap_v4.png"
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {fig_path}")


def plot_fig2(raw_dir: Path, outputs_dir: Path) -> None:
    expr_raw = pd.read_csv(raw_dir / "HiSeqV2.gz", sep="\t")
    expr_raw["sample"] = expr_raw["sample"].astype(str).str.strip()
    expr_sub = expr_raw[expr_raw["sample"].isin(PANEL_A_GENES)].drop_duplicates(subset=["sample"]).set_index("sample")
    tumor_cols = [c for c in expr_sub.columns if c.endswith("-01")]
    expr_t = expr_sub[tumor_cols].T
    expr_t.index.name = "sample"
    expr_t = expr_t.reset_index()

    surv_df = pd.read_csv(raw_dir / "HNSC_survival.txt", sep="\t")
    surv_df["sample"] = surv_df["sample"].astype(str).str.strip()
    bulk_df = expr_t.merge(surv_df.drop_duplicates(subset=["sample"]), on="sample", how="inner")

    clin_df = pd.read_csv(raw_dir / "HNSC_clinicalMatrix.tsv", sep="\t").rename(columns={"sampleID": "sample"})
    clin_df["sample"] = clin_df["sample"].astype(str).str.strip()
    clin_df = clin_df[clin_df["sample"].str.endswith("-01")].drop_duplicates(subset=["sample"])
    clin_df["hpv_concordance"] = clin_df.apply(classify_hpv_concordance, axis=1)
    conc_neg_ids = set(clin_df.loc[clin_df["hpv_concordance"] == "Concordant_HPV_Negative", "sample"])
    conc_neg_df = bulk_df[bulk_df["sample"].isin(conc_neg_ids)]

    forest_rows = []
    for g in PANEL_A_GENES:
        for cname, cdf in [("Bulk TCGA-HNSC", bulk_df), ("Concordant HPV-Negative", conc_neg_df)]:
            res = fit_os_cox(cdf, g)
            forest_rows.append({"Gene": g, "Cohort": cname, **res})
    forest_df = pd.DataFrame(forest_rows)

    model_df = pd.read_csv(raw_dir / "Model.csv")
    hnsc_mask = (
        model_df["OncotreeLineage"].astype(str).str.contains("Head and Neck", case=False, na=False)
        | model_df["OncotreePrimaryDisease"].astype(str).str.contains("Head and Neck", case=False, na=False)
    )
    hnsc_ids = set(model_df.loc[hnsc_mask, "ModelID"].dropna().astype(str).str.strip())
    portal_df = pd.read_csv(raw_dir / "PortalCompounds.csv")
    portal_df["_cname_low"] = portal_df["CompoundName"].astype(str).str.strip().str.lower()
    prism_df = pd.read_csv(raw_dir / "primary-screen-replicate-collapsed-logfold-change.csv", index_col=0)
    prism_hnsc = prism_df.loc[prism_df.index.isin(hnsc_ids)]
    col_prefixes = {col: str(col).split("::")[0].strip() for col in prism_hnsc.columns}

    long_rows = []
    for drug in PANEL_B_DRUGS:
        match = portal_df[portal_df["_cname_low"] == drug.lower()]
        sids = set()
        for raw_sids in match["SampleIDs"].dropna():
            for tok in re.split(r"[;,|]", str(raw_sids)):
                tok = tok.strip()
                if tok:
                    sids.add(tok.split(":", 1)[1].strip() if ":" in tok else tok)
        matched_cols = [col for col, pref in col_prefixes.items() if pref in sids]
        line_vals = prism_hnsc[matched_cols].median(axis=1, skipna=True).dropna()
        for model_id, lfc in line_vals.items():
            long_rows.append({"Drug": drug, "ModelID": model_id, "LFC": float(lfc)})
    prism_long_df = pd.DataFrame(long_rows)
    drug_order = prism_long_df.groupby("Drug")["LFC"].median().sort_values(ascending=True).index.tolist()

    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
    sns.set_theme(style="ticks", font_scale=1.0)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.2), gridspec_kw={"width_ratios": [1.15, 1.0]})

    cohort_styles = {
        "Bulk TCGA-HNSC": {"color": "#0072B2", "marker": "o", "offset": 0.16, "label": "Bulk TCGA-HNSC (n = 519)"},
        "Concordant HPV-Negative": {"color": "#D55E00", "marker": "s", "offset": -0.16, "label": "Concordant HPV-Neg (n = 80)"},
    }
    gene_order_plot = PANEL_A_GENES[::-1]
    y_positions = np.arange(len(gene_order_plot))
    ax1.axvline(1.0, color="#555555", linestyle="--", linewidth=1.2, zorder=1)
    for idx, gene in enumerate(gene_order_plot):
        for cohort_name, style in cohort_styles.items():
            row = forest_df[(forest_df["Gene"] == gene) & (forest_df["Cohort"] == cohort_name)].iloc[0]
            y = y_positions[idx] + style["offset"]
            ax1.errorbar(
                row["hr"], y,
                xerr=[[max(row["hr"] - row["ci_low"], 0.0)], [max(row["ci_high"] - row["hr"], 0.0)]],
                fmt=style["marker"], color=style["color"], ecolor=style["color"], elinewidth=1.8,
                capsize=3.5, markersize=7, label=style["label"] if idx == 0 else None, zorder=3,
            )
            ax1.text(4.1, y, f"{row['hr']:.2f} ({row['ci_low']:.2f}–{row['ci_high']:.2f})",
                     va="center", ha="left", fontsize=8.8, color=style["color"])

    ax1.set_xscale("log")
    ax1.set_xlim(0.25, 11.5)
    ax1.set_xticks([0.25, 0.5, 1.0, 2.0, 3.0])
    ax1.set_xticklabels(["0.25", "0.5", "1.0", "2.0", "3.0"])
    ax1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1.set_yticks(y_positions)
    ax1.set_yticklabels(gene_order_plot, fontsize=10.5, fontweight="bold")
    ax1.set_ylim(-0.6, len(gene_order_plot) - 0.3)
    ax1.set_xlabel("Overall Survival Hazard Ratio (Median Split, Log Scale)", fontsize=10, fontweight="bold", labelpad=8)
    ax1.set_title("Unadjusted Cox HRs; no target survives BH-FDR (bulk OS q >= 0.34; HPV-neg q >= 0.78); CA9 PFI PH p = 0.014", fontsize=8.3, fontweight="bold", pad=12)
    ax1.text(4.1, len(gene_order_plot) - 0.35, "HR (95% CI)", fontsize=9, fontweight="bold", color="#333333", ha="left")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=8.8)
    ax1.text(-0.12, 1.05, "A", transform=ax1.transAxes, fontsize=15, fontweight="bold", va="top")
    sns.despine(ax=ax1, top=True, right=True)

    palette = {"Benzydamine": "#009E73", "Curcumin": "#009E73", "Pentoxifylline": "#56B4E9", "Melatonin": "#56B4E9"}
    sns.boxplot(
        data=prism_long_df, x="Drug", y="LFC", order=drug_order, hue="Drug", palette=palette,
        width=0.5, fliersize=0, boxprops={"alpha": 0.45, "linewidth": 1.3},
        medianprops={"color": "#111111", "linewidth": 2.0}, legend=False, ax=ax2,
    )
    sns.stripplot(
        data=prism_long_df, x="Drug", y="LFC", order=drug_order,
        color="#222222", alpha=0.65, size=4.5, jitter=0.18, ax=ax2,
    )
    ax2.axhline(0.20, color="#D55E00", linestyle="--", linewidth=1.4, label="Exploratory Pro-Survival Cutoff (+0.20)")
    ax2.axhline(0.00, color="#777777", linestyle=":", linewidth=1.2, label="Neutral Viability (0.00)")
    ax2.axhline(-0.50, color="#009E73", linestyle="--", linewidth=1.4, label="Exploratory Cytotoxic Cutoff (-0.50)")

    for i, drug in enumerate(drug_order):
        vals = prism_long_df.loc[prism_long_df["Drug"] == drug, "LFC"]
        y_annot = max(vals.max(), 0.25) + 0.15
        ax2.text(i, y_annot, f"Med: {vals.median():.2f}\n(n={len(vals)})", ha="center", va="bottom", fontsize=8.6, fontweight="bold")

    ax2.set_ylim(min(prism_long_df["LFC"].min() - 0.35, -3.2), max(prism_long_df["LFC"].max() + 0.65, 1.35))
    ax2.set_xlabel("Arm B: Screened Protectors (4 of 8 Evaluable in PRISM)", fontsize=10, fontweight="bold", labelpad=8)
    ax2.set_ylabel("Single-Agent Viability LFC (2.5 uM; Ionizing Radiation Not Tested)", fontsize=9.8, fontweight="bold", labelpad=8)
    ax2.set_title("DepMap PRISM Single-Agent HNSCC Screen (n = 28 Lines)", fontsize=10.5, fontweight="bold", pad=12)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=8.0)
    ax2.text(-0.12, 1.05, "B", transform=ax2.transAxes, fontsize=15, fontweight="bold", va="top")
    sns.despine(ax=ax2, top=True, right=True)

    fig.suptitle("Arm A Paired Expression / Unadjusted Survival Associations and Arm B Single-Agent PRISM Viability", fontsize=12.2, fontweight="bold", y=1.02)
    plt.tight_layout(w_pad=3.0)
    fig_path = outputs_dir / "fig2_exploratory_evidence_summary_v4.png"
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {fig_path}")


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    plot_fig1(root / "outputs")
    plot_fig2(root / "raw", root / "outputs")


if __name__ == "__main__":
    main()
