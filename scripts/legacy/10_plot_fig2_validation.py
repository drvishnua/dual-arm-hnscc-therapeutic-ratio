"""Figure 2: Dual-Arm Biological Validation (Arm A Forest Plot + Arm B PRISM Viability)."""

from pathlib import Path
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from lifelines import CoxPHFitter

PANEL_A_GENES = ["AKT1", "EGFR", "IL6", "CA9", "HIF1A"]
PANEL_B_DRUGS = ["Benzydamine", "Curcumin", "Pentoxifylline", "Melatonin"]


def classify_hpv(row: pd.Series) -> str | None:
    p16 = str(row.get("hpv_status_by_p16_testing") or "").strip()
    ish = str(row.get("hpv_status_by_ish_testing") or "").strip()
    if p16 == "Positive" or ish == "Positive":
        return "HPV_Positive"
    if p16 == "Negative" or ish == "Negative":
        return "HPV_Negative"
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
        "p_value": float(cph.summary.loc["high", "p"]),
    }


def extract_panel_a_data(raw_dir: Path) -> pd.DataFrame:
    expr_raw = pd.read_csv(raw_dir / "HiSeqV2.gz", sep="\t")
    expr_raw["sample"] = expr_raw["sample"].astype(str).str.strip()
    expr_sub = expr_raw[expr_raw["sample"].isin(PANEL_A_GENES)].drop_duplicates(subset=["sample"]).set_index("sample")

    tumor_cols = [c for c in expr_sub.columns if c.endswith("-01")]
    expr_t = expr_sub[tumor_cols].T
    expr_t.index.name = "sample"
    expr_t = expr_t.reset_index()

    surv_df = pd.read_csv(raw_dir / "HNSC_survival.txt", sep="\t")
    surv_df["sample"] = surv_df["sample"].astype(str).str.strip()
    surv_df = surv_df.drop_duplicates(subset=["sample"])

    bulk_df = expr_t.merge(surv_df, on="sample", how="inner")

    clin_df = pd.read_csv(raw_dir / "HNSC_clinicalMatrix.tsv", sep="\t").rename(columns={"sampleID": "sample"})
    clin_df["sample"] = clin_df["sample"].astype(str).str.strip()
    clin_df = clin_df[clin_df["sample"].str.endswith("-01")].drop_duplicates(subset=["sample"])
    clin_df["hpv_status"] = clin_df.apply(classify_hpv, axis=1)
    hpv_neg_ids = set(clin_df.loc[clin_df["hpv_status"] == "HPV_Negative", "sample"])
    hpv_neg_df = bulk_df[bulk_df["sample"].isin(hpv_neg_ids)]

    rows = []
    for gene in PANEL_A_GENES:
        for cohort_name, cdf in [("Bulk TCGA-HNSC", bulk_df), ("HPV-Negative HNSCC", hpv_neg_df)]:
            res = fit_os_cox(cdf, gene)
            rows.append({
                "Gene": gene,
                "Cohort": cohort_name,
                "n": res["n"],
                "HR": res["hr"],
                "CI_Lower_95": res["ci_low"],
                "CI_Upper_95": res["ci_high"],
                "Cox_p": res["p_value"],
            })
    return pd.DataFrame(rows)


def extract_panel_b_data(raw_dir: Path) -> pd.DataFrame:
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

    return pd.DataFrame(long_rows)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    processed_dir.mkdir(parents=True, exist_ok=True)
    outputs_dir.mkdir(parents=True, exist_ok=True)

    forest_df = extract_panel_a_data(raw_dir)
    forest_csv = processed_dir / "fig2a_arm_a_forest_data.csv"
    forest_df.to_csv(forest_csv, index=False)
    print(f"Saved Panel A forest data to {forest_csv}")
    print(forest_df.to_string(index=False))

    prism_long_df = extract_panel_b_data(raw_dir)
    drug_order = (
        prism_long_df.groupby("Drug")["LFC"]
        .median()
        .sort_values(ascending=True)
        .index.tolist()
    )
    print(f"\nPanel B PRISM drug order (most negative to neutral): {drug_order}")

    # Publication Figure (14 x 6, 300 DPI)
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial"]
    sns.set_theme(style="ticks", font_scale=1.0)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.0), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # --- Panel A: Forest Plot ---
    # Colorblind-safe Okabe-Ito Blue & Vermilion
    cohort_styles = {
        "Bulk TCGA-HNSC": {"color": "#0072B2", "marker": "o", "offset": 0.16, "label": "Bulk TCGA-HNSC (n = 519)"},
        "HPV-Negative HNSCC": {"color": "#D55E00", "marker": "s", "offset": -0.16, "label": "HPV-Negative HNSCC (n = 80)"},
    }
    gene_order_plot = PANEL_A_GENES[::-1]  # Top-to-bottom: AKT1, EGFR, IL6, CA9, HIF1A
    y_positions = np.arange(len(gene_order_plot))

    ax1.axvline(1.0, color="#555555", linestyle="--", linewidth=1.2, zorder=1)
    for idx, gene in enumerate(gene_order_plot):
        for cohort_name, style in cohort_styles.items():
            row = forest_df[(forest_df["Gene"] == gene) & (forest_df["Cohort"] == cohort_name)].iloc[0]
            y = y_positions[idx] + style["offset"]
            err_low = max(row["HR"] - row["CI_Lower_95"], 0.0)
            err_high = max(row["CI_Upper_95"] - row["HR"], 0.0)
            ax1.errorbar(
                row["HR"],
                y,
                xerr=[[err_low], [err_high]],
                fmt=style["marker"],
                color=style["color"],
                ecolor=style["color"],
                elinewidth=1.8,
                capsize=3.5,
                markersize=7,
                label=style["label"] if idx == 0 else None,
                zorder=3,
            )
            label_txt = f"{row['HR']:.2f} ({row['CI_Lower_95']:.2f}–{row['CI_Upper_95']:.2f})"
            ax1.text(
                4.1,
                y,
                label_txt,
                va="center",
                ha="left",
                fontsize=8.8,
                color=style["color"],
                fontweight="medium",
            )

    ax1.set_xscale("log")
    ax1.set_xlim(0.25, 11.5)
    ax1.set_xticks([0.25, 0.5, 1.0, 2.0, 3.0])
    ax1.set_xticklabels(["0.25", "0.5", "1.0", "2.0", "3.0"])
    ax1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1.set_yticks(y_positions)
    ax1.set_yticklabels(gene_order_plot, fontsize=10.5, fontweight="bold")
    ax1.set_ylim(-0.6, len(gene_order_plot) - 0.3)
    ax1.set_xlabel("Overall Survival Hazard Ratio (High vs. Low Median Split, Log Scale)", fontsize=10, fontweight="bold", labelpad=8)
    ax1.set_title("Arm A: Target Survival Association (TCGA-HNSC)", fontsize=11.5, fontweight="bold", pad=12)
    ax1.text(4.1, len(gene_order_plot) - 0.35, "HR (95% CI)", fontsize=9, fontweight="bold", color="#333333", ha="left")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=8.8)
    ax1.text(-0.12, 1.05, "A", transform=ax1.transAxes, fontsize=15, fontweight="bold", va="top")
    sns.despine(ax=ax1, top=True, right=True)

    # --- Panel B: PRISM Boxplot + Jitter ---
    palette = {
        "Benzydamine": "#009E73",     # Cytotoxic beneficial (teal)
        "Curcumin": "#009E73",        # Cytotoxic beneficial (teal)
        "Pentoxifylline": "#56B4E9",  # Neutral safe (sky blue)
        "Melatonin": "#56B4E9",       # Neutral safe (sky blue)
    }
    sns.boxplot(
        data=prism_long_df,
        x="Drug",
        y="LFC",
        order=drug_order,
        hue="Drug",
        palette=palette,
        width=0.5,
        fliersize=0,
        boxprops={"alpha": 0.45, "linewidth": 1.3},
        medianprops={"color": "#111111", "linewidth": 2.0},
        legend=False,
        ax=ax2,
    )
    sns.stripplot(
        data=prism_long_df,
        x="Drug",
        y="LFC",
        order=drug_order,
        color="#222222",
        alpha=0.65,
        size=4.5,
        jitter=0.18,
        ax=ax2,
    )

    ax2.axhline(0.20, color="#D55E00", linestyle="--", linewidth=1.4, label="Pro-Survival Exclusion (+0.20)")
    ax2.axhline(0.00, color="#777777", linestyle=":", linewidth=1.2, label="Neutral Viability (0.00)")
    ax2.axhline(-0.50, color="#009E73", linestyle="--", linewidth=1.4, label="Cytotoxic Threshold (-0.50)")

    for i, drug in enumerate(drug_order):
        vals = prism_long_df.loc[prism_long_df["Drug"] == drug, "LFC"]
        med_val = vals.median()
        n_val = len(vals)
        q75 = vals.quantile(0.75)
        max_val = vals.max()
        y_annot = max(max_val, 0.25) + 0.15
        ax2.text(
            i,
            y_annot,
            f"Med: {med_val:.2f}\n(n={n_val})",
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
            color="#222222",
        )

    y_min = min(prism_long_df["LFC"].min() - 0.35, -3.2)
    y_max = max(prism_long_df["LFC"].max() + 0.65, 1.35)
    ax2.set_ylim(y_min, y_max)
    ax2.set_xlabel("Arm B: Normal-Tissue Protector / Mitigator", fontsize=10, fontweight="bold", labelpad=8)
    ax2.set_ylabel("PRISM Log2 Fold Change (HNSCC Viability)", fontsize=10, fontweight="bold", labelpad=8)
    ax2.set_title("Arm B: Anti-Tumor-Shielding Screen (DepMap PRISM)", fontsize=11.5, fontweight="bold", pad=12)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=8.3)
    ax2.text(-0.12, 1.05, "B", transform=ax2.transAxes, fontsize=15, fontweight="bold", va="top")
    sns.despine(ax=ax2, top=True, right=True)

    plt.tight_layout(w_pad=3.0)
    fig_path = outputs_dir / "fig2_dual_arm_validation.png"
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved Figure 2 to {fig_path}")


if __name__ == "__main__":
    main()
