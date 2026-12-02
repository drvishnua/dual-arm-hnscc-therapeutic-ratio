"""Validate Arm A (HNSCC Radioresistance) targets against TCGA-HNSC expression and survival."""

from pathlib import Path
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from scipy.stats import mannwhitneyu

ALIAS_MAP = {
    "TP53/p53": "TP53",
    "HIF-1α": "HIF1A",
    "DNA-PK/PRKDC": "PRKDC",
    "HER2/ERBB2": "ERBB2",
    "CA9/CA-IX": "CA9",
    "GLUT1": "SLC2A1",
    "CHK1": "CHEK1",
    "CHK2": "CHEK2",
    "53BP1": "TP53BP1",
    "mTOR": "MTOR",
    "AKT": "AKT1",
    "IL-6": "IL6",
    "TNF-α": "TNF",
    "Caspase-3": "CASP3",
    "Caspase-8": "CASP8",
    "NF-κB": "NFKB1",
    "γH2AX": "H2AFX",
}

EXCLUDED_FACTORS = {"Cetuximab", "Gold nanoparticles"}


def compute_survival_stats(merged_df: pd.DataFrame, symbol: str, event_col: str, time_col: str) -> tuple[int, float, float, float]:
    """Compute median-split log-rank p-value and univariate Cox HR (High vs Low)."""
    sub = merged_df[[symbol, event_col, time_col]].dropna().copy()
    sub[symbol] = pd.to_numeric(sub[symbol], errors="coerce")
    sub[event_col] = pd.to_numeric(sub[event_col], errors="coerce")
    sub[time_col] = pd.to_numeric(sub[time_col], errors="coerce")
    sub = sub.dropna()
    sub = sub[sub[time_col] > 0]

    n_samples = len(sub)
    if n_samples < 4:
        return n_samples, np.nan, np.nan, np.nan

    median_val = sub[symbol].median()
    sub["high"] = (sub[symbol] >= median_val).astype(int)
    high = sub[sub["high"] == 1]
    low = sub[sub["high"] == 0]

    if high.empty or low.empty or sub["high"].nunique() < 2:
        return n_samples, np.nan, np.nan, np.nan

    lr = logrank_test(
        high[time_col],
        low[time_col],
        event_observed_A=high[event_col],
        event_observed_B=low[event_col],
    )
    lr_p = float(lr.p_value)

    cox_hr = np.nan
    cox_p = np.nan
    for penalizer in (0.0, 0.01):
        try:
            cph = CoxPHFitter(penalizer=penalizer)
            cph.fit(sub[[time_col, event_col, "high"]], duration_col=time_col, event_col=event_col)
            cox_hr = float(np.exp(cph.params_["high"]))
            cox_p = float(cph.summary.loc["high", "p"])
            break
        except Exception:
            continue

    return n_samples, lr_p, cox_hr, cox_p


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    rad_df = pd.read_csv(raw_dir / "radbionet_hnscc_radioresistance.csv", sep=",")
    rr_df = rad_df[rad_df["Direction"].astype(str).str.contains("Radioresistance", case=False, na=False)]
    raw_factors = sorted(rr_df["Factor"].dropna().astype(str).str.strip().unique())

    excluded = [f for f in raw_factors if f in EXCLUDED_FACTORS]
    gene_factors = [f for f in raw_factors if f not in EXCLUDED_FACTORS]
    print(f"Excluded non-gene factors ({len(excluded)}): {excluded}")

    candidate_pairs = [(f, ALIAS_MAP.get(f, f)) for f in gene_factors]
    candidate_symbols = {sym for _, sym in candidate_pairs}

    print("Loading raw/HiSeqV2.gz...")
    expr_full = pd.read_csv(raw_dir / "HiSeqV2.gz", sep="\t")
    expr_full["sample"] = expr_full["sample"].astype(str).str.strip()
    available_genes = set(expr_full["sample"])

    matched_pairs = [(f, sym) for f, sym in candidate_pairs if sym in available_genes]
    unmapped = [(f, sym) for f, sym in candidate_pairs if sym not in available_genes]
    print(f"Matched {len(matched_pairs)} factors to HiSeqV2.gz.")
    print(f"Unmapped factors ({len(unmapped)}): {unmapped}")

    matched_symbols = {sym for _, sym in matched_pairs}
    expr_sub = expr_full[expr_full["sample"].isin(matched_symbols)].drop_duplicates(subset=["sample"]).set_index("sample")

    tumor_cols = [c for c in expr_sub.columns if c.endswith("-01")]
    normal_cols = [c for c in expr_sub.columns if c.endswith("-11")]
    print(f"TCGA-HNSC samples: {len(tumor_cols)} primary tumor (-01), {len(normal_cols)} normal (-11)")

    surv_df = pd.read_csv(raw_dir / "HNSC_survival.txt", sep="\t")
    surv_df["sample"] = surv_df["sample"].astype(str).str.strip()
    surv_df = surv_df.drop_duplicates(subset=["sample"])

    tumor_expr_t = expr_sub[tumor_cols].T
    tumor_expr_t.index.name = "sample"
    tumor_expr_t = tumor_expr_t.reset_index()
    merged_df = tumor_expr_t.merge(surv_df, on="sample", how="inner")
    print(f"Merged primary tumor samples with survival: {len(merged_df)}")

    rows = []
    for factor, symbol in matched_pairs:
        t_vals = pd.to_numeric(expr_sub.loc[symbol, tumor_cols], errors="coerce").dropna()
        n_vals = pd.to_numeric(expr_sub.loc[symbol, normal_cols], errors="coerce").dropna()

        mean_tumor = float(t_vals.mean()) if not t_vals.empty else np.nan
        mean_normal = float(n_vals.mean()) if not n_vals.empty else np.nan
        tumor_minus_normal = mean_tumor - mean_normal
        mw_p = float(mannwhitneyu(t_vals, n_vals, alternative="two-sided").pvalue) if (not t_vals.empty and not n_vals.empty) else np.nan

        os_n, os_lr_p, os_hr, os_cox_p = compute_survival_stats(merged_df, symbol, "OS", "OS.time")
        pfi_n, pfi_lr_p, pfi_hr, pfi_cox_p = compute_survival_stats(merged_df, symbol, "PFI", "PFI.time")

        surv_ps = [p for p in (os_lr_p, pfi_lr_p) if pd.notna(p)]
        min_surv_p = min(surv_ps) if surv_ps else np.nan

        rows.append({
            "factor": factor,
            "symbol": symbol,
            "n_tumor": len(t_vals),
            "n_normal": len(n_vals),
            "mean_tumor": mean_tumor,
            "mean_normal": mean_normal,
            "tumor_minus_normal": tumor_minus_normal,
            "mw_p": mw_p,
            "os_n": os_n,
            "os_logrank_p": os_lr_p,
            "os_cox_hr": os_hr,
            "os_cox_p": os_cox_p,
            "pfi_n": pfi_n,
            "pfi_logrank_p": pfi_lr_p,
            "pfi_cox_hr": pfi_hr,
            "pfi_cox_p": pfi_cox_p,
            "min_surv_p": min_surv_p,
        })

    out_df = pd.DataFrame(rows)
    out_df = out_df.sort_values(by=["min_surv_p", "tumor_minus_normal"], ascending=[True, False], na_position="last")
    out_path = processed_dir / "arm_a_validated_targets.csv"
    out_df.to_csv(out_path, index=False)
    print(f"\nSaved {len(out_df)} validated targets to {out_path}")
    print(out_df.to_string(index=False))


if __name__ == "__main__":
    main()
