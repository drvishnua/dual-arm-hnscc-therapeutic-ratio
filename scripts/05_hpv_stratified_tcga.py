"""Upgrade 1: HPV-Stratified Arm A Survival in TCGA-HNSC."""

from pathlib import Path
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test


def compute_survival_stats(df: pd.DataFrame, symbol: str, event_col: str, time_col: str) -> tuple[int, float, float, float]:
    """Compute within-cohort median-split log-rank p-value and univariate Cox HR (High vs Low)."""
    sub = df[[symbol, event_col, time_col]].dropna().copy()
    sub[symbol] = pd.to_numeric(sub[symbol], errors="coerce")
    sub[event_col] = pd.to_numeric(sub[event_col], errors="coerce")
    sub[time_col] = pd.to_numeric(sub[time_col], errors="coerce")
    sub = sub.dropna()
    sub = sub[sub[time_col] > 0]

    n_samples = len(sub)
    if n_samples < 6:
        return n_samples, np.nan, np.nan, np.nan

    med = sub[symbol].median()
    sub["high"] = (sub[symbol] >= med).astype(int)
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


def classify_hpv(row: pd.Series) -> str | None:
    p16 = str(row.get("hpv_status_by_p16_testing") or "").strip()
    ish = str(row.get("hpv_status_by_ish_testing") or "").strip()
    if p16 == "Positive" or ish == "Positive":
        return "HPV_Positive"
    if p16 == "Negative" or ish == "Negative":
        return "HPV_Negative"
    return None


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets.csv")
    symbols = targets_df["symbol"].dropna().astype(str).str.strip().tolist()
    factor_map = dict(zip(targets_df["symbol"], targets_df["factor"]))

    expr_raw = pd.read_csv(raw_dir / "HiSeqV2.gz", sep="\t")
    expr_raw["sample"] = expr_raw["sample"].astype(str).str.strip()
    expr_sub = expr_raw[expr_raw["sample"].isin(symbols)].drop_duplicates(subset=["sample"]).set_index("sample")

    tumor_cols = [c for c in expr_sub.columns if c.endswith("-01")]
    expr_t = expr_sub[tumor_cols].T
    expr_t.index.name = "sample"
    expr_t = expr_t.reset_index()

    surv_df = pd.read_csv(raw_dir / "HNSC_survival.txt", sep="\t")
    surv_df["sample"] = surv_df["sample"].astype(str).str.strip()
    surv_df = surv_df.drop_duplicates(subset=["sample"])

    clin_df = pd.read_csv(raw_dir / "HNSC_clinicalMatrix.tsv", sep="\t")
    clin_df = clin_df.rename(columns={"sampleID": "sample"})
    clin_df["sample"] = clin_df["sample"].astype(str).str.strip()
    clin_df = clin_df[clin_df["sample"].str.endswith("-01")].drop_duplicates(subset=["sample"])
    clin_df["hpv_status"] = clin_df.apply(classify_hpv, axis=1)
    clin_df = clin_df[clin_df["hpv_status"].notna()][["sample", "hpv_status"]]

    merged = expr_t.merge(surv_df, on="sample", how="inner").merge(clin_df, on="sample", how="inner")
    cohort_counts = merged["hpv_status"].value_counts().to_dict()
    print(f"Merged primary tumor (-01) HPV cohorts: {cohort_counts}")

    neg_df = merged[merged["hpv_status"] == "HPV_Negative"]
    pos_df = merged[merged["hpv_status"] == "HPV_Positive"]

    rows = []
    for sym in symbols:
        neg_os_n, neg_os_lr, neg_os_hr, neg_os_cox_p = compute_survival_stats(neg_df, sym, "OS", "OS.time")
        neg_pfi_n, neg_pfi_lr, neg_pfi_hr, neg_pfi_cox_p = compute_survival_stats(neg_df, sym, "PFI", "PFI.time")
        pos_os_n, pos_os_lr, pos_os_hr, pos_os_cox_p = compute_survival_stats(pos_df, sym, "OS", "OS.time")
        pos_pfi_n, pos_pfi_lr, pos_pfi_hr, pos_pfi_cox_p = compute_survival_stats(pos_df, sym, "PFI", "PFI.time")

        neg_ps = [p for p in (neg_os_lr, neg_pfi_lr) if pd.notna(p)]
        neg_min_p = min(neg_ps) if neg_ps else np.nan

        rows.append({
            "factor": factor_map.get(sym, sym),
            "symbol": sym,
            "hpv_neg_os_n": neg_os_n,
            "hpv_neg_os_lr_p": neg_os_lr,
            "hpv_neg_os_hr": neg_os_hr,
            "hpv_neg_os_cox_p": neg_os_cox_p,
            "hpv_neg_pfi_n": neg_pfi_n,
            "hpv_neg_pfi_lr_p": neg_pfi_lr,
            "hpv_neg_pfi_hr": neg_pfi_hr,
            "hpv_neg_pfi_cox_p": neg_pfi_cox_p,
            "hpv_neg_min_p": neg_min_p,
            "hpv_pos_os_n": pos_os_n,
            "hpv_pos_os_lr_p": pos_os_lr,
            "hpv_pos_os_hr": pos_os_hr,
            "hpv_pos_os_cox_p": pos_os_cox_p,
            "hpv_pos_pfi_n": pos_pfi_n,
            "hpv_pos_pfi_lr_p": pos_pfi_lr,
            "hpv_pos_pfi_hr": pos_pfi_hr,
            "hpv_pos_pfi_cox_p": pos_pfi_cox_p,
        })

    out_df = pd.DataFrame(rows).sort_values(by="hpv_neg_min_p", ascending=True, na_position="last")
    out_path = processed_dir / "arm_a_hpv_stratified.csv"
    out_df.to_csv(out_path, index=False)
    print(f"\nSaved {len(out_df)} genes to {out_path}")
    print("\nTop 10 Radioresistance Genes in HPV-Negative HNSCC:")
    cols = [
        "factor", "symbol",
        "hpv_neg_os_n", "hpv_neg_os_lr_p", "hpv_neg_os_hr",
        "hpv_neg_pfi_n", "hpv_neg_pfi_lr_p", "hpv_neg_pfi_hr",
        "hpv_neg_min_p",
    ]
    print(out_df.head(10)[cols].to_string(index=False))


if __name__ == "__main__":
    main()
