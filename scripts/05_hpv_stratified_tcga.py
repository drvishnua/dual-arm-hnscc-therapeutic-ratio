"""v4.1 Subsite-Stratified HPV Concordance & Multivariable Missingness Analysis."""

from pathlib import Path
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from scipy.stats import false_discovery_control

OROPHARYNX_SUBSITES = {"tonsil", "base of tongue", "oropharynx"}


def bh_adjust(pvals: list[float]) -> list[float]:
    arr = np.asarray(pvals, dtype=float)
    valid = np.isfinite(arr)
    out = np.full_like(arr, np.nan)
    if valid.any():
        out[valid] = false_discovery_control(arr[valid], method="bh")
    return out.tolist()


def _fit_cox_with_ph(sub: pd.DataFrame, col: str, event_col: str, time_col: str) -> tuple[float, float, float, float, float]:
    for penalizer in (0.0, 0.01):
        try:
            cph = CoxPHFitter(penalizer=penalizer)
            cph.fit(sub[[time_col, event_col, col]], duration_col=time_col, event_col=event_col)
            hr = float(np.exp(cph.params_[col]))
            ci_low = float(np.exp(cph.confidence_intervals_.iloc[0, 0]))
            ci_high = float(np.exp(cph.confidence_intervals_.iloc[0, 1]))
            p_val = float(cph.summary.loc[col, "p"])
            ph_res = proportional_hazard_test(cph, sub[[time_col, event_col, col]], time_transform="rank")
            ph_p = float(ph_res.p_value[0])
            return hr, ci_low, ci_high, p_val, ph_p
        except Exception:
            continue
    return np.nan, np.nan, np.nan, np.nan, np.nan


def compute_survival_stats(df: pd.DataFrame, symbol: str, event_col: str, time_col: str) -> dict:
    sub = df[[symbol, event_col, time_col]].copy()
    sub[symbol] = pd.to_numeric(sub[symbol], errors="coerce")
    sub[event_col] = pd.to_numeric(sub[event_col], errors="coerce")
    sub[time_col] = pd.to_numeric(sub[time_col], errors="coerce")
    sub = sub.dropna()
    sub = sub[sub[time_col] > 0]

    n_samples = len(sub)
    n_events = int(sub[event_col].sum()) if n_samples > 0 else 0
    empty = {
        "n": n_samples, "events": n_events, "lr_p": np.nan,
        "med_hr": np.nan, "med_ci_low": np.nan, "med_ci_high": np.nan, "med_p": np.nan, "med_ph_p": np.nan, "med_ph_violated": False,
        "cont_hr": np.nan, "cont_ci_low": np.nan, "cont_ci_high": np.nan, "cont_p": np.nan, "cont_ph_p": np.nan, "cont_ph_violated": False,
    }
    if n_samples < 10 or n_events < 3:
        return empty

    med = sub[symbol].median()
    sub["high"] = (sub[symbol] >= med).astype(int)
    high = sub[sub["high"] == 1]
    low = sub[sub["high"] == 0]
    if high.empty or low.empty or sub["high"].nunique() < 2:
        return empty

    lr_p = float(logrank_test(high[time_col], low[time_col], event_observed_A=high[event_col], event_observed_B=low[event_col]).p_value)
    med_hr, med_ci_low, med_ci_high, med_p, med_ph_p = _fit_cox_with_ph(sub, "high", event_col, time_col)
    cont_hr, cont_ci_low, cont_ci_high, cont_p, cont_ph_p = _fit_cox_with_ph(sub, symbol, event_col, time_col)

    return {
        "n": n_samples,
        "events": n_events,
        "lr_p": lr_p,
        "med_hr": med_hr,
        "med_ci_low": med_ci_low,
        "med_ci_high": med_ci_high,
        "med_p": med_p,
        "med_ph_p": med_ph_p,
        "med_ph_violated": bool(pd.notna(med_ph_p) and med_ph_p < 0.05),
        "cont_hr": cont_hr,
        "cont_ci_low": cont_ci_low,
        "cont_ci_high": cont_ci_high,
        "cont_p": cont_p,
        "cont_ph_p": cont_ph_p,
        "cont_ph_violated": bool(pd.notna(cont_ph_p) and cont_ph_p < 0.05),
    }


def classify_subsite(val) -> str:
    if pd.isna(val) or not str(val).strip():
        return "Unknown"
    s = str(val).strip().lower()
    return "Oropharyngeal" if s in OROPHARYNX_SUBSITES else "Non_Oropharyngeal"


def classify_hpv_8cat(row: pd.Series) -> str:
    p16 = str(row.get("hpv_status_by_p16_testing") or "").strip()
    ish = str(row.get("hpv_status_by_ish_testing") or "").strip()
    p16_pos, p16_neg = p16 == "Positive", p16 == "Negative"
    ish_pos, ish_neg = ish == "Positive", ish == "Negative"

    if (p16_pos and ish_neg) or (p16_neg and ish_pos):
        return "Discordant_p16_ISH"
    if p16_pos and ish_pos:
        return "Dual_Assay_Concordant_Positive"
    if p16_neg and ish_neg:
        return "Dual_Assay_Concordant_Negative"
    if p16_pos and not (ish_pos or ish_neg):
        return "Single_Assay_Positive_p16_only"
    if ish_pos and not (p16_pos or p16_neg):
        return "Single_Assay_Positive_ISH_only"
    if p16_neg and not (ish_pos or ish_neg):
        return "Single_Assay_Negative_p16_only"
    if ish_neg and not (p16_pos or p16_neg):
        return "Single_Assay_Negative_ISH_only"
    return "Unannotated"


def classify_ascocap_7cat(row: pd.Series) -> str:
    cat8 = row["hpv_assay_category"]
    sub = row["anatomic_subsite"]
    if cat8 == "Discordant_p16_ISH":
        return "Discordant_p16_ISH"
    if cat8 == "Unannotated":
        return "Unannotated"
    if sub == "Oropharyngeal":
        if cat8 in {"Dual_Assay_Concordant_Positive", "Single_Assay_Positive_p16_only", "Single_Assay_Positive_ISH_only"}:
            return "Oropharyngeal_HPV_Positive"
        return "Oropharyngeal_HPV_Negative"
    # Non-Oropharyngeal: separate direct ISH from p16-only uncertain surrogate per ASCO/CAP
    if cat8 in {"Dual_Assay_Concordant_Positive", "Single_Assay_Positive_ISH_only"}:
        return "Non_Oropharyngeal_ISH_Verified_Positive"
    if cat8 in {"Dual_Assay_Concordant_Negative", "Single_Assay_Negative_ISH_only"}:
        return "Non_Oropharyngeal_ISH_Verified_Negative"
    return "Non_Oropharyngeal_p16_Only_Uncertain_Surrogate"


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v42.csv")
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

    clin_df = pd.read_csv(raw_dir / "HNSC_clinicalMatrix.tsv", sep="\t").rename(columns={"sampleID": "sample"})
    clin_df["sample"] = clin_df["sample"].astype(str).str.strip()
    clin_df = clin_df[clin_df["sample"].str.endswith("-01")].drop_duplicates(subset=["sample"])
    clin_df["anatomic_subsite"] = clin_df["anatomic_neoplasm_subdivision"].apply(classify_subsite)
    clin_df["hpv_assay_category"] = clin_df.apply(classify_hpv_8cat, axis=1)
    clin_df["hpv_ascocap_category"] = clin_df.apply(classify_ascocap_7cat, axis=1)

    clin_cols = [
        "sample", "anatomic_neoplasm_subdivision", "anatomic_subsite",
        "hpv_assay_category", "hpv_ascocap_category", "hpv_status_by_p16_testing",
        "clinical_stage", "age_at_initial_pathologic_diagnosis", "gender", "tobacco_smoking_history"
    ]
    bulk = expr_t.merge(surv_df, on="sample", how="inner").merge(clin_df[clin_cols], on="sample", how="left")
    bulk["anatomic_subsite"] = bulk["anatomic_subsite"].fillna("Unknown")
    bulk["hpv_assay_category"] = bulk["hpv_assay_category"].fillna("Unannotated")
    bulk["hpv_ascocap_category"] = bulk["hpv_ascocap_category"].fillna("Unannotated")

    # 1. Subsite-aware ASCO/CAP 7-category counts
    asco_counts = (
        bulk["hpv_ascocap_category"]
        .value_counts()
        .rename_axis("ASCO_CAP_HPV_Category")
        .reset_index(name="Primary_Tumor_Count")
    )
    asco_counts.to_csv(processed_dir / "hpv_subsite_ascocap_v42.csv", index=False)
    print("ASCO/CAP Subsite-Aware 7-Category Counts (n=520):")
    print(asco_counts.to_string(index=False))

    # 2. Cohort survival stratification
    hpv_neg_cats = {"Dual_Assay_Concordant_Negative", "Single_Assay_Negative_p16_only", "Single_Assay_Negative_ISH_only"}
    hpv_pos_cats = {"Dual_Assay_Concordant_Positive", "Single_Assay_Positive_p16_only", "Single_Assay_Positive_ISH_only"}

    cohorts = {
        "ASCO_CAP_Verified_HPV_Negative": bulk[bulk["hpv_ascocap_category"].isin({"Oropharyngeal_HPV_Negative", "Non_Oropharyngeal_ISH_Verified_Negative"})],
        "Including_NonOropharyngeal_p16_Only_Neg": bulk[
            bulk["hpv_ascocap_category"].isin({"Oropharyngeal_HPV_Negative", "Non_Oropharyngeal_ISH_Verified_Negative"})
            | ((bulk["hpv_ascocap_category"] == "Non_Oropharyngeal_p16_Only_Uncertain_Surrogate") & (bulk["hpv_status_by_p16_testing"] == "Negative"))
        ],
        "Oropharyngeal_HPV_Negative": bulk[bulk["hpv_ascocap_category"] == "Oropharyngeal_HPV_Negative"],
        "Oropharyngeal_HPV_Positive": bulk[bulk["hpv_ascocap_category"] == "Oropharyngeal_HPV_Positive"],
        "Non_Oropharyngeal_ISH_Verified_Negative": bulk[bulk["hpv_ascocap_category"] == "Non_Oropharyngeal_ISH_Verified_Negative"],
        "Oropharyngeal_All": bulk[bulk["anatomic_subsite"] == "Oropharyngeal"],
        "Non_Oropharyngeal_All": bulk[bulk["anatomic_subsite"] == "Non_Oropharyngeal"],
    }

    strat_rows = []
    for cohort_name, cdf in cohorts.items():
        c_rows = []
        for sym in symbols:
            os_res = compute_survival_stats(cdf, sym, "OS", "OS.time")
            pfi_res = compute_survival_stats(cdf, sym, "PFI", "PFI.time")
            c_rows.append({
                "cohort": cohort_name,
                "factor": factor_map.get(sym, sym),
                "symbol": sym,
                "os_n": os_res["n"],
                "os_events": os_res["events"],
                "os_med_hr": os_res["med_hr"],
                "os_med_ci_low": os_res["med_ci_low"],
                "os_med_ci_high": os_res["med_ci_high"],
                "os_med_p": os_res["med_p"],
                "os_med_ph_p": os_res["med_ph_p"],
                "os_med_ph_violated": os_res["med_ph_violated"],
                "os_cont_hr": os_res["cont_hr"],
                "os_cont_ci_low": os_res["cont_ci_low"],
                "os_cont_ci_high": os_res["cont_ci_high"],
                "os_cont_p": os_res["cont_p"],
                "os_cont_ph_p": os_res["cont_ph_p"],
                "os_cont_ph_violated": os_res["cont_ph_violated"],
                "pfi_n": pfi_res["n"],
                "pfi_events": pfi_res["events"],
                "pfi_med_hr": pfi_res["med_hr"],
                "pfi_med_p": pfi_res["med_p"],
                "pfi_med_ph_p": pfi_res["med_ph_p"],
                "pfi_cont_hr": pfi_res["cont_hr"],
                "pfi_cont_p": pfi_res["cont_p"],
                "pfi_cont_ph_p": pfi_res["cont_ph_p"],
            })
        cdf_out = pd.DataFrame(c_rows)
        cdf_out["os_med_q_bh"] = bh_adjust(cdf_out["os_med_p"].tolist())
        cdf_out["os_cont_q_bh"] = bh_adjust(cdf_out["os_cont_p"].tolist())
        cdf_out["pfi_med_q_bh"] = bh_adjust(cdf_out["pfi_med_p"].tolist())
        cdf_out["pfi_cont_q_bh"] = bh_adjust(cdf_out["pfi_cont_p"].tolist())
        strat_rows.append(cdf_out)

    strat_df = pd.concat(strat_rows, ignore_index=True)
    strat_df.to_csv(processed_dir / "arm_a_hpv_stratified_v42.csv", index=False)
    print(f"Saved {len(strat_df)} stratified rows to {processed_dir / 'arm_a_hpv_stratified_v42.csv'}")

    # 3. Multivariable Cox OS model for HPV missingness
    mv = bulk.copy()
    mv["OS"] = pd.to_numeric(mv["OS"], errors="coerce")
    mv["OS.time"] = pd.to_numeric(mv["OS.time"], errors="coerce")
    mv = mv.dropna(subset=["OS", "OS.time"])
    mv = mv[mv["OS.time"] > 0].copy()

    mv["hpv_annotated"] = (mv["hpv_assay_category"] != "Unannotated").astype(int)
    mv["is_oropharyngeal"] = (mv["anatomic_subsite"] == "Oropharyngeal").astype(int)
    mv["stage_advanced"] = mv["clinical_stage"].apply(
        lambda s: 1.0 if str(s).strip() in {"Stage III", "Stage IVA", "Stage IVB", "Stage IVC"}
        else (0.0 if str(s).strip() in {"Stage I", "Stage II"} else np.nan)
    )
    mv["age"] = pd.to_numeric(mv["age_at_initial_pathologic_diagnosis"], errors="coerce")
    mv["male"] = (mv["gender"].astype(str).str.strip().str.upper() == "MALE").astype(int)
    mv["ever_smoker"] = pd.to_numeric(mv["tobacco_smoking_history"], errors="coerce").apply(
        lambda x: 1.0 if x in {2.0, 3.0, 4.0, 5.0} else (0.0 if x == 1.0 else np.nan)
    )

    mv_rows = []
    # (a) Unadjusted all n=519
    cph_a = CoxPHFitter()
    cph_a.fit(mv[["OS.time", "OS", "hpv_annotated"]], duration_col="OS.time", event_col="OS")
    mv_rows.append({
        "model": "Unadjusted_All_Primary",
        "term": "hpv_annotated",
        "n": len(mv),
        "events": int(mv["OS"].sum()),
        "hr": float(np.exp(cph_a.params_["hpv_annotated"])),
        "ci_low": float(np.exp(cph_a.confidence_intervals_.loc["hpv_annotated"].iloc[0])),
        "ci_high": float(np.exp(cph_a.confidence_intervals_.loc["hpv_annotated"].iloc[1])),
        "p_value": float(cph_a.summary.loc["hpv_annotated", "p"]),
    })

    # Complete-case subset
    covs = ["hpv_annotated", "is_oropharyngeal", "stage_advanced", "age", "male", "ever_smoker"]
    mv_cc = mv[["OS.time", "OS"] + covs].dropna().copy()

    # (b) Unadjusted complete-case
    cph_b = CoxPHFitter()
    cph_b.fit(mv_cc[["OS.time", "OS", "hpv_annotated"]], duration_col="OS.time", event_col="OS")
    mv_rows.append({
        "model": "Unadjusted_Complete_Case",
        "term": "hpv_annotated",
        "n": len(mv_cc),
        "events": int(mv_cc["OS"].sum()),
        "hr": float(np.exp(cph_b.params_["hpv_annotated"])),
        "ci_low": float(np.exp(cph_b.confidence_intervals_.loc["hpv_annotated"].iloc[0])),
        "ci_high": float(np.exp(cph_b.confidence_intervals_.loc["hpv_annotated"].iloc[1])),
        "p_value": float(cph_b.summary.loc["hpv_annotated", "p"]),
    })

    # (c) Multivariable complete-case
    cph_c = CoxPHFitter()
    cph_c.fit(mv_cc[["OS.time", "OS"] + covs], duration_col="OS.time", event_col="OS")
    for term in covs:
        mv_rows.append({
            "model": "Multivariable_Adjusted_OS",
            "term": term,
            "n": len(mv_cc),
            "events": int(mv_cc["OS"].sum()),
            "hr": float(np.exp(cph_c.params_[term])),
            "ci_low": float(np.exp(cph_c.confidence_intervals_.loc[term].iloc[0])),
            "ci_high": float(np.exp(cph_c.confidence_intervals_.loc[term].iloc[1])),
            "p_value": float(cph_c.summary.loc[term, "p"]),
        })

    mv_df = pd.DataFrame(mv_rows)
    mv_df.to_csv(processed_dir / "hpv_missingness_multivariable_v42.csv", index=False)
    print("Multivariable HPV missingness Cox OS:")
    print(mv_df.to_string(index=False))


if __name__ == "__main__":
    main()
