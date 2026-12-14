"""v4 HPV Concordance Stratification & Missingness Sensitivity."""

from pathlib import Path
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from scipy.stats import false_discovery_control


def bh_adjust(pvals: list[float]) -> list[float]:
    arr = np.asarray(pvals, dtype=float)
    valid = np.isfinite(arr)
    out = np.full_like(arr, np.nan)
    if valid.any():
        out[valid] = false_discovery_control(arr[valid], method="bh")
    return out.tolist()


def compute_survival_stats(df: pd.DataFrame, symbol: str, event_col: str, time_col: str) -> dict:
    sub = df[[symbol, event_col, time_col]].copy()
    sub[symbol] = pd.to_numeric(sub[symbol], errors="coerce")
    sub[event_col] = pd.to_numeric(sub[event_col], errors="coerce")
    sub[time_col] = pd.to_numeric(sub[time_col], errors="coerce")
    sub = sub.dropna()
    sub = sub[sub[time_col] > 0]

    n_samples = len(sub)
    empty = {"n": n_samples, "lr_p": np.nan, "hr": np.nan, "cox_p": np.nan, "ph_p": np.nan, "ph_violated": False}
    if n_samples < 6:
        return empty

    med = sub[symbol].median()
    sub["high"] = (sub[symbol] >= med).astype(int)
    high = sub[sub["high"] == 1]
    low = sub[sub["high"] == 0]
    if high.empty or low.empty or sub["high"].nunique() < 2:
        return empty

    lr_p = float(logrank_test(high[time_col], low[time_col], event_observed_A=high[event_col], event_observed_B=low[event_col]).p_value)
    cox_hr = cox_p = ph_p = np.nan
    for penalizer in (0.0, 0.01):
        try:
            cph = CoxPHFitter(penalizer=penalizer)
            cph.fit(sub[[time_col, event_col, "high"]], duration_col=time_col, event_col=event_col)
            cox_hr = float(np.exp(cph.params_["high"]))
            cox_p = float(cph.summary.loc["high", "p"])
            ph_res = proportional_hazard_test(cph, sub[[time_col, event_col, "high"]], time_transform="rank")
            ph_p = float(ph_res.p_value[0])
            break
        except Exception:
            continue
    return {
        "n": n_samples, "lr_p": lr_p, "hr": cox_hr, "cox_p": cox_p,
        "ph_p": ph_p, "ph_violated": bool(pd.notna(ph_p) and ph_p < 0.05),
    }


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


def classify_hpv_legacy_or(row: pd.Series) -> str | None:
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

    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v4.csv")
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
    clin_df["hpv_concordance"] = clin_df.apply(classify_hpv_concordance, axis=1)
    clin_df["hpv_legacy_or"] = clin_df.apply(classify_hpv_legacy_or, axis=1)

    bulk = expr_t.merge(surv_df, on="sample", how="inner").merge(
        clin_df[["sample", "hpv_concordance", "hpv_legacy_or"]], on="sample", how="left"
    )
    print("HPV Concordance Counts (all primary -01 merged):", bulk["hpv_concordance"].value_counts(dropna=False).to_dict())

    # Missingness sensitivity (annotated n=121 vs unannotated n=398)
    bulk["hpv_annotated"] = bulk["hpv_concordance"].notna().astype(int)
    miss_rows = []
    for ep_event, ep_time in [("OS", "OS.time"), ("PFI", "PFI.time")]:
        sub = bulk[["hpv_annotated", ep_event, ep_time]].dropna()
        sub = sub[sub[ep_time] > 0]
        ann, unann = sub[sub["hpv_annotated"] == 1], sub[sub["hpv_annotated"] == 0]
        lr_p = float(logrank_test(ann[ep_time], unann[ep_time], event_observed_A=ann[ep_event], event_observed_B=unann[ep_event]).p_value)
        cph = CoxPHFitter()
        cph.fit(sub[[ep_time, ep_event, "hpv_annotated"]], duration_col=ep_time, event_col=ep_event)
        miss_rows.append({
            "endpoint": ep_event,
            "n_annotated": len(ann), "events_annotated": int(ann[ep_event].sum()),
            "n_unannotated": len(unann), "events_unannotated": int(unann[ep_event].sum()),
            "logrank_p": lr_p,
            "cox_hr_annotated_vs_unannotated": float(np.exp(cph.params_["hpv_annotated"])),
            "cox_p": float(cph.summary.loc["hpv_annotated", "p"]),
        })
    pd.DataFrame(miss_rows).to_csv(processed_dir / "hpv_missingness_sensitivity.csv", index=False)

    neg_conc = bulk[bulk["hpv_concordance"] == "Concordant_HPV_Negative"]
    pos_conc = bulk[bulk["hpv_concordance"] == "Concordant_HPV_Positive"]
    neg_leg = bulk[bulk["hpv_legacy_or"] == "HPV_Negative"]
    pos_leg = bulk[bulk["hpv_legacy_or"] == "HPV_Positive"]

    rows = []
    sens_rows = []
    for sym in symbols:
        nc_os = compute_survival_stats(neg_conc, sym, "OS", "OS.time")
        nc_pfi = compute_survival_stats(neg_conc, sym, "PFI", "PFI.time")
        pc_os = compute_survival_stats(pos_conc, sym, "OS", "OS.time")
        pc_pfi = compute_survival_stats(pos_conc, sym, "PFI", "PFI.time")

        nl_os = compute_survival_stats(neg_leg, sym, "OS", "OS.time")
        nl_pfi = compute_survival_stats(neg_leg, sym, "PFI", "PFI.time")

        rows.append({
            "factor": factor_map.get(sym, sym),
            "symbol": sym,
            "hpv_neg_concordant_os_n": nc_os["n"],
            "hpv_neg_concordant_os_lr_p": nc_os["lr_p"],
            "hpv_neg_concordant_os_hr": nc_os["hr"],
            "hpv_neg_concordant_os_cox_p": nc_os["cox_p"],
            "hpv_neg_concordant_os_ph_p": nc_os["ph_p"],
            "hpv_neg_concordant_os_ph_violated": nc_os["ph_violated"],
            "hpv_neg_concordant_pfi_n": nc_pfi["n"],
            "hpv_neg_concordant_pfi_lr_p": nc_pfi["lr_p"],
            "hpv_neg_concordant_pfi_hr": nc_pfi["hr"],
            "hpv_neg_concordant_pfi_cox_p": nc_pfi["cox_p"],
            "hpv_neg_concordant_pfi_ph_p": nc_pfi["ph_p"],
            "hpv_neg_concordant_pfi_ph_violated": nc_pfi["ph_violated"],
            "hpv_pos_concordant_os_n": pc_os["n"],
            "hpv_pos_concordant_os_hr": pc_os["hr"],
            "hpv_pos_concordant_os_cox_p": pc_os["cox_p"],
            "hpv_pos_concordant_pfi_n": pc_pfi["n"],
            "hpv_pos_concordant_pfi_hr": pc_pfi["hr"],
            "hpv_pos_concordant_pfi_cox_p": pc_pfi["cox_p"],
        })
        sens_rows.append({
            "symbol": sym,
            "concordant_neg_os_n": nc_os["n"],
            "concordant_neg_os_hr": nc_os["hr"],
            "concordant_neg_os_p": nc_os["cox_p"],
            "legacy_or_neg_os_n": nl_os["n"],
            "legacy_or_neg_os_hr": nl_os["hr"],
            "legacy_or_neg_os_p": nl_os["cox_p"],
            "concordant_neg_pfi_hr": nc_pfi["hr"],
            "legacy_or_neg_pfi_hr": nl_pfi["hr"],
        })

    out_df = pd.DataFrame(rows)
    out_df["hpv_neg_concordant_os_q_bh"] = bh_adjust(out_df["hpv_neg_concordant_os_cox_p"].tolist())
    out_df["hpv_neg_concordant_pfi_q_bh"] = bh_adjust(out_df["hpv_neg_concordant_pfi_cox_p"].tolist())
    out_df["hpv_pos_concordant_os_q_bh"] = bh_adjust(out_df["hpv_pos_concordant_os_cox_p"].tolist())
    out_df["hpv_pos_concordant_pfi_q_bh"] = bh_adjust(out_df["hpv_pos_concordant_pfi_cox_p"].tolist())
    out_df.to_csv(processed_dir / "arm_a_hpv_stratified_v4.csv", index=False)

    sens_df = pd.DataFrame(sens_rows)
    sens_df["concordant_neg_os_q_bh"] = out_df["hpv_neg_concordant_os_q_bh"]
    sens_df.to_csv(processed_dir / "hpv_concordance_sensitivity_v4.csv", index=False)
    print(f"Saved arm_a_hpv_stratified_v4.csv and hpv_concordance_sensitivity_v4.csv")


if __name__ == "__main__":
    main()
