"""v4.1 Arm A Target Validation: Paired (n=43) Wilcoxon, Unmatched (477 vs 44), BH-FDR, and 4-Model PH Diagnostics."""

from pathlib import Path
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from scipy.stats import false_discovery_control, mannwhitneyu, wilcoxon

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


def compute_survival_stats(merged_df: pd.DataFrame, symbol: str, event_col: str, time_col: str) -> dict:
    sub = merged_df[[symbol, event_col, time_col]].copy()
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
    if n_samples < 4 or n_events < 1:
        return empty

    median_val = sub[symbol].median()
    sub["high"] = (sub[symbol] >= median_val).astype(int)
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


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    rad_df = pd.read_csv(raw_dir / "radbionet_hnscc_radioresistance.csv", sep=",")
    rr_df = rad_df[rad_df["Direction"].astype(str).str.contains("Radioresistance", case=False, na=False)]
    raw_factors = sorted(rr_df["Factor"].dropna().astype(str).str.strip().unique())
    gene_factors = [f for f in raw_factors if f not in EXCLUDED_FACTORS]
    candidate_pairs = [(f, ALIAS_MAP.get(f, f)) for f in gene_factors]

    expr_full = pd.read_csv(raw_dir / "HiSeqV2.gz", sep="\t")
    expr_full["sample"] = expr_full["sample"].astype(str).str.strip()
    available_genes = set(expr_full["sample"])
    matched_pairs = [(f, sym) for f, sym in candidate_pairs if sym in available_genes]
    unmapped = [(f, sym) for f, sym in candidate_pairs if sym not in available_genes]
    print(f"Matched Arm A genes: {len(matched_pairs)} | Unmapped: {unmapped}")

    matched_symbols = {sym for _, sym in matched_pairs}
    expr_sub = expr_full[expr_full["sample"].isin(matched_symbols)].drop_duplicates(subset=["sample"]).set_index("sample")

    tumor_cols = [c for c in expr_sub.columns if c.endswith("-01")]
    normal_cols = [c for c in expr_sub.columns if c.endswith("-11")]

    tumor_by_pt = {c[:12]: c for c in tumor_cols}
    normal_by_pt = {c[:12]: c for c in normal_cols}
    paired_pts = sorted(set(tumor_by_pt) & set(normal_by_pt))
    paired_tumor_cols = [tumor_by_pt[p] for p in paired_pts]
    paired_normal_cols = [normal_by_pt[p] for p in paired_pts]
    unmatched_tumor_cols = [c for c in tumor_cols if c[:12] not in set(paired_pts)]
    print(f"Paired patients (-01 & -11): {len(paired_pts)} | Unmatched tumors: {len(unmatched_tumor_cols)} | All normals: {len(normal_cols)}")

    surv_df = pd.read_csv(raw_dir / "HNSC_survival.txt", sep="\t")
    surv_df["sample"] = surv_df["sample"].astype(str).str.strip()
    surv_df = surv_df.drop_duplicates(subset=["sample"])

    tumor_expr_t = expr_sub[tumor_cols].T
    tumor_expr_t.index.name = "sample"
    merged_df = tumor_expr_t.reset_index().merge(surv_df, on="sample", how="inner")

    rows = []
    for factor, symbol in matched_pairs:
        pt_vals = pd.to_numeric(expr_sub.loc[symbol, paired_tumor_cols], errors="coerce").to_numpy(dtype=float)
        pn_vals = pd.to_numeric(expr_sub.loc[symbol, paired_normal_cols], errors="coerce").to_numpy(dtype=float)
        valid_pair = np.isfinite(pt_vals) & np.isfinite(pn_vals)
        diffs = pt_vals[valid_pair] - pn_vals[valid_pair]
        paired_med_diff = float(np.median(diffs))
        paired_w_p = float(wilcoxon(pt_vals[valid_pair], pn_vals[valid_pair], alternative="two-sided").pvalue)

        ut_vals = pd.to_numeric(expr_sub.loc[symbol, unmatched_tumor_cols], errors="coerce").dropna()
        an_vals = pd.to_numeric(expr_sub.loc[symbol, normal_cols], errors="coerce").dropna()
        unmatched_med_diff = float(ut_vals.median() - an_vals.median())
        unmatched_mw_p = float(mannwhitneyu(ut_vals, an_vals, alternative="two-sided").pvalue)

        at_vals = pd.to_numeric(expr_sub.loc[symbol, tumor_cols], errors="coerce").dropna()
        leg_mt = float(at_vals.mean())
        leg_mn = float(an_vals.mean())
        leg_mw_p = float(mannwhitneyu(at_vals, an_vals, alternative="two-sided").pvalue)

        os_res = compute_survival_stats(merged_df, symbol, "OS", "OS.time")
        pfi_res = compute_survival_stats(merged_df, symbol, "PFI", "PFI.time")

        rows.append({
            "factor": factor,
            "symbol": symbol,
            "n_paired": int(valid_pair.sum()),
            "paired_median_diff": paired_med_diff,
            "paired_wilcoxon_p": paired_w_p,
            "n_unmatched_tumor": len(ut_vals),
            "n_normal": len(an_vals),
            "unmatched_median_diff": unmatched_med_diff,
            "unmatched_mw_p": unmatched_mw_p,
            "legacy_unpaired_ref_n_tumor": len(at_vals),
            "legacy_unpaired_ref_mean_tumor": leg_mt,
            "legacy_unpaired_ref_mean_normal": leg_mn,
            "legacy_unpaired_ref_diff": leg_mt - leg_mn,
            "legacy_unpaired_ref_mw_p": leg_mw_p,
            "os_med_n": os_res["n"],
            "os_med_events": os_res["events"],
            "os_med_logrank_p": os_res["lr_p"],
            "os_med_hr": os_res["med_hr"],
            "os_med_hr_ci_low": os_res["med_ci_low"],
            "os_med_hr_ci_high": os_res["med_ci_high"],
            "os_med_p": os_res["med_p"],
            "os_med_ph_p": os_res["med_ph_p"],
            "os_med_ph_violated": os_res["med_ph_violated"],
            "os_cont_hr": os_res["cont_hr"],
            "os_cont_hr_ci_low": os_res["cont_ci_low"],
            "os_cont_hr_ci_high": os_res["cont_ci_high"],
            "os_cont_p": os_res["cont_p"],
            "os_cont_ph_p": os_res["cont_ph_p"],
            "os_cont_ph_violated": os_res["cont_ph_violated"],
            "pfi_med_n": pfi_res["n"],
            "pfi_med_events": pfi_res["events"],
            "pfi_med_logrank_p": pfi_res["lr_p"],
            "pfi_med_hr": pfi_res["med_hr"],
            "pfi_med_hr_ci_low": pfi_res["med_ci_low"],
            "pfi_med_hr_ci_high": pfi_res["med_ci_high"],
            "pfi_med_p": pfi_res["med_p"],
            "pfi_med_ph_p": pfi_res["med_ph_p"],
            "pfi_med_ph_violated": pfi_res["med_ph_violated"],
            "pfi_cont_hr": pfi_res["cont_hr"],
            "pfi_cont_hr_ci_low": pfi_res["cont_ci_low"],
            "pfi_cont_hr_ci_high": pfi_res["cont_ci_high"],
            "pfi_cont_p": pfi_res["cont_p"],
            "pfi_cont_ph_p": pfi_res["cont_ph_p"],
            "pfi_cont_ph_violated": pfi_res["cont_ph_violated"],
        })

    out_df = pd.DataFrame(rows)
    out_df["paired_wilcoxon_q_bh"] = bh_adjust(out_df["paired_wilcoxon_p"].tolist())
    out_df["unmatched_mw_q_bh"] = bh_adjust(out_df["unmatched_mw_p"].tolist())
    out_df["os_med_q_bh"] = bh_adjust(out_df["os_med_p"].tolist())
    out_df["os_cont_q_bh"] = bh_adjust(out_df["os_cont_p"].tolist())
    out_df["pfi_med_q_bh"] = bh_adjust(out_df["pfi_med_p"].tolist())
    out_df["pfi_cont_q_bh"] = bh_adjust(out_df["pfi_cont_p"].tolist())

    out_df = out_df.sort_values(by=["os_cont_p", "paired_median_diff"], ascending=[True, False], na_position="last")
    v46_path = processed_dir / "arm_a_validated_targets_v48.csv"
    out_df.to_csv(v46_path, index=False, lineterminator="\n")
    print(f"Saved {len(out_df)} targets to {v46_path}")


if __name__ == "__main__":
    main()
