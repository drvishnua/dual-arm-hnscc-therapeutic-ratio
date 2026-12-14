"""v4 Arm A Target Validation: Paired (n=43) Wilcoxon, Unmatched (477 vs 44), BH-FDR, Continuous Cox & PH Diagnostics."""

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


def compute_survival_stats(merged_df: pd.DataFrame, symbol: str, event_col: str, time_col: str) -> dict:
    sub = merged_df[[symbol, event_col, time_col]].copy()
    sub[symbol] = pd.to_numeric(sub[symbol], errors="coerce")
    sub[event_col] = pd.to_numeric(sub[event_col], errors="coerce")
    sub[time_col] = pd.to_numeric(sub[time_col], errors="coerce")
    sub = sub.dropna()
    sub = sub[sub[time_col] > 0]

    n_samples = len(sub)
    empty = {
        "n": n_samples, "lr_p": np.nan, "hr": np.nan, "cox_p": np.nan,
        "cont_hr": np.nan, "cont_p": np.nan, "ph_p": np.nan, "ph_violated": False,
    }
    if n_samples < 4:
        return empty

    median_val = sub[symbol].median()
    sub["high"] = (sub[symbol] >= median_val).astype(int)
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

    cont_hr = cont_p = np.nan
    for penalizer in (0.0, 0.01):
        try:
            cph_c = CoxPHFitter(penalizer=penalizer)
            cph_c.fit(sub[[time_col, event_col, symbol]], duration_col=time_col, event_col=event_col)
            cont_hr = float(np.exp(cph_c.params_[symbol]))
            cont_p = float(cph_c.summary.loc[symbol, "p"])
            break
        except Exception:
            continue

    return {
        "n": n_samples, "lr_p": lr_p, "hr": cox_hr, "cox_p": cox_p,
        "cont_hr": cont_hr, "cont_p": cont_p, "ph_p": ph_p,
        "ph_violated": bool(pd.notna(ph_p) and ph_p < 0.05),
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

    matched_symbols = {sym for _, sym in matched_pairs}
    expr_sub = expr_full[expr_full["sample"].isin(matched_symbols)].drop_duplicates(subset=["sample"]).set_index("sample")

    tumor_cols = [c for c in expr_sub.columns if c.endswith("-01")]
    normal_cols = [c for c in expr_sub.columns if c.endswith("-11")]

    # Map by 12-char patient barcode for paired (n=43) vs unmatched (n=477) split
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
        surv_ps = [p for p in (os_res["lr_p"], pfi_res["lr_p"]) if pd.notna(p)]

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
            "os_n": os_res["n"],
            "os_logrank_p": os_res["lr_p"],
            "os_cox_hr": os_res["hr"],
            "os_cox_p": os_res["cox_p"],
            "os_cont_hr": os_res["cont_hr"],
            "os_cont_p": os_res["cont_p"],
            "os_ph_p": os_res["ph_p"],
            "os_ph_violated": os_res["ph_violated"],
            "pfi_n": pfi_res["n"],
            "pfi_logrank_p": pfi_res["lr_p"],
            "pfi_cox_hr": pfi_res["hr"],
            "pfi_cox_p": pfi_res["cox_p"],
            "pfi_cont_hr": pfi_res["cont_hr"],
            "pfi_cont_p": pfi_res["cont_p"],
            "pfi_ph_p": pfi_res["ph_p"],
            "pfi_ph_violated": pfi_res["ph_violated"],
            "min_surv_p": min(surv_ps) if surv_ps else np.nan,
        })

    out_df = pd.DataFrame(rows)
    out_df["paired_wilcoxon_q_bh"] = bh_adjust(out_df["paired_wilcoxon_p"].tolist())
    out_df["unmatched_mw_q_bh"] = bh_adjust(out_df["unmatched_mw_p"].tolist())
    out_df["os_cox_q_bh"] = bh_adjust(out_df["os_cox_p"].tolist())
    out_df["os_cont_q_bh"] = bh_adjust(out_df["os_cont_p"].tolist())
    out_df["pfi_cox_q_bh"] = bh_adjust(out_df["pfi_cox_p"].tolist())
    out_df["pfi_cont_q_bh"] = bh_adjust(out_df["pfi_cont_p"].tolist())

    out_df = out_df.sort_values(by=["min_surv_p", "paired_median_diff"], ascending=[True, False], na_position="last")
    v4_path = processed_dir / "arm_a_validated_targets_v4.csv"
    out_df.to_csv(v4_path, index=False)
    print(f"Saved {len(out_df)} targets to {v4_path}")


if __name__ == "__main__":
    main()
