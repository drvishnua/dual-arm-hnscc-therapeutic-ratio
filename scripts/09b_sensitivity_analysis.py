"""Sensitivity Analyses: Composite Weight Perturbation, LODO, and PRISM Thresholds."""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

DOMAINS = [
    "Score_ArmA_Evidence",
    "Score_ArmB_Evidence",
    "Score_Shielding_Safety",
    "Score_LMIC_Access",
    "Score_DDI_Compat",
    "Score_Trial_Novelty",
]


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"

    df = pd.read_csv(outputs_dir / "final_scored_matrix_v3.csv")
    base_score = df["Exploratory_Prioritization_Index"].to_numpy(dtype=float)
    base_top5 = set(zip(df.head(5)["Sensitizer_Drug"], df.head(5)["Protector_Drug"]))

    # 1. Monte Carlo +/-25% weight perturbation (1,000 draws)
    rng = np.random.default_rng(42)
    domain_mat = df[DOMAINS].to_numpy(dtype=float)
    mc_rhos = []
    mc_top5_overlap = []

    for _ in range(1000):
        weights = rng.uniform(0.75, 1.25, size=len(DOMAINS))
        pert_score = domain_mat @ weights
        rho, _ = spearmanr(base_score, pert_score)
        mc_rhos.append(float(rho))
        top5_idx = np.argsort(-pert_score)[:5]
        pert_top5 = set(zip(df.iloc[top5_idx]["Sensitizer_Drug"], df.iloc[top5_idx]["Protector_Drug"]))
        mc_top5_overlap.append(len(base_top5 & pert_top5) / 5.0)

    sens_rows = [{
        "analysis": "Monte_Carlo_pm25pct_1000",
        "omitted_domain": "None",
        "spearman_rho_median": float(np.median(mc_rhos)),
        "spearman_rho_min": float(np.min(mc_rhos)),
        "spearman_rho_max": float(np.max(mc_rhos)),
        "top5_stability_freq": float(np.mean(mc_top5_overlap)),
    }]

    # 2. Leave-One-Domain-Out (LODO)
    for dom in DOMAINS:
        lodo_score = base_score - df[dom].to_numpy(dtype=float)
        rho, _ = spearmanr(base_score, lodo_score)
        top5_idx = np.argsort(-lodo_score)[:5]
        lodo_top5 = set(zip(df.iloc[top5_idx]["Sensitizer_Drug"], df.iloc[top5_idx]["Protector_Drug"]))
        sens_rows.append({
            "analysis": "Leave_One_Domain_Out",
            "omitted_domain": dom,
            "spearman_rho_median": float(rho),
            "spearman_rho_min": float(rho),
            "spearman_rho_max": float(rho),
            "top5_stability_freq": len(base_top5 & lodo_top5) / 5.0,
        })

    ws_df = pd.DataFrame(sens_rows)
    ws_path = processed_dir / "weight_sensitivity_summary.csv"
    ws_df.to_csv(ws_path, index=False)
    print(f"Saved weight sensitivity summary to {ws_path}")

    # 3. PRISM Pro-Survival Threshold Sensitivity (+0.10, +0.20, +0.30)
    prism_sub = df[["Protector_Drug", "n_HNSCC_lines", "median_LFC", "iqr_LFC", "PRISM_Flag"]].drop_duplicates()
    prism_rows = []
    for cutoff in (0.10, 0.20, 0.30):
        for _, r in prism_sub.iterrows():
            med = r["median_LFC"]
            if pd.isna(med):
                cat = "NOT_IN_PRISM"
            elif med > cutoff:
                cat = "PRO_SURVIVAL_RISK"
            elif med < -0.50:
                cat = "CYTOTOXIC_BENEFICIAL"
            else:
                cat = "NEUTRAL_SAFE"
            prism_rows.append({
                "pro_survival_cutoff": cutoff,
                "Protector_Drug": r["Protector_Drug"],
                "n_HNSCC_lines": int(r["n_HNSCC_lines"]),
                "median_LFC": med,
                "iqr_LFC": r["iqr_LFC"],
                "classification": cat,
            })

    ps_df = pd.DataFrame(prism_rows)
    ps_path = processed_dir / "prism_threshold_sensitivity.csv"
    ps_df.to_csv(ps_path, index=False)
    print(f"Saved PRISM threshold sensitivity to {ps_path}")


if __name__ == "__main__":
    main()
