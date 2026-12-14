"""v4.4 Recomputed Structural + Evidence-Assumption Sensitivity Suite."""

import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

_MOD_PATH = Path(__file__).resolve().parent / "09_tighten_depmap_and_score.py"
_SPEC = importlib.util.spec_from_file_location("score_v44", _MOD_PATH)
_SCORE_MOD = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_SCORE_MOD)

DEFAULT_WEIGHTS = _SCORE_MOD.DEFAULT_WEIGHTS
load_v44_inputs = _SCORE_MOD.load_v44_inputs
compute_v44_scores = _SCORE_MOD.compute_v44_scores


def _pair_key(df: pd.DataFrame) -> pd.Series:
    return df["Sensitizer_Drug"] + " + " + df["Protector_Drug"]


def compare_to_baseline(base_df: pd.DataFrame, alt_df: pd.DataFrame) -> tuple[float, float, str, int]:
    b = base_df.copy()
    a = alt_df.copy()
    b["pair"] = _pair_key(b)
    a["pair"] = _pair_key(a)
    m = b[["pair", "Exploratory_Prioritization_Index_v44"]].merge(
        a[["pair", "Exploratory_Prioritization_Index_v44"]], on="pair", suffixes=("_base", "_alt")
    )
    rho = float(spearmanr(m["Exploratory_Prioritization_Index_v44_base"], m["Exploratory_Prioritization_Index_v44_alt"]).statistic)
    top5_base = set(b.head(5)["pair"])
    top5_alt = set(a.head(5)["pair"])
    top5_overlap = len(top5_base & top5_alt) / 5.0
    top1_alt = str(a.iloc[0]["pair"])
    return round(rho, 4), round(top5_overlap, 4), top1_alt, len(m)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    df_all = load_v44_inputs(root)
    df_prim = df_all[df_all["Cohort_Tier"] == "Primary_Active_Market"].copy()
    base_prim = compute_v44_scores(df_prim)

    rows = []

    # 1. Monte Carlo +/-25% weight perturbation (1,000 draws)
    rng = np.random.default_rng(42)
    mc_rhos, mc_top5, mc_top1 = [], [], []
    for _ in range(1000):
        w_mc = {k: float(v * rng.uniform(0.75, 1.25)) for k, v in DEFAULT_WEIGHTS.items()}
        alt = compute_v44_scores(df_prim, weights=w_mc)
        rho, t5, t1, _ = compare_to_baseline(base_prim, alt)
        mc_rhos.append(rho)
        mc_top5.append(t5)
        mc_top1.append(t1)
    rows.append({
        "Analysis_Group": "Monte_Carlo_25pct_1000draws",
        "Scenario": "Median (Min-Max)",
        "Spearman_Rho": round(float(np.median(mc_rhos)), 4),
        "Rho_Range_Or_Note": f"{min(mc_rhos):.4f}-{max(mc_rhos):.4f}",
        "Top5_Overlap": round(float(np.mean(mc_top5)), 4),
        "Top1_Pair": max(set(mc_top1), key=mc_top1.count),
        "N_Shared_Pairs": len(base_prim),
    })

    # 2. Leave-One-Domain-Out (5 numeric domains)
    for dom in DEFAULT_WEIGHTS:
        w_lodo = dict(DEFAULT_WEIGHTS)
        w_lodo[dom] = 0.0
        alt = compute_v44_scores(df_prim, weights=w_lodo)
        rho, t5, t1, n_sh = compare_to_baseline(base_prim, alt)
        rows.append({
            "Analysis_Group": "LODO_Domain_Drop",
            "Scenario": f"Drop_{dom}",
            "Spearman_Rho": rho,
            "Rho_Range_Or_Note": f"Dropped {dom}",
            "Top5_Overlap": t5,
            "Top1_Pair": t1,
            "N_Shared_Pairs": n_sh,
        })

    # 3a. Primary binary PRISM pos-cutoff sweep
    for p_cut in (0.00, 0.10, 0.20, 0.30):
        alt = compute_v44_scores(df_prim, prism_pos_cutoff=p_cut, prism_neg_bonus=False)
        rho, t5, t1, n_sh = compare_to_baseline(base_prim, alt)
        rows.append({
            "Analysis_Group": "PRISM_Binary_Cutoff_Sweep",
            "Scenario": f"pos_cutoff={p_cut:+.2f}",
            "Spearman_Rho": rho,
            "Rho_Range_Or_Note": "Binary non-pro-survival model",
            "Top5_Overlap": t5,
            "Top1_Pair": t1,
            "N_Shared_Pairs": n_sh,
        })

    # 3b. Alternative tiered PRISM viability model (3x3 grid)
    for n_cut in (-0.30, -0.50, -0.70):
        for p_cut in (0.10, 0.20, 0.30):
            alt = compute_v44_scores(df_prim, prism_pos_cutoff=p_cut, prism_neg_bonus=True, prism_neg_cutoff=n_cut)
            rho, t5, t1, n_sh = compare_to_baseline(base_prim, alt)
            rows.append({
                "Analysis_Group": "PRISM_Tiered_Viability_Grid",
                "Scenario": f"neg={n_cut:+.2f}, pos={p_cut:+.2f}",
                "Spearman_Rho": rho,
                "Rho_Range_Or_Note": "10 pts if < neg_cut, else 6 pts",
                "Top5_Overlap": t5,
                "Top1_Pair": t1,
                "N_Shared_Pairs": n_sh,
            })

    # 4. Historical Ethoxzolamide inclusion (48 vs 40)
    ext_48 = compute_v44_scores(df_all)
    rho_48, t5_48, t1_48, n_sh_48 = compare_to_baseline(base_prim, ext_48)
    rows.append({
        "Analysis_Group": "Historical_Inclusion_Sensitivity",
        "Scenario": "S_Include_Historical_Ethoxzolamide_48pairs",
        "Spearman_Rho": rho_48,
        "Rho_Range_Or_Note": "48-pair vs 40-pair shared-pair Spearman rho & true top-5 overlap",
        "Top5_Overlap": t5_48,
        "Top1_Pair": t1_48,
        "N_Shared_Pairs": n_sh_48,
    })

    # 5. Evidence-Assumption Perturbation Scenarios (E1-E6)
    evid_specs = [
        ("E1_DeOverlap_Benzydamine_NoTopicalDDI", df_prim, dict(benzydamine_ddi_override=0.0), "Set Benzydamine DDI bonus 7.0 -> 0.0"),
        ("E2_HardPenalty_DDI_ProtocolExcl_Minus10", df_prim, dict(hard_ddi_penalty_pts=-10.0), "Assign -10.0 penalty to Any_DDI_Caution_Flag pairs"),
        ("E3_Pentoxifylline_CoIntervention_Zero", df_prim, dict(pentoxifylline_evid_pts=0.0), "Set Pentoxifylline clinical evidence -> 0.0 (Vit E co-intervention)"),
        ("E4_Indirect_NSCLC_Evidence_Exclude_Nitroglycerin", df_prim[df_prim["Sensitizer_Drug"] != "NITROGLYCERIN"].copy(), dict(), "Exclude Nitroglycerin (32 pairs vs 40 baseline)"),
        ("E5_Penalize_PanTarget_ArmA", df_prim, dict(penalize_pan_target_arma=True), "Halve Arm A biology points for non-selective pan-inhibitors"),
        ("E6_Strict_US_FDA_Only_All_Drugs", df_prim, dict(us_fda_only_avail=True), "Uniform US FDA-only availability across all 14 drugs (Benzydamine/Melatonin/Curcumin/Ethoxzolamide=0)"),
    ]
    for name, sub_df, kw, note in evid_specs:
        alt = compute_v44_scores(sub_df, **kw)
        rho, t5, t1, n_sh = compare_to_baseline(base_prim, alt)
        rows.append({
            "Analysis_Group": "Evidence_Assumption_Sensitivity",
            "Scenario": name,
            "Spearman_Rho": rho,
            "Rho_Range_Or_Note": note,
            "Top5_Overlap": t5,
            "Top1_Pair": t1,
            "N_Shared_Pairs": n_sh,
        })

    out_df = pd.DataFrame(rows)
    out_path = processed_dir / "sensitivity_suite_v44.csv"
    out_df.to_csv(out_path, index=False)
    print(f"Saved {len(out_df)} computed v4.4 sensitivity rows to {out_path}")


if __name__ == "__main__":
    main()
