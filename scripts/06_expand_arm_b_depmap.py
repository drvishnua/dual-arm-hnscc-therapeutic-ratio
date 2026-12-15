"""v4.1 Unified Arm B Expansion & DepMap PRISM HNSCC Viability Audit."""

import json
from pathlib import Path
import re
import numpy as np
import pandas as pd


def split_tokens(val: object) -> list[str]:
    if pd.isna(val):
        return []
    return [t.strip() for t in re.split(r"[;,|]", str(val)) if t.strip()]


def run_prism_hnscc_audit(raw_dir: Path, prot_names: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    model_df = pd.read_csv(raw_dir / "Model.csv")
    hnsc_mask = (
        model_df["OncotreeLineage"].astype(str).str.contains("Head and Neck", case=False, na=False)
        | model_df["OncotreePrimaryDisease"].astype(str).str.contains("Head and Neck", case=False, na=False)
    )
    hnsc_model_ids = set(model_df.loc[hnsc_mask, "ModelID"].dropna().astype(str).str.strip())

    portal_df = pd.read_csv(raw_dir / "PortalCompounds.csv")
    portal_df["_cname_low"] = portal_df["CompoundName"].astype(str).str.strip().str.lower()
    portal_df["_syn_list"] = portal_df["Synonyms"].apply(lambda x: [t.lower() for t in split_tokens(x)])

    prism_df = pd.read_csv(raw_dir / "primary-screen-replicate-collapsed-logfold-change.csv", index_col=0)
    prism_hnsc = prism_df.loc[prism_df.index.isin(hnsc_model_ids)]
    n_total_hnsc = len(prism_hnsc)
    col_prefixes = {col: str(col).split("::")[0].strip() for col in prism_hnsc.columns}

    rows = []
    miss_rows = []
    for drug in prot_names:
        dlow = drug.lower()
        match_mask = (portal_df["_cname_low"] == dlow) | portal_df["_syn_list"].apply(lambda syns: dlow in syns)
        sids = set()
        for raw_sids in portal_df.loc[match_mask, "SampleIDs"]:
            for tok in split_tokens(raw_sids):
                sids.add(tok.split(":", 1)[1].strip() if ":" in tok else tok)

        matched_cols = [col for col, pref in col_prefixes.items() if pref in sids] if sids else []
        if not matched_cols:
            rows.append({
                "Protector_Drug": drug,
                "n_HNSCC_lines": 0,
                "median_LFC": np.nan,
                "iqr_LFC": np.nan,
                "PRISM_Evaluable": False,
                "PRISM_Result_Label": "No_Evaluable_Matched_HNSCC_PRISM_Result",
            })
            miss_rows.append({
                "Protector_Drug": drug,
                "Matched_PRISM_Cols": 0,
                "Total_PRISM_HNSCC_Lines": n_total_hnsc,
                "n_non_missing": 0,
                "n_missing": n_total_hnsc,
                "completeness_pct": 0.0,
            })
            continue

        line_medians = prism_hnsc[matched_cols].median(axis=1, skipna=True)
        non_miss = line_medians.dropna()
        n_non_miss = int(len(non_miss))
        med_lfc = float(non_miss.median())
        iqr_lfc = float(non_miss.quantile(0.75) - non_miss.quantile(0.25))

        if med_lfc > 0.20:
            label = "Pro_Survival_Signal_2.5uM"
        elif med_lfc < -0.50:
            label = "No_Single_Agent_Pro_Survival_Signal_Cytotoxic"
        else:
            label = "No_Single_Agent_Pro_Survival_Signal_Neutral"

        rows.append({
            "Protector_Drug": drug,
            "n_HNSCC_lines": n_non_miss,
            "median_LFC": round(med_lfc, 4),
            "iqr_LFC": round(iqr_lfc, 4),
            "PRISM_Evaluable": True,
            "PRISM_Result_Label": label,
        })
        miss_rows.append({
            "Protector_Drug": drug,
            "Matched_PRISM_Cols": len(matched_cols),
            "Total_PRISM_HNSCC_Lines": n_total_hnsc,
            "n_non_missing": n_non_miss,
            "n_missing": n_total_hnsc - n_non_miss,
            "completeness_pct": round(100.0 * n_non_miss / n_total_hnsc, 2),
        })

    return pd.DataFrame(rows), pd.DataFrame(miss_rows)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v48.json").read_text(encoding="utf-8"))
    reg_prot = reg["arm_b_protectors"]

    vetted_03 = pd.read_csv(processed_dir / "arm_b_protectors_vetted_v48.csv")
    clin_03 = vetted_03[vetted_03["in_clinical_pool"] == True].copy()
    # Integrity assertion between 03 automated filter and v4.3 regulatory registry
    for _, r in clin_03.iterrows():
        fac = str(r["factor"]).strip()
        auto_st = str(r["Automated_Pathway_Filter_Status"])
        reg_st = reg_prot[fac]["regulatory_triage_status"]
        if reg_st == "NO_CONFIGURED_EXCLUSION_FLAG":
            assert auto_st == "CLEARED_AUTOMATED_FILTER", f"{fac}: 03={auto_st} vs reg={reg_st}"
        elif reg_st == "ANTIOXIDANT_ROS_CAUTION":
            assert auto_st == "CAUTION_ANTIOXIDANT_ROS", f"{fac}: 03={auto_st} vs reg={reg_st}"
    clin_names = clin_03["factor"].astype(str).str.strip().tolist()

    prism_df, miss_df = run_prism_hnscc_audit(raw_dir, clin_names)
    miss_df.to_csv(processed_dir / "arm_b_prism_missingness_v48.csv", index=False, lineterminator="\n")

    prism_map = prism_df.set_index("Protector_Drug").to_dict(orient="index")

    rows = []
    for _, r in vetted_03.iterrows():
        fac = str(r["factor"]).strip()
        if bool(r["in_clinical_pool"]) and fac in reg_prot:
            meta = reg_prot[fac]
            pm = prism_map.get(fac, {})
            rows.append({
                "Drug_Name": fac,
                "In_Clinical_Pool": True,
                "Entity_Type": "Drug / Compound",
                "Mechanism_Class": meta["mechanism_class"],
                "Clinical_Evidence_Label": meta["clinical_evidence_label"],
                "Clinical_Evidence_Level": meta["clinical_evidence_level"],
                "Evidence_Pts": meta["evidence_pts"],
                "Automated_Pathway_Filter_Status": r["Automated_Pathway_Filter_Status"],
                "Regulatory_Triage_Status": meta["regulatory_triage_status"],
                "Risk_Gate_Tier": meta["risk_gate_tier"],
                "Inclusion_Disposition": meta["inclusion_disposition"],
                "Independent_Safety_Evidence": meta["independent_safety_evidence_citation"],
                "Approved_Jurisdictions": "; ".join(meta["approved_jurisdictions"]),
                "Market_Status": meta["market_status"],
                "Formulation_Route": meta["formulation_route"],
                "Availability_Pts": meta["availability_pts"],
                "US_FDA_Strict_Availability_Pts": meta["us_fda_strict_availability_pts"],
                "Jurisdiction": meta["jurisdiction"],
                "Source_URL_Or_SetID": meta["source_url_or_setid"],
                "Date_Verified": meta["date_verified"],
                "n_HNSCC_lines": pm.get("n_HNSCC_lines", 0),
                "median_LFC": pm.get("median_LFC", np.nan),
                "iqr_LFC": pm.get("iqr_LFC", np.nan),
                "PRISM_Evaluable": pm.get("PRISM_Evaluable", False),
                "PRISM_Result_Label": pm.get("PRISM_Result_Label", "No_Evaluable_Matched_HNSCC_PRISM_Result"),
            })
        else:
            rows.append({
                "Drug_Name": fac,
                "In_Clinical_Pool": False,
                "Entity_Type": str(r["factor_type"]),
                "Mechanism_Class": str(r["toxicity_endpoint"]),
                "Clinical_Evidence_Label": "RadBioNet_Reference_Only",
                "Clinical_Evidence_Level": "Not_Applicable",
                "Evidence_Pts": np.nan,
                "Automated_Pathway_Filter_Status": r["Automated_Pathway_Filter_Status"],
                "Regulatory_Triage_Status": r["Regulatory_Triage_Status"],
                "Risk_Gate_Tier": "Not_Applicable",
                "Inclusion_Disposition": r["Inclusion_Disposition"],
                "Independent_Safety_Evidence": "",
                "Approved_Jurisdictions": "",
                "Market_Status": "Non_Drug_Or_Reference_Only",
                "Formulation_Route": "Non-drug biological factor",
                "Availability_Pts": np.nan,
                "US_FDA_Strict_Availability_Pts": np.nan,
                "Jurisdiction": "",
                "Source_URL_Or_SetID": "",
                "Date_Verified": "",
                "n_HNSCC_lines": np.nan,
                "median_LFC": np.nan,
                "iqr_LFC": np.nan,
                "PRISM_Evaluable": False,
                "PRISM_Result_Label": "Not_Applicable",
            })

    out_df = pd.DataFrame(rows)
    out_path = processed_dir / "arm_b_expanded_vetted_v48.csv"
    out_df.to_csv(out_path, index=False, lineterminator="\n")
    print(f"Unified 03->06 v4.8: saved {len(out_df)} rows ({int(out_df['In_Clinical_Pool'].sum())} clinical pool) to {out_path}")


if __name__ == "__main__":
    main()
