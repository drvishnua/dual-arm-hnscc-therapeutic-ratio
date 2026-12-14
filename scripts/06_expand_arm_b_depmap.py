"""v4 Unified Arm B Expansion consuming 03_arm_b_filter.py + canonical regulatory registry."""

import json
from pathlib import Path
import pandas as pd


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v4.json").read_text(encoding="utf-8"))

    vetted_03 = pd.read_csv(processed_dir / "arm_b_protectors_vetted.csv")
    excl_03 = pd.read_csv(processed_dir / "arm_b_protectors_excluded_log.csv")
    has_prism = (raw_dir / "primary-screen-replicate-collapsed-logfold-change.csv").exists()

    rows = []
    for name, meta in reg["arm_b_protectors"].items():
        rows.append({
            "Drug_Name": name,
            "Entity_Type": "Drug / Compound",
            "Clinical_Evidence_Label": meta["clinical_evidence_label"],
            "Safety_Class": meta["safety_class"],
            "Formulation_Route": meta["formulation_route"],
            "Mechanism_Class": meta["mechanism_class"],
            "PRISM_Summary_Note": meta["prism_summary"],
            "Source": "Canonical_Registry_v4" + ("; RadBioNet" if name in set(vetted_03["factor"]) else ""),
            "DepMap_PRISM_File_Present": has_prism,
        })

    # Include non-excluded RadBioNet gene/protein entries as reference-only rows
    for _, r in vetted_03.iterrows():
        fac = str(r["factor"]).strip()
        if fac not in reg["arm_b_protectors"]:
            rows.append({
                "Drug_Name": fac,
                "Entity_Type": str(r["factor_type"]),
                "Clinical_Evidence_Label": "RadBioNet_Gene_Protein_Reference_Only",
                "Safety_Class": str(r["filter_status"]),
                "Formulation_Route": "Non-drug biological factor",
                "Mechanism_Class": str(r["toxicity_endpoint"]),
                "PRISM_Summary_Note": "Not applicable (gene/protein factor)",
                "Source": "03_arm_b_filter_vetted",
                "DepMap_PRISM_File_Present": has_prism,
            })

    out_df = pd.DataFrame(rows)
    out_path = processed_dir / "arm_b_expanded_vetted_v4.csv"
    out_df.to_csv(out_path, index=False)
    print(f"Unified 03->06: {len(excl_03[excl_03['filter_status']=='EXCLUDED'])} excluded in 03; saved {len(out_df)} rows to {out_path}")


if __name__ == "__main__":
    main()
