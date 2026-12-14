"""Final Pilot Step: ClinicalTrials.gov v2 Gap Check & Therapeutic Ratio Matrix."""

from pathlib import Path
import time
import pandas as pd
import requests

DGIDB_URL = "https://dgidb.org/api/graphql"
DGIDB_DRUGS_QUERY = """
query($names: [String!]!) {
  drugs(names: $names) {
    nodes {
      name
      approved
      interactions {
        gene {
          name
        }
        interactionTypes {
          type
          directionality
        }
      }
    }
  }
}
"""

CT_URL = "https://clinicaltrials.gov/api/v2/studies"


def select_top_diverse_sensitizers(sens_df: pd.DataFrame, n: int = 5) -> pd.DataFrame:
    """Select top approved inhibitor per unique gene, then fill up to n with top remaining approved inhibitors."""
    approved_df = sens_df[sens_df["approved"] == True].copy()
    approved_df["interaction_score"] = pd.to_numeric(approved_df["interaction_score"], errors="coerce").fillna(-1.0)
    approved_df = approved_df.sort_values(by="interaction_score", ascending=False)

    per_gene = approved_df.drop_duplicates(subset=["gene"], keep="first")
    if len(per_gene) >= n:
        return per_gene.head(n).reset_index(drop=True)

    chosen_keys = set(zip(per_gene["gene"], per_gene["drug_name"]))
    remaining = approved_df[
        ~approved_df.apply(lambda r: (r["gene"], r["drug_name"]) in chosen_keys, axis=1)
    ]
    combined = pd.concat([per_gene, remaining.head(n - len(per_gene))], ignore_index=True)
    return combined.head(n).reset_index(drop=True)


def check_dgidb_activating_clashes(protector_names: list[str], arm_a_genes: set[str]) -> dict[str, list[str]]:
    """Return mapping of lowercase protector name -> list of clashing Arm A gene interactions."""
    resp = requests.post(
        DGIDB_URL,
        json={"query": DGIDB_DRUGS_QUERY, "variables": {"names": protector_names}},
        timeout=30,
    )
    resp.raise_for_status()
    data = resp.json()
    if data.get("errors"):
        raise RuntimeError(f"DGIdb GraphQL errors: {data['errors']}")

    clashes: dict[str, list[str]] = {}
    nodes = (data.get("data") or {}).get("drugs", {}).get("nodes") or []
    for node in nodes:
        dname = str(node.get("name") or "").strip().lower()
        for inter in node.get("interactions") or []:
            gname = str((inter.get("gene") or {}).get("name") or "").strip()
            itypes = inter.get("interactionTypes") or []
            is_activating = any(
                str(it.get("directionality") or "").upper() == "ACTIVATING"
                or any(k in str(it.get("type") or "").lower() for k in ("agonist", "activator", "inducer"))
                for it in itypes
            )
            if gname in arm_a_genes and is_activating:
                clashes.setdefault(dname, []).append(gname)
    return clashes


def query_ct_total_count(term: str) -> int:
    """Query ClinicalTrials.gov v2 API and return totalCount with polite delay."""
    params = {"query.term": term, "pageSize": 5, "countTotal": "true"}
    resp = requests.get(CT_URL, params=params, timeout=30)
    resp.raise_for_status()
    data = resp.json()
    time.sleep(0.3)
    return int(data.get("totalCount", 0))


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    sens_df = pd.read_csv(processed_dir / "arm_a_sensitizer_drugs.csv")
    targets_df = pd.read_csv(processed_dir / "arm_a_validated_targets.csv")
    arm_a_genes = set(targets_df["symbol"].dropna().astype(str).str.strip())

    top5_sens = select_top_diverse_sensitizers(sens_df, n=5)
    print("Selected Top 5 Diverse Approved Arm A Sensitizers:")
    print(top5_sens[["gene", "drug_name", "interaction_score", "anti_neoplastic"]].to_string(index=False))

    arm_b_pool = [
        {
            "Protector_Drug": "Curcumin",
            "ArmB_Mechanism_Class": "Natural polyphenol / ROS scavenger",
            "Shielding_Filter_Status": "CAUTION_ROS_SCAVENGER",
            "Scheduling_Recommendation": "Post-RT or non-concurrent; hypoxic ROS caution",
        },
        {
            "Protector_Drug": "Benzydamine",
            "ArmB_Mechanism_Class": "Topical anti-inflammatory rinse",
            "Shielding_Filter_Status": "PASS",
            "Scheduling_Recommendation": "Concurrent / topical oral rinse",
        },
        {
            "Protector_Drug": "BMX-001",
            "ArmB_Mechanism_Class": "SOD mimetic",
            "Shielding_Filter_Status": "PASS",
            "Scheduling_Recommendation": "Concurrent / pre-RT",
        },
        {
            "Protector_Drug": "Avasopasem",
            "ArmB_Mechanism_Class": "SOD mimetic",
            "Shielding_Filter_Status": "PASS",
            "Scheduling_Recommendation": "Concurrent / pre-RT",
        },
        {
            "Protector_Drug": "Pentoxifylline",
            "ArmB_Mechanism_Class": "Anti-fibrotic / TNF-alpha modulator",
            "Shielding_Filter_Status": "PASS",
            "Scheduling_Recommendation": "Concurrent or post-RT",
        },
        {
            "Protector_Drug": "Melatonin",
            "ArmB_Mechanism_Class": "Mitigator / antioxidant",
            "Shielding_Filter_Status": "PASS",
            "Scheduling_Recommendation": "Post-RT / evening dosing",
        },
        {
            "Protector_Drug": "Palifermin",
            "ArmB_Mechanism_Class": "KGF epithelial growth factor",
            "Shielding_Filter_Status": "CAUTION_EPITHELIAL_GROWTH",
            "Scheduling_Recommendation": "Post-RT only; avoid concurrent tumor-mucosal overlap",
        },
        {
            "Protector_Drug": "Amifostine",
            "ArmB_Mechanism_Class": "Systemic free-radical scavenger",
            "Shielding_Filter_Status": "CAUTION_ROS_SCAVENGER",
            "Scheduling_Recommendation": "Pre-RT only with hypoxic tumor caution",
        },
    ]

    protector_names = [p["Protector_Drug"] for p in arm_b_pool]
    dgidb_clashes = check_dgidb_activating_clashes(protector_names, arm_a_genes)
    print(f"\nDGIdb activating clashes against Arm A genes: {dgidb_clashes}")
    for p in arm_b_pool:
        if p["Protector_Drug"].lower() in dgidb_clashes:
            p["Shielding_Filter_Status"] = "EXCLUDE_PRO_SURVIVAL_CLASH"

    print("\nQuerying ClinicalTrials.gov v2 API for Arm A sensitizers...")
    arm_a_counts = {}
    for _, row in top5_sens.iterrows():
        drug = str(row["drug_name"]).strip()
        arm_a_counts[drug] = query_ct_total_count(f'"{drug}" AND "head and neck" AND radiation')

    print("Querying ClinicalTrials.gov v2 API for Arm B protectors...")
    arm_b_counts = {}
    for p in arm_b_pool:
        drug = p["Protector_Drug"]
        arm_b_counts[drug] = query_ct_total_count(f'"{drug}" AND "oral mucositis" AND radiation')

    print("Querying ClinicalTrials.gov v2 API for all 40 Sensitizer + Protector pairs...")
    matrix_rows = []
    for _, srow in top5_sens.iterrows():
        sens_drug = str(srow["drug_name"]).strip()
        target_gene = str(srow["gene"]).strip()
        arm_a_n = arm_a_counts[sens_drug]
        for p in arm_b_pool:
            prot_drug = p["Protector_Drug"]
            pair_n = query_ct_total_count(f'"{sens_drug}" AND "{prot_drug}" AND "head and neck"')
            matrix_rows.append({
                "Sensitizer_Drug": sens_drug,
                "Target_Gene": target_gene,
                "ArmA_Trials_HN_RT": arm_a_n,
                "Protector_Drug": prot_drug,
                "ArmB_Mechanism_Class": p["ArmB_Mechanism_Class"],
                "Shielding_Filter_Status": p["Shielding_Filter_Status"],
                "Scheduling_Recommendation": p["Scheduling_Recommendation"],
                "ArmB_Trials_Mucositis_RT": arm_b_counts[prot_drug],
                "Combination_Trials_Count": pair_n,
                "Novel_Pair_Flag": pair_n == 0,
            })

    out_df = pd.DataFrame(matrix_rows)
    out_df["_is_pass"] = out_df["Shielding_Filter_Status"] == "PASS"
    out_df = out_df.sort_values(
        by=["_is_pass", "Novel_Pair_Flag", "Combination_Trials_Count", "ArmA_Trials_HN_RT", "ArmB_Trials_Mucositis_RT"],
        ascending=[False, False, True, False, False],
    ).drop(columns=["_is_pass"])

    out_path = outputs_dir / "pilot_therapeutic_ratio_matrix.csv"
    out_df.to_csv(out_path, index=False)
    print(f"\nSaved {len(out_df)} pairs to {out_path}")
    print("\nTop 15 Therapeutic Ratio Matrix Rows:")
    print(out_df.head(15).to_string(index=False))


if __name__ == "__main__":
    main()
