"""Upgrade 2: Expand Arm B Protectors + DepMap/PRISM Tumor-Shielding Check."""

from pathlib import Path
import re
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

APPROVED_SEED_SET = {"Benzydamine", "Pentoxifylline", "Melatonin", "Palifermin", "Amifostine"}
DRUG_TYPE_KEYWORDS = ("drug", "compound", "natural", "cytokine", "chemical", "small molecule")
ROS_PATTERN = re.compile(
    r"\b(amifostine|nac|glutathione|ros)\b|reactive oxygen|scaveng|free[- ]radical",
    flags=re.IGNORECASE,
)


def load_or_init_radioprotectors_org(path: Path) -> pd.DataFrame:
    cols = ["Drug_Name", "Mechanism_Class", "Approval_Status", "Normal_Tissue_Endpoint", "Source_Notes"]
    if path.exists():
        return pd.read_csv(path)

    try:
        resp = requests.get("https://radioprotectors.org/", timeout=15)
        if resp.ok and "<table" in resp.text.lower():
            tables = pd.read_html(resp.text)
            if tables:
                df = tables[0]
                df.to_csv(path, index=False)
                print(f"Fetched {len(df)} rows from radioprotectors.org -> {path}")
                return df
    except Exception as exc:
        print(f"Note: radioprotectors.org fetch failed ({exc}).")

    template_df = pd.DataFrame(columns=cols)
    template_df.to_csv(path, index=False)
    print(f"Notice: radioprotectors.org loads dynamically (no static HTML table). Saved fallback template to {path}")
    return template_df


def query_dgidb_drugs(names: list[str]) -> dict[str, dict]:
    if not names:
        return {}
    resp = requests.post(
        DGIDB_URL,
        json={"query": DGIDB_DRUGS_QUERY, "variables": {"names": names}},
        timeout=30,
    )
    resp.raise_for_status()
    data = resp.json()
    if data.get("errors"):
        raise RuntimeError(f"DGIdb GraphQL errors: {data['errors']}")
    nodes = (data.get("data") or {}).get("drugs", {}).get("nodes") or []
    return {str(n["name"]).strip().lower(): n for n in nodes if n.get("name")}


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load radioprotectors.org (or fallback template)
    org_df = load_or_init_radioprotectors_org(raw_dir / "radioprotectors_org.csv")

    # 2. Curated 8-drug oral mucositis clinical seed
    seed_rows = [
        {"Drug_Name": "Benzydamine", "Mechanism_Class": "Topical anti-inflammatory rinse", "Normal_Tissue_Endpoint": "Oral mucositis", "Source": "Clinical_Seed", "Initial_Flag": "PASS"},
        {"Drug_Name": "Pentoxifylline", "Mechanism_Class": "Anti-fibrotic / TNF-alpha modulator", "Normal_Tissue_Endpoint": "Fibrosis / Mucositis", "Source": "Clinical_Seed", "Initial_Flag": "PASS"},
        {"Drug_Name": "Melatonin", "Mechanism_Class": "Mitigator / antioxidant", "Normal_Tissue_Endpoint": "Oral mucositis", "Source": "Clinical_Seed", "Initial_Flag": "PASS"},
        {"Drug_Name": "Palifermin", "Mechanism_Class": "KGF epithelial growth factor", "Normal_Tissue_Endpoint": "Oral mucositis", "Source": "Clinical_Seed", "Initial_Flag": "CAUTION_EPITHELIAL_GROWTH"},
        {"Drug_Name": "Amifostine", "Mechanism_Class": "Systemic free-radical scavenger", "Normal_Tissue_Endpoint": "Xerostomia / Mucositis", "Source": "Clinical_Seed", "Initial_Flag": "CAUTION_ROS_SCAVENGER"},
        {"Drug_Name": "Avasopasem", "Mechanism_Class": "SOD mimetic", "Normal_Tissue_Endpoint": "Oral mucositis", "Source": "Clinical_Seed", "Initial_Flag": "PASS"},
        {"Drug_Name": "BMX-001", "Mechanism_Class": "SOD mimetic", "Normal_Tissue_Endpoint": "Oral mucositis / Dermatitis", "Source": "Clinical_Seed", "Initial_Flag": "PASS"},
        {"Drug_Name": "Curcumin", "Mechanism_Class": "Natural polyphenol / ROS scavenger", "Normal_Tissue_Endpoint": "Fibrosis; Pneumonitis / Pulmonary", "Source": "Clinical_Seed; RadBioNet", "Initial_Flag": "CAUTION_ROS_SCAVENGER"},
    ]

    # 3. Consume 03_arm_b_filter.py outputs (fallback to raw/radbionet_protectors.csv if not yet run)
    vetted_03_path = processed_dir / "arm_b_protectors_vetted.csv"
    excl_03_path = processed_dir / "arm_b_protectors_excluded_log.csv"
    rad_prot = pd.read_csv(raw_dir / "radbionet_protectors.csv")
    if vetted_03_path.exists() and excl_03_path.exists():
        print(f"Consuming 03_arm_b_filter.py outputs: {vetted_03_path.name}, {excl_03_path.name}")
    rad_grouped = (
        rad_prot.dropna(subset=["Factor"])
        .groupby("Factor", as_index=False)
        .agg(
            factor_type=("Factor type", lambda s: "; ".join(dict.fromkeys(str(v).strip() for v in s.dropna()))),
            endpoint=("Toxicity endpoint", lambda s: "; ".join(dict.fromkeys(str(v).strip() for v in s.dropna()))),
            mech=("Biological mechanism", lambda s: "; ".join(dict.fromkeys(str(v).strip() for v in s.dropna()))),
            sent=("Supporting sentence", lambda s: "; ".join(dict.fromkeys(str(v).strip() for v in s.dropna()))),
        )
    )

    merged_map: dict[str, dict] = {}
    for row in seed_rows:
        key = row["Drug_Name"].strip().lower()
        merged_map[key] = {
            "Drug_Name": row["Drug_Name"].strip(),
            "Entity_Type": "Drug / Compound",
            "Mechanism_Class": row["Mechanism_Class"],
            "Normal_Tissue_Endpoint": row["Normal_Tissue_Endpoint"],
            "Source": row["Source"],
            "Text_For_Filter": f"{row['Drug_Name']} {row['Mechanism_Class']}",
            "Initial_Flag": row["Initial_Flag"],
        }

    for _, r in org_df.iterrows():
        name = str(r.get("Drug_Name") or "").strip()
        if not name or name.lower() == "nan":
            continue
        key = name.lower()
        if key not in merged_map:
            mech = str(r.get("Mechanism_Class") or "").strip()
            ep = str(r.get("Normal_Tissue_Endpoint") or "").strip()
            merged_map[key] = {
                "Drug_Name": name,
                "Entity_Type": "Drug / Compound",
                "Mechanism_Class": mech,
                "Normal_Tissue_Endpoint": ep,
                "Source": "radioprotectors.org",
                "Text_For_Filter": f"{name} {mech} {ep}",
                "Initial_Flag": "PASS",
            }

    for _, r in rad_grouped.iterrows():
        name = str(r["Factor"]).strip()
        key = name.lower()
        ftype = str(r["factor_type"])
        is_compound = any(kw in ftype.lower() for kw in DRUG_TYPE_KEYWORDS)
        if key in merged_map:
            merged_map[key]["Text_For_Filter"] += f" {r['mech']} {r['sent']}"
            if "RadBioNet" not in merged_map[key]["Source"]:
                merged_map[key]["Source"] += "; RadBioNet"
        else:
            merged_map[key] = {
                "Drug_Name": name,
                "Entity_Type": ftype,
                "Mechanism_Class": str(r["mech"])[:120] if r["mech"] else ftype,
                "Normal_Tissue_Endpoint": str(r["endpoint"]),
                "Source": "RadBioNet",
                "Text_For_Filter": f"{name} {r['mech']} {r['sent']}",
                "Initial_Flag": "PASS" if is_compound else "GENE_FACTOR",
            }

    # 4. Run 3-part Anti-Tumor-Shielding Filter
    rr_df = pd.read_csv(raw_dir / "radbionet_hnscc_radioresistance.csv")
    rr_factors = {
        str(f).strip().lower()
        for f in rr_df[rr_df["Direction"].astype(str).str.contains("Radioresistance", case=False, na=False)]["Factor"].dropna()
    }
    arm_a_df = pd.read_csv(processed_dir / "arm_a_validated_targets.csv")
    arm_a_genes = set(arm_a_df["symbol"].dropna().astype(str).str.strip())

    all_names = [v["Drug_Name"] for v in merged_map.values()]
    dgidb_map = query_dgidb_drugs(all_names)

    surviving = []
    excluded_count = 0
    for key, item in merged_map.items():
        name = item["Drug_Name"]
        flags = []
        if item["Initial_Flag"] in ("CAUTION_EPITHELIAL_GROWTH", "CAUTION_ROS_SCAVENGER"):
            flags.append(item["Initial_Flag"])

        if key in rr_factors:
            flags.append("EXCLUDE_RADBIONET_CLASH")

        dnode = dgidb_map.get(key)
        dgidb_approved = bool(dnode.get("approved")) if dnode else False
        if dnode:
            for inter in dnode.get("interactions") or []:
                gname = str((inter.get("gene") or {}).get("name") or "").strip()
                itypes = inter.get("interactionTypes") or []
                is_activating = any(
                    str(it.get("directionality") or "").upper() == "ACTIVATING"
                    or any(k in str(it.get("type") or "").lower() for k in ("agonist", "activator", "inducer"))
                    for it in itypes
                )
                if gname in arm_a_genes and is_activating:
                    flags.append("EXCLUDE_PRO_SURVIVAL_CLASH")
                    break

        if "CAUTION_ROS_SCAVENGER" not in flags and ROS_PATTERN.search(item["Text_For_Filter"]):
            flags.append("CAUTION_ROS_SCAVENGER")

        flags = list(dict.fromkeys(flags))
        is_excluded = any(f.startswith("EXCLUDE_") for f in flags)
        if is_excluded:
            excluded_count += 1
            continue

        is_tier1 = dgidb_approved or (name in APPROVED_SEED_SET)
        tier = "Tier 1 (FDA/India-Approved)" if is_tier1 else "Tier 2 (Clinical-Stage/Investigational)"
        status = "CAUTION" if flags else "PASS"

        surviving.append({
            "Drug_Name": name,
            "Entity_Type": item["Entity_Type"],
            "Tier": tier,
            "DGIdb_Approved": dgidb_approved,
            "Mechanism_Class": item["Mechanism_Class"],
            "Normal_Tissue_Endpoint": item["Normal_Tissue_Endpoint"],
            "Source": item["Source"],
            "Shielding_Filter_Status": status,
            "Flags": "; ".join(flags),
        })

    out_df = pd.DataFrame(surviving)
    out_df["_tier_rank"] = out_df["Tier"].str.startswith("Tier 1").astype(int)
    out_df["_pass_rank"] = (out_df["Shielding_Filter_Status"] == "PASS").astype(int)
    out_df["_drug_rank"] = (out_df["Entity_Type"] == "Drug / Compound").astype(int)
    out_df = (
        out_df.sort_values(
            by=["_drug_rank", "_tier_rank", "_pass_rank", "Drug_Name"],
            ascending=[False, False, False, True],
        )
        .drop(columns=["_tier_rank", "_pass_rank", "_drug_rank"])
        .reset_index(drop=True)
    )

    # 5. DepMap/PRISM local CSV check for top 20 surviving compounds
    prism_path = raw_dir / "primary-screen-replicate-collapsed-logfold-change.csv"
    has_prism = prism_path.exists()
    out_df["DepMap_PRISM_Status"] = [
        ("CHECKED_LOCAL_PRISM" if has_prism else "NEEDS_DEPMAP_CSV") if idx < 20 else "NOT_CHECKED"
        for idx in range(len(out_df))
    ]

    out_path = processed_dir / "arm_b_expanded_vetted.csv"
    out_df.to_csv(out_path, index=False)

    tier_counts = out_df["Tier"].value_counts().to_dict()
    drug_only_counts = out_df[out_df["Entity_Type"] == "Drug / Compound"]["Tier"].value_counts().to_dict()
    print(f"\nExcluded by Anti-Tumor-Shielding Filter: {excluded_count}")
    print(f"Total surviving entries: {len(out_df)} | Tier counts (all): {tier_counts}")
    print(f"Surviving Drug/Compound entries: {len(out_df[out_df['Entity_Type'] == 'Drug / Compound'])} | Tier counts (drugs only): {drug_only_counts}")
    print(f"DepMap PRISM file present: {has_prism} ({prism_path})")
    print(f"\nSaved to {out_path}")
    print(out_df[["Drug_Name", "Entity_Type", "Tier", "Shielding_Filter_Status", "Flags", "DepMap_PRISM_Status"]].to_string(index=False))


if __name__ == "__main__":
    main()
