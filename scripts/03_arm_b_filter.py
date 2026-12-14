"""Arm B: Normal-Tissue Protectors & Anti-Tumor-Shielding Filter."""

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

DRUG_TYPE_KEYWORDS = ("drug", "compound", "natural", "cytokine", "chemical", "small molecule")
ROS_PATTERN = re.compile(
    r"\b(amifostine|nac|glutathione|ros)\b|reactive oxygen|scaveng|free[- ]radical",
    flags=re.IGNORECASE,
)


def join_unique(series: pd.Series) -> str:
    vals = [str(v).strip() for v in series.dropna() if str(v).strip()]
    return "; ".join(dict.fromkeys(vals))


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

    prot_df = pd.read_csv(raw_dir / "radbionet_protectors.csv")
    muc_df = pd.read_csv(raw_dir / "radbionet_mucositis.csv")
    rr_df = pd.read_csv(raw_dir / "radbionet_hnscc_radioresistance.csv")
    arm_a_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v4.csv")

    print("Unique Factor types in radbionet_protectors.csv:", prot_df["Factor type"].dropna().unique().tolist())
    print("Unique Factor types in radbionet_mucositis.csv:", muc_df["Factor type"].dropna().unique().tolist())

    arm_a_genes = set(arm_a_df["symbol"].dropna().astype(str).str.strip())
    rr_factors = set(
        rr_df[rr_df["Direction"].astype(str).str.contains("Radioresistance", case=False, na=False)]["Factor"]
        .dropna()
        .astype(str)
        .str.strip()
    )
    muc_factors = set(muc_df["Factor"].dropna().astype(str).str.strip())

    grouped = (
        prot_df.dropna(subset=["Factor"])
        .groupby("Factor", as_index=False)
        .agg(
            factor_type=("Factor type", join_unique),
            direction=("Direction", join_unique),
            toxicity_endpoint=("Toxicity endpoint", join_unique),
            biological_mechanism=("Biological mechanism", join_unique),
            supporting_sentence=("Supporting sentence", join_unique),
            n_records=("Factor", "size"),
        )
    )

    candidate_names = grouped["Factor"].astype(str).str.strip().tolist()
    print(f"\nTotal unique candidate factors in radbionet_protectors.csv: {len(candidate_names)}")
    drug_filtered_count = sum(
        any(kw in str(ft).lower() for kw in DRUG_TYPE_KEYWORDS)
        for ft in grouped["factor_type"]
    )
    print(f"Candidates matching Drug/Compound/Natural/Cytokine/Chemical/Small molecule: {drug_filtered_count}")

    dgidb_map = query_dgidb_drugs(candidate_names)

    records = []
    for _, row in grouped.iterrows():
        factor = str(row["Factor"]).strip()
        ftype = str(row["factor_type"])
        direction = str(row["direction"])
        tox = str(row["toxicity_endpoint"])
        mech = str(row["biological_mechanism"])
        sent = str(row["supporting_sentence"])
        combined_text = f"{factor} {tox} {mech} {sent}"
        tox_sent_text = f"{tox} {sent}".lower()

        is_drug_or_sm = any(kw in ftype.lower() for kw in DRUG_TYPE_KEYWORDS)
        oral_mucosal = ("mucositis" in tox_sent_text) or ("oral" in tox_sent_text)
        salivary = any(k in tox_sent_text for k in ("salivary", "xerostomia", "parotid"))
        skin = ("dermatitis" in tox_sent_text) or ("skin" in tox_sent_text)
        general_nt = bool(tox.strip()) or ("toxicity-sparing" in direction.lower())
        in_mucositis_ref = factor in muc_factors

        flags = []
        reasons = []

        # a) Direct RadBioNet Clash
        if factor in rr_factors:
            flags.append("EXCLUDE_RADBIONET_CLASH")
            reasons.append("Present in radbionet_hnscc_radioresistance.csv with Radioresistance direction")

        # b) DGIdb Target-Gene Clash
        dnode = dgidb_map.get(factor.lower())
        dgidb_approved = bool(dnode.get("approved")) if dnode else False
        matched_targets = []
        clashing_targets = []
        if dnode:
            for inter in dnode.get("interactions") or []:
                gname = ((inter.get("gene") or {}).get("name") or "").strip()
                if gname:
                    matched_targets.append(gname)
                itypes = inter.get("interactionTypes") or []
                is_activating = any(
                    str(it.get("directionality") or "").upper() == "ACTIVATING"
                    or any(k in str(it.get("type") or "").lower() for k in ("agonist", "activator", "inducer"))
                    for it in itypes
                )
                if gname in arm_a_genes and is_activating:
                    t_str = "/".join(str(it.get("type") or it.get("directionality") or "") for it in itypes)
                    clashing_targets.append(f"{gname} ({t_str})")

        if clashing_targets:
            flags.append("EXCLUDE_PRO_SURVIVAL_CLASH")
            reasons.append(f"Activating interaction with Arm A gene(s): {', '.join(sorted(set(clashing_targets)))}")

        # c) Hypoxic ROS Scavenger Guardrail
        if ROS_PATTERN.search(f"{factor} {mech} {sent}"):
            flags.append("CAUTION_ROS_SCAVENGER")
            reasons.append("Mechanism/sentence references free-radical or ROS scavenging")

        excluded = ("EXCLUDE_RADBIONET_CLASH" in flags) or ("EXCLUDE_PRO_SURVIVAL_CLASH" in flags)
        status = "EXCLUDED" if excluded else ("CAUTION" if flags else "PASS")

        records.append({
            "factor": factor,
            "factor_type": ftype,
            "is_drug_or_small_molecule": is_drug_or_sm,
            "n_records": int(row["n_records"]),
            "direction": direction,
            "toxicity_endpoint": tox,
            "oral_mucosal_relevance": oral_mucosal,
            "salivary_relevance": salivary,
            "skin_relevance": skin,
            "general_normal_tissue": general_nt,
            "in_mucositis_ref": in_mucositis_ref,
            "dgidb_found": dnode is not None,
            "dgidb_approved": dgidb_approved,
            "dgidb_targets": "; ".join(sorted(set(matched_targets))),
            "filter_status": status,
            "flags": "; ".join(flags),
            "exclusion_reason": "; ".join(reasons),
        })

    all_df = pd.DataFrame(records)
    vetted_df = all_df[all_df["filter_status"] != "EXCLUDED"].sort_values(
        by=["oral_mucosal_relevance", "is_drug_or_small_molecule", "dgidb_approved", "general_normal_tissue"],
        ascending=[False, False, False, False],
    )
    excluded_log_df = all_df[all_df["flags"] != ""].sort_values(by=["filter_status", "factor"])

    vetted_path = processed_dir / "arm_b_protectors_vetted.csv"
    excluded_path = processed_dir / "arm_b_protectors_excluded_log.csv"
    vetted_df.to_csv(vetted_path, index=False)
    excluded_log_df.to_csv(excluded_path, index=False)

    print(f"\nSaved {len(vetted_df)} surviving candidates to {vetted_path}")
    print(vetted_df[["factor", "factor_type", "is_drug_or_small_molecule", "toxicity_endpoint", "dgidb_approved", "filter_status", "flags"]].to_string(index=False))

    print(f"\nSaved {len(excluded_log_df)} excluded/flagged candidates to {excluded_path}")
    print(excluded_log_df[["factor", "factor_type", "filter_status", "flags", "exclusion_reason"]].to_string(index=False))


if __name__ == "__main__":
    main()
