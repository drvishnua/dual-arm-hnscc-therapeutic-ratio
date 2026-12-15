"""v4.1 Arm B: Normal-Tissue Protectors, Anti-Tumor-Shielding Filter & --offline Replay."""

import argparse
from datetime import datetime, timezone
import json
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
    r"(?<!non-)(?<!non )(?<!without )(?<!anti-)(?<!pan-)\b(?:amifostine|nac|glutathione|ros|free[- ]radical|antioxidant)\b",
    flags=re.IGNORECASE,
)


def join_unique(series: pd.Series) -> str:
    vals = [str(v).strip() for v in series.dropna() if str(v).strip()]
    return "; ".join(dict.fromkeys(vals))


def load_or_query_dgidb_drugs(names: list[str], snap_dir: Path, offline: bool) -> dict[str, dict]:
    if offline:
        snaps = sorted(snap_dir.glob("dgidb_arm_b_protectors_*.json"))
        if not snaps:
            raise FileNotFoundError("No frozen DGIdb Arm B snapshot found in raw/api_snapshots/ for --offline mode.")
        snap_path = snaps[-1]
        snap_obj = json.loads(snap_path.read_text(encoding="utf-8"))
        snap_vars = snap_obj.get("variables", {}).get("names", [])
        if set(snap_vars) != set(names) or "response" not in snap_obj:
            raise ValueError(f"Snapshot query mismatch in {snap_path.name}")
        data = snap_obj["response"]
        print(f"Offline replay: loaded & verified {snap_path.name}")
    else:
        resp = requests.post(
            DGIDB_URL,
            json={"query": DGIDB_DRUGS_QUERY, "variables": {"names": names}},
            timeout=30,
        )
        resp.raise_for_status()
        data = resp.json()
        if data.get("errors"):
            raise RuntimeError(f"DGIdb GraphQL errors: {data['errors']}")
        ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        snap_path = snap_dir / f"dgidb_arm_b_protectors_{ts}.json"
        snap_path.write_text(
            json.dumps(
                {"queried_at_utc": ts, "url": DGIDB_URL, "query": DGIDB_DRUGS_QUERY, "variables": {"names": names}, "response": data},
                indent=2,
            ),
            encoding="utf-8",
        )
        print(f"Saved DGIdb Arm B snapshot to {snap_path}")

    nodes = (data.get("data") or {}).get("drugs", {}).get("nodes") or []
    return {str(n["name"]).strip().lower(): n for n in nodes if n.get("name")}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true", help="Replay latest frozen DGIdb Arm B snapshot")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    raw_dir = root / "raw"
    processed_dir = root / "processed"
    snap_dir = raw_dir / "api_snapshots"
    processed_dir.mkdir(parents=True, exist_ok=True)
    snap_dir.mkdir(parents=True, exist_ok=True)

    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v48.json").read_text(encoding="utf-8"))
    reg_protectors = reg["arm_b_protectors"]

    prot_df = pd.read_csv(raw_dir / "radbionet_protectors.csv")
    muc_df = pd.read_csv(raw_dir / "radbionet_mucositis.csv")
    rr_df = pd.read_csv(raw_dir / "radbionet_hnscc_radioresistance.csv")
    arm_a_df = pd.read_csv(processed_dir / "arm_a_validated_targets_v48.csv")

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
    rad_map = {str(r["Factor"]).strip().lower(): r for _, r in grouped.iterrows()}

    # Unified candidate list: all 8 clinical oral mucositis candidates + all RadBioNet protector factors
    all_names = list(dict.fromkeys(list(reg_protectors.keys()) + [str(r["Factor"]).strip() for _, r in grouped.iterrows()]))
    dgidb_map = load_or_query_dgidb_drugs(all_names, snap_dir, args.offline)

    records = []
    for name in all_names:
        r_rad = rad_map.get(name.lower())
        r_reg = reg_protectors.get(name)

        in_radbionet = r_rad is not None
        in_registry = r_reg is not None
        ftype = str(r_rad["factor_type"]) if in_radbionet else ("Clinical_Registry_Drug" if in_registry else "")
        direction = str(r_rad["direction"]) if in_radbionet else ""
        tox = str(r_rad["toxicity_endpoint"]) if in_radbionet else (r_reg["mechanism_class"] if in_registry else "")
        mech = str(r_rad["biological_mechanism"]) if in_radbionet else (r_reg["mechanism_class"] if in_registry else "")
        sent = str(r_rad["supporting_sentence"]) if in_radbionet else (r_reg["independent_safety_evidence_citation"] if in_registry else "")
        n_rec = int(r_rad["n_records"]) if in_radbionet else 0

        is_drug_or_sm = bool(in_registry or any(kw in ftype.lower() for kw in DRUG_TYPE_KEYWORDS))
        tox_sent_text = f"{tox} {sent}".lower()
        oral_mucosal = bool(in_registry or ("mucositis" in tox_sent_text) or ("oral" in tox_sent_text))
        in_mucositis_ref = name in muc_factors

        flags = []
        reasons = []
        if name in rr_factors:
            flags.append("EXCLUDE_RADBIONET_CLASH")
            reasons.append("Present in radbionet_hnscc_radioresistance.csv with Radioresistance direction")

        dnode = dgidb_map.get(name.lower())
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

        if ROS_PATTERN.search(f"{name} {mech} {sent}"):
            flags.append("CAUTION_ROS_SCAVENGER")
            reasons.append("Mechanism/evidence references free-radical or antioxidant ROS scavenging")

        if "EXCLUDE_RADBIONET_CLASH" in flags or "EXCLUDE_PRO_SURVIVAL_CLASH" in flags:
            auto_status = "EXCLUDED_PATHWAY_CLASH"
        elif "CAUTION_ROS_SCAVENGER" in flags:
            auto_status = "CAUTION_ANTIOXIDANT_ROS"
        else:
            auto_status = "CLEARED_AUTOMATED_FILTER"

        reg_status = r_reg["regulatory_triage_status"] if in_registry else ("Reference_Only_Non_Drug" if not is_drug_or_sm else "Not_In_Clinical_Pool")
        disposition = r_reg["inclusion_disposition"] if in_registry else ("Excluded_RadBioNet_Clash" if auto_status == "EXCLUDED_PATHWAY_CLASH" else "Reference_Only")

        records.append({
            "factor": name,
            "in_clinical_pool": in_registry,
            "in_radbionet_protectors": in_radbionet,
            "factor_type": ftype,
            "is_drug_or_small_molecule": is_drug_or_sm,
            "n_records": n_rec,
            "toxicity_endpoint": tox,
            "oral_mucosal_relevance": oral_mucosal,
            "in_mucositis_ref": in_mucositis_ref,
            "dgidb_found": dnode is not None,
            "dgidb_approved": dgidb_approved,
            "dgidb_targets": "; ".join(sorted(set(matched_targets))),
            "Automated_Pathway_Filter_Status": auto_status,
            "Regulatory_Triage_Status": reg_status,
            "Inclusion_Disposition": disposition,
            "flags": "; ".join(flags),
            "exclusion_reason": "; ".join(reasons),
        })

    all_df = pd.DataFrame(records)
    vetted_path = processed_dir / "arm_b_protectors_vetted_v48.csv"
    excluded_path = processed_dir / "arm_b_protectors_excluded_log_v48.csv"
    all_df.to_csv(vetted_path, index=False, lineterminator="\n")
    all_df[all_df["flags"] != ""].to_csv(excluded_path, index=False, lineterminator="\n")
    print(f"Saved {len(all_df)} evaluated Arm B entries (8 clinical pool + RadBioNet) to {vetted_path}")


if __name__ == "__main__":
    main()
