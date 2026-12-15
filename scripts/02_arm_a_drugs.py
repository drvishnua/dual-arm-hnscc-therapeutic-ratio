"""v4.1 Arm A Drug Mapping via DGIdb 5.0 with --offline frozen-snapshot replay."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import pandas as pd
import requests

DGIDB_URL = "https://dgidb.org/api/graphql"
QUERY = """query($names: [String!]!) {
  genes(names: $names) {
    nodes {
      name
      interactions {
        drug {
          name
          conceptId
          approved
          antiNeoplastic
        }
        interactionScore
        interactionTypes {
          type
          directionality
        }
        sources {
          sourceDbName
        }
      }
    }
  }
}"""


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true", help="Replay latest frozen DGIdb snapshot from raw/api_snapshots/")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    snap_dir = root / "raw" / "api_snapshots"
    snap_dir.mkdir(parents=True, exist_ok=True)
    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v48.json").read_text(encoding="utf-8"))

    df = pd.read_csv(processed_dir / "arm_a_validated_targets_v48.csv")
    priority_df = df[(df["os_med_hr"] > 1.0) | ((df["unmatched_median_diff"] > 0.5) & (df["unmatched_mw_p"] < 0.01))]
    priority_genes = set(priority_df["symbol"].dropna().astype(str).tolist())
    priority_genes.update(["AKT1", "EGFR", "IL6", "CA9", "PRKDC", "HIF1A", "ATM", "ATR", "CHEK1"])
    priority_list = sorted(priority_genes)

    if args.offline:
        snaps = sorted(snap_dir.glob("dgidb_arm_a_genes_*.json"))
        if not snaps:
            raise FileNotFoundError("No frozen DGIdb snapshot found in raw/api_snapshots/ for --offline mode.")
        snap_path = snaps[-1]
        snap_obj = json.loads(snap_path.read_text(encoding="utf-8"))
        snap_vars = sorted(snap_obj.get("variables", {}).get("names", []))
        if snap_vars != priority_list or "response" not in snap_obj:
            raise ValueError(f"Snapshot query mismatch in {snap_path.name}: expected {priority_list}, got {snap_vars}")
        data = snap_obj["response"]
        print(f"Offline replay: loaded & verified {snap_path.name}")
    else:
        variables = {"names": priority_list}
        resp = requests.post(DGIDB_URL, json={"query": QUERY, "variables": variables}, timeout=30)
        resp.raise_for_status()
        data = resp.json()
        if data.get("errors"):
            raise RuntimeError(f"DGIdb GraphQL errors: {data['errors']}")
        ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        snap_path = snap_dir / f"dgidb_arm_a_genes_{ts}.json"
        snap_path.write_text(
            json.dumps({"queried_at_utc": ts, "url": DGIDB_URL, "query": QUERY, "variables": variables, "response": data}, indent=2),
            encoding="utf-8",
        )
        print(f"Saved DGIdb 5.0 snapshot to {snap_path}")

    interactions = []
    for node in (data.get("data") or {}).get("genes", {}).get("nodes", []):
        gene = node["name"]
        for inter in node.get("interactions") or []:
            drug = inter["drug"]
            itypes = [t.get("type") for t in (inter.get("interactionTypes") or []) if t.get("type")]
            dirs = [t.get("directionality") for t in (inter.get("interactionTypes") or []) if t.get("directionality")]
            is_inhib = any(d.lower() == "inhibitory" for d in dirs) or any(
                k in t.lower() for t in itypes for k in ("inhibitor", "antagonist", "blocker", "antibody")
            )
            if not is_inhib:
                continue
            interactions.append((
                gene,
                drug["name"],
                drug.get("conceptId"),
                bool(drug.get("approved")),
                bool(drug.get("antiNeoplastic")),
                inter.get("interactionScore"),
                "; ".join(sorted(set(itypes))),
                "; ".join(sorted(set(dirs))),
                "; ".join(sorted({s.get("sourceDbName", "") for s in (inter.get("sources") or []) if s.get("sourceDbName")})),
            ))

    interactions.sort(key=lambda x: (bool(x[3]), float(x[5]) if x[5] is not None else -1.0), reverse=True)
    seen = set()
    unique_rows = []
    for row in interactions:
        key = (row[0], row[1])
        if key not in seen:
            seen.add(key)
            unique_rows.append(row)

    out_df = pd.DataFrame(
        unique_rows,
        columns=["gene", "drug_name", "concept_id", "approved", "anti_neoplastic", "interaction_score", "interaction_types", "directionality", "sources"],
    )
    out_path = processed_dir / "arm_a_sensitizer_drugs.csv"
    out_df.to_csv(out_path, index=False, lineterminator="\n")

    # Programmatically match and retain the 6 curated Arm A candidates from canonical registry
    vetted_rows = []
    for drug_key, meta in reg["arm_a_candidates"].items():
        t_gene = meta["target_gene"]
        match = out_df[(out_df["gene"] == t_gene) & (out_df["drug_name"].str.upper() == drug_key.upper())]
        if not match.empty:
            r0 = match.iloc[0]
            dgidb_matched = True
            iscore = r0["interaction_score"]
            isources = r0["sources"]
            itypes = r0["interaction_types"]
            concept_id = r0["concept_id"]
        else:
            dgidb_matched = False
            iscore = None
            isources = "Not matched in inhibitory DGIdb query"
            itypes = ""
            concept_id = ""
        vetted_rows.append({
            "drug_key": drug_key,
            "inn": meta["inn"],
            "target_gene": t_gene,
            "cohort_tier": meta["cohort_tier"],
            "dgidb_matched": dgidb_matched,
            "concept_id": concept_id,
            "interaction_score": iscore,
            "interaction_types": itypes,
            "dgidb_sources": isources,
            "market_status": meta["market_status"],
            "regulatory_status": meta["regulatory_status"],
            "approved_indication": meta["approved_indication"],
            "approved_jurisdictions": "; ".join(meta["approved_jurisdictions"]),
            "target_selectivity_caveat": meta["target_selectivity_caveat"],
            "is_pan_target": meta["is_pan_target"],
            "availability_pts": meta["availability_pts"],
            "us_fda_strict_availability_pts": meta["us_fda_strict_availability_pts"],
            "jurisdiction": meta["jurisdiction"],
            "source_url_or_setid": meta["source_url_or_setid"],
            "date_verified": meta["date_verified"],
        })

    vetted_df = pd.DataFrame(vetted_rows)
    vetted_path = processed_dir / "arm_a_drugs_vetted_v48.csv"
    vetted_df.to_csv(vetted_path, index=False, lineterminator="\n")
    print(f"Saved {len(out_df)} DGIdb interactions and {len(vetted_df)} vetted Arm A candidates to {vetted_path}")


if __name__ == "__main__":
    main()
