"""Map priority Arm A HNSCC targets to repurposable inhibitors via DGIdb 5.0 with frozen API snapshot."""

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
    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    snap_dir = root / "raw" / "api_snapshots"
    snap_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(processed_dir / "arm_a_validated_targets.csv")
    priority_df = df[(df["os_cox_hr"] > 1.0) | ((df["tumor_minus_normal"] > 0.5) & (df["mw_p"] < 0.01))]
    priority_genes = set(priority_df["symbol"].dropna().astype(str).tolist())
    priority_genes.update(["AKT1", "EGFR", "IL6", "CA9", "PRKDC", "HIF1A", "ATM", "ATR", "CHEK1"])
    priority_list = sorted(priority_genes)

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
    out_df.to_csv(out_path, index=False)
    print(f"Saved {len(out_df)} unique inhibitory interactions ({int(out_df['approved'].sum())} approved) to {out_path}")


if __name__ == "__main__":
    main()
