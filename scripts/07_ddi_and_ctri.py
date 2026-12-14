"""v4 Paginated ClinicalTrials.gov v2 Adjudication, Structured DDI & Offline Replay."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import time
import pandas as pd
import requests

CT_URL = "https://clinicaltrials.gov/api/v2/studies"

CTRI_REFERENCES = {
    "Curcumin": "CTRI/2015/12/006413",
}


def fetch_all_ctgov_pages(term: str) -> dict:
    """Paginate ClinicalTrials.gov v2 (pageSize=100) until all matching studies are retrieved."""
    all_studies = []
    page_token = None
    total_count = 0
    while True:
        params = {"query.term": term, "pageSize": 100, "countTotal": "true"}
        if page_token:
            params["pageToken"] = page_token
        resp = requests.get(CT_URL, params=params, timeout=30)
        resp.raise_for_status()
        data = resp.json()
        if page_token is None:
            total_count = int(data.get("totalCount", 0))
        all_studies.extend(data.get("studies") or [])
        page_token = data.get("nextPageToken")
        time.sleep(0.2)
        if not page_token:
            break
    return {"query_term": term, "totalCount": total_count, "studies": all_studies}


def adjudicate_study(study: dict, query_type: str, sens: str = "", prot: str = "") -> dict:
    psec = study.get("protocolSection") or {}
    idm = psec.get("identificationModule") or {}
    stm = psec.get("statusModule") or {}
    dsm = psec.get("designModule") or {}
    cond_mod = psec.get("conditionsModule") or {}
    arm_mod = psec.get("armsInterventionsModule") or {}

    nct_id = idm.get("nctId", "")
    title = idm.get("briefTitle", "")
    status = stm.get("overallStatus", "")
    phases = "; ".join(dsm.get("phases") or [])
    conditions = "; ".join(cond_mod.get("conditions") or [])
    interventions = [str(iv.get("name") or "").strip() for iv in (arm_mod.get("interventions") or []) if iv.get("name")]
    iv_joined = "; ".join(interventions)
    iv_lower = iv_joined.lower()
    cond_title_lower = f"{conditions} {title}".lower()

    has_hnsc = any(k in cond_title_lower for k in ("head and neck", "oral", "oropharyn", "laryn", "hypopharyn", "hnscc", "nasopharyn"))
    has_rt = any(k in f"{cond_title_lower} {iv_lower}" for k in ("radiat", "radiother", "chemoradi", "imrt"))

    if query_type == "DualArm_Pair_HN":
        has_sens = sens.lower() in iv_lower
        has_prot = prot.lower() in iv_lower
        adjudicated_match = bool(has_hnsc and has_rt and has_sens and has_prot)
        if not adjudicated_match:
            missing = []
            if not has_hnsc:
                missing.append("no_HNSCC")
            if not has_rt:
                missing.append("no_RT")
            if not has_sens:
                missing.append(f"missing_{sens}")
            if not has_prot:
                missing.append(f"missing_{prot}")
            reason = "REJECTED (" + ", ".join(missing) + ")"
        else:
            reason = "VERIFIED_DUAL_ARM_MATCH"
    elif query_type == "ArmB_Mucositis_RT":
        has_muc = "mucositis" in cond_title_lower
        has_prot = prot.lower() in iv_lower or prot.lower() in title.lower()
        adjudicated_match = bool(has_muc and has_prot)
        reason = "VERIFIED_MUCOSITIS_INTERVENTION" if adjudicated_match else "REJECTED_NOT_MUCOSITIS_OR_INTERVENTION"
    else:
        adjudicated_match = bool(has_hnsc and has_rt)
        reason = "VERIFIED_HN_RT" if adjudicated_match else "REJECTED_NOT_HN_RT"

    return {
        "nct_id": nct_id,
        "brief_title": title,
        "overall_status": status,
        "phases": phases,
        "conditions": conditions,
        "interventions": iv_joined,
        "adjudicated_match": adjudicated_match,
        "adjudication_reason": reason,
    }


def assess_structured_ddi(sensitizer: str, protector: str) -> dict:
    if protector == "Benzydamine":
        return {
            "PK_CYP_Transporter_Assessment": "No systemic CYP450/P-gp interaction expected (topical rinse)",
            "PD_Hemodynamic_Assessment": "No systemic hemodynamic overlap",
            "Route_Systemic_Exposure": "Topical oral rinse; minimal systemic absorption",
            "Concurrent_RT_Mucosal_Overlap": "Intended for concurrent/mucosal supportive use" + ("; monitor mucosal irritation with Cetuximab" if sensitizer == "CETUXIMAB" else ""),
            "DDI_Evidence_Status": "Documented_Primary_Source",
            "DDI_Pts_v4": 10,
            "DDI_Evidence_Source": "EMA/MHRA Benzydamine SmPC; Flockhart CYP Table",
        }
    if protector == "Curcumin":
        if sensitizer == "CAPIVASERTIB":
            return {
                "PK_CYP_Transporter_Assessment": "Moderate/High DDI: Curcumin inhibits CYP3A4/UGTs; Capivasertib is sensitive CYP3A4 substrate",
                "PD_Hemodynamic_Assessment": "No major hemodynamic overlap",
                "Route_Systemic_Exposure": "Oral systemic supplement (avoid systemic co-administration)",
                "Concurrent_RT_Mucosal_Overlap": "ROS-scavenging caution during RT",
                "DDI_Evidence_Status": "Documented_Primary_Source",
                "DDI_Pts_v4": 0,
                "DDI_Evidence_Source": "FDA DailyMed Capivasertib PI (CYP3A4); Flockhart CYP Table",
            }
        if sensitizer == "AFATINIB":
            return {
                "PK_CYP_Transporter_Assessment": "Moderate DDI: Curcumin modulates P-gp; Afatinib is a P-gp substrate",
                "PD_Hemodynamic_Assessment": "No major hemodynamic overlap",
                "Route_Systemic_Exposure": "Oral systemic supplement",
                "Concurrent_RT_Mucosal_Overlap": "ROS-scavenging caution + diarrhea/mucositis overlap",
                "DDI_Evidence_Status": "Documented_Primary_Source",
                "DDI_Pts_v4": 3,
                "DDI_Evidence_Source": "FDA DailyMed Afatinib PI (P-gp); Flockhart Transporter Table",
            }
    if sensitizer == "NITROGLYCERIN" and protector in {"Amifostine", "Avasopasem", "BMX-001"}:
        return {
            "PK_CYP_Transporter_Assessment": "No CYP450/P-gp overlap (ALDH2 denitration vs parenteral clearance)",
            "PD_Hemodynamic_Assessment": "Additive systemic hypotension risk (vasodilator + SOD mimetic/amifostine)",
            "Route_Systemic_Exposure": "Systemic vasodilator + parenteral protector",
            "Concurrent_RT_Mucosal_Overlap": "Requires blood-pressure monitoring during infusion",
            "DDI_Evidence_Status": "Documented_Primary_Source",
            "DDI_Pts_v4": 6,
            "DDI_Evidence_Source": "FDA DailyMed Nitroglycerin & Amifostine PIs (hypotension warnings)",
        }
    return {
        "PK_CYP_Transporter_Assessment": "No dedicated pair-specific PK study; non-overlapping primary clearance pathways",
        "PD_Hemodynamic_Assessment": "No known direct PD antagonism" if protector not in {"Melatonin", "Curcumin"} else "Antioxidant/ROS radiobiological caution",
        "Route_Systemic_Exposure": "Systemic/parenteral or oral co-exposure",
        "Concurrent_RT_Mucosal_Overlap": "Requires prospective mucosal/PK monitoring",
        "DDI_Evidence_Status": "Insufficient_Dedicated_Pair_Data",
        "DDI_Pts_v4": 6,
        "DDI_Evidence_Source": "FDA DailyMed PIs (individual agents); Flockhart CYP Table",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true", help="Replay latest frozen full-paginated CT.gov snapshot")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v4.json").read_text(encoding="utf-8"))
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    snap_dir = root / "raw" / "api_snapshots"
    snap_dir.mkdir(parents=True, exist_ok=True)
    outputs_dir.mkdir(parents=True, exist_ok=True)

    sens_list = list(reg["arm_a_candidates"].keys())
    prot_list = list(reg["arm_b_protectors"].keys())

    if args.offline:
        snaps = sorted(snap_dir.glob("ctgov_v2_full_*.json"))
        if not snaps:
            raise FileNotFoundError("No ctgov_v2_full_*.json snapshot found in raw/api_snapshots/")
        snap_data = json.loads(snaps[-1].read_text(encoding="utf-8"))
        query_cache = {q["query_term"]: q for q in snap_data["queries"]}
        print(f"Offline replay: loaded {snaps[-1].name} ({len(query_cache)} queries)")
    else:
        query_cache = {}
        for s in sens_list:
            term = f'"{s}" AND "head and neck" AND radiation'
            query_cache[term] = fetch_all_ctgov_pages(term)
        for p in prot_list:
            term = f'"{p}" AND "oral mucositis" AND radiation'
            query_cache[term] = fetch_all_ctgov_pages(term)
        for s in sens_list:
            for p in prot_list:
                term = f'"{s}" AND "{p}" AND "head and neck"'
                query_cache[term] = fetch_all_ctgov_pages(term)
        ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        snap_path = snap_dir / f"ctgov_v2_full_{ts}.json"
        snap_path.write_text(
            json.dumps({"queried_at_utc": ts, "url": CT_URL, "queries": list(query_cache.values())}, indent=2),
            encoding="utf-8",
        )
        print(f"Saved full paginated CT.gov v2 snapshot ({len(query_cache)} queries) to {snap_path}")

    adj_rows = []
    arm_a_counts = {}
    for s in sens_list:
        term = f'"{s}" AND "head and neck" AND radiation'
        qres = query_cache[term]
        adj_n = 0
        for st in qres["studies"]:
            a = adjudicate_study(st, "ArmA_HN_RT", sens=s)
            if a["adjudicated_match"]:
                adj_n += 1
            adj_rows.append({"query_type": "ArmA_HN_RT", "query_entity": s, "query_string": term, "raw_total_count": qres["totalCount"], **a})
        arm_a_counts[s] = {"raw": qres["totalCount"], "adjudicated": adj_n}

    arm_b_counts = {}
    for p in prot_list:
        term = f'"{p}" AND "oral mucositis" AND radiation'
        qres = query_cache[term]
        adj_n = 0
        for st in qres["studies"]:
            a = adjudicate_study(st, "ArmB_Mucositis_RT", prot=p)
            if a["adjudicated_match"]:
                adj_n += 1
            adj_rows.append({"query_type": "ArmB_Mucositis_RT", "query_entity": p, "query_string": term, "raw_total_count": qres["totalCount"], **a})
        arm_b_counts[p] = {"raw": qres["totalCount"], "adjudicated": adj_n}

    matrix_rows = []
    for s in sens_list:
        s_meta = reg["arm_a_candidates"][s]
        for p in prot_list:
            p_meta = reg["arm_b_protectors"][p]
            term = f'"{s}" AND "{p}" AND "head and neck"'
            qres = query_cache[term]
            adj_n = 0
            for st in qres["studies"]:
                a = adjudicate_study(st, "DualArm_Pair_HN", sens=s, prot=p)
                if a["adjudicated_match"]:
                    adj_n += 1
                adj_rows.append({"query_type": "DualArm_Pair_HN", "query_entity": f"{s} + {p}", "query_string": term, "raw_total_count": qres["totalCount"], **a})

            ddi = assess_structured_ddi(s, p)
            status_str = "No_Retrieved_Adjudicated_Trial_In_Query" if adj_n == 0 else f"Adjudicated_Hits_{adj_n}"
            matrix_rows.append({
                "Sensitizer_Drug": s,
                "Target_Gene": s_meta["target_gene"],
                "ArmA_Regulatory_Status": s_meta["regulatory_status"],
                "ArmA_Raw_CTgov_HN_RT": arm_a_counts[s]["raw"],
                "ArmA_Adjudicated_HN_RT": arm_a_counts[s]["adjudicated"],
                "Protector_Drug": p,
                "ArmB_Clinical_Evidence_Label": p_meta["clinical_evidence_label"],
                "ArmB_Safety_Class": p_meta["safety_class"],
                "ArmB_Raw_CTgov_Mucositis_RT": arm_b_counts[p]["raw"],
                "ArmB_Adjudicated_Mucositis_RT": arm_b_counts[p]["adjudicated"],
                "Raw_Pair_CTgov_Hits": qres["totalCount"],
                "Adjudicated_Pair_Trials_CTgov": adj_n,
                "CTgov_Adjudicated_Pair_Status": status_str,
                "CTRI_ArmB_Reference": CTRI_REFERENCES.get(p, "Not queried"),
                "CTRI_Programmatic_Query": "NOT_PERFORMED",
                **ddi,
            })

    adj_df = pd.DataFrame(adj_rows)
    adj_df.to_csv(processed_dir / "trial_adjudication_ctgov_v4.csv", index=False)
    pd.DataFrame(matrix_rows).to_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v4.csv", index=False)
    print(f"Saved {len(adj_df)} study-level adjudication rows to processed/trial_adjudication_ctgov_v4.csv")
    print(f"Saved {len(matrix_rows)} pairs to outputs/manuscript_therapeutic_ratio_matrix_v4.csv")


if __name__ == "__main__":
    main()
