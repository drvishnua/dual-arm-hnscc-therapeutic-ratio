"""v4.1 Arm-Level ClinicalTrials.gov v2 Adjudication & Drug-Specific Pairwise DDI Matrix."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import time
import pandas as pd
import requests

CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies"


def fetch_ctgov_paginated(term: str) -> tuple[int, list[dict]]:
    studies = []
    total_count = 0
    page_token = None
    while True:
        params = {"query.term": term, "pageSize": 100, "countTotal": "true"}
        if page_token:
            params["pageToken"] = page_token
        resp = requests.get(CTGOV_URL, params=params, timeout=30)
        resp.raise_for_status()
        data = resp.json()
        if not total_count:
            total_count = int(data.get("totalCount") or 0)
        batch = data.get("studies") or []
        studies.extend(batch)
        page_token = data.get("nextPageToken")
        if not page_token or not batch:
            break
        time.sleep(0.2)
    return total_count, studies


def _extract_study_fields(study: dict) -> dict:
    ps = study.get("protocolSection") or {}
    ident = ps.get("identificationModule") or {}
    status_mod = ps.get("statusModule") or {}
    cond_mod = ps.get("conditionsModule") or {}
    arms_mod = ps.get("armsInterventionsModule") or {}
    design_mod = ps.get("designModule") or {}

    interventions = arms_mod.get("interventions") or []
    int_names = [str(i.get("name") or "").strip() for i in interventions if i.get("name")]
    int_types = [str(i.get("type") or "").strip() for i in interventions if i.get("type")]
    arm_groups = arms_mod.get("armGroups") or []
    conditions = [str(c) for c in (cond_mod.get("conditions") or [])]
    phases = [str(p) for p in (design_mod.get("phases") or [])]

    desc_mod = ps.get("descriptionModule") or {}
    ag_desc = " ".join(str(ag.get("description") or "") for ag in arm_groups)
    brief_sum = str(desc_mod.get("briefSummary") or "")

    return {
        "nct_id": ident.get("nctId", ""),
        "title": ident.get("briefTitle", ""),
        "status": status_mod.get("overallStatus", ""),
        "phases": "; ".join(phases),
        "conditions": "; ".join(conditions),
        "interventions": "; ".join(int_names),
        "intervention_types": "; ".join(int_types),
        "arm_groups": arm_groups,
        "blob": " ".join([ident.get("briefTitle", ""), " ".join(conditions), " ".join(int_names), ag_desc, brief_sum]).lower(),
        "int_blob": " ".join(int_names).lower(),
        "cond_title_blob": " ".join([ident.get("briefTitle", ""), " ".join(conditions), brief_sum]).lower(),
    }


def _has_hnscc(blob: str) -> bool:
    return any(k in blob for k in (
        "head and neck", "head/neck", "head & neck", "hnscc", "oropharyn", "hypopharyn",
        "laryn", "oral cavity", "oral cancer", "nasopharyn", "squamous cell", "tongue", "pharyn"
    ))


def _has_rt(blob: str) -> bool:
    return any(k in blob for k in (
        "radiation", "radiotherapy", "chemoradiation", "chemoradiotherapy",
        "imrt", "irradiation", "xrt", "chemo/xrt"
    ))


def _has_mucositis_or_xerostomia(blob: str) -> bool:
    return any(k in blob for k in ("mucositis", "stomatitis", "xerostomia", "salivary", "dry mouth"))


def _match_terms(text: str, terms: list[str]) -> bool:
    tl = text.lower()
    return any(t.lower() in tl for t in terms)


def adjudicate_arm_b(study: dict, prot_name: str, synonyms: list[str]) -> tuple[bool, str]:
    f = _extract_study_fields(study)
    in_int = _match_terms(f["int_blob"], synonyms)
    hnscc_ok = _has_hnscc(f["cond_title_blob"])
    rt_ok = _has_rt(f["blob"])
    muc_ok = _has_mucositis_or_xerostomia(f["blob"])
    passed = in_int and hnscc_ok and rt_ok and muc_ok
    reasons = []
    if not in_int:
        reasons.append("protector_absent_in_interventions")
    if not hnscc_ok:
        reasons.append("not_hnscc")
    if not rt_ok:
        reasons.append("no_rt_mention")
    if not muc_ok:
        reasons.append("no_mucositis_or_xerostomia")
    return passed, ("ADJUDICATED_VALID_ARM_B" if passed else "; ".join(reasons))


def adjudicate_arm_a(study: dict, sens_name: str) -> tuple[bool, str]:
    f = _extract_study_fields(study)
    in_int = sens_name.lower() in f["int_blob"]
    hnscc_ok = _has_hnscc(f["cond_title_blob"])
    rt_ok = _has_rt(f["blob"])
    passed = in_int and hnscc_ok and rt_ok
    reasons = []
    if not in_int:
        reasons.append("sensitizer_absent_in_interventions")
    if not hnscc_ok:
        reasons.append("not_hnscc")
    if not rt_ok:
        reasons.append("no_rt_mention")
    return passed, ("ADJUDICATED_VALID_ARM_A" if passed else "; ".join(reasons))


def adjudicate_pair_same_arm(study: dict, sens_name: str, prot_synonyms: list[str]) -> tuple[str, str]:
    f = _extract_study_fields(study)
    sens_in_int = sens_name.lower() in f["int_blob"]
    prot_in_int = _match_terms(f["int_blob"], prot_synonyms)
    hnscc_ok = _has_hnscc(f["cond_title_blob"])
    rt_ok = _has_rt(f["blob"])

    if not (sens_in_int and prot_in_int):
        return "REJECTED_MISSING_BOTH_INTERVENTIONS", f"sens_in_int={sens_in_int}, prot_in_int={prot_in_int}"
    if not (hnscc_ok and rt_ok):
        return "REJECTED_NOT_HNSCC_RT", f"hnscc={hnscc_ok}, rt={rt_ok}"

    arm_groups = f["arm_groups"]
    if not arm_groups:
        return "Manual_Arm_Review_Required", "Both drugs in interventions + HNSCC + RT, but armGroups empty"

    active_arms = [ag for ag in arm_groups if str(ag.get("type") or "").upper() in {"EXPERIMENTAL", "ACTIVE_COMPARATOR", ""}]
    for ag in active_arms:
        ag_text = " ".join([
            str(ag.get("label") or ""),
            str(ag.get("description") or ""),
            " ".join(str(x) for x in (ag.get("interventionNames") or [])),
        ]).lower()
        if (sens_name.lower() in ag_text) and _match_terms(ag_text, prot_synonyms):
            return "ADJUDICATED_SAME_ARM_PAIR", f"Matched in armGroup: {ag.get('label', 'unnamed')}"

    return "REJECTED_DIFFERENT_OR_PLACEBO_ARMS", "Both drugs present in study but never co-assigned in same active armGroup"


def evaluate_pairwise_ddi(sens_key: str, sens_meta: dict, prot_key: str, prot_meta: dict) -> dict:
    s_flags = set(sens_meta.get("cyp_flags") or []) | set(sens_meta.get("hemodynamic_flags") or [])
    p_flags = set(prot_meta.get("cyp_flags") or []) | set(prot_meta.get("hemodynamic_flags") or [])

    if "TOPICAL_MINIMAL_SYSTEMIC" in p_flags:
        return {
            "DDI_Category": "Topical_Minimal_Systemic_Overlap_Documented",
            "DDI_Score": 10,
            "PK_CYP_Transporter_Assessment": f"{prot_meta['inn']} topical oral rinse (<5% systemic absorption); minimal overlap with {sens_meta['inn']} ({sens_meta['primary_pk_pathways']})",
            "PD_Hemodynamic_Assessment": "No systemic hemodynamic overlap expected with topical mucosal rinse",
            "Route_Systemic_Exposure": "Topical oromucosal vs systemic/oral/IV",
            "Concurrent_RT_Mucosal_Overlap": "Intended local mucosal protection during RT",
            "DDI_Evidence_Status": "Documented_Primary_Source_Topical_Profile",
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; {prot_meta['source_url_or_setid']}",
        }

    # High PK or Hemodynamic Risk
    if sens_key == "CAPIVASERTIB" and prot_key == "Curcumin":
        return {
            "DDI_Category": "Documented_High_PK_or_Hemodynamic_Risk",
            "DDI_Score": 0,
            "PK_CYP_Transporter_Assessment": "HIGH PK RISK: Capivasertib is a sensitive CYP3A4/UGT2B7 substrate; curcumin inhibits CYP3A4, UGTs, and P-gp",
            "PD_Hemodynamic_Assessment": "No direct hemodynamic clash",
            "Route_Systemic_Exposure": "Dual oral systemic exposure",
            "Concurrent_RT_Mucosal_Overlap": "Systemic exposure elevation could worsen toxicity",
            "DDI_Evidence_Status": "Documented_Primary_Source",
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; Alkaabba et al. 2026",
        }
    if sens_key == "NITROGLYCERIN" and prot_key == "Amifostine":
        return {
            "DDI_Category": "Documented_High_PK_or_Hemodynamic_Risk",
            "DDI_Score": 0,
            "PK_CYP_Transporter_Assessment": "Non-CYP clearance (nitrate reductase vs alkaline phosphatase)",
            "PD_Hemodynamic_Assessment": "HIGH HEMODYNAMIC RISK: Additive severe acute hypotension (DailyMed ETHYOL warning + nitrate vasodilation)",
            "Route_Systemic_Exposure": "Systemic/transdermal + IV infusion",
            "Concurrent_RT_Mucosal_Overlap": "DailyMed advises avoiding amifostine in definitive RT",
            "DDI_Evidence_Status": "Documented_Primary_Source",
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; DailyMed ETHYOL PI",
        }

    # Biological / CYP Modulation Caution
    if sens_key == "SILTUXIMAB" and ({"CYP1A2_SUBSTRATE", "CYP3A4_INHIBITOR"} & p_flags):
        return {
            "DDI_Category": "Documented_Biological_or_CYP_Modulation_Caution",
            "DDI_Score": 2,
            "PK_CYP_Transporter_Assessment": f"BIOLOGICAL CYP MODULATION: Per SYLVANT PI, IL-6 neutralization reverses CYP1A2/CYP3A4 suppression, potentially altering {prot_meta['inn']} exposure",
            "PD_Hemodynamic_Assessment": "Monitor for mild vasodilation if pentoxifylline",
            "Route_Systemic_Exposure": "IV biologic + oral systemic",
            "Concurrent_RT_Mucosal_Overlap": "Unstudied biological-CYP combination",
            "DDI_Evidence_Status": "Documented_Primary_Source_Label_Mechanism",
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; {prot_meta['source_url_or_setid']}",
        }
    if sens_key == "AFATINIB" and prot_key == "Curcumin":
        return {
            "DDI_Category": "Documented_Biological_or_CYP_Modulation_Caution",
            "DDI_Score": 2,
            "PK_CYP_Transporter_Assessment": "MODULATION CAUTION: Afatinib is a P-gp substrate/inhibitor; curcumin inhibits P-gp and CYP3A4, risking altered afatinib bioavailability",
            "PD_Hemodynamic_Assessment": "Additive GI/diarrhea overlap possible",
            "Route_Systemic_Exposure": "Dual oral systemic exposure",
            "Concurrent_RT_Mucosal_Overlap": "Unstudied pair in HNSCC RT",
            "DDI_Evidence_Status": "Documented_Primary_Source",
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; Alkaabba et al. 2026",
        }

    # Default: Individual-agent pathway screen with no predicted major clash, but unstudied pair
    return {
        "DDI_Category": "Individual_Agent_Pathway_Screen_No_Predicted_Major_Clash_Unstudied_Pair",
        "DDI_Score": 4,
        "PK_CYP_Transporter_Assessment": f"No dedicated pair-specific clinical PK study; individual pathways ({sens_meta['primary_pk_pathways']} | {prot_meta['primary_pk_pathways']})",
        "PD_Hemodynamic_Assessment": "Monitor blood pressure if vasoactive agent present" if ("VASODILATOR_HYPOTENSION" in s_flags or "MILD_VASODILATION" in p_flags or "TRANSIENT_HYPOTENSION" in p_flags or "SEVERE_HYPOTENSION_WARNING" in p_flags) else "No major hemodynamic clash predicted",
        "Route_Systemic_Exposure": f"{sens_meta['formulation_route']} + {prot_meta['formulation_route']}",
        "Concurrent_RT_Mucosal_Overlap": "Dedicated concurrent HNSCC RT pair PK/safety unstudied",
        "DDI_Evidence_Status": "Insufficient_Dedicated_Pair_Data",
        "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; {prot_meta['source_url_or_setid']}",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true", help="Replay latest full paginated CT.gov snapshot")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    snap_dir = root / "raw" / "api_snapshots"
    outputs_dir.mkdir(parents=True, exist_ok=True)
    snap_dir.mkdir(parents=True, exist_ok=True)

    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v41.json").read_text(encoding="utf-8"))
    arm_a_df = pd.read_csv(processed_dir / "arm_a_drugs_vetted_v41.csv")
    arm_b_df = pd.read_csv(processed_dir / "arm_b_expanded_vetted_v41.csv")
    arm_b_pool = arm_b_df[arm_b_df["In_Clinical_Pool"] == True].copy()

    sens_list = arm_a_df["drug_key"].tolist()
    prot_list = arm_b_pool["Drug_Name"].tolist()

    query_map: dict[str, dict] = {}
    if args.offline:
        snaps = sorted(snap_dir.glob("ctgov_v2_full_*.json"))
        if not snaps:
            raise FileNotFoundError("No ctgov_v2_full_*.json snapshot found for --offline mode.")
        snap_path = snaps[-1]
        raw_snap = json.loads(snap_path.read_text(encoding="utf-8"))
        for qitem in raw_snap["queries"]:
            query_map[qitem["query_term"]] = qitem
        print(f"Offline replay: loaded {snap_path.name} ({len(query_map)} queries)")
    else:
        queries_list = []
        terms = (
            [f'"{s}" AND "head and neck" AND radiation' for s in sens_list]
            + [f'"{p}" AND "oral mucositis" AND radiation' for p in prot_list]
            + [f'"{s}" AND "{p}" AND "head and neck"' for s in sens_list for p in prot_list]
        )
        for t in terms:
            tc, sts = fetch_ctgov_paginated(t)
            item = {"query_term": t, "totalCount": tc, "studies": sts}
            queries_list.append(item)
            query_map[t] = item
            time.sleep(0.2)
        ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        snap_path = snap_dir / f"ctgov_v2_full_{ts}.json"
        snap_path.write_text(json.dumps({"queried_at_utc": ts, "url": CTGOV_URL, "queries": queries_list}, indent=2), encoding="utf-8")

    # Adjudicate every retrieved study
    adj_rows = []
    arm_a_counts = {}
    for s in sens_list:
        term = f'"{s}" AND "head and neck" AND radiation'
        sts = query_map.get(term, {}).get("studies", [])
        valid_n = 0
        for st in sts:
            ok, reason = adjudicate_arm_a(st, s)
            if ok:
                valid_n += 1
            f = _extract_study_fields(st)
            adj_rows.append({
                "Query_Type": "ArmA_HNSCC_RT", "Query_Target": s, "Query_Term": term,
                "Raw_TotalCount": query_map.get(term, {}).get("totalCount", 0),
                "NCT_ID": f["nct_id"], "Title": f["title"], "Status": f["status"],
                "Adjudication_Verdict": reason, "Adjudicated_Valid": ok,
            })
        arm_a_counts[s] = valid_n

    arm_b_summary_rows = []
    arm_b_counts = {}
    for p in prot_list:
        term = f'"{p}" AND "oral mucositis" AND radiation'
        qobj = query_map.get(term, {})
        sts = qobj.get("studies", [])
        syns = reg["arm_b_protectors"][p]["ctgov_synonyms"]
        valid_ncts = []
        for st in sts:
            ok, reason = adjudicate_arm_b(st, p, syns)
            f = _extract_study_fields(st)
            if ok:
                valid_ncts.append(f["nct_id"])
            adj_rows.append({
                "Query_Type": "ArmB_Mucositis_RT", "Query_Target": p, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0),
                "NCT_ID": f["nct_id"], "Title": f["title"], "Status": f["status"],
                "Adjudication_Verdict": reason, "Adjudicated_Valid": ok,
            })
        arm_b_counts[p] = len(valid_ncts)
        arm_b_summary_rows.append({
            "Protector_Drug": p,
            "Raw_Hits": qobj.get("totalCount", len(sts)),
            "Adjudicated_HNSCC_RT_Mucositis_Count": len(valid_ncts),
            "Adjudicated_NCT_List": "; ".join(valid_ncts),
        })

    pair_counts = {}
    manual_reviews = []
    for s in sens_list:
        for p in prot_list:
            term = f'"{s}" AND "{p}" AND "head and neck"'
            qobj = query_map.get(term, {})
            sts = qobj.get("studies", [])
            syns = reg["arm_b_protectors"][p]["ctgov_synonyms"]
            valid_n = 0
            for st in sts:
                verdict, reason = adjudicate_pair_same_arm(st, s, syns)
                f = _extract_study_fields(st)
                if verdict == "ADJUDICATED_SAME_ARM_PAIR":
                    valid_n += 1
                elif verdict == "Manual_Arm_Review_Required":
                    manual_reviews.append((s, p, f["nct_id"], f["title"]))
                adj_rows.append({
                    "Query_Type": "Dual_Pair_HNSCC", "Query_Target": f"{s}+{p}", "Query_Term": term,
                    "Raw_TotalCount": qobj.get("totalCount", 0),
                    "NCT_ID": f["nct_id"], "Title": f["title"], "Status": f["status"],
                    "Adjudication_Verdict": f"{verdict}: {reason}",
                    "Adjudicated_Valid": verdict == "ADJUDICATED_SAME_ARM_PAIR",
                })
            pair_counts[(s, p)] = valid_n

    adj_df = pd.DataFrame(adj_rows)
    adj_df.to_csv(processed_dir / "trial_adjudication_ctgov_v41.csv", index=False)
    pd.DataFrame(arm_b_summary_rows).to_csv(processed_dir / "arm_b_ctgov_summary_v41.csv", index=False)

    # Pairwise DDI + Merged Matrix
    ddi_rows = []
    merged_rows = []
    for _, sa in arm_a_df.iterrows():
        s_key = sa["drug_key"]
        s_meta = reg["arm_a_candidates"][s_key]
        for _, sb in arm_b_pool.iterrows():
            p_key = sb["Drug_Name"]
            p_meta = reg["arm_b_protectors"][p_key]
            ddi = evaluate_pairwise_ddi(s_key, s_meta, p_key, p_meta)
            ddi_rows.append({"Sensitizer_Drug": s_key, "Protector_Drug": p_key, **ddi})
            merged_rows.append({
                "Sensitizer_Drug": s_key,
                "Sensitizer_INN": sa["inn"],
                "Target_Gene": sa["target_gene"],
                "Cohort_Tier": sa["cohort_tier"],
                "ArmA_Availability_Pts": sa["availability_pts"],
                "ArmA_Adjudicated_Trials_HN_RT": arm_a_counts.get(s_key, 0),
                "Protector_Drug": p_key,
                "ArmB_Mechanism_Class": sb["Mechanism_Class"],
                "ArmB_Clinical_Evidence_Label": sb["Clinical_Evidence_Label"],
                "ArmB_Evidence_Pts": sb["Evidence_Pts"],
                "ArmB_Regulatory_Triage_Status": sb["Regulatory_Triage_Status"],
                "ArmB_Safety_Tier_v41_Pts": sb["Safety_Tier_v41_Pts"],
                "ArmB_Availability_Pts": sb["Availability_Pts"],
                "ArmB_n_HNSCC_lines": sb["n_HNSCC_lines"],
                "ArmB_median_LFC": sb["median_LFC"],
                "ArmB_iqr_LFC": sb["iqr_LFC"],
                "ArmB_PRISM_Evaluable": sb["PRISM_Evaluable"],
                "ArmB_PRISM_Result_Label": sb["PRISM_Result_Label"],
                "ArmB_Adjudicated_Trials_Mucositis_RT": arm_b_counts.get(p_key, 0),
                "Adjudicated_Pair_Trials_CTgov": pair_counts.get((s_key, p_key), 0),
                "Pair_Trial_Search_Status": "No_Retrieved_Adjudicated_Same_Arm_Trial" if pair_counts.get((s_key, p_key), 0) == 0 else "Adjudicated_Same_Arm_Trial_Found",
                "CTRI_Programmatic_Query": "NOT_PERFORMED",
                **ddi,
            })

    pd.DataFrame(ddi_rows).to_csv(processed_dir / "ddi_pairwise_v41.csv", index=False)
    pd.DataFrame(merged_rows).to_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v41.csv", index=False)
    print(f"Adjudicated {len(adj_df)} CT.gov records (unique NCTs: {adj_df['NCT_ID'].nunique()}); manual reviews needed: {len(manual_reviews)}")
    if manual_reviews:
        print("Manual reviews:", manual_reviews)
    print("\nArm B CT.gov Summary:")
    print(pd.DataFrame(arm_b_summary_rows).to_string(index=False))


if __name__ == "__main__":
    main()
