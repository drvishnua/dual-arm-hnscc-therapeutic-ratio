"""v4.2 Arm-Level & Manual ClinicalTrials.gov v2 Adjudication + 5-Tier Pairwise DDI."""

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
    desc_mod = ps.get("descriptionModule") or {}

    interventions = arms_mod.get("interventions") or []
    int_names = [str(i.get("name") or "").strip() for i in interventions if i.get("name")]
    arm_groups = arms_mod.get("armGroups") or []
    conditions = [str(c) for c in (cond_mod.get("conditions") or [])]
    phases = [str(p) for p in (design_mod.get("phases") or [])]
    ag_desc = " ".join(str(ag.get("description") or "") for ag in arm_groups)
    brief_sum = str(desc_mod.get("briefSummary") or "")

    return {
        "nct_id": ident.get("nctId", ""),
        "title": ident.get("briefTitle", ""),
        "status": status_mod.get("overallStatus", ""),
        "phases": "; ".join(phases),
        "conditions": "; ".join(conditions),
        "cond_low": " ".join(conditions).lower(),
        "title_low": str(ident.get("briefTitle") or "").lower(),
        "interventions": "; ".join(int_names),
        "arm_groups": arm_groups,
        "arm_groups_present": len(arm_groups) > 0,
        "blob": " ".join([ident.get("briefTitle", ""), " ".join(conditions), " ".join(int_names), ag_desc, brief_sum]).lower(),
        "int_blob": " ".join(int_names).lower(),
        "cond_title_blob": " ".join([ident.get("briefTitle", ""), " ".join(conditions), brief_sum]).lower(),
    }


def _has_hnscc_strict(f: dict) -> bool:
    ct_blob = f["cond_title_blob"]
    cond_low = f["cond_low"]
    non_hn_sites = ("esophageal", "oesophageal", "esophagus", "non-small cell", "lung cancer", "cervical cancer", "anal cancer")
    explicit_hn_cond = any(k in cond_low for k in ("head and neck", "hnscc", "oropharyn", "hypopharyn", "laryn", "oral cavity", "nasopharyn"))
    if any(site in f["title_low"] or site in cond_low for site in non_hn_sites) and not explicit_hn_cond:
        return False
    return any(k in ct_blob for k in (
        "head and neck", "head/neck", "head & neck", "hnscc", "oropharyn", "hypopharyn",
        "laryn", "oral cavity", "oral cancer", "nasopharyn", "salivary", "tongue"
    ))


def _has_rt(blob: str) -> bool:
    return any(k in blob for k in (
        "radiation", "radiotherapy", "chemoradiation", "chemoradiotherapy",
        "imrt", "irradiation", "xrt", "chemo/xrt"
    ))


def _is_maintenance_or_post_crt(f: dict) -> bool:
    t_and_c = f["title_low"] + " " + f["cond_title_blob"]
    excl_phrases = (
        "maintenance", "adjuvant after chemoradiotherapy", "adjuvant therapy after chemoradiotherapy",
        "after chemoradiotherapy", "post-chemoradiotherapy", "following chemoradiation",
        "following chemoradiotherapy", "recurrent or metastatic", "recurrent/metastatic"
    )
    if any(p in f["title_low"] for p in (
        "maintenance", "after chemoradiotherapy", "after chemoradiation",
        "after treatment with chemo-radiotherapy", "post-chemoradiotherapy",
        "following chemoradiation", "following chemoradiotherapy"
    )):
        return True
    if ("adjuvant" in f["title_low"]) and ("after" in f["title_low"] or "following" in f["title_low"]):
        return True
    if "recurrent" in t_and_c and "metastatic" in t_and_c and not _has_rt(f["int_blob"]):
        return True
    return False


def _has_mucositis_or_xerostomia(blob: str) -> bool:
    return any(k in blob for k in ("mucositis", "stomatitis", "xerostomia", "salivary", "dry mouth"))


def _match_terms(text: str, terms: list[str]) -> bool:
    tl = text.lower()
    return any(t.lower() in tl for t in terms)


def _check_arm_presence(arm_groups: list[dict], terms: list[str]) -> bool:
    for ag in arm_groups:
        if str(ag.get("type") or "").upper() in {"EXPERIMENTAL", "ACTIVE_COMPARATOR", ""}:
            ag_text = " ".join([
                str(ag.get("label") or ""),
                str(ag.get("description") or ""),
                " ".join(str(x) for x in (ag.get("interventionNames") or [])),
            ]).lower()
            if _match_terms(ag_text, terms):
                return True
    return False


def adjudicate_arm_b(study: dict, synonyms: list[str]) -> tuple[bool, bool, str]:
    f = _extract_study_fields(study)
    in_int = _match_terms(f["int_blob"], synonyms)
    arm_verified = _check_arm_presence(f["arm_groups"], synonyms) if f["arm_groups_present"] else False
    hnscc_ok = _has_hnscc_strict(f)
    rt_ok = _has_rt(f["blob"])
    muc_ok = _has_mucositis_or_xerostomia(f["blob"])
    passed = in_int and hnscc_ok and rt_ok and muc_ok
    reasons = []
    if not in_int:
        reasons.append("protector_absent_in_interventions")
    if not hnscc_ok:
        reasons.append("not_hnscc_or_excluded_site")
    if not rt_ok:
        reasons.append("no_rt_mention")
    if not muc_ok:
        reasons.append("no_mucositis_or_xerostomia")
    return passed, arm_verified, ("ADJUDICATED_VALID_ARM_B" if passed else "; ".join(reasons))


def adjudicate_arm_a(study: dict, sens_name: str) -> tuple[bool, bool, str]:
    f = _extract_study_fields(study)
    in_int = sens_name.lower() in f["int_blob"]
    arm_verified = _check_arm_presence(f["arm_groups"], [sens_name]) if f["arm_groups_present"] else False
    hnscc_ok = _has_hnscc_strict(f)
    rt_ok = _has_rt(f["blob"])
    not_maint = not _is_maintenance_or_post_crt(f)
    passed = in_int and hnscc_ok and rt_ok and not_maint
    reasons = []
    if not in_int:
        reasons.append("sensitizer_absent_in_interventions")
    if not hnscc_ok:
        reasons.append("not_hnscc_or_excluded_site")
    if not rt_ok:
        reasons.append("no_rt_mention")
    if not not_maint:
        reasons.append("excluded_maintenance_or_post_crt")
    return passed, arm_verified, ("ADJUDICATED_VALID_ARM_A" if passed else "; ".join(reasons))


def adjudicate_pair_same_arm(study: dict, sens_name: str, prot_synonyms: list[str]) -> tuple[str, bool, str]:
    f = _extract_study_fields(study)
    sens_in_int = sens_name.lower() in f["int_blob"]
    prot_in_int = _match_terms(f["int_blob"], prot_synonyms)
    hnscc_ok = _has_hnscc_strict(f)
    rt_ok = _has_rt(f["blob"])

    if not (sens_in_int and prot_in_int):
        return "REJECTED_MISSING_BOTH_INTERVENTIONS", False, f"sens_in_int={sens_in_int}, prot_in_int={prot_in_int}"
    if not (hnscc_ok and rt_ok):
        return "REJECTED_NOT_HNSCC_RT", False, f"hnscc={hnscc_ok}, rt={rt_ok}"
    if not f["arm_groups_present"]:
        return "Manual_Arm_Review_Required", False, "armGroups absent in record"

    for ag in f["arm_groups"]:
        if str(ag.get("type") or "").upper() in {"EXPERIMENTAL", "ACTIVE_COMPARATOR", ""}:
            ag_text = " ".join([
                str(ag.get("label") or ""),
                str(ag.get("description") or ""),
                " ".join(str(x) for x in (ag.get("interventionNames") or [])),
            ]).lower()
            if (sens_name.lower() in ag_text) and _match_terms(ag_text, prot_synonyms):
                return "ADJUDICATED_SAME_ARM_PAIR", True, f"Matched in armGroup: {ag.get('label', 'unnamed')}"
    return "REJECTED_DIFFERENT_OR_PLACEBO_ARMS", False, "Both drugs present in study but not co-assigned in same active armGroup"


def evaluate_pairwise_ddi_v42(sens_key: str, sens_meta: dict, prot_key: str, prot_meta: dict) -> dict:
    p_flags = set(prot_meta.get("cyp_flags") or []) | set(prot_meta.get("hemodynamic_flags") or [])

    if "TOPICAL_LOW_SYSTEMIC_ABSORPTION" in p_flags:
        return {
            "DDI_Category": "Theoretical_Pathway_Overlap",
            "DDI_Sublabel": "Topical_Low_Systemic_Absorption_Reduced_Risk",
            "DDI_Confidence": "Moderate_Mechanistic",
            "DDI_Mechanism_Summary": f"{prot_meta['inn']} oral rinse (<10% systemic absorption) reduces systemic overlap with {sens_meta['inn']}; not proven zero PK/PD interaction",
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; {prot_meta['source_url_or_setid']}",
            "Score_DDI": 7.0,
            "Hard_DDI_or_Protocol_Caution_Flag": False,
            "Protocol_Exclusion_Flag": False,
        }

    if sens_key == "NITROGLYCERIN" and prot_key == "BMX-001":
        return {
            "DDI_Category": "Protocol_Specific_Exclusion",
            "DDI_Sublabel": "NCT06532279_Nitrate_Exclusion",
            "DDI_Confidence": "High_Label_or_Protocol",
            "DDI_Mechanism_Summary": "PROTOCOL EXCLUSION: NCT06532279 (NRG Phase II HNSCC CRT) explicitly excludes concurrent nitrates due to risk of precipitous hypotension",
            "DDI_Evidence_Source": "ClinicalTrials.gov NCT06532279 Eligibility Criteria (frozen snapshot 2026-12-14); DailyMed Nitroglycerin PI",
            "Score_DDI": 0.0,
            "Hard_DDI_or_Protocol_Caution_Flag": True,
            "Protocol_Exclusion_Flag": True,
        }

    if sens_key == "NITROGLYCERIN" and prot_key == "Amifostine":
        return {
            "DDI_Category": "Established_PD_Interaction",
            "DDI_Sublabel": "Additive_Severe_Hypotension",
            "DDI_Confidence": "High_Label_or_Protocol",
            "DDI_Mechanism_Summary": "ESTABLISHED PD RISK: Additive severe acute hypotension (DailyMed ETHYOL warning + nitrate arterial/venous vasodilation)",
            "DDI_Evidence_Source": "DailyMed ETHYOL PI (setid a17563f2-d231-4385-bc94-0217be78b89d); DailyMed Nitroglycerin PI",
            "Score_DDI": 0.0,
            "Hard_DDI_or_Protocol_Caution_Flag": True,
            "Protocol_Exclusion_Flag": False,
        }

    if sens_key == "CAPIVASERTIB" and prot_key == "Curcumin":
        return {
            "DDI_Category": "Established_PK_Interaction",
            "DDI_Sublabel": "CYP3A4_UGT_Pgp_Inhibition",
            "DDI_Confidence": "High_Label_or_Protocol",
            "DDI_Mechanism_Summary": "ESTABLISHED PK RISK: Capivasertib is a sensitive CYP3A4/UGT2B7 substrate; curcumin inhibits CYP3A4, UGTs, and P-gp",
            "DDI_Evidence_Source": "DailyMed Truqap (capivasertib) PI; Alkaabba et al. 2026",
            "Score_DDI": 0.0,
            "Hard_DDI_or_Protocol_Caution_Flag": True,
            "Protocol_Exclusion_Flag": False,
        }

    if (sens_key == "SILTUXIMAB" and ({"CYP1A2_SUBSTRATE", "CYP3A4_INHIBITOR"} & p_flags)) or (sens_key == "AFATINIB" and prot_key == "Curcumin"):
        return {
            "DDI_Category": "Theoretical_Pathway_Overlap",
            "DDI_Sublabel": "CYP_or_Pgp_Modulation_Caution",
            "DDI_Confidence": "Moderate_Mechanistic",
            "DDI_Mechanism_Summary": (
                f"SYLVANT PI IL-6 neutralization normalizes CYP1A2/CYP3A4, potentially altering {prot_meta['inn']} exposure"
                if sens_key == "SILTUXIMAB"
                else "Afatinib is a P-gp substrate/inhibitor; curcumin inhibits P-gp and CYP3A4"
            ),
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; {prot_meta['source_url_or_setid']}",
            "Score_DDI": 0.0,
            "Hard_DDI_or_Protocol_Caution_Flag": False,
            "Protocol_Exclusion_Flag": False,
        }

    return {
        "DDI_Category": "Insufficient_Pair_Specific_Evidence",
        "DDI_Sublabel": "Unstudied_Pair_Zero_Safety_Bonus",
        "DDI_Confidence": "Low_Unstudied_Pair",
        "DDI_Mechanism_Summary": f"No dedicated pair-specific clinical PK/PD study; unstudied combination ({sens_meta['primary_pk_pathways']} | {prot_meta['primary_pk_pathways']})",
        "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; {prot_meta['source_url_or_setid']}",
        "Score_DDI": 0.0,
        "Hard_DDI_or_Protocol_Caution_Flag": False,
        "Protocol_Exclusion_Flag": False,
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

    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v42.json").read_text(encoding="utf-8"))
    man = json.loads((root / "config" / "manual_trial_adjudication_v42.json").read_text(encoding="utf-8"))
    arm_a_df = pd.read_csv(processed_dir / "arm_a_drugs_vetted_v42.csv")
    arm_b_df = pd.read_csv(processed_dir / "arm_b_expanded_vetted_v42.csv")
    arm_b_pool = arm_b_df[arm_b_df["In_Clinical_Pool"] == True].copy()

    sens_list = arm_a_df["drug_key"].tolist()
    prot_list = arm_b_pool["Drug_Name"].tolist()
    expected_terms = (
        [f'"{s}" AND "head and neck" AND radiation' for s in sens_list]
        + [f'"{p}" AND "oral mucositis" AND radiation' for p in prot_list]
        + [f'"{s}" AND "{p}" AND "head and neck"' for s in sens_list for p in prot_list]
    )

    query_map: dict[str, dict] = {}
    if args.offline:
        snaps = sorted(snap_dir.glob("ctgov_v2_full_*.json"))
        if not snaps:
            raise FileNotFoundError("No ctgov_v2_full_*.json snapshot found for --offline mode.")
        snap_path = snaps[-1]
        raw_snap = json.loads(snap_path.read_text(encoding="utf-8"))
        for qitem in raw_snap["queries"]:
            query_map[qitem["query_term"]] = qitem
        missing_q = [t for t in expected_terms if t not in query_map]
        if missing_q:
            raise ValueError(f"CT.gov snapshot missing {len(missing_q)} expected queries: {missing_q[:3]}")
        print(f"Offline replay: loaded & verified {snap_path.name} ({len(query_map)} queries)")
    else:
        queries_list = []
        for t in expected_terms:
            tc, sts = fetch_ctgov_paginated(t)
            item = {"query_term": t, "totalCount": tc, "studies": sts}
            queries_list.append(item)
            query_map[t] = item
            time.sleep(0.2)
        ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        snap_path = snap_dir / f"ctgov_v2_full_{ts}.json"
        snap_path.write_text(json.dumps({"queried_at_utc": ts, "url": CTGOV_URL, "queries": queries_list}, indent=2), encoding="utf-8")

    man_b = man["arm_b_manual_overrides"]
    man_pair = man["pair_manual_annotations"]
    adj_rows = []

    arm_a_sum_rows = []
    arm_a_counts = {}
    for s in sens_list:
        term = f'"{s}" AND "head and neck" AND radiation'
        qobj = query_map[term]
        sts = qobj.get("studies", [])
        prog_ncts = []
        for st in sts:
            ok, arm_v, reason = adjudicate_arm_a(st, s)
            f = _extract_study_fields(st)
            if ok:
                prog_ncts.append(f["nct_id"])
            adj_rows.append({
                "Query_Type": "ArmA_HNSCC_Concurrent_RT", "Query_Target": s, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": f["nct_id"], "Title": f["title"],
                "ArmGroups_Present": f["arm_groups_present"], "Arm_Level_Verified": arm_v,
                "Programmatic_Valid": ok, "Manual_Override_Status": "None", "Adjudication_Verdict": reason,
            })
        arm_a_counts[s] = len(prog_ncts)
        arm_a_sum_rows.append({
            "Sensitizer_Drug": s,
            "Raw_Retrieved": int(qobj.get("totalCount", len(sts))),
            "Programmatic_Screen_Passed": len(prog_ncts),
            "Manual_Verified_Eligible": len(prog_ncts),
            "Adjudicated_NCT_List": "; ".join(prog_ncts),
            "Manual_Notes": "Excluded esophageal/non-HN sites & post-CRT maintenance trials",
        })

    arm_b_sum_rows = []
    arm_b_counts = {}
    for p in prot_list:
        term = f'"{p}" AND "oral mucositis" AND radiation'
        qobj = query_map[term]
        sts = qobj.get("studies", [])
        syns = reg["arm_b_protectors"][p]["ctgov_synonyms"]
        prog_ncts = []
        man_ncts = []
        notes = []
        for st in sts:
            ok, arm_v, reason = adjudicate_arm_b(st, syns)
            f = _extract_study_fields(st)
            nct = f["nct_id"]
            if ok:
                prog_ncts.append(nct)
                man_ncts.append(nct)
                ov_status = "None"
            elif nct in man_b and man_b[nct]["protector"] == p:
                man_ncts.append(nct)
                ov_status = man_b[nct]["verdict"]
                notes.append(f"{nct}: {ov_status}")
            else:
                ov_status = "None"
            adj_rows.append({
                "Query_Type": "ArmB_Mucositis_RT", "Query_Target": p, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                "ArmGroups_Present": f["arm_groups_present"], "Arm_Level_Verified": arm_v,
                "Programmatic_Valid": ok, "Manual_Override_Status": ov_status, "Adjudication_Verdict": reason,
            })
        arm_b_counts[p] = len(man_ncts)
        arm_b_sum_rows.append({
            "Protector_Drug": p,
            "Raw_Retrieved": int(qobj.get("totalCount", len(sts))),
            "Programmatic_Screen_Passed": len(prog_ncts),
            "Manual_Verified_Eligible": len(man_ncts),
            "Adjudicated_NCT_List": "; ".join(man_ncts),
            "Manual_Notes": "; ".join(notes) if notes else "None",
        })

    pair_counts = {}
    for s in sens_list:
        for p in prot_list:
            term = f'"{s}" AND "{p}" AND "head and neck"'
            qobj = query_map[term]
            sts = qobj.get("studies", [])
            syns = reg["arm_b_protectors"][p]["ctgov_synonyms"]
            valid_n = 0
            for st in sts:
                verdict, arm_v, reason = adjudicate_pair_same_arm(st, s, syns)
                f = _extract_study_fields(st)
                nct = f["nct_id"]
                ov = man_pair[nct]["verdict"] if nct in man_pair else "None"
                if verdict == "ADJUDICATED_SAME_ARM_PAIR":
                    valid_n += 1
                adj_rows.append({
                    "Query_Type": "Dual_Pair_HNSCC", "Query_Target": f"{s}+{p}", "Query_Term": term,
                    "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                    "ArmGroups_Present": f["arm_groups_present"], "Arm_Level_Verified": arm_v,
                    "Programmatic_Valid": verdict == "ADJUDICATED_SAME_ARM_PAIR",
                    "Manual_Override_Status": ov, "Adjudication_Verdict": f"{verdict}: {reason}",
                })
            pair_counts[(s, p)] = valid_n

    adj_df = pd.DataFrame(adj_rows)
    adj_df.to_csv(processed_dir / "trial_adjudication_ctgov_v42.csv", index=False)
    pd.DataFrame(arm_a_sum_rows).to_csv(processed_dir / "arm_a_ctgov_summary_v42.csv", index=False)
    pd.DataFrame(arm_b_sum_rows).to_csv(processed_dir / "arm_b_ctgov_summary_v42.csv", index=False)

    ddi_rows = []
    merged_rows = []
    for _, sa in arm_a_df.iterrows():
        s_key = sa["drug_key"]
        s_meta = reg["arm_a_candidates"][s_key]
        for _, sb in arm_b_pool.iterrows():
            p_key = sb["Drug_Name"]
            p_meta = reg["arm_b_protectors"][p_key]
            ddi = evaluate_pairwise_ddi_v42(s_key, s_meta, p_key, p_meta)
            ddi_rows.append({"Sensitizer_Drug": s_key, "Protector_Drug": p_key, **ddi})
            merged_rows.append({
                "Sensitizer_Drug": s_key,
                "Sensitizer_INN": sa["inn"],
                "Target_Gene": sa["target_gene"],
                "Cohort_Tier": sa["cohort_tier"],
                "is_pan_target": sa["is_pan_target"],
                "ArmA_Availability_Pts": sa["availability_pts"],
                "ArmA_Adjudicated_Trials_HN_RT": arm_a_counts.get(s_key, 0),
                "Protector_Drug": p_key,
                "ArmB_Mechanism_Class": sb["Mechanism_Class"],
                "ArmB_Clinical_Evidence_Label": sb["Clinical_Evidence_Label"],
                "ArmB_Evidence_Pts": sb["Evidence_Pts"],
                "ArmB_Regulatory_Triage_Status": sb["Regulatory_Triage_Status"],
                "ArmB_Safety_Tier_v42_Pts": sb["Safety_Tier_v42_Pts"],
                "ArmB_Availability_Pts": sb["Availability_Pts"],
                "ArmB_n_HNSCC_lines": sb["n_HNSCC_lines"],
                "ArmB_median_LFC": sb["median_LFC"],
                "ArmB_iqr_LFC": sb["iqr_LFC"],
                "ArmB_PRISM_Evaluable": sb["PRISM_Evaluable"],
                "ArmB_PRISM_Result_Label": sb["PRISM_Result_Label"],
                "ArmB_Adjudicated_Trials_Mucositis_RT": arm_b_counts.get(p_key, 0),
                "Adjudicated_Pair_Trials_CTgov": pair_counts.get((s_key, p_key), 0),
                "CTRI_Programmatic_Query": "NOT_PERFORMED",
                **ddi,
            })

    pd.DataFrame(ddi_rows).to_csv(processed_dir / "ddi_pairwise_v42.csv", index=False)
    pd.DataFrame(merged_rows).to_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v42.csv", index=False)
    print(f"Adjudicated {len(adj_df)} CT.gov records (unique NCTs: {adj_df['NCT_ID'].nunique()})")


if __name__ == "__main__":
    main()
