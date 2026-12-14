"""v4.3 Strict Arm-Level & Manual ClinicalTrials.gov v2 Adjudication + Precedence-Fixed 5-Tier DDI."""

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
        "interventions_raw": interventions,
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


def _check_arm_and_same_arm_rt(f: dict, terms: list[str]) -> tuple[bool, bool]:
    if not f["arm_groups_present"]:
        return False, False

    rt_int_labels: list[set[str]] = []
    rt_study_wide = False
    for iv in f["interventions_raw"]:
        iv_text = f"{iv.get('name', '')} {iv.get('type', '')} {iv.get('description', '')}".lower()
        if _has_rt(iv_text):
            labels = {str(lb).strip() for lb in (iv.get("armGroupLabels") or []) if str(lb).strip()}
            if labels:
                rt_int_labels.append(labels)
            else:
                rt_study_wide = True

    arm_verified = False
    same_arm_rt_verified = False
    for ag in f["arm_groups"]:
        if str(ag.get("type") or "").upper() in {"EXPERIMENTAL", "ACTIVE_COMPARATOR", ""}:
            ag_label = str(ag.get("label") or "").strip()
            ag_text = " ".join([
                ag_label,
                str(ag.get("description") or ""),
                " ".join(str(x) for x in (ag.get("interventionNames") or [])),
            ]).lower()
            if _match_terms(ag_text, terms):
                arm_verified = True
                rt_in_arm = _has_rt(ag_text) or rt_study_wide or any(ag_label in lbs for lbs in rt_int_labels)
                if rt_in_arm:
                    same_arm_rt_verified = True
    return arm_verified, same_arm_rt_verified


def adjudicate_arm_b(study: dict, synonyms: list[str]) -> tuple[bool, bool, bool, bool, str]:
    f = _extract_study_fields(study)
    in_int = _match_terms(f["int_blob"], synonyms)
    hnscc_ok = _has_hnscc_strict(f)
    rt_ok = _has_rt(f["blob"])
    muc_ok = _has_mucositis_or_xerostomia(f["blob"])
    study_passed = in_int and hnscc_ok and rt_ok and muc_ok
    arm_verified, same_arm_rt_verified = _check_arm_and_same_arm_rt(f, synonyms)
    arm_confirmed = bool(study_passed and arm_verified and same_arm_rt_verified)

    reasons = []
    if not in_int:
        reasons.append("protector_absent_in_interventions")
    if not hnscc_ok:
        reasons.append("not_hnscc_or_excluded_site")
    if not rt_ok:
        reasons.append("no_rt_mention")
    if not muc_ok:
        reasons.append("no_mucositis_or_xerostomia")
    if study_passed and not arm_confirmed:
        reasons.append(f"arm_unconfirmed(armGroups={f['arm_groups_present']},arm={arm_verified},same_arm_rt={same_arm_rt_verified})")

    verdict = "ARM_LEVEL_CONFIRMED" if arm_confirmed else ("STUDY_SCREEN_ONLY_ARM_UNCONFIRMED" if study_passed else "; ".join(reasons))
    return study_passed, arm_verified, same_arm_rt_verified, arm_confirmed, verdict


def adjudicate_arm_a(study: dict, sens_name: str) -> tuple[bool, bool, bool, bool, str]:
    f = _extract_study_fields(study)
    in_int = sens_name.lower() in f["int_blob"]
    hnscc_ok = _has_hnscc_strict(f)
    rt_ok = _has_rt(f["blob"])
    not_maint = not _is_maintenance_or_post_crt(f)
    study_passed = in_int and hnscc_ok and rt_ok and not_maint
    arm_verified, same_arm_rt_verified = _check_arm_and_same_arm_rt(f, [sens_name])
    arm_confirmed = bool(study_passed and arm_verified and same_arm_rt_verified)

    reasons = []
    if not in_int:
        reasons.append("sensitizer_absent_in_interventions")
    if not hnscc_ok:
        reasons.append("not_hnscc_or_excluded_site")
    if not rt_ok:
        reasons.append("no_rt_mention")
    if not not_maint:
        reasons.append("excluded_maintenance_or_post_crt")
    if study_passed and not arm_confirmed:
        reasons.append(f"arm_unconfirmed(armGroups={f['arm_groups_present']},arm={arm_verified},same_arm_rt={same_arm_rt_verified})")

    verdict = "ARM_LEVEL_CONFIRMED" if arm_confirmed else ("STUDY_SCREEN_ONLY_ARM_UNCONFIRMED" if study_passed else "; ".join(reasons))
    return study_passed, arm_verified, same_arm_rt_verified, arm_confirmed, verdict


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


def evaluate_pairwise_ddi_v43(sens_key: str, sens_meta: dict, prot_key: str, prot_meta: dict) -> dict:
    p_flags = set(prot_meta.get("cyp_flags") or []) | set(prot_meta.get("hemodynamic_flags") or [])

    # 1. Pair-specific rules evaluated FIRST (never shadowed by general route fallback)
    if sens_key == "NITROGLYCERIN" and prot_key == "BMX-001":
        return {
            "DDI_Category": "Protocol_Specific_Exclusion",
            "DDI_Confidence": "High_Protocol_Exclusion",
            "DDI_Mechanism_Summary": "Protocol-specific exclusion: NCT06532279 (NRG Phase II HNSCC CRT) excludes concurrent nitrates due to risk of precipitous hypotension (not proof of universal contraindication)",
            "DDI_Evidence_Source": "ClinicalTrials.gov NCT06532279 Eligibility Criteria (frozen snapshot 2026-12-14); DailyMed Nitroglycerin PI",
            "Score_DDI": 0.0,
            "Protocol_Exclusion_Flag": True,
            "Label_PD_Caution_Flag": False,
            "Mechanistic_PK_Caution_Flag": False,
        }

    if sens_key == "NITROGLYCERIN" and prot_key == "Amifostine":
        return {
            "DDI_Category": "Potential_Label_Based_Additive_Hypotension_Risk",
            "DDI_Confidence": "Moderate_Label_Derived",
            "DDI_Mechanism_Summary": "Potential label-based additive hypotension risk (individual DailyMed hypotension warnings; no dedicated pair-specific clinical trial)",
            "DDI_Evidence_Source": "DailyMed ETHYOL PI (setid a17563f2-d231-4385-bc94-0217be78b89d); DailyMed Nitroglycerin PI",
            "Score_DDI": 0.0,
            "Protocol_Exclusion_Flag": False,
            "Label_PD_Caution_Flag": True,
            "Mechanistic_PK_Caution_Flag": False,
        }

    if sens_key == "CAPIVASERTIB" and prot_key == "Curcumin":
        return {
            "DDI_Category": "Potential_Mechanistic_PK_Interaction",
            "DDI_Confidence": "Moderate_Mechanistic_Formulation_Dependent",
            "DDI_Mechanism_Summary": "Capivasertib is a CYP3A substrate per DailyMed; curcuminoid CYP3A/P-gp data are largely preclinical/inconsistent and formulation/dose/piperine-dependent with no direct capivasertib-curcumin clinical PK study",
            "DDI_Evidence_Source": "DailyMed Truqap (capivasertib) PI; Alkaabba et al. 2026",
            "Score_DDI": 0.0,
            "Protocol_Exclusion_Flag": False,
            "Label_PD_Caution_Flag": False,
            "Mechanistic_PK_Caution_Flag": True,
        }

    if (sens_key == "SILTUXIMAB" and ({"CYP1A2_SUBSTRATE", "CYP3A4_MODULATOR_PRECLINICAL"} & p_flags)) or (sens_key == "AFATINIB" and prot_key == "Curcumin"):
        return {
            "DDI_Category": "Potential_Mechanistic_PK_Interaction",
            "DDI_Confidence": "Low_to_Moderate_Mechanistic",
            "DDI_Mechanism_Summary": (
                f"SYLVANT PI IL-6 neutralisation normalises CYP1A2/CYP3A4, potentially altering {prot_meta['inn']} exposure"
                if sens_key == "SILTUXIMAB"
                else "Afatinib is a P-gp substrate/inhibitor; curcumin shows formulation-dependent preclinical P-gp/CYP3A modulation"
            ),
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; {prot_meta['source_url_or_setid']}",
            "Score_DDI": 0.0,
            "Protocol_Exclusion_Flag": False,
            "Label_PD_Caution_Flag": False,
            "Mechanistic_PK_Caution_Flag": True,
        }

    # 2. General topical-route fallback evaluated AFTER pair-specific checks
    if "TOPICAL_LOW_SYSTEMIC_ABSORPTION" in p_flags:
        return {
            "DDI_Category": "Reduced_Systemic_Interaction_Potential_Topical",
            "DDI_Confidence": "Moderate_Route_Based",
            "DDI_Mechanism_Summary": f"{prot_meta['inn']} topical rinse (<10% systemic absorption in small human PK study Baldock 1991); reduced systemic interaction potential with {sens_meta['inn']}, not established absence of PK/PD interactions",
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; Baldock et al. 1991 (DOI 10.1002/bdd.2510120702)",
            "Score_DDI": 7.0,
            "Protocol_Exclusion_Flag": False,
            "Label_PD_Caution_Flag": False,
            "Mechanistic_PK_Caution_Flag": False,
        }

    # 3. Remaining unstudied pairs
    return {
        "DDI_Category": "Insufficient_Pair_Specific_Evidence",
        "DDI_Confidence": "Low_Unstudied_Pair",
        "DDI_Mechanism_Summary": f"No dedicated pair-specific clinical PK/PD study; unstudied combination ({sens_meta['primary_pk_pathways']} | {prot_meta['primary_pk_pathways']})",
        "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; {prot_meta['source_url_or_setid']}",
        "Score_DDI": 0.0,
        "Protocol_Exclusion_Flag": False,
        "Label_PD_Caution_Flag": False,
        "Mechanistic_PK_Caution_Flag": False,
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

    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v43.json").read_text(encoding="utf-8"))
    man = json.loads((root / "config" / "manual_trial_adjudication_v43.json").read_text(encoding="utf-8"))
    arm_a_df = pd.read_csv(processed_dir / "arm_a_drugs_vetted_v43.csv")
    arm_b_df = pd.read_csv(processed_dir / "arm_b_expanded_vetted_v43.csv")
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
            raise ValueError(f"CT.gov snapshot missing {len(missing_q)} expected queries")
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

    man_a = man["arm_a_manual_reviews"]
    man_b = man["arm_b_manual_reviews"]
    man_pair = man["pair_manual_reviews"]
    adj_rows = []

    arm_a_sum_rows = []
    arm_a_counts = {}
    for s in sens_list:
        term = f'"{s}" AND "head and neck" AND radiation'
        qobj = query_map[term]
        sts = qobj.get("studies", [])
        study_ncts, arm_ncts, man_rev_ncts, ov_ncts = set(), set(), set(), set()
        for st in sts:
            sp, av, srt, ac, verdict = adjudicate_arm_a(st, s)
            f = _extract_study_fields(st)
            nct = f["nct_id"]
            if sp:
                study_ncts.add(nct)
            if ac:
                arm_ncts.add(nct)
            mr = man_a.get(nct) if (nct in man_a and man_a[nct]["agent"] == s) else None
            if mr and mr.get("manually_reviewed"):
                man_rev_ncts.add(nct)
                if mr.get("override_applied"):
                    ov_ncts.add(nct)
            adj_rows.append({
                "Query_Type": "ArmA_HNSCC_Concurrent_RT", "Query_Target": s, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                "ArmGroups_Present": f["arm_groups_present"], "Arm_Verified": av, "Same_Arm_RT_Verified": srt,
                "Study_Level_Screen_Passed": sp, "Arm_Level_Confirmed_Passed": ac,
                "Manually_Reviewed": bool(mr and mr.get("manually_reviewed")),
                "Manual_Override_Applied": bool(mr and mr.get("override_applied")),
                "Adjudication_Verdict": verdict,
            })
        final_ncts = sorted(arm_ncts | ov_ncts)
        arm_a_counts[s] = len(final_ncts)
        arm_a_sum_rows.append({
            "Sensitizer_Drug": s,
            "Retrieved_Records": int(qobj.get("totalCount", len(sts))),
            "Study_Level_Screen_Passed": len(study_ncts),
            "Arm_Level_Confirmed_Passed": len(arm_ncts),
            "Manually_Reviewed_Records": len(man_rev_ncts),
            "Manual_Override_Accepted": len(ov_ncts),
            "Final_Arm_Confirmed_Plus_Override": len(final_ncts),
            "Adjudicated_NCT_List": "; ".join(final_ncts),
        })

    arm_b_sum_rows = []
    arm_b_counts = {}
    for p in prot_list:
        term = f'"{p}" AND "oral mucositis" AND radiation'
        qobj = query_map[term]
        sts = qobj.get("studies", [])
        syns = reg["arm_b_protectors"][p]["ctgov_synonyms"]
        study_ncts, arm_ncts, man_rev_ncts, ov_ncts = set(), set(), set(), set()
        for st in sts:
            sp, av, srt, ac, verdict = adjudicate_arm_b(st, syns)
            f = _extract_study_fields(st)
            nct = f["nct_id"]
            if sp:
                study_ncts.add(nct)
            if ac:
                arm_ncts.add(nct)
            mr = man_b.get(nct) if (nct in man_b and man_b[nct]["agent"] == p) else None
            if mr and mr.get("manually_reviewed"):
                man_rev_ncts.add(nct)
                if mr.get("override_applied"):
                    ov_ncts.add(nct)
            adj_rows.append({
                "Query_Type": "ArmB_Mucositis_RT", "Query_Target": p, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                "ArmGroups_Present": f["arm_groups_present"], "Arm_Verified": av, "Same_Arm_RT_Verified": srt,
                "Study_Level_Screen_Passed": sp, "Arm_Level_Confirmed_Passed": ac,
                "Manually_Reviewed": bool(mr and mr.get("manually_reviewed")),
                "Manual_Override_Applied": bool(mr and mr.get("override_applied")),
                "Adjudication_Verdict": verdict,
            })
        final_ncts = sorted(arm_ncts | ov_ncts)
        arm_b_counts[p] = len(final_ncts)
        arm_b_sum_rows.append({
            "Protector_Drug": p,
            "Retrieved_Records": int(qobj.get("totalCount", len(sts))),
            "Study_Level_Screen_Passed": len(study_ncts),
            "Arm_Level_Confirmed_Passed": len(arm_ncts),
            "Manually_Reviewed_Records": len(man_rev_ncts),
            "Manual_Override_Accepted": len(ov_ncts),
            "Final_Arm_Confirmed_Plus_Override": len(final_ncts),
            "Adjudicated_NCT_List": "; ".join(final_ncts),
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
                mr = man_pair.get(nct) if (nct in man_pair and man_pair[nct]["agent"] == f"{s}+{p}") else None
                if verdict == "ADJUDICATED_SAME_ARM_PAIR":
                    valid_n += 1
                adj_rows.append({
                    "Query_Type": "Dual_Pair_HNSCC", "Query_Target": f"{s}+{p}", "Query_Term": term,
                    "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                    "ArmGroups_Present": f["arm_groups_present"], "Arm_Verified": arm_v, "Same_Arm_RT_Verified": arm_v,
                    "Study_Level_Screen_Passed": verdict == "ADJUDICATED_SAME_ARM_PAIR",
                    "Arm_Level_Confirmed_Passed": verdict == "ADJUDICATED_SAME_ARM_PAIR",
                    "Manually_Reviewed": bool(mr and mr.get("manually_reviewed")),
                    "Manual_Override_Applied": bool(mr and mr.get("override_applied")),
                    "Adjudication_Verdict": f"{mr['verdict']}: {reason}" if mr else f"{verdict}: {reason}",
                })
            pair_counts[(s, p)] = valid_n

    adj_df = pd.DataFrame(adj_rows)
    adj_df.to_csv(processed_dir / "trial_adjudication_ctgov_v43.csv", index=False)
    pd.DataFrame(arm_a_sum_rows).to_csv(processed_dir / "arm_a_ctgov_summary_v43.csv", index=False)
    pd.DataFrame(arm_b_sum_rows).to_csv(processed_dir / "arm_b_ctgov_summary_v43.csv", index=False)

    ddi_rows = []
    merged_rows = []
    for _, sa in arm_a_df.iterrows():
        s_key = sa["drug_key"]
        s_meta = reg["arm_a_candidates"][s_key]
        for _, sb in arm_b_pool.iterrows():
            p_key = sb["Drug_Name"]
            p_meta = reg["arm_b_protectors"][p_key]
            ddi = evaluate_pairwise_ddi_v43(s_key, s_meta, p_key, p_meta)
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
                "ArmB_Safety_Gating_Code": sb["Regulatory_Triage_Status"],
                "ArmB_Safety_Tier_v43_Pts": sb["Safety_Tier_v43_Pts"],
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

    pd.DataFrame(ddi_rows).to_csv(processed_dir / "ddi_pairwise_v43.csv", index=False)
    pd.DataFrame(merged_rows).to_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v43.csv", index=False)
    print(f"Adjudicated {len(adj_df)} CT.gov records (unique NCTs: {adj_df['NCT_ID'].nunique()})")


if __name__ == "__main__":
    main()
