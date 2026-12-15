"""v4.8 ClinicalTrials.gov v2 Adjudication (14-Value Official Status Taxonomy, Decoupled Eligibility Exclusion, Explicit Universal-RT Backbone Verification) + Pairwise DDI."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import time
import pandas as pd
import requests

CTGOV_URL = "https://clinicaltrials.gov/api/v2/studies"
CONCURRENT_TEMPORAL_SET = {"Standard_Concurrent", "Conditional_Concurrent", "Response_Selected_Concurrent"}

OFFICIAL_CTGOV_OVERALL_STATUSES = {
    "RECRUITING",
    "ACTIVE_NOT_RECRUITING",
    "ENROLLING_BY_INVITATION",
    "NOT_YET_RECRUITING",
    "COMPLETED",
    "TERMINATED",
    "SUSPENDED",
    "WITHDRAWN",
    "AVAILABLE",
    "NO_LONGER_AVAILABLE",
    "TEMPORARILY_NOT_AVAILABLE",
    "APPROVED_FOR_MARKETING",
    "WITHHELD",
    "UNKNOWN",
}

REGISTRY_STATUS_CATEGORIES_V48 = [
    "Recruiting",
    "Active_Not_Recruiting",
    "Enrolling_By_Invitation",
    "Not_Yet_Recruiting",
    "Completed_With_Results",
    "Completed_No_Results",
    "Terminated_With_Results",
    "Terminated_No_Results",
    "Suspended",
    "Withdrawn",
    "Available",
    "No_Longer_Available",
    "Temporarily_Not_Available",
    "Approved_For_Marketing",
    "Withheld",
    "Unknown",
]

SUMMARY_STATUS_COLUMNS_V48 = [
    "Recruiting",
    "Active_Not_Recruiting",
    "Enrolling_By_Invitation",
    "Not_Yet_Recruiting",
    "Completed_With_Results",
    "Completed_No_Results",
    "Terminated_With_Results",
    "Terminated_No_Results",
    "Suspended",
    "Withdrawn",
    "Expanded_Access_Or_Withheld",
    "Unknown",
]

OTHER_STATUS_CATS_V48 = {
    "Available",
    "No_Longer_Available",
    "Temporarily_Not_Available",
    "Approved_For_Marketing",
    "Withheld",
}


def classify_registry_status_v48(overall_status: str, has_results_posted: bool) -> str:
    st = str(overall_status or "").strip().upper()
    if st not in OFFICIAL_CTGOV_OVERALL_STATUSES:
        raise ValueError(f"Unrecognised ClinicalTrials.gov overallStatus: {st!r}")
    mapping = {
        "RECRUITING": "Recruiting",
        "ACTIVE_NOT_RECRUITING": "Active_Not_Recruiting",
        "ENROLLING_BY_INVITATION": "Enrolling_By_Invitation",
        "NOT_YET_RECRUITING": "Not_Yet_Recruiting",
        "COMPLETED": "Completed_With_Results" if has_results_posted else "Completed_No_Results",
        "TERMINATED": "Terminated_With_Results" if has_results_posted else "Terminated_No_Results",
        "SUSPENDED": "Suspended",
        "WITHDRAWN": "Withdrawn",
        "AVAILABLE": "Available",
        "NO_LONGER_AVAILABLE": "No_Longer_Available",
        "TEMPORARILY_NOT_AVAILABLE": "Temporarily_Not_Available",
        "APPROVED_FOR_MARKETING": "Approved_For_Marketing",
        "WITHHELD": "Withheld",
        "UNKNOWN": "Unknown",
    }
    return mapping[st]


def _derive_eligibility_exclusion_reason(query_type: str, res: dict, f: dict, verdict: str = "") -> str:
    if query_type == "Dual_Pair_HNSCC":
        if verdict == "ADJUDICATED_SAME_ARM_PAIR":
            return "None_Eligible"
        if f["overall_status"] == "WITHDRAWN":
            return "Excluded_Withdrawn"
        if f["is_withdrawn_or_zero"]:
            return "Excluded_Zero_Enrolment_Terminated_Or_Suspended"
        return "Excluded_Not_Dedicated_Pair_Or_No_Overlap"

    if res.get("Arm_Level_Eligibility_Adjudicated"):
        return "None_Eligible"
    if f["overall_status"] == "WITHDRAWN":
        return "Excluded_Withdrawn"
    if f["is_withdrawn_or_zero"]:
        return "Excluded_Zero_Enrolment_Terminated_Or_Suspended"
    v_str = str(res.get("Adjudication_Verdict", ""))
    ftemp = str(res.get("Final_Temporal_Category", ""))
    if res.get("rt_arm_linkage_status") == "Unknown_Unlabelled_RT_Intervention" or "REJECTED_ARM_UNCONFIRMED" in v_str or "Manual_Backbone_Review_Required" in v_str:
        return "Excluded_Unlabelled_RT_Linkage"
    if "Sequential" in ftemp or "SEQUENTIAL" in v_str:
        return "Excluded_Sequential_Regimen"
    if "Uncertain" in ftemp or "UNCERTAIN" in v_str:
        return "Excluded_Temporal_Uncertain"
    return "Excluded_NonMucosal_Or_Diagnostic"


def build_or_clause(terms: list[str]) -> str:
    quoted = [f'"{t}"' for t in terms if t.strip()]
    if len(quoted) == 1:
        return quoted[0]
    return "(" + " OR ".join(quoted) + ")"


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
    out_mod = ps.get("outcomesModule") or {}
    elig_mod = ps.get("eligibilityModule") or {}

    interventions = arms_mod.get("interventions") or []
    int_names = [str(i.get("name") or "").strip() for i in interventions if i.get("name")]
    int_descs = [str(i.get("description") or "").strip() for i in interventions if i.get("description")]
    arm_groups = arms_mod.get("armGroups") or []
    conditions = [str(c) for c in (cond_mod.get("conditions") or [])]
    phases = [str(p) for p in (design_mod.get("phases") or [])]
    ag_desc = " ".join(str(ag.get("description") or "") for ag in arm_groups)
    ag_labels = " ".join(str(ag.get("label") or "") for ag in arm_groups)
    brief_sum = str(desc_mod.get("briefSummary") or "")
    detailed_desc = str(desc_mod.get("detailedDescription") or "")
    elig_crit = str(elig_mod.get("eligibilityCriteria") or "")

    prim_outs = " ".join(
        f"{o.get('measure', '')} {o.get('description', '')}"
        for o in (out_mod.get("primaryOutcomes") or [])
    )
    sec_outs = " ".join(
        f"{o.get('measure', '')} {o.get('description', '')}"
        for o in (out_mod.get("secondaryOutcomes") or [])
    )
    outcome_text = f"{prim_outs} {sec_outs}".strip()

    overall_status = str(status_mod.get("overallStatus") or "").strip().upper()
    enroll_info = design_mod.get("enrollmentInfo") or {}
    enroll_count = enroll_info.get("count")
    enroll_int = int(enroll_count) if enroll_count is not None else -1
    has_results = bool(study.get("hasResults", False))
    prim_comp_date = str((status_mod.get("primaryCompletionDateStruct") or {}).get("date") or "")
    last_upd_date = str((status_mod.get("lastUpdatePostDateStruct") or {}).get("date") or "")
    is_withdrawn_zero = (overall_status == "WITHDRAWN") or (
        overall_status in {"TERMINATED", "SUSPENDED"} and enroll_int == 0
    )
    reg_status_cat = classify_registry_status_v48(overall_status, has_results)

    return {
        "nct_id": ident.get("nctId", ""),
        "title": ident.get("briefTitle", ""),
        "overall_status": overall_status,
        "registry_status_category": reg_status_cat,
        "enrollment_count": enroll_int if enroll_int >= 0 else None,
        "has_participants": bool(enroll_int > 0),
        "has_results_posted": has_results,
        "primary_completion_date": prim_comp_date,
        "last_update_post_date": last_upd_date,
        "is_withdrawn_or_zero": is_withdrawn_zero,
        "phases": "; ".join(phases),
        "conditions": "; ".join(conditions),
        "cond_low": " ".join(conditions).lower(),
        "title_low": str(ident.get("briefTitle") or "").lower(),
        "interventions": "; ".join(int_names),
        "interventions_raw": interventions,
        "arm_groups": arm_groups,
        "arm_groups_present": len(arm_groups) > 0,
        "ag_blob": f"{ag_labels} {ag_desc}".lower(),
        "int_blob": " ".join(int_names + int_descs).lower(),
        "int_names_low": " ".join(int_names).lower(),
        "brief_sum_low": brief_sum.lower(),
        "detailed_low": detailed_desc.lower(),
        "elig_low": elig_crit.lower(),
        "outcome_low": outcome_text.lower(),
        "cond_title_blob": " ".join([ident.get("briefTitle", ""), " ".join(conditions), brief_sum]).lower(),
        "full_blob": " ".join([
            ident.get("briefTitle", ""), " ".join(conditions), " ".join(int_names),
            ag_labels, ag_desc, brief_sum, detailed_desc, elig_crit,
        ]).lower(),
    }


def _match_terms(text: str, terms: list[str]) -> bool:
    tl = text.lower()
    for t in terms:
        t_low = t.strip().lower()
        if not t_low:
            continue
        if len(t_low) <= 6 and t_low.isalnum():
            if re.search(rf"\b{re.escape(t_low)}\b", tl):
                return True
        elif t_low in tl:
            return True
    return False


def _has_therapeutic_rt(blob: str) -> bool:
    if any(d in blob for d in ("dosimetry", "radiotracer", "biodistribution", "pet/ct", "fdg-pet", "zr-89", "f-18", "ga-68", "cu-64")):
        if not any(rt in blob for rt in ("radiotherapy", "radiation therapy", "chemoradiation", "chemoradiotherapy", "imrt", "vmat", "ebrt", "external beam")):
            return False
    return any(k in blob for k in (
        "radiation therapy", "radiotherapy", "chemoradiation", "chemoradiotherapy",
        "chemo-radiotherapy", "chemo-radiation", "imrt", "vmat", "irradiation",
        "xrt", "chemo/xrt", "external beam", "ebrt", "intensity-modulated",
        "concurrent radiation", "definitive radiation", "adjuvant radiation",
        "low-dose radiation", "preoperative radiation", "stereotactic body radiation",
        "sbrt", "fractionated radiation", "proton therapy",
    ))


def _classify_anatomical_site_v46(f: dict) -> str:
    cond_low = f["cond_low"]
    title_low = f["title_low"]
    site_blob = f"{title_low} {cond_low} {f['brief_sum_low']} {f['elig_low']}"

    non_hn_keys = (
        "esophageal", "oesophageal", "esophagus", "non-small cell", "nsclc",
        "lung cancer", "cervical cancer", "anal cancer", "rectal", "colorectal",
        "breast cancer", "prostate", "glioblastoma", "pancrea", "gastric",
        "melanoma", "bladder", "sarcoma",
    )
    mucosal_sites = (
        "head and neck", "head & neck", "head/neck", "hnscc", "scchn",
        "oropharyn", "hypopharyn", "laryn", "oral cavity", "oral squamous",
        "oscc", "nasopharyn", "tongue", "tonsil", "floor of mouth", "buccal",
    )
    squamous_keys = (
        "squamous cell", "squamous carcinoma", "hnscc", "scchn", "oscc", "opscc",
        "epidermoid carcinoma",
    )

    has_salivary = "salivary" in f"{title_low} {cond_low}"
    has_cutaneous = any(k in f"{title_low} {cond_low}" for k in ("cutaneous squamous", "cutaneous scc", "cutaneous head and neck", "skin cancer", "basal cell"))
    has_mucosal_in_tc = any(k in f"{title_low} {cond_low}" for k in ("head and neck squamous", "hnscc", "scchn", "oropharyn", "hypopharyn", "laryn", "oral cavity", "nasopharyn", "tongue", "tonsil"))

    if has_salivary and not has_mucosal_in_tc:
        return "Salivary_Malignancy"
    if has_cutaneous and not has_mucosal_in_tc:
        return "Cutaneous_SCC"
    if any(k in f"{title_low} {cond_low}" for k in non_hn_keys) and not any(k in f"{title_low} {cond_low}" for k in mucosal_sites):
        return "Non_HNSCC_or_Unclear"
    if any(k in f"{title_low} {cond_low}" for k in ("thyroid", "lymphoma", "glioma", "sinonasal melanoma")):
        return "Other_HN_Malignancy"

    has_hn_any = any(k in site_blob for k in mucosal_sites) or ("oral cancer" in site_blob)
    has_squamous = any(k in site_blob for k in squamous_keys)

    if has_hn_any and has_squamous:
        return "Confirmed_Mucosal_HNSCC"
    if has_hn_any and not has_squamous:
        return "HN_Cancer_Histology_Unspecified"
    return "Non_HNSCC_or_Unclear"


def _classify_rt_modality_v46(f: dict) -> str:
    # 1. Check diagnostic imaging / radiotracer exclusions FIRST (before RADIATION type or keywords)
    diag_blob = f"{f['title_low']} {f['cond_low']} {f['int_blob']}"
    is_diag_study = any(k in diag_blob for k in (
        "pet/ct", "fdg-pet", "radiotracer", "biodistribution", "zr-89", "f-18", "ga-68", "cu-64", "18f-nota", "dosimetry",
    ))
    has_explicit_ther_rt = any(k in (f["int_blob"] + " " + f["ag_blob"]) for k in (
        "imrt", "vmat", "3d-crt", "external beam", "ebrt", "intensity-modulated",
        "radiotherapy", "radiation therapy", "chemoradiation", "chemoradiotherapy", "xrt", "sbrt", "brachytherapy",
    ))
    if is_diag_study and not has_explicit_ther_rt:
        return "Diagnostic_Or_Imaging_Only"

    has_rad_type = any(str(iv.get("type") or "").upper() == "RADIATION" for iv in f["interventions_raw"])
    int_and_ag = f["int_blob"] + " " + f["ag_blob"]
    if any(k in int_and_ag for k in ("imrt", "vmat", "3d-crt", "external beam", "ebrt", "intensity-modulated", "radiotherapy", "radiation therapy", "chemoradiation", "chemoradiotherapy", "xrt", "irradiation")):
        return "EBRT_IMRT_Definitive_Or_Adjuvant"
    if any(k in int_and_ag for k in ("sbrt", "stereotactic", "brachytherapy", "iort", "intraoperative radiation")):
        return "SBRT_Brachytherapy_Or_Focal"
    if has_rad_type:
        return "EBRT_IMRT_Definitive_Or_Adjuvant"
    if _has_therapeutic_rt(f["title_low"] + " " + f["brief_sum_low"]):
        return "EBRT_IMRT_Definitive_Or_Adjuvant"
    return "Non_RT_Or_None"


def _classify_temporal_v47(f: dict, terms: list[str], man_entry: dict | None = None) -> dict:
    rt_mod = _classify_rt_modality_v46(f)

    rt_int_labels: list[set[str]] = []
    has_empty_label_rt = False
    for iv in f["interventions_raw"]:
        iv_text = f"{iv.get('name', '')} {iv.get('type', '')} {iv.get('description', '')}".lower()
        if _has_therapeutic_rt(iv_text) or str(iv.get("type") or "").upper() == "RADIATION":
            labels = {str(lb).strip() for lb in (iv.get("armGroupLabels") or []) if str(lb).strip()}
            if labels:
                rt_int_labels.append(labels)
            else:
                has_empty_label_rt = True

    active_arms = [
        ag for ag in f["arm_groups"]
        if str(ag.get("type") or "").upper() in {"EXPERIMENTAL", "ACTIVE_COMPARATOR", "PLACEBO_COMPARATOR", ""}
    ]
    active_arm_labels = {str(ag.get("label") or "").strip() for ag in active_arms if str(ag.get("label") or "").strip()}
    cond_a = any(active_arm_labels and active_arm_labels.issubset(lbs) for lbs in rt_int_labels)
    cond_b = bool(active_arms) and all(
        _has_therapeutic_rt(
            " ".join([
                str(ag.get("label") or ""),
                str(ag.get("description") or ""),
                " ".join(str(x) for x in (ag.get("interventionNames") or [])),
            ]).lower()
        )
        for ag in active_arms
    )
    cond_c = bool(man_entry and man_entry.get("universal_rt_backbone_verified") is True)
    universal_rt_backbone_verified = bool(cond_a or cond_b or cond_c)

    arm_verified = False
    same_arm_rt = False
    matched_ag_explicit_rt = False
    matched_ag_texts = []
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
                matched_ag_texts.append(ag_text)
                rt_in_arm = _has_therapeutic_rt(ag_text)
                arm_label_in_rt_labels = any(ag_label in lbs for lbs in rt_int_labels)
                if rt_in_arm or arm_label_in_rt_labels:
                    matched_ag_explicit_rt = True
                if rt_in_arm or arm_label_in_rt_labels or universal_rt_backbone_verified:
                    same_arm_rt = True

    if matched_ag_explicit_rt:
        rt_arm_linkage_status = "Explicit_In_Arm_RT"
    elif universal_rt_backbone_verified:
        rt_arm_linkage_status = "Universal_RT_Backbone_Verified"
    elif has_empty_label_rt:
        rt_arm_linkage_status = "Unknown_Unlabelled_RT_Intervention"
    else:
        rt_arm_linkage_status = "Not_Confirmed"

    regimen_blob = " ".join([
        f["title_low"],
        " ".join(matched_ag_texts),
        f["int_blob"],
        f["brief_sum_low"],
        f["detailed_low"],
    ])

    # Intra-RT loading + maintenance dosing is concurrent, NOT post-CRT maintenance
    is_intra_rt_loading_maint = ("loading dose" in regimen_blob) and ("radiation" in regimen_blob or "radiotherapy" in regimen_blob)
    is_post_crt_maint = (not is_intra_rt_loading_maint) and any(p in f["title_low"] or p in " ".join(matched_ag_texts) for p in (
        "maintenance therapy after", "maintenance following", "maintenance after", "adjuvant/maintenance",
        "after chemoradiotherapy", "after chemoradiation", "after treatment with chemo-radiotherapy",
        "post-chemoradiotherapy", "following chemoradiation", "following chemoradiotherapy",
        "adjuvant after", "after concurrent", "post-crt", "consolidation",
    ))
    is_neoadj_concurrent_ldrt = any(p in f["title_low"] or p in " ".join(matched_ag_texts) for p in (
        "low-dose radiotherapy", "low dose radiotherapy", "low-dose radiation", "low dose radiation", "ldrt",
        "neoadjuvant radiotherapy", "neoadjuvant chemoradiotherapy", "neoadjuvant chemoradiation",
    ))
    is_seq_cue = any(p in regimen_blob for p in (
        "conversion therapy", "followed by radiation", "followed by radiotherapy", "followed by chemoradi",
        "induction + radiation", "neoadjuvant treatment arm",
    )) or (
        ("induction" in f["title_low"] or "neoadjuvant" in f["title_low"])
        and not is_neoadj_concurrent_ldrt
        and not any(c in f["title_low"] for c in ("concurrent", "concomitant", "with radiation", "with radiotherapy", "chemoradiation"))
    )
    is_conditional = any(p in regimen_blob for p in (
        "cisplatin-ineligible", "cisplatin ineligible", "unable to receive cisplatin", "contraindication to cisplatin",
    ))
    is_resp_sel = any(p in f["title_low"] or p in f["brief_sum_low"] for p in (
        "who have responded", "responder", "responders to",
    ))
    is_rm_no_rt = ("recurrent" in f["cond_title_blob"] and "metastatic" in f["cond_title_blob"]) and not _has_therapeutic_rt(f["int_blob"])

    if is_post_crt_maint or is_seq_cue:
        temporal_cat = "Sequential"
        drug_period = "Sequential_Induction_Conversion_Or_Maintenance"
        rt_period = "Subsequent_Or_Prior_RT"
        intent = "Sequential_Or_Maintenance"
    elif is_neoadj_concurrent_ldrt and same_arm_rt:
        temporal_cat = "Neoadjuvant_Concurrent_LowDose_RT"
        drug_period = "Neoadjuvant_Concurrent_LowDose_RT"
        rt_period = "Preoperative_Or_LowDose_RT"
        intent = "Neoadjuvant_Concurrent_LowDose_RT"
    elif is_rm_no_rt:
        temporal_cat = "Uncertain"
        drug_period = "Recurrent_Metastatic_Systemic"
        rt_period = "Absent_Or_Historical"
        intent = "Palliative_Or_RM"
    elif same_arm_rt and rt_mod in {"EBRT_IMRT_Definitive_Or_Adjuvant", "SBRT_Brachytherapy_Or_Focal"}:
        if is_resp_sel:
            temporal_cat = "Response_Selected_Concurrent"
        elif is_conditional:
            temporal_cat = "Conditional_Concurrent"
        else:
            temporal_cat = "Standard_Concurrent"
        drug_period = "Concurrent_With_RT"
        rt_period = "Definitive_Or_Adjuvant_RT"
        intent = "Definitive_Or_Adjuvant_Curative"
    else:
        temporal_cat = "Uncertain"
        drug_period = "Unclear_Or_Non_RT"
        rt_period = "Absent_Or_Different_Arm"
        intent = "Unclear"

    rt_req = "Mandatory_In_Active_Arm" if same_arm_rt else ("Optional_Or_Background_Only" if _has_therapeutic_rt(regimen_blob) else "Not_Required_Or_Absent")
    return {
        "RT_Modality": rt_mod,
        "Auto_Drug_Admin_Period": drug_period,
        "Auto_RT_Admin_Period": rt_period,
        "Auto_Temporal_Category": temporal_cat,
        "Auto_RT_Treatment_Intent": intent,
        "RT_Requirement": rt_req,
        "arm_verified": arm_verified,
        "same_arm_rt": same_arm_rt,
        "universal_rt_backbone_verified": universal_rt_backbone_verified,
        "rt_arm_linkage_status": rt_arm_linkage_status,
    }


def _sync_final_timeline(tf: dict, man_entry: dict | None) -> tuple[dict, bool, bool]:
    final = {
        "Final_Drug_Admin_Period": tf["Auto_Drug_Admin_Period"],
        "Final_RT_Admin_Period": tf["Auto_RT_Admin_Period"],
        "Final_Temporal_Category": tf["Auto_Temporal_Category"],
        "Final_RT_Treatment_Intent": tf["Auto_RT_Treatment_Intent"],
    }
    if not man_entry:
        return final, False, False

    dec = man_entry["binding_decision"]
    if dec in {"EXCLUDE", "INCLUDE", "RECLASSIFY_TEMPORAL"}:
        final["Final_Temporal_Category"] = man_entry["assigned_temporal_category"]
        final["Final_Drug_Admin_Period"] = man_entry["assigned_drug_admin_period"]
        final["Final_RT_Admin_Period"] = man_entry["assigned_rt_admin_period"]
        final["Final_RT_Treatment_Intent"] = man_entry["assigned_rt_intent"]
        if final["Final_Temporal_Category"] in CONCURRENT_TEMPORAL_SET:
            for k in ("Final_Drug_Admin_Period", "Final_RT_Admin_Period", "Final_RT_Treatment_Intent"):
                assert "Sequential" not in final[k], f"Inconsistent manual override in {k}: {final}"
        return final, True, True
    return final, True, False


def adjudicate_arm_a_v47(study: dict, synonyms: list[str], man_entry: dict | None) -> dict:
    f = _extract_study_fields(study)
    site = _classify_anatomical_site_v46(f)
    tf = _classify_temporal_v47(f, synonyms, man_entry)
    final_tf, man_rev, man_applied = _sync_final_timeline(tf, man_entry)
    in_int = _match_terms(f["int_names_low"], synonyms)
    rt_ok = tf["RT_Modality"] in {"EBRT_IMRT_Definitive_Or_Adjuvant", "SBRT_Brachytherapy_Or_Focal"}
    site_ok = site == "Confirmed_Mucosal_HNSCC"

    ftemp = final_tf["Final_Temporal_Category"]
    if f["is_withdrawn_or_zero"]:
        bucket = "Withdrawn_Or_Zero_Enrolment_Excluded"
        arm_confirmed = False
        verdict = f"EXCLUDED_STATUS({f['overall_status']}|enroll={f['enrollment_count']})"
    elif man_applied:
        dec = man_entry["binding_decision"]
        if dec == "EXCLUDE":
            bucket = "NonMucosal_or_Diagnostic_Excluded" if ftemp in {"NonMucosal_Salivary", "NonMucosal_Cutaneous", "NonMucosal_or_Diagnostic"} else "Sequential_Excluded"
            arm_confirmed = False
            verdict = f"MANUAL_BINDING_EXCLUDE({ftemp}): {man_entry['rationale']}"
        elif dec == "RECLASSIFY_TEMPORAL":
            bucket = ftemp
            arm_confirmed = ftemp in CONCURRENT_TEMPORAL_SET
            verdict = f"MANUAL_BINDING_RECLASSIFY({ftemp}): {man_entry['rationale']}"
        else:
            bucket = ftemp
            arm_confirmed = True
            verdict = f"MANUAL_BINDING_INCLUDE({ftemp}): {man_entry['rationale']}"
    elif not (in_int and site_ok and rt_ok):
        bucket = "NonMucosal_or_Diagnostic_Excluded"
        arm_confirmed = False
        verdict = f"REJECTED({site}|{tf['RT_Modality']}|in_int={in_int})"
    elif ftemp == "Sequential":
        bucket = "Sequential_Excluded"
        arm_confirmed = False
        verdict = f"REJECTED_SEQUENTIAL({final_tf['Final_Drug_Admin_Period']})"
    elif ftemp == "Neoadjuvant_Concurrent_LowDose_RT":
        bucket = "Neoadjuvant_LowDose_RT"
        arm_confirmed = False
        verdict = "SEPARATE_BUCKET_NEOADJUVANT_CONCURRENT_LDRT"
    elif ftemp in CONCURRENT_TEMPORAL_SET and tf["arm_verified"] and tf["same_arm_rt"]:
        bucket = ftemp
        arm_confirmed = True
        verdict = f"ARM_LEVEL_CONFIRMED({bucket})"
    else:
        bucket = "Uncertain"
        arm_confirmed = False
        verdict = f"UNCERTAIN_OR_UNCONFIRMED({ftemp}|arm={tf['arm_verified']}|same_rt={tf['same_arm_rt']})"

    return {
        "f": f, "Anatomical_Site_Category": site, **tf, **final_tf,
        "Arm_RT_Linkage": tf["rt_arm_linkage_status"],
        "Study_Level_Screen_Passed": bool(in_int and site_ok and rt_ok and not f["is_withdrawn_or_zero"] and ftemp != "Sequential"),
        "Arm_Level_Eligibility_Adjudicated": arm_confirmed,
        "ArmA_Bucket": bucket,
        "Manually_Reviewed": man_rev,
        "Manual_Override_Applied": man_applied,
        "Adjudication_Verdict": verdict,
    }


def _has_outcome_mucositis(f: dict) -> bool:
    muc_keys = ("mucositis", "stomatitis", "oral mucositis")
    return any(k in f"{f['title_low']} {f['cond_low']} {f['outcome_low']}" for k in muc_keys)


def _has_concurrent_chemo_in_regimen(f: dict) -> bool:
    reg_text = f"{f['title_low']} {f['int_blob']} {f['ag_blob']} {f['brief_sum_low']} {f['elig_low']}"
    if any(neg in reg_text for neg in ("without concurrent chemotherapy", "without chemotherapy", "no concurrent chemotherapy", "none of participants received concurrent chemotherapy")):
        return False
    return bool(re.search(r"(?<!without )(?<!no )\b(?:cisplatin|carboplatin|chemoradiotherapy|chemoradiation|chemo-radiotherapy|crt|concurrent chemotherapy)\b", reg_text))


def adjudicate_arm_b_v47(study: dict, synonyms: list[str], man_entry: dict | None) -> dict:
    f = _extract_study_fields(study)
    site = _classify_anatomical_site_v46(f)
    tf = _classify_temporal_v47(f, synonyms, man_entry)
    final_tf, man_rev, man_applied = _sync_final_timeline(tf, man_entry)
    in_int = _match_terms(f["int_names_low"], synonyms)
    muc_ok = _has_outcome_mucositis(f)
    rt_ok = tf["RT_Modality"] in {"EBRT_IMRT_Definitive_Or_Adjuvant", "SBRT_Brachytherapy_Or_Focal"}
    site_ok = site in {"Confirmed_Mucosal_HNSCC", "HN_Cancer_Histology_Unspecified"}

    ftemp = final_tf["Final_Temporal_Category"]
    temporal_ok = ftemp in CONCURRENT_TEMPORAL_SET

    if man_entry and man_entry.get("assigned_backbone"):
        arm_rt_linkage = man_entry["assigned_backbone"]
    elif tf["rt_arm_linkage_status"] == "Explicit_In_Arm_RT":
        arm_rt_linkage = "Explicit_In_Arm_RT"
    elif tf["universal_rt_backbone_verified"] and rt_ok:
        arm_rt_linkage = "Uniform_CRT_Backbone_Supportive_Care" if _has_concurrent_chemo_in_regimen(f) else "Uniform_RT_Only_Backbone_Supportive_Care"
    elif tf["rt_arm_linkage_status"] == "Unknown_Unlabelled_RT_Intervention":
        arm_rt_linkage = "Unknown_Unlabelled_RT_Intervention"
    else:
        arm_rt_linkage = "Manual_Backbone_Review_Required" if (in_int and site_ok and rt_ok and muc_ok) else "Not_Confirmed"

    study_screen = bool(in_int and site_ok and rt_ok and muc_ok and ftemp != "Sequential")

    if f["is_withdrawn_or_zero"]:
        arm_confirmed = False
        verdict = f"EXCLUDED_WITHDRAWN_OR_ZERO_ENROLMENT({f['overall_status']}|enroll={f['enrollment_count']}|{ftemp})"
    elif man_entry and man_entry["binding_decision"] == "INCLUDE":
        arm_confirmed = True
        verdict = f"MANUAL_BINDING_INCLUDE({site}|{arm_rt_linkage}): {man_entry['rationale']}"
    elif not (in_int and site_ok and rt_ok and muc_ok):
        arm_confirmed = False
        verdict = f"REJECTED({site}|{tf['RT_Modality']}|muc={muc_ok}|in_int={in_int})"
    elif ftemp == "Sequential":
        arm_confirmed = False
        verdict = f"REJECTED_SEQUENTIAL({final_tf['Final_Drug_Admin_Period']})"
    elif not temporal_ok:
        arm_confirmed = False
        verdict = f"Temporal_Uncertain_Not_Confirmed({ftemp})"
    elif tf["arm_verified"] and tf["same_arm_rt"]:
        arm_confirmed = True
        verdict = f"ARM_LEVEL_CONFIRMED({site}|{arm_rt_linkage})"
    else:
        arm_confirmed = False
        verdict = f"REJECTED_ARM_UNCONFIRMED({arm_rt_linkage})"

    return {
        "f": f, "Anatomical_Site_Category": site, **tf, **final_tf,
        "Arm_RT_Linkage": arm_rt_linkage,
        "Study_Level_Screen_Passed": study_screen and not f["is_withdrawn_or_zero"],
        "Arm_Level_Eligibility_Adjudicated": arm_confirmed,
        "Manually_Reviewed": man_rev,
        "Manual_Override_Applied": man_applied,
        "Adjudication_Verdict": verdict,
    }


def adjudicate_pair_v47(study: dict, sens_syns: list[str], prot_syns: list[str], man_entry: dict | None) -> tuple[str, bool, str, dict]:
    f = _extract_study_fields(study)
    site = _classify_anatomical_site_v46(f)
    tf_sens = _classify_temporal_v47(f, sens_syns, man_entry)
    tf_prot = _classify_temporal_v47(f, prot_syns, man_entry)
    sens_in_int = _match_terms(f["int_names_low"], sens_syns)
    prot_in_int = _match_terms(f["int_names_low"], prot_syns)
    rt_ok = tf_sens["RT_Modality"] in {"EBRT_IMRT_Definitive_Or_Adjuvant", "SBRT_Brachytherapy_Or_Focal"}

    rt_int_labels: list[set[str]] = []
    has_empty_label_rt = False
    for iv in f["interventions_raw"]:
        iv_text = f"{iv.get('name', '')} {iv.get('type', '')} {iv.get('description', '')}".lower()
        if _has_therapeutic_rt(iv_text) or str(iv.get("type") or "").upper() == "RADIATION":
            labels = {str(lb).strip() for lb in (iv.get("armGroupLabels") or []) if str(lb).strip()}
            if labels:
                rt_int_labels.append(labels)
            else:
                has_empty_label_rt = True

    active_arms = [
        ag for ag in f["arm_groups"]
        if str(ag.get("type") or "").upper() in {"EXPERIMENTAL", "ACTIVE_COMPARATOR", "PLACEBO_COMPARATOR", ""}
    ]
    active_arm_labels = {str(ag.get("label") or "").strip() for ag in active_arms if str(ag.get("label") or "").strip()}
    cond_a = any(active_arm_labels and active_arm_labels.issubset(lbs) for lbs in rt_int_labels)
    cond_b = bool(active_arms) and all(
        _has_therapeutic_rt(
            " ".join([
                str(ag.get("label") or ""),
                str(ag.get("description") or ""),
                " ".join(str(x) for x in (ag.get("interventionNames") or [])),
            ]).lower()
        )
        for ag in active_arms
    )
    cond_c = bool(man_entry and man_entry.get("universal_rt_backbone_verified") is True)
    universal_rt_backbone_verified = bool(cond_a or cond_b or cond_c)
    tf_sens["universal_rt_backbone_verified"] = universal_rt_backbone_verified
    if not tf_sens["rt_arm_linkage_status"] or tf_sens["rt_arm_linkage_status"] == "Not_Confirmed":
        if has_empty_label_rt and not universal_rt_backbone_verified:
            tf_sens["rt_arm_linkage_status"] = "Unknown_Unlabelled_RT_Intervention"

    base_info = {
        "f": f, "Anatomical_Site_Category": site, **tf_sens,
        "Final_Drug_Admin_Period": tf_sens["Auto_Drug_Admin_Period"],
        "Final_RT_Admin_Period": tf_sens["Auto_RT_Admin_Period"],
        "Final_Temporal_Category": tf_sens["Auto_Temporal_Category"],
        "Final_RT_Treatment_Intent": tf_sens["Auto_RT_Treatment_Intent"],
    }

    if f["is_withdrawn_or_zero"]:
        return "REJECTED_WITHDRAWN_OR_ZERO_ENROLMENT", False, f"{f['overall_status']}|enroll={f['enrollment_count']}", base_info
    if not (sens_in_int and prot_in_int):
        return "REJECTED_MISSING_BOTH_INTERVENTIONS", False, f"sens={sens_in_int}, prot={prot_in_int}", base_info
    if site != "Confirmed_Mucosal_HNSCC" or not rt_ok:
        return "REJECTED_NOT_CONFIRMED_MUCOSAL_HNSCC_RT", False, f"{site}|{tf_sens['RT_Modality']}", base_info
    if tf_sens["Auto_Temporal_Category"] not in CONCURRENT_TEMPORAL_SET or tf_prot["Auto_Temporal_Category"] not in CONCURRENT_TEMPORAL_SET:
        return "REJECTED_NON_CONCURRENT_TIMELINE", False, f"sens={tf_sens['Auto_Temporal_Category']},prot={tf_prot['Auto_Temporal_Category']}", base_info
    if not f["arm_groups_present"]:
        return "Manual_Arm_Review_Required", False, "armGroups absent", base_info

    for ag in f["arm_groups"]:
        if str(ag.get("type") or "").upper() in {"EXPERIMENTAL", "ACTIVE_COMPARATOR", ""}:
            ag_label = str(ag.get("label") or "").strip()
            ag_text = " ".join([
                ag_label,
                str(ag.get("description") or ""),
                " ".join(str(x) for x in (ag.get("interventionNames") or [])),
            ]).lower()
            if _match_terms(ag_text, sens_syns) and _match_terms(ag_text, prot_syns):
                rt_in_arm = _has_therapeutic_rt(ag_text)
                arm_label_in_rt_labels = any(ag_label in lbs for lbs in rt_int_labels)
                same_arm_rt = rt_in_arm or arm_label_in_rt_labels or universal_rt_backbone_verified
                if not same_arm_rt:
                    return "REJECTED_NO_SAME_ARM_RT", False, f"Both drugs in {ag_label} without RT in same arm", base_info
                if man_entry and man_entry["binding_decision"] == "NOTE_ONLY":
                    return man_entry["assigned_temporal_category"], False, man_entry["rationale"], base_info
                return "ADJUDICATED_SAME_ARM_PAIR", True, f"Matched both drugs + RT in armGroup: {ag_label}", base_info
    return "REJECTED_DIFFERENT_OR_PLACEBO_ARMS", False, "Not co-assigned in same active armGroup", base_info


def evaluate_pairwise_ddi_v46(sens_key: str, sens_meta: dict, prot_key: str, prot_meta: dict) -> dict:
    p_flags = set(prot_meta.get("cyp_flags") or []) | set(prot_meta.get("hemodynamic_flags") or [])

    if sens_key == "NITROGLYCERIN" and prot_key == "BMX-001":
        return {
            "DDI_Category": "Protocol_Specific_Exclusion",
            "DDI_Confidence": "High_Protocol_Exclusion",
            "DDI_Mechanism_Summary": "Protocol-specific exclusion: NCT06532279 (NRG-CC013 Phase II HNSCC CRT) excludes concurrent nitrates due to risk of precipitous hypotension",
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
            "DDI_Mechanism_Summary": "Capivasertib is a CYP3A substrate per DailyMed; curcuminoid CYP3A/P-gp data are largely preclinical/inconsistent and formulation/dose/piperine-dependent",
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

    if "TOPICAL_LOW_SYSTEMIC_ABSORPTION" in p_flags:
        return {
            "DDI_Category": "Reduced_Systemic_Interaction_Potential_Topical",
            "DDI_Confidence": "Moderate_Route_Based",
            "DDI_Mechanism_Summary": f"{prot_meta['inn']} topical rinse (<10% systemic absorption in small human PK study Baldock 1991); reduced systemic interaction potential with {sens_meta['inn']}",
            "DDI_Evidence_Source": f"{sens_meta['dailymed_ref']}; Baldock et al. 1991 (DOI 10.1002/bdd.2510120702)",
            "Score_DDI": 7.0,
            "Protocol_Exclusion_Flag": False,
            "Label_PD_Caution_Flag": False,
            "Mechanistic_PK_Caution_Flag": False,
        }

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
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--offline", action="store_true", help="Replay latest synonym-expanded CT.gov snapshot")
    mode.add_argument("--refresh", action="store_true", help="Fetch live synonym-expanded paginated CT.gov v2 snapshot")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    processed_dir = root / "processed"
    outputs_dir = root / "outputs"
    snap_dir = root / "raw" / "api_snapshots"
    outputs_dir.mkdir(parents=True, exist_ok=True)
    snap_dir.mkdir(parents=True, exist_ok=True)

    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v48.json").read_text(encoding="utf-8"))
    man = json.loads((root / "config" / "manual_trial_adjudication_v48.json").read_text(encoding="utf-8"))
    man_entries = man["entries"]
    man_lookup = {(e["query_type"], e["query_agent"], e["nct_id"]): e for e in man_entries}
    bound_keys: set[tuple[str, str, str]] = set()

    syn_map = {
        **{k: v["ctgov_search_synonyms"] for k, v in reg["arm_a_candidates"].items()},
        **{k: v["ctgov_search_synonyms"] for k, v in reg["arm_b_protectors"].items()},
    }

    arm_a_df = pd.read_csv(processed_dir / "arm_a_drugs_vetted_v48.csv")
    arm_b_df = pd.read_csv(processed_dir / "arm_b_expanded_vetted_v48.csv")
    arm_b_pool = arm_b_df[arm_b_df["In_Clinical_Pool"] == True].copy()

    sens_list = arm_a_df["drug_key"].tolist()
    prot_list = arm_b_pool["Drug_Name"].tolist()

    arm_a_terms = {s: f'{build_or_clause(syn_map[s])} AND "head and neck" AND radiation' for s in sens_list}
    arm_b_terms = {p: f'{build_or_clause(syn_map[p])} AND "oral mucositis" AND radiation' for p in prot_list}
    pair_terms = {(s, p): f'{build_or_clause(syn_map[s])} AND {build_or_clause(syn_map[p])} AND "head and neck"' for s in sens_list for p in prot_list}

    expected_terms = list(arm_a_terms.values()) + list(arm_b_terms.values()) + list(pair_terms.values())
    query_hash = hashlib.sha256("\n".join(expected_terms).encode("utf-8")).hexdigest()

    query_map: dict[str, dict] = {}
    if args.offline or not args.refresh:
        snaps = sorted(snap_dir.glob("ctgov_v2_synonym_full_*.json"))
        if not snaps:
            raise FileNotFoundError("No ctgov_v2_synonym_full_*.json snapshot found; run once with --refresh.")
        snap_path = snaps[-1]
        raw_snap = json.loads(snap_path.read_text(encoding="utf-8"))
        if raw_snap.get("query_hash") != query_hash:
            raise ValueError(f"Snapshot query_hash mismatch in {snap_path.name}")
        for qitem in raw_snap["queries"]:
            query_map[qitem["query_term"]] = qitem
        print(f"Offline replay: loaded & verified {snap_path.name} (hash {query_hash[:12]}..., {len(query_map)} queries)")
    else:
        queries_list = []
        for t in expected_terms:
            tc, sts = fetch_ctgov_paginated(t)
            item = {"query_term": t, "totalCount": tc, "studies": sts}
            queries_list.append(item)
            query_map[t] = item
            time.sleep(0.2)
        ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        snap_path = snap_dir / f"ctgov_v2_synonym_full_{ts}.json"
        snap_path.write_text(
            json.dumps({"queried_at_utc": ts, "url": CTGOV_URL, "query_hash": query_hash, "queries": queries_list}, indent=2),
            encoding="utf-8",
        )

    adj_rows = []
    arm_a_sum_rows = []
    arm_a_counts = {}
    for s in sens_list:
        term = arm_a_terms[s]
        qobj = query_map[term]
        sts = qobj.get("studies", [])
        syns = syn_map[s]
        b_sets: dict[str, set[str]] = {
            "Standard_Concurrent": set(),
            "Conditional_Concurrent": set(),
            "Response_Selected_Concurrent": set(),
            "Neoadjuvant_LowDose_RT": set(),
            "Sequential_Excluded": set(),
            "Uncertain": set(),
            "NonMucosal_or_Diagnostic_Excluded": set(),
            "Withdrawn_Or_Zero_Enrolment_Excluded": set(),
        }
        status_counts_a = {col: 0 for col in SUMMARY_STATUS_COLUMNS_V48}
        excl_wd_a, excl_zero_a = 0, 0
        for st in sts:
            nct_tmp = ((st.get("protocolSection") or {}).get("identificationModule") or {}).get("nctId", "")
            m_key = ("ArmA_HNSCC_Concurrent_RT", s, nct_tmp)
            mr = man_lookup.get(m_key)
            if mr:
                bound_keys.add(m_key)
            res = adjudicate_arm_a_v47(st, syns, mr)
            f = res["f"]
            nct = f["nct_id"]
            b = res["ArmA_Bucket"]
            b_sets[b].add(nct)
            excl_reason = _derive_eligibility_exclusion_reason("ArmA_HNSCC_Concurrent_RT", res, f)
            if excl_reason == "Excluded_Withdrawn":
                excl_wd_a += 1
            elif excl_reason == "Excluded_Zero_Enrolment_Terminated_Or_Suspended":
                excl_zero_a += 1
            if res["Arm_Level_Eligibility_Adjudicated"]:
                cat = f["registry_status_category"]
                col_k = "Expanded_Access_Or_Withheld" if cat in OTHER_STATUS_CATS_V48 else cat
                status_counts_a[col_k] = status_counts_a.get(col_k, 0) + 1
            adj_rows.append({
                "Query_Type": "ArmA_HNSCC_Concurrent_RT", "Query_Target": s, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                "Original_ClinicalTrials_Status": f["overall_status"],
                "Overall_Status": f["overall_status"],
                "Registry_Status_Category": f["registry_status_category"],
                "Enrollment_Count": f["enrollment_count"],
                "Has_Participants": f["has_participants"],
                "Has_Results_Posted": f["has_results_posted"], "Primary_Completion_Date": f["primary_completion_date"],
                "Last_Update_Post_Date": f["last_update_post_date"], "Is_Withdrawn_Or_Zero_Enrolment": f["is_withdrawn_or_zero"],
                "Eligibility_Exclusion_Reason": excl_reason,
                "Anatomical_Site_Category": res["Anatomical_Site_Category"],
                "RT_Modality": res["RT_Modality"],
                "Auto_Drug_Admin_Period": res["Auto_Drug_Admin_Period"],
                "Auto_RT_Admin_Period": res["Auto_RT_Admin_Period"],
                "Auto_Temporal_Category": res["Auto_Temporal_Category"],
                "Auto_RT_Treatment_Intent": res["Auto_RT_Treatment_Intent"],
                "Final_Drug_Admin_Period": res["Final_Drug_Admin_Period"],
                "Final_RT_Admin_Period": res["Final_RT_Admin_Period"],
                "Final_Temporal_Category": res["Final_Temporal_Category"],
                "Final_RT_Treatment_Intent": res["Final_RT_Treatment_Intent"],
                "RT_Requirement": res["RT_Requirement"],
                "ArmGroups_Present": f["arm_groups_present"],
                "Arm_Verified": res["arm_verified"],
                "Same_Arm_RT_Verified": res["same_arm_rt"],
                "Universal_RT_Backbone_Verified": res["universal_rt_backbone_verified"],
                "RT_Arm_Linkage_Status": res["rt_arm_linkage_status"],
                "Arm_RT_Linkage": res["Arm_RT_Linkage"],
                "Study_Level_Screen_Passed": res["Study_Level_Screen_Passed"],
                "Arm_Level_Eligibility_Adjudicated": res["Arm_Level_Eligibility_Adjudicated"],
                "ArmA_Bucket": b,
                "Manually_Reviewed": res["Manually_Reviewed"],
                "Manual_Override_Applied": res["Manual_Override_Applied"],
                "Adjudication_Verdict": res["Adjudication_Verdict"],
            })

        arm_a_counts[s] = len(b_sets["Standard_Concurrent"])
        arm_a_sum_rows.append({
            "Sensitizer_Drug": s,
            "Retrieved_Records": int(qobj.get("totalCount", len(sts))),
            "Standard_Concurrent": len(b_sets["Standard_Concurrent"]),
            "Conditional_Concurrent": len(b_sets["Conditional_Concurrent"]),
            "Response_Selected_Concurrent": len(b_sets["Response_Selected_Concurrent"]),
            "Neoadjuvant_LowDose_RT": len(b_sets["Neoadjuvant_LowDose_RT"]),
            "Sequential_Excluded": len(b_sets["Sequential_Excluded"]),
            "Uncertain": len(b_sets["Uncertain"]),
            "NonMucosal_or_Diagnostic_Excluded": len(b_sets["NonMucosal_or_Diagnostic_Excluded"]),
            "Withdrawn_Or_Zero_Enrolment_Excluded": len(b_sets["Withdrawn_Or_Zero_Enrolment_Excluded"]),
            "Excluded_Withdrawn": excl_wd_a,
            "Excluded_Zero_Enrolment_Terminated_Or_Suspended": excl_zero_a,
            **status_counts_a,
            "Adjudicated_Standard_Concurrent_NCT_List": "; ".join(sorted(b_sets["Standard_Concurrent"])),
            "Adjudicated_Conditional_Or_Response_NCT_List": "; ".join(sorted(b_sets["Conditional_Concurrent"] | b_sets["Response_Selected_Concurrent"])),
            "Adjudicated_Neoadjuvant_LDRT_NCT_List": "; ".join(sorted(b_sets["Neoadjuvant_LowDose_RT"])),
        })

    arm_b_sum_rows = []
    arm_b_counts = {}
    for p in prot_list:
        term = arm_b_terms[p]
        qobj = query_map[term]
        sts = qobj.get("studies", [])
        syns = syn_map[p]
        conf_hnscc_ncts, hist_unspec_ncts, ov_ncts, wd_ncts = set(), set(), set(), set()
        status_counts_b = {col: 0 for col in SUMMARY_STATUS_COLUMNS_V48}
        excl_wd_b, excl_zero_b = 0, 0
        link_counts: dict[str, int] = {}
        for st in sts:
            nct_tmp = ((st.get("protocolSection") or {}).get("identificationModule") or {}).get("nctId", "")
            m_key = ("ArmB_Mucositis_RT", p, nct_tmp)
            mr = man_lookup.get(m_key)
            if mr:
                bound_keys.add(m_key)
            res = adjudicate_arm_b_v47(st, syns, mr)
            f = res["f"]
            nct = f["nct_id"]
            excl_reason = _derive_eligibility_exclusion_reason("ArmB_Mucositis_RT", res, f)
            if excl_reason == "Excluded_Withdrawn":
                excl_wd_b += 1
            elif excl_reason == "Excluded_Zero_Enrolment_Terminated_Or_Suspended":
                excl_zero_b += 1
            if f["is_withdrawn_or_zero"]:
                wd_ncts.add(nct)
            elif res["Arm_Level_Eligibility_Adjudicated"]:
                assert res["Final_Temporal_Category"] in CONCURRENT_TEMPORAL_SET, f"Non-concurrent Arm B pass: {nct}"
                cat = f["registry_status_category"]
                col_k = "Expanded_Access_Or_Withheld" if cat in OTHER_STATUS_CATS_V48 else cat
                status_counts_b[col_k] = status_counts_b.get(col_k, 0) + 1
                if res["Manual_Override_Applied"] and mr["binding_decision"] == "INCLUDE":
                    ov_ncts.add(nct)
                elif res["Anatomical_Site_Category"] == "Confirmed_Mucosal_HNSCC":
                    conf_hnscc_ncts.add(nct)
                elif res["Anatomical_Site_Category"] == "HN_Cancer_Histology_Unspecified":
                    hist_unspec_ncts.add(nct)
                lnk = res["Arm_RT_Linkage"]
                link_counts[lnk] = link_counts.get(lnk, 0) + 1

            adj_rows.append({
                "Query_Type": "ArmB_Mucositis_RT", "Query_Target": p, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                "Original_ClinicalTrials_Status": f["overall_status"],
                "Overall_Status": f["overall_status"],
                "Registry_Status_Category": f["registry_status_category"],
                "Enrollment_Count": f["enrollment_count"],
                "Has_Participants": f["has_participants"],
                "Has_Results_Posted": f["has_results_posted"], "Primary_Completion_Date": f["primary_completion_date"],
                "Last_Update_Post_Date": f["last_update_post_date"], "Is_Withdrawn_Or_Zero_Enrolment": f["is_withdrawn_or_zero"],
                "Eligibility_Exclusion_Reason": excl_reason,
                "Anatomical_Site_Category": res["Anatomical_Site_Category"],
                "RT_Modality": res["RT_Modality"],
                "Auto_Drug_Admin_Period": res["Auto_Drug_Admin_Period"],
                "Auto_RT_Admin_Period": res["Auto_RT_Admin_Period"],
                "Auto_Temporal_Category": res["Auto_Temporal_Category"],
                "Auto_RT_Treatment_Intent": res["Auto_RT_Treatment_Intent"],
                "Final_Drug_Admin_Period": res["Final_Drug_Admin_Period"],
                "Final_RT_Admin_Period": res["Final_RT_Admin_Period"],
                "Final_Temporal_Category": res["Final_Temporal_Category"],
                "Final_RT_Treatment_Intent": res["Final_RT_Treatment_Intent"],
                "RT_Requirement": res["RT_Requirement"],
                "ArmGroups_Present": f["arm_groups_present"],
                "Arm_Verified": res["arm_verified"],
                "Same_Arm_RT_Verified": res["same_arm_rt"],
                "Universal_RT_Backbone_Verified": res["universal_rt_backbone_verified"],
                "RT_Arm_Linkage_Status": res["rt_arm_linkage_status"],
                "Arm_RT_Linkage": res["Arm_RT_Linkage"],
                "Study_Level_Screen_Passed": res["Study_Level_Screen_Passed"],
                "Arm_Level_Eligibility_Adjudicated": res["Arm_Level_Eligibility_Adjudicated"],
                "ArmA_Bucket": "",
                "Manually_Reviewed": res["Manually_Reviewed"],
                "Manual_Override_Applied": res["Manual_Override_Applied"],
                "Adjudication_Verdict": res["Adjudication_Verdict"],
            })

        final_conf = sorted(conf_hnscc_ncts | ov_ncts)
        arm_b_counts[p] = len(final_conf)
        bk_str = "; ".join(f"{k}:{v}" for k, v in sorted(link_counts.items())) if link_counts else "None"
        arm_b_sum_rows.append({
            "Protector_Drug": p,
            "Retrieved_Records": int(qobj.get("totalCount", len(sts))),
            "Confirmed_HNSCC_Eligibility_Adjudicated": len(conf_hnscc_ncts),
            "HN_Histology_Unspecified_Eligibility_Adjudicated": len(hist_unspec_ncts),
            "Manual_Override_Accepted": len(ov_ncts),
            "Final_Confirmed_HNSCC_Plus_Override": len(final_conf),
            "Excluded_Withdrawn": excl_wd_b,
            "Excluded_Zero_Enrolment_Terminated_Or_Suspended": excl_zero_b,
            **status_counts_b,
            "Arm_RT_Backbone_Breakdown": bk_str,
            "Adjudicated_Confirmed_HNSCC_NCT_List": "; ".join(final_conf),
            "Adjudicated_Histology_Unspecified_NCT_List": "; ".join(sorted(hist_unspec_ncts)),
            "Withdrawn_Or_Zero_Enrolment_NCT_List": "; ".join(sorted(wd_ncts)),
        })

    pair_counts = {}
    for s in sens_list:
        for p in prot_list:
            term = pair_terms[(s, p)]
            qobj = query_map[term]
            sts = qobj.get("studies", [])
            valid_n = 0
            for st in sts:
                nct_tmp = ((st.get("protocolSection") or {}).get("identificationModule") or {}).get("nctId", "")
                m_key = ("Dual_Pair_HNSCC", f"{s}+{p}", nct_tmp)
                mr = man_lookup.get(m_key)
                if mr:
                    bound_keys.add(m_key)
                verdict, arm_v, reason, res = adjudicate_pair_v47(st, syn_map[s], syn_map[p], mr)
                f = res["f"]
                nct = f["nct_id"]
                if verdict == "ADJUDICATED_SAME_ARM_PAIR" and arm_v:
                    valid_n += 1
                excl_reason = _derive_eligibility_exclusion_reason("Dual_Pair_HNSCC", res, f, verdict)
                adj_rows.append({
                    "Query_Type": "Dual_Pair_HNSCC", "Query_Target": f"{s}+{p}", "Query_Term": term,
                    "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                    "Original_ClinicalTrials_Status": f["overall_status"],
                    "Overall_Status": f["overall_status"],
                    "Registry_Status_Category": f["registry_status_category"],
                    "Enrollment_Count": f["enrollment_count"],
                    "Has_Participants": f["has_participants"],
                    "Has_Results_Posted": f["has_results_posted"], "Primary_Completion_Date": f["primary_completion_date"],
                    "Last_Update_Post_Date": f["last_update_post_date"], "Is_Withdrawn_Or_Zero_Enrolment": f["is_withdrawn_or_zero"],
                    "Eligibility_Exclusion_Reason": excl_reason,
                    "Anatomical_Site_Category": res["Anatomical_Site_Category"],
                    "RT_Modality": res["RT_Modality"],
                    "Auto_Drug_Admin_Period": res["Auto_Drug_Admin_Period"],
                    "Auto_RT_Admin_Period": res["Auto_RT_Admin_Period"],
                    "Auto_Temporal_Category": res["Auto_Temporal_Category"],
                    "Auto_RT_Treatment_Intent": res["Auto_RT_Treatment_Intent"],
                    "Final_Drug_Admin_Period": res["Final_Drug_Admin_Period"],
                    "Final_RT_Admin_Period": res["Final_RT_Admin_Period"],
                    "Final_Temporal_Category": res["Final_Temporal_Category"],
                    "Final_RT_Treatment_Intent": res["Final_RT_Treatment_Intent"],
                    "RT_Requirement": res["RT_Requirement"],
                    "ArmGroups_Present": f["arm_groups_present"],
                    "Arm_Verified": arm_v, "Same_Arm_RT_Verified": arm_v,
                    "Universal_RT_Backbone_Verified": res["universal_rt_backbone_verified"],
                    "RT_Arm_Linkage_Status": res["rt_arm_linkage_status"],
                    "Arm_RT_Linkage": res["rt_arm_linkage_status"] if arm_v else "Not_Confirmed",
                    "Study_Level_Screen_Passed": arm_v,
                    "Arm_Level_Eligibility_Adjudicated": arm_v,
                    "ArmA_Bucket": "",
                    "Manually_Reviewed": bool(mr is not None),
                    "Manual_Override_Applied": bool(mr and mr["binding_decision"] != "NOTE_ONLY"),
                    "Adjudication_Verdict": f"{verdict}: {reason}",
                })
            pair_counts[(s, p)] = valid_n

    unbound = set(man_lookup.keys()) - bound_keys
    assert not unbound, f"Unbound manual_trial_adjudication_v48.json entries: {sorted(unbound)}"
    print(f"Binding assertion PASS: all {len(man_lookup)} manual adjudication entries bound to snapshot records.")

    adj_df = pd.DataFrame(adj_rows)
    assert set(adj_df["Registry_Status_Category"]).issubset(set(REGISTRY_STATUS_CATEGORIES_V48)), "Unexpected Registry_Status_Category"

    arm_b_sum_df = pd.DataFrame(arm_b_sum_rows)
    active_check = {
        r["Protector_Drug"]: int(r["Recruiting"]) + int(r["Active_Not_Recruiting"]) + int(r["Enrolling_By_Invitation"])
        for _, r in arm_b_sum_df.iterrows()
    }
    assert active_check["Benzydamine"] == 0, f"Expected Benzydamine open-enrol=0, got {active_check['Benzydamine']}"
    assert active_check["Amifostine"] == 0, f"Expected Amifostine open-enrol=0, got {active_check['Amifostine']}"
    assert active_check["Palifermin"] == 0, f"Expected Palifermin open-enrol=0, got {active_check['Palifermin']}"
    assert active_check["BMX-001"] == 1, f"Expected BMX-001 open-enrol=1, got {active_check['BMX-001']}"
    print("Arm B 16-category status assertion PASS (Recruiting+Active_Not_Recruiting+Enrolling_By_Invitation: Benzydamine=0, Amifostine=0, Palifermin=0, BMX-001=1).")

    adj_df.to_csv(processed_dir / "trial_adjudication_ctgov_v48.csv", index=False, lineterminator="\n")
    pd.DataFrame(arm_a_sum_rows).to_csv(processed_dir / "arm_a_ctgov_summary_v48.csv", index=False, lineterminator="\n")
    arm_b_sum_df.to_csv(processed_dir / "arm_b_ctgov_summary_v48.csv", index=False, lineterminator="\n")

    ddi_rows = []
    merged_rows = []
    for _, sa in arm_a_df.iterrows():
        s_key = sa["drug_key"]
        s_meta = reg["arm_a_candidates"][s_key]
        for _, sb in arm_b_pool.iterrows():
            p_key = sb["Drug_Name"]
            p_meta = reg["arm_b_protectors"][p_key]
            ddi = evaluate_pairwise_ddi_v46(s_key, s_meta, p_key, p_meta)
            ddi_rows.append({"Sensitizer_Drug": s_key, "Protector_Drug": p_key, **ddi})
            merged_rows.append({
                "Sensitizer_Drug": s_key,
                "Sensitizer_INN": sa["inn"],
                "Target_Gene": sa["target_gene"],
                "Cohort_Tier": sa["cohort_tier"],
                "is_pan_target": sa["is_pan_target"],
                "ArmA_Availability_Pts": sa["availability_pts"],
                "ArmA_US_FDA_Strict_Availability_Pts": sa["us_fda_strict_availability_pts"],
                "ArmA_Adjudicated_Trials_HN_RT": arm_a_counts.get(s_key, 0),
                "Protector_Drug": p_key,
                "ArmB_Mechanism_Class": sb["Mechanism_Class"],
                "ArmB_Clinical_Evidence_Label": sb["Clinical_Evidence_Label"],
                "ArmB_Clinical_Evidence_Level": sb["Clinical_Evidence_Level"],
                "ArmB_Evidence_Pts": sb["Evidence_Pts"],
                "ArmB_Safety_Gating_Code": sb["Regulatory_Triage_Status"],
                "ArmB_Risk_Gate_Tier": sb["Risk_Gate_Tier"],
                "ArmB_Availability_Pts": sb["Availability_Pts"],
                "ArmB_US_FDA_Strict_Availability_Pts": sb["US_FDA_Strict_Availability_Pts"],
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

    pd.DataFrame(ddi_rows).to_csv(processed_dir / "ddi_pairwise_v48.csv", index=False, lineterminator="\n")
    pd.DataFrame(merged_rows).to_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v48.csv", index=False, lineterminator="\n")
    print(f"Adjudicated {len(adj_df)} CT.gov records (unique NCTs: {adj_df['NCT_ID'].nunique()})")


if __name__ == "__main__":
    main()
