"""v4.4 Synonym-Expanded ClinicalTrials.gov v2 Adjudication (7 Clinical Fields) + Pairwise DDI."""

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

    prim_outs = " ".join(
        f"{o.get('measure', '')} {o.get('description', '')}"
        for o in (out_mod.get("primaryOutcomes") or [])
    )
    sec_outs = " ".join(
        f"{o.get('measure', '')} {o.get('description', '')}"
        for o in (out_mod.get("secondaryOutcomes") or [])
    )
    outcome_text = f"{prim_outs} {sec_outs}".strip()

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
        "ag_blob": f"{ag_labels} {ag_desc}".lower(),
        "int_blob": " ".join(int_names + int_descs).lower(),
        "int_names_low": " ".join(int_names).lower(),
        "brief_sum_low": brief_sum.lower(),
        "detailed_low": detailed_desc.lower(),
        "outcome_low": outcome_text.lower(),
        "cond_title_blob": " ".join([ident.get("briefTitle", ""), " ".join(conditions), brief_sum]).lower(),
        "full_blob": " ".join([
            ident.get("briefTitle", ""), " ".join(conditions), " ".join(int_names),
            ag_labels, ag_desc, brief_sum,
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
    if "dosimetry" in blob and "radiotherapy" not in blob and "chemoradiation" not in blob and "radiation therapy" not in blob:
        return False
    return any(k in blob for k in (
        "radiation therapy", "radiotherapy", "chemoradiation", "chemoradiotherapy",
        "chemo-radiotherapy", "chemo-radiation", "imrt", "vmat", "irradiation",
        "xrt", "chemo/xrt", "external beam", "ebrt", "intensity-modulated",
        "concurrent radiation", "definitive radiation", "adjuvant radiation",
        "low-dose radiation", "preoperative radiation", "stereotactic body radiation",
        "sbrt", "fractionated radiation", "proton therapy",
    )) or bool(re.search(r"\b(radiation|rt|crt)\b", blob))


def _classify_anatomical_site(f: dict) -> str:
    cond_low = f["cond_low"]
    title_low = f["title_low"]
    mucosal_hn_keys = (
        "head and neck squamous", "hnscc", "scchn", "oropharyn", "hypopharyn",
        "laryn", "oral cavity", "oral cancer", "nasopharyn", "tongue", "tonsil",
    )
    if any(k in title_low or k in cond_low for k in ("cutaneous squamous", "cutaneous scc", "cutaneous head and neck", "skin cancer", "basal cell")):
        if not any(mk in cond_low or mk in title_low for mk in mucosal_hn_keys):
            return "Excluded_Non_HNSCC"
    hn_keys = (
        "head and neck", "head & neck", "head/neck", "hnscc", "scchn",
        "oropharyn", "hypopharyn", "laryn", "oral cavity", "oral cancer",
        "nasopharyn", "salivary", "tongue", "tonsil", "floor of mouth", "buccal",
    )
    non_hn_keys = (
        "esophageal", "oesophageal", "esophagus", "non-small cell", "nsclc",
        "lung cancer", "cervical cancer", "anal cancer", "rectal", "colorectal",
        "breast cancer", "prostate", "glioblastoma", "pancrea", "gastric",
        "melanoma", "bladder", "sarcoma",
    )
    explicit_hn_cond = any(k in cond_low for k in hn_keys)
    explicit_hn_title = any(k in title_low for k in hn_keys)
    non_hn_cond = any(k in cond_low for k in non_hn_keys)
    non_hn_title = any(k in title_low for k in non_hn_keys)

    if (non_hn_cond or non_hn_title) and not (explicit_hn_cond or explicit_hn_title):
        return "Excluded_Non_HNSCC"
    if explicit_hn_cond or explicit_hn_title:
        return "HNSCC_Primary"
    if any(k in f["brief_sum_low"] for k in ("head and neck", "hnscc", "oropharyn", "laryn", "oral cavity")) and not (non_hn_cond or non_hn_title):
        return "HNSCC_Primary"
    return "Other_Or_Unclear"


def _classify_rt_modality(f: dict) -> str:
    has_rad_type = any(str(iv.get("type") or "").upper() == "RADIATION" for iv in f["interventions_raw"])
    int_and_ag = f["int_blob"] + " " + f["ag_blob"]
    if any(k in int_and_ag for k in ("imrt", "vmat", "3d-crt", "external beam", "ebrt", "intensity-modulated", "radiotherapy", "radiation therapy", "chemoradiation", "chemoradiotherapy", "xrt", "irradiation")):
        return "EBRT_IMRT_Definitive_Or_Adjuvant"
    if any(k in int_and_ag for k in ("sbrt", "stereotactic", "brachytherapy", "iort", "intraoperative radiation")):
        return "SBRT_Brachytherapy_Or_Focal"
    if has_rad_type:
        return "EBRT_IMRT_Definitive_Or_Adjuvant"
    if any(k in f["full_blob"] for k in ("pet/ct", "fdg-pet", "radiotracer", "dosimetry")):
        return "Diagnostic_Or_Imaging_Only"
    if _has_therapeutic_rt(f["title_low"]):
        return "EBRT_IMRT_Definitive_Or_Adjuvant"
    return "Non_RT_Or_None"


def _classify_7_fields(f: dict, terms: list[str]) -> dict:
    site = _classify_anatomical_site(f)
    rt_mod = _classify_rt_modality(f)

    # Check arm-level drug + RT presence
    rt_int_labels: list[set[str]] = []
    rt_study_wide = False
    for iv in f["interventions_raw"]:
        iv_text = f"{iv.get('name', '')} {iv.get('type', '')} {iv.get('description', '')}".lower()
        if _has_therapeutic_rt(iv_text):
            labels = {str(lb).strip() for lb in (iv.get("armGroupLabels") or []) if str(lb).strip()}
            if labels:
                rt_int_labels.append(labels)
            else:
                rt_study_wide = True

    arm_verified = False
    same_arm_rt = False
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
                if _has_therapeutic_rt(ag_text) or rt_study_wide or any(ag_label in lbs for lbs in rt_int_labels):
                    same_arm_rt = True

    t_blob = f["title_low"] + " " + " ".join(matched_ag_texts) + " " + f["brief_sum_low"]
    is_neoadj_concurrent_ldrt = any(p in f["title_low"] or p in " ".join(matched_ag_texts) for p in (
        "low-dose radiotherapy", "low dose radiotherapy", "low-dose radiation", "low dose radiation", "ldrt",
        "neoadjuvant radiotherapy", "neoadjuvant chemoradiotherapy", "neoadjuvant chemoradiation",
    ))
    is_neoadj_sys_seq = ("neoadjuvant" in f["title_low"]) and not is_neoadj_concurrent_ldrt and not any(
        c in f["title_low"] for c in ("concurrent chemoradi", "concurrent radiation", "concurrent radiotherapy")
    )
    is_post_crt_maint = any(p in f["title_low"] for p in (
        "maintenance", "after chemoradiotherapy", "after chemoradiation",
        "after treatment with chemo-radiotherapy", "post-chemoradiotherapy",
        "following chemoradiation", "following chemoradiotherapy",
        "adjuvant after", "after concurrent", "post-crt",
    ))
    is_induction_only = (
        ("induction" in f["title_low"])
        or any(p in f["title_low"] for p in ("followed by radiation", "followed by radiotherapy", "followed by chemoradi"))
    ) and not any(
        c in f["title_low"] for c in ("concurrent", "concomitant", "with radiation", "with radiotherapy", "chemoradiation")
    )
    is_rm_no_rt_int = ("recurrent" in f["cond_title_blob"] and "metastatic" in f["cond_title_blob"]) and not _has_therapeutic_rt(f["int_blob"])

    if is_post_crt_maint:
        drug_period = "Post_CRT_Maintenance_Or_Adjuvant"
        rt_period = "Prior_Completed_CRT"
        overlap = "Sequential_Neoadjuvant_Induction_or_Maintenance_Rejected"
        intent = "Adjuvant_Maintenance"
    elif is_induction_only or is_neoadj_sys_seq:
        drug_period = "Sequential_Neoadjuvant_Or_Induction_Pre_RT"
        rt_period = "Subsequent_Or_Postop_RT"
        overlap = "Sequential_Neoadjuvant_Induction_or_Maintenance_Rejected"
        intent = "Sequential_Neoadjuvant_Or_Induction"
    elif is_neoadj_concurrent_ldrt and same_arm_rt:
        drug_period = "Neoadjuvant_Concurrent_LowDose_RT"
        rt_period = "Preoperative_Or_LowDose_RT"
        overlap = "Neoadjuvant_Concurrent_LowDose_RT"
        intent = "Neoadjuvant_Concurrent_LowDose_RT"
    elif is_rm_no_rt_int:
        drug_period = "Recurrent_Metastatic_Systemic"
        rt_period = "Absent_Or_Historical"
        overlap = "No_Overlap_Or_Different_Arm"
        intent = "Palliative_Or_RM"
    elif same_arm_rt and rt_mod in {"EBRT_IMRT_Definitive_Or_Adjuvant", "SBRT_Brachytherapy_Or_Focal"}:
        drug_period = "Concurrent_With_RT"
        rt_period = "Definitive_Or_Adjuvant_RT"
        overlap = "Concurrent_Verified"
        intent = "Definitive_Or_Adjuvant_Curative"
    else:
        drug_period = "Unclear_Or_Non_RT"
        rt_period = "Absent_Or_Different_Arm"
        overlap = "No_Overlap_Or_Different_Arm"
        intent = "Unclear"

    rt_req = "Mandatory_In_Active_Arm" if same_arm_rt else ("Optional_Or_Background_Only" if _has_therapeutic_rt(t_blob) else "Not_Required_Or_Absent")

    return {
        "Anatomical_Site_Category": site,
        "RT_Modality": rt_mod,
        "Drug_Admin_Period": drug_period,
        "RT_Admin_Period": rt_period,
        "Drug_RT_Temporal_Overlap": overlap,
        "RT_Treatment_Intent": intent,
        "RT_Requirement": rt_req,
        "arm_verified": arm_verified,
        "same_arm_rt": same_arm_rt,
    }


def adjudicate_arm_a_v44(study: dict, synonyms: list[str], man_entry: dict | None) -> dict:
    f = _extract_study_fields(study)
    in_int = _match_terms(f["int_names_low"], synonyms)
    cf = _classify_7_fields(f, synonyms)

    if man_entry and man_entry.get("override_applied"):
        bucket = str(man_entry.get("verdict") or "Rejected_Manual_Exclusion")
        passed_concurrent = bucket == "Concurrent_Definitive_Adjuvant_RT"
        return {
            "f": f, **cf,
            "Study_Level_Screen_Passed": False,
            "Arm_Level_Confirmed_Passed": passed_concurrent,
            "ArmA_Bucket": bucket,
            "Adjudication_Verdict": f"MANUAL_OVERRIDE: {man_entry.get('note', bucket)}",
        }

    rt_ok = cf["RT_Modality"] in {"EBRT_IMRT_Definitive_Or_Adjuvant", "SBRT_Brachytherapy_Or_Focal"}
    site_ok = cf["Anatomical_Site_Category"] == "HNSCC_Primary"
    study_screen = bool(in_int and site_ok and rt_ok and cf["Drug_RT_Temporal_Overlap"] not in {"Sequential_Neoadjuvant_Induction_or_Maintenance_Rejected", "No_Overlap_Or_Different_Arm"})

    if not (in_int and site_ok and rt_ok):
        bucket = "Non_HNSCC_or_No_RT_Rejected"
        verdict = f"REJECTED({cf['Anatomical_Site_Category']}|{cf['RT_Modality']}|in_int={in_int})"
        arm_confirmed = False
    elif cf["Drug_RT_Temporal_Overlap"] == "Sequential_Neoadjuvant_Induction_or_Maintenance_Rejected":
        bucket = "Induction_or_PostCRT_Maintenance_Rejected"
        verdict = f"REJECTED_TEMPORAL({cf['Drug_Admin_Period']})"
        arm_confirmed = False
    elif cf["Drug_RT_Temporal_Overlap"] == "Neoadjuvant_Concurrent_LowDose_RT":
        bucket = "Neoadjuvant_Concurrent_LowDose_RT"
        verdict = "SEPARATE_BUCKET_NEOADJUVANT_CONCURRENT_LDRT"
        arm_confirmed = False
    elif cf["Drug_RT_Temporal_Overlap"] == "Concurrent_Verified" and cf["arm_verified"] and cf["same_arm_rt"]:
        bucket = "Concurrent_Definitive_Adjuvant_RT"
        verdict = "ARM_LEVEL_CONFIRMED_CONCURRENT_RT"
        arm_confirmed = True
    else:
        bucket = "Non_HNSCC_or_No_RT_Rejected"
        verdict = f"REJECTED_ARM_OR_OVERLAP({cf['Drug_RT_Temporal_Overlap']}|arm={cf['arm_verified']}|same_rt={cf['same_arm_rt']})"
        arm_confirmed = False

    return {
        "f": f, **cf,
        "Study_Level_Screen_Passed": study_screen,
        "Arm_Level_Confirmed_Passed": arm_confirmed,
        "ArmA_Bucket": bucket,
        "Adjudication_Verdict": verdict,
    }


def _has_outcome_mucositis(f: dict) -> bool:
    muc_keys = ("mucositis", "stomatitis", "oral mucositis")
    target_text = f"{f['title_low']} {f['cond_low']} {f['outcome_low']}"
    return any(k in target_text for k in muc_keys)


def adjudicate_arm_b_v44(study: dict, synonyms: list[str], man_entry: dict | None) -> dict:
    f = _extract_study_fields(study)
    in_int = _match_terms(f["int_names_low"], synonyms)
    cf = _classify_7_fields(f, synonyms)
    muc_outcome_ok = _has_outcome_mucositis(f)
    site_ok = cf["Anatomical_Site_Category"] == "HNSCC_Primary"
    rt_ok = cf["RT_Modality"] in {"EBRT_IMRT_Definitive_Or_Adjuvant", "SBRT_Brachytherapy_Or_Focal"}

    study_screen = bool(in_int and site_ok and rt_ok and muc_outcome_ok)
    if study_screen and cf["arm_verified"] and cf["same_arm_rt"]:
        arm_confirmed = True
        arm_rt_linkage = "Explicit_In_Arm"
    elif study_screen and cf["arm_verified"] and rt_ok:
        arm_confirmed = True
        arm_rt_linkage = "Uniform_CRT_Backbone_Supportive_Care"
    else:
        arm_confirmed = False
        arm_rt_linkage = "Not_Confirmed"

    if man_entry and man_entry.get("override_applied"):
        verdict = f"MANUAL_OVERRIDE_ELIGIBLE: {man_entry.get('verdict', '')}"
        return {
            "f": f, **cf,
            "Arm_RT_Linkage": arm_rt_linkage,
            "Study_Level_Screen_Passed": study_screen,
            "Arm_Level_Confirmed_Passed": arm_confirmed,
            "Adjudication_Verdict": verdict,
        }

    reasons = []
    if not in_int:
        reasons.append("protector_absent_in_interventions")
    if not site_ok:
        reasons.append(cf["Anatomical_Site_Category"])
    if not rt_ok:
        reasons.append(cf["RT_Modality"])
    if not muc_outcome_ok:
        reasons.append("no_mucositis_in_title_cond_or_outcomes")
    if study_screen and not arm_confirmed:
        reasons.append(f"arm_unconfirmed(arm={cf['arm_verified']},same_rt={cf['same_arm_rt']})")

    verdict = f"ARM_LEVEL_CONFIRMED({arm_rt_linkage})" if arm_confirmed else "; ".join(reasons)
    return {
        "f": f, **cf,
        "Arm_RT_Linkage": arm_rt_linkage,
        "Study_Level_Screen_Passed": study_screen,
        "Arm_Level_Confirmed_Passed": arm_confirmed,
        "Adjudication_Verdict": verdict,
    }


def adjudicate_pair_v44(study: dict, sens_syns: list[str], prot_syns: list[str]) -> tuple[str, bool, str, dict]:
    f = _extract_study_fields(study)
    cf = _classify_7_fields(f, sens_syns)
    sens_in_int = _match_terms(f["int_names_low"], sens_syns)
    prot_in_int = _match_terms(f["int_names_low"], prot_syns)
    site_ok = cf["Anatomical_Site_Category"] == "HNSCC_Primary"
    rt_ok = cf["RT_Modality"] in {"EBRT_IMRT_Definitive_Or_Adjuvant", "SBRT_Brachytherapy_Or_Focal"}

    if not (sens_in_int and prot_in_int):
        return "REJECTED_MISSING_BOTH_INTERVENTIONS", False, f"sens={sens_in_int}, prot={prot_in_int}", {"f": f, **cf}
    if not (site_ok and rt_ok):
        return "REJECTED_NOT_HNSCC_RT", False, f"{cf['Anatomical_Site_Category']}|{cf['RT_Modality']}", {"f": f, **cf}
    if not f["arm_groups_present"]:
        return "Manual_Arm_Review_Required", False, "armGroups absent", {"f": f, **cf}

    for ag in f["arm_groups"]:
        if str(ag.get("type") or "").upper() in {"EXPERIMENTAL", "ACTIVE_COMPARATOR", ""}:
            ag_text = " ".join([
                str(ag.get("label") or ""),
                str(ag.get("description") or ""),
                " ".join(str(x) for x in (ag.get("interventionNames") or [])),
            ]).lower()
            if _match_terms(ag_text, sens_syns) and _match_terms(ag_text, prot_syns):
                return "ADJUDICATED_SAME_ARM_PAIR", True, f"Matched in armGroup: {ag.get('label', 'unnamed')}", {"f": f, **cf}
    return "REJECTED_DIFFERENT_OR_PLACEBO_ARMS", False, "Not co-assigned in same active armGroup", {"f": f, **cf}


def evaluate_pairwise_ddi_v44(sens_key: str, sens_meta: dict, prot_key: str, prot_meta: dict) -> dict:
    p_flags = set(prot_meta.get("cyp_flags") or []) | set(prot_meta.get("hemodynamic_flags") or [])

    if sens_key == "NITROGLYCERIN" and prot_key == "BMX-001":
        return {
            "DDI_Category": "Protocol_Specific_Exclusion",
            "DDI_Confidence": "High_Protocol_Exclusion",
            "DDI_Mechanism_Summary": "Protocol-specific exclusion: NCT06532279 (NRG Phase II HNSCC CRT) excludes concurrent nitrates due to risk of precipitous hypotension",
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

    reg = json.loads((root / "config" / "arm_a_b_regulatory_registry_v44.json").read_text(encoding="utf-8"))
    man = json.loads((root / "config" / "manual_trial_adjudication_v44.json").read_text(encoding="utf-8"))
    syn_map = {
        **{k: v["ctgov_search_synonyms"] for k, v in reg["arm_a_candidates"].items()},
        **{k: v["ctgov_search_synonyms"] for k, v in reg["arm_b_protectors"].items()},
    }

    arm_a_df = pd.read_csv(processed_dir / "arm_a_drugs_vetted_v44.csv")
    arm_b_df = pd.read_csv(processed_dir / "arm_b_expanded_vetted_v44.csv")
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
        missing_q = [t for t in expected_terms if t not in query_map]
        if missing_q:
            raise ValueError(f"Snapshot missing {len(missing_q)} expected queries")
        print(f"Offline replay: loaded & verified {snap_path.name} (hash {query_hash[:12]}..., {len(query_map)} queries)")
    else:
        queries_list = []
        for idx, t in enumerate(expected_terms, 1):
            tc, sts = fetch_ctgov_paginated(t)
            item = {"query_term": t, "totalCount": tc, "studies": sts}
            queries_list.append(item)
            query_map[t] = item
            if idx % 10 == 0 or idx == len(expected_terms):
                print(f"  Fetched {idx}/{len(expected_terms)} CT.gov queries...")
            time.sleep(0.2)
        ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        snap_path = snap_dir / f"ctgov_v2_synonym_full_{ts}.json"
        snap_path.write_text(
            json.dumps({"queried_at_utc": ts, "url": CTGOV_URL, "query_hash": query_hash, "queries": queries_list}, indent=2),
            encoding="utf-8",
        )
        print(f"Saved live synonym-expanded CT.gov snapshot to {snap_path.name} (hash {query_hash[:12]}...)")

    man_a = man.get("arm_a_manual_reviews", {})
    man_b = man.get("arm_b_manual_reviews", {})
    man_pair = man.get("pair_manual_reviews", {})
    adj_rows = []

    arm_a_sum_rows = []
    arm_a_counts = {}
    for s in sens_list:
        term = arm_a_terms[s]
        qobj = query_map[term]
        sts = qobj.get("studies", [])
        syns = syn_map[s]
        conc_ncts, neoadj_ncts, maint_ncts, rej_ncts = set(), set(), set(), set()
        for st in sts:
            nct_tmp = ((st.get("protocolSection") or {}).get("identificationModule") or {}).get("nctId", "")
            mr = man_a.get(nct_tmp) if (nct_tmp in man_a and man_a[nct_tmp].get("agent") == s) else None
            res = adjudicate_arm_a_v44(st, syns, mr)
            f = res["f"]
            nct = f["nct_id"]
            b = res["ArmA_Bucket"]
            if b == "Concurrent_Definitive_Adjuvant_RT":
                conc_ncts.add(nct)
            elif b == "Neoadjuvant_Concurrent_LowDose_RT":
                neoadj_ncts.add(nct)
            elif b == "Induction_or_PostCRT_Maintenance_Rejected":
                maint_ncts.add(nct)
            else:
                rej_ncts.add(nct)

            adj_rows.append({
                "Query_Type": "ArmA_HNSCC_Concurrent_RT", "Query_Target": s, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                "Anatomical_Site_Category": res["Anatomical_Site_Category"],
                "RT_Modality": res["RT_Modality"],
                "Drug_Admin_Period": res["Drug_Admin_Period"],
                "RT_Admin_Period": res["RT_Admin_Period"],
                "Drug_RT_Temporal_Overlap": res["Drug_RT_Temporal_Overlap"],
                "RT_Treatment_Intent": res["RT_Treatment_Intent"],
                "RT_Requirement": res["RT_Requirement"],
                "ArmGroups_Present": f["arm_groups_present"],
                "Arm_Verified": res["arm_verified"],
                "Same_Arm_RT_Verified": res["same_arm_rt"],
                "Arm_RT_Linkage": "Explicit_In_Arm" if res["same_arm_rt"] else "Not_Confirmed",
                "Study_Level_Screen_Passed": res["Study_Level_Screen_Passed"],
                "Arm_Level_Confirmed_Passed": res["Arm_Level_Confirmed_Passed"],
                "ArmA_Bucket": b,
                "Manually_Reviewed": bool(mr and mr.get("manually_reviewed")),
                "Manual_Override_Applied": bool(mr and mr.get("override_applied")),
                "Adjudication_Verdict": res["Adjudication_Verdict"],
            })

        arm_a_counts[s] = len(conc_ncts)
        arm_a_sum_rows.append({
            "Sensitizer_Drug": s,
            "Retrieved_Records": int(qobj.get("totalCount", len(sts))),
            "Concurrent_Definitive_Adjuvant_RT": len(conc_ncts),
            "Neoadjuvant_Concurrent_LowDose_RT": len(neoadj_ncts),
            "Induction_or_PostCRT_Maintenance_Rejected": len(maint_ncts),
            "Non_HNSCC_or_No_RT_Rejected": len(rej_ncts),
            "Adjudicated_Concurrent_NCT_List": "; ".join(sorted(conc_ncts)),
            "Adjudicated_Neoadjuvant_NCT_List": "; ".join(sorted(neoadj_ncts)),
        })

    arm_b_sum_rows = []
    arm_b_counts = {}
    for p in prot_list:
        term = arm_b_terms[p]
        qobj = query_map[term]
        sts = qobj.get("studies", [])
        syns = syn_map[p]
        study_ncts, arm_ncts, man_rev_ncts, ov_ncts = set(), set(), set(), set()
        for st in sts:
            nct_tmp = ((st.get("protocolSection") or {}).get("identificationModule") or {}).get("nctId", "")
            mr = man_b.get(nct_tmp) if (nct_tmp in man_b and man_b[nct_tmp].get("agent") == p) else None
            res = adjudicate_arm_b_v44(st, syns, mr)
            f = res["f"]
            nct = f["nct_id"]
            if res["Study_Level_Screen_Passed"]:
                study_ncts.add(nct)
            if res["Arm_Level_Confirmed_Passed"]:
                arm_ncts.add(nct)
            if mr and mr.get("manually_reviewed"):
                man_rev_ncts.add(nct)
                if mr.get("override_applied"):
                    ov_ncts.add(nct)

            adj_rows.append({
                "Query_Type": "ArmB_Mucositis_RT", "Query_Target": p, "Query_Term": term,
                "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                "Anatomical_Site_Category": res["Anatomical_Site_Category"],
                "RT_Modality": res["RT_Modality"],
                "Drug_Admin_Period": res["Drug_Admin_Period"],
                "RT_Admin_Period": res["RT_Admin_Period"],
                "Drug_RT_Temporal_Overlap": res["Drug_RT_Temporal_Overlap"],
                "RT_Treatment_Intent": res["RT_Treatment_Intent"],
                "RT_Requirement": res["RT_Requirement"],
                "ArmGroups_Present": f["arm_groups_present"],
                "Arm_Verified": res["arm_verified"],
                "Same_Arm_RT_Verified": res["same_arm_rt"],
                "Arm_RT_Linkage": res["Arm_RT_Linkage"],
                "Study_Level_Screen_Passed": res["Study_Level_Screen_Passed"],
                "Arm_Level_Confirmed_Passed": res["Arm_Level_Confirmed_Passed"],
                "ArmA_Bucket": "",
                "Manually_Reviewed": bool(mr and mr.get("manually_reviewed")),
                "Manual_Override_Applied": bool(mr and mr.get("override_applied")),
                "Adjudication_Verdict": res["Adjudication_Verdict"],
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
            term = pair_terms[(s, p)]
            qobj = query_map[term]
            sts = qobj.get("studies", [])
            valid_n = 0
            for st in sts:
                verdict, arm_v, reason, res = adjudicate_pair_v44(st, syn_map[s], syn_map[p])
                f = res["f"]
                nct = f["nct_id"]
                mr = man_pair.get(nct) if (nct in man_pair and man_pair[nct].get("agent") == f"{s}+{p}") else None
                if verdict == "ADJUDICATED_SAME_ARM_PAIR" and not (mr and mr.get("override_applied") and mr.get("verdict") != "ADJUDICATED_SAME_ARM_PAIR"):
                    valid_n += 1
                adj_rows.append({
                    "Query_Type": "Dual_Pair_HNSCC", "Query_Target": f"{s}+{p}", "Query_Term": term,
                    "Raw_TotalCount": qobj.get("totalCount", 0), "NCT_ID": nct, "Title": f["title"],
                    "Anatomical_Site_Category": res["Anatomical_Site_Category"],
                    "RT_Modality": res["RT_Modality"],
                    "Drug_Admin_Period": res["Drug_Admin_Period"],
                    "RT_Admin_Period": res["RT_Admin_Period"],
                    "Drug_RT_Temporal_Overlap": res["Drug_RT_Temporal_Overlap"],
                    "RT_Treatment_Intent": res["RT_Treatment_Intent"],
                    "RT_Requirement": res["RT_Requirement"],
                    "ArmGroups_Present": f["arm_groups_present"],
                    "Arm_Verified": arm_v, "Same_Arm_RT_Verified": arm_v,
                    "Arm_RT_Linkage": "Explicit_In_Arm" if arm_v else "Not_Confirmed",
                    "Study_Level_Screen_Passed": verdict == "ADJUDICATED_SAME_ARM_PAIR",
                    "Arm_Level_Confirmed_Passed": verdict == "ADJUDICATED_SAME_ARM_PAIR",
                    "ArmA_Bucket": "",
                    "Manually_Reviewed": bool(mr and mr.get("manually_reviewed")),
                    "Manual_Override_Applied": bool(mr and mr.get("override_applied")),
                    "Adjudication_Verdict": f"{mr['verdict']}: {reason}" if mr else f"{verdict}: {reason}",
                })
            pair_counts[(s, p)] = valid_n

    adj_df = pd.DataFrame(adj_rows)
    adj_df.to_csv(processed_dir / "trial_adjudication_ctgov_v44.csv", index=False)
    pd.DataFrame(arm_a_sum_rows).to_csv(processed_dir / "arm_a_ctgov_summary_v44.csv", index=False)
    pd.DataFrame(arm_b_sum_rows).to_csv(processed_dir / "arm_b_ctgov_summary_v44.csv", index=False)

    ddi_rows = []
    merged_rows = []
    for _, sa in arm_a_df.iterrows():
        s_key = sa["drug_key"]
        s_meta = reg["arm_a_candidates"][s_key]
        for _, sb in arm_b_pool.iterrows():
            p_key = sb["Drug_Name"]
            p_meta = reg["arm_b_protectors"][p_key]
            ddi = evaluate_pairwise_ddi_v44(s_key, s_meta, p_key, p_meta)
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

    pd.DataFrame(ddi_rows).to_csv(processed_dir / "ddi_pairwise_v44.csv", index=False)
    pd.DataFrame(merged_rows).to_csv(outputs_dir / "manuscript_therapeutic_ratio_matrix_v44.csv", index=False)
    print(f"Adjudicated {len(adj_df)} CT.gov records (unique NCTs: {adj_df['NCT_ID'].nunique()})")


if __name__ == "__main__":
    main()
