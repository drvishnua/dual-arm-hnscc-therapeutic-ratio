"""Automated integrity test suite for v4.8 pipeline (14-value CT.gov status taxonomy, decoupled eligibility, bindings, RT backbone, DDI & gate dominance)."""

import importlib.util
import json
from pathlib import Path
import sys
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent


def _load_mod(name: str, rel_path: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel_path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


m07 = _load_mod("m07_v48", "scripts/07_ddi_and_ctri.py")
m09 = _load_mod("m09_v48", "scripts/09_tighten_depmap_and_score.py")


def test_all_14_official_ctgov_statuses_and_invalid_rejected():
    expected_14 = {
        "RECRUITING", "ACTIVE_NOT_RECRUITING", "ENROLLING_BY_INVITATION", "NOT_YET_RECRUITING",
        "COMPLETED", "TERMINATED", "SUSPENDED", "WITHDRAWN",
        "AVAILABLE", "NO_LONGER_AVAILABLE", "TEMPORARILY_NOT_AVAILABLE",
        "APPROVED_FOR_MARKETING", "WITHHELD", "UNKNOWN",
    }
    assert m07.OFFICIAL_CTGOV_OVERALL_STATUSES == expected_14
    for st in expected_14:
        for has_res in (False, True):
            cat = m07.classify_registry_status_v48(st, has_res)
            assert cat in m07.REGISTRY_STATUS_CATEGORIES_V48

    assert m07.classify_registry_status_v48("COMPLETED", True) == "Completed_With_Results"
    assert m07.classify_registry_status_v48("COMPLETED", False) == "Completed_No_Results"
    assert m07.classify_registry_status_v48("TERMINATED", True) == "Terminated_With_Results"
    assert m07.classify_registry_status_v48("TERMINATED", False) == "Terminated_No_Results"

    with pytest.raises(ValueError):
        m07.classify_registry_status_v48("INVALID_STATUS", False)


def test_decoupled_status_vs_eligibility_exclusion():
    adj_df = pd.read_csv(ROOT / "processed" / "trial_adjudication_ctgov_v48.csv")
    # Synthetic zero-enrolment SUSPENDED and TERMINATED checks
    for st_raw, expected_cat in [("SUSPENDED", "Suspended"), ("TERMINATED", "Terminated_No_Results")]:
        study = {
            "hasResults": False,
            "protocolSection": {
                "identificationModule": {"nctId": "NCT99999999", "briefTitle": "Head and neck radiation trial"},
                "statusModule": {"overallStatus": st_raw},
                "designModule": {"enrollmentInfo": {"count": 0}},
                "conditionsModule": {"conditions": ["Head and Neck Squamous Cell Carcinoma"]},
                "armsInterventionsModule": {"interventions": [{"name": "Cetuximab", "type": "DRUG"}]},
            },
        }
        res = m07.adjudicate_arm_a_v47(study, ["cetuximab"], None)
        f = res["f"]
        assert f["registry_status_category"] == expected_cat
        assert f["has_participants"] is False
        excl = m07._derive_eligibility_exclusion_reason("ArmA_HNSCC_Concurrent_RT", res, f)
        assert excl == "Excluded_Zero_Enrolment_Terminated_Or_Suspended"

    # Real snapshot check: WITHDRAWN and any zero-enrolment TERMINATED/SUSPENDED remain cleanly separated
    wd_df = adj_df[adj_df["Original_ClinicalTrials_Status"] == "WITHDRAWN"]
    assert len(wd_df) == 16
    assert (wd_df["Registry_Status_Category"] == "Withdrawn").all()
    assert (wd_df["Eligibility_Exclusion_Reason"] == "Excluded_Withdrawn").all()

    zero_ts = adj_df[
        adj_df["Original_ClinicalTrials_Status"].isin(["TERMINATED", "SUSPENDED"])
        & (adj_df["Has_Participants"] == False)
    ]
    if len(zero_ts) > 0:
        assert (zero_ts["Registry_Status_Category"] != "Withdrawn").all()
        assert (zero_ts["Eligibility_Exclusion_Reason"] == "Excluded_Zero_Enrolment_Terminated_Or_Suspended").all()


def test_summary_accounting_and_enrolling_by_invitation():
    adj_df = pd.read_csv(ROOT / "processed" / "trial_adjudication_ctgov_v48.csv")
    assert len(adj_df) == 290
    assert adj_df["NCT_ID"].nunique() == 286
    assert set(adj_df["Registry_Status_Category"]).issubset(set(m07.REGISTRY_STATUS_CATEGORIES_V48))

    enr_inv = adj_df[adj_df["Registry_Status_Category"] == "Enrolling_By_Invitation"]
    assert len(enr_inv) == 2
    assert set(enr_inv["Original_ClinicalTrials_Status"]) == {"ENROLLING_BY_INVITATION"}

    arm_b = pd.read_csv(ROOT / "processed" / "arm_b_ctgov_summary_v48.csv")
    status_cols = [
        "Recruiting", "Active_Not_Recruiting", "Enrolling_By_Invitation", "Not_Yet_Recruiting",
        "Completed_With_Results", "Completed_No_Results", "Terminated_With_Results", "Terminated_No_Results",
        "Suspended", "Withdrawn", "Expanded_Access_Or_Withheld", "Unknown",
    ]
    for col in status_cols + ["Excluded_Withdrawn", "Excluded_Zero_Enrolment_Terminated_Or_Suspended"]:
        assert col in arm_b.columns


def test_manual_adjudication_bindings_and_timeline_sync():
    man = json.loads((ROOT / "config" / "manual_trial_adjudication_v48.json").read_text(encoding="utf-8"))
    assert len(man["entries"]) == 29
    adj_df = pd.read_csv(ROOT / "processed" / "trial_adjudication_ctgov_v48.csv")
    for nct in ("NCT01566435", "NCT00599131"):
        sub = adj_df[(adj_df["NCT_ID"] == nct) & (adj_df["Query_Type"] == "ArmA_HNSCC_Concurrent_RT")]
        assert len(sub) == 1
        row = sub.iloc[0]
        assert bool(row["Manual_Override_Applied"]) is True
        for col in ("Final_Drug_Admin_Period", "Final_RT_Admin_Period", "Final_RT_Treatment_Intent"):
            assert "Sequential" not in str(row[col])


def test_universal_rt_backbone_integrity():
    study = {
        "hasResults": False,
        "protocolSection": {
            "identificationModule": {"nctId": "NCT88888888", "briefTitle": "Oral mucositis radiotherapy trial"},
            "statusModule": {"overallStatus": "COMPLETED"},
            "designModule": {"enrollmentInfo": {"count": 50}},
            "conditionsModule": {"conditions": ["Head and Neck Squamous Cell Carcinoma", "Oral Mucositis"]},
            "armsInterventionsModule": {
                "armGroups": [{"label": "Arm A", "type": "EXPERIMENTAL", "interventionNames": ["Drug: Benzydamine"]}],
                "interventions": [
                    {"name": "Benzydamine", "type": "DRUG", "armGroupLabels": ["Arm A"]},
                    {"name": "Radiation therapy", "type": "RADIATION", "armGroupLabels": []},
                ],
            },
        },
    }
    res = m07.adjudicate_arm_b_v47(study, ["benzydamine"], None)
    assert res["universal_rt_backbone_verified"] is False
    assert res["rt_arm_linkage_status"] == "Unknown_Unlabelled_RT_Intervention"
    assert res["Arm_Level_Eligibility_Adjudicated"] is False


def test_pair_ddi_precedence_and_gate_dominance():
    reg = json.loads((ROOT / "config" / "arm_a_b_regulatory_registry_v48.json").read_text(encoding="utf-8"))
    ddi_df = pd.read_csv(ROOT / "processed" / "ddi_pairwise_v48.csv")
    m09._test_ddi_precedence(ddi_df)

    # Synthetic benzydamine warning overrides 7.0 -> 0.0
    s_meta = dict(reg["arm_a_candidates"]["AFATINIB"])
    p_meta_warn = dict(reg["arm_b_protectors"]["Benzydamine"])
    p_meta_warn["cyp_flags"] = ["cyp3a4_strong_inhibitor"]
    ddi_res = m07.evaluate_pairwise_ddi_v46("AFATINIB", s_meta, "Benzydamine", p_meta_warn)
    assert float(ddi_res["Score_DDI"]) == 0.0

    # Synthetic Gate_1, Gate_2, and Gate_3 pairs with Protocol_Exclusion_Flag == True
    df_inputs = m09.load_v48_inputs(ROOT)
    for g_in, g_out in [
        ("Gate_1_No_Configured_Exclusion_Flag", "Gate_1_With_Pair_Protocol_Exclusion"),
        ("Gate_2_Antioxidant_ROS_Caution", "Gate_2_Antioxidant_ROS_Caution_With_Pair_Protocol_Exclusion"),
        ("Gate_3_Regulatory_Avoid_or_OffLabel_High_Risk", "Gate_3_Regulatory_Avoid_or_OffLabel_High_Risk_With_Pair_Protocol_Exclusion"),
    ]:
        syn = df_inputs.iloc[[0]].copy()
        syn["ArmB_Risk_Gate_Tier"] = g_in
        syn["Protocol_Exclusion_Flag"] = True
        scored = m09.compute_v48_scores(syn)
        assert scored.iloc[0]["Combined_Pair_Risk_Gate"] == g_out
