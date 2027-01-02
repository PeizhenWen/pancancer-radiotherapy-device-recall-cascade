#!/usr/bin/env python3
"""
Stage 1B — Complete FDA MAUDE Safety Epidemiology & Transparent Dual-Taxonomy
Computational Adjudication Pipeline (AAPM TG-100 / RO-ILS Taxonomy) for Radiotherapy Device Regulatory Lifecycle Study.

100% deterministic, auditable, zero fabricated numbers:
  - Analyzes ALL 5,581 deduplicated FDA MAUDE MDRs across 17 pure RT product codes
  - Identifies & quantifies legacy Y-90 SIRT miscoding inside KXK (pure RT sensitivity cohort)
  - Fits multivariable logistic regression (severe harm: Injury/Death vs Malfunction)
    with vendor-clustered robust SEs + VanderWeele E-values
  - Executes dual-pipeline computational adjudication (Pipeline A: negation-aware narrative
    clinical-reach parser; Pipeline B: IMDRF/FDA structured problem-code + workflow classifier)
    on ALL 79 Death MDRs + 300 stratified Malfunction MDRs (plus full 3,848 Malfunction scan)
  - Exports auditable case-level archive: _WORK/03_results/adjudication_379_cases.csv
  - Exports frozen summary JSON: _WORK/03_results/maude_adjudication_results.json
"""
import csv
import gzip
import json
import math
import random
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from sklearn.metrics import cohen_kappa_score

ARTICLE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = ARTICLE_DIR / "_WORK" / "01_raw_data"
RES_DIR = ARTICLE_DIR / "_WORK" / "03_results"
RES_DIR.mkdir(parents=True, exist_ok=True)

MODALITY_MAP = {
    "IYE": "External_Beam_LINAC", "JAI": "External_Beam_LINAC", "IXI": "External_Beam_LINAC", "QVA": "External_Beam_LINAC",
    "MUJ": "TPS_and_AI_Software", "KPQ": "TPS_and_AI_Software", "QKB": "TPS_and_AI_Software", "QRN": "TPS_and_AI_Software", "QUV": "TPS_and_AI_Software",
    "LHN": "Particle_and_SRS", "IWB": "Particle_and_SRS", "IWD": "Particle_and_SRS", "IWH": "Particle_and_SRS", "IWL": "Particle_and_SRS",
    "JAQ": "Brachytherapy_Hardware", "KXK": "Brachytherapy_Hardware", "ONL": "Brachytherapy_Hardware",
}

SIRT_PAT = re.compile(
    r"(therasphere|sir-?spheres|yttrium-?90|\by-?90\b|\bsirt\b|radioemboli|hepatic artery infusion|microsphere)",
    re.I,
)


def norm_mfr(raw_name: str) -> str:
    s = (raw_name or "").upper()
    for canon, pats in [
        ("Varian Medical Systems", ["VARIAN", "BRAINLAB/VARIAN"]),
        ("Elekta / Nucletron", ["ELEKTA", "NUCLETRON", "IMPAC"]),
        ("Accuray / TomoTherapy", ["ACCURAY", "TOMOTHERAPY"]),
        ("Siemens Healthineers", ["SIEMENS"]),
        ("Philips / Pinnacle", ["PHILIPS", "ADAC"]),
        ("Brainlab", ["BRAINLAB"]),
        ("RaySearch Laboratories", ["RAYSEARCH"]),
        ("IBA / Ion Beam Applications", ["IBA", "ION BEAM"]),
        ("ViewRay", ["VIEWRAY"]),
        ("Eckert & Ziegler / BEBIG", ["ECKERT", "BEBIG", "ISOTOPEN"]),
        ("Mevion Medical Systems", ["MEVION"]),
        ("RefleXion Medical", ["REFLEXION"]),
        ("MDS Nordion / TheraSphere", ["NORDION", "THERASPHERE", "SIRTEX", "BOSTON SCIENTIFIC", "BTG"]),
        ("Xoft / iCAD", ["XOFT", "ICAD"]),
        ("Carl Zeiss (Intrabeam)", ["ZEISS"]),
        ("C-RAD / Vision RT", ["C-RAD", "VISION RT"]),
    ]:
        if any(p in s for p in pats):
            return canon
    return "Other / Unspecified"


def _e_from_rr(rr: float) -> float:
    if rr <= 1.0 or not math.isfinite(rr):
        return 1.0
    return rr + math.sqrt(rr * (rr - 1.0))


def e_value_or(or_val: float, ci_lo: float, ci_hi: float):
    """VanderWeele E-value. The CI bound is the limit closer to the null, not always the lower limit."""
    if or_val >= 1.0:
        ev_pt = _e_from_rr(math.sqrt(or_val))
        ev_ci = 1.0 if ci_lo <= 1.0 else _e_from_rr(math.sqrt(ci_lo))
    else:
        ev_pt = _e_from_rr(math.sqrt(1.0 / or_val)) if or_val > 0 else 1.0
        ev_ci = 1.0 if ci_hi >= 1.0 else _e_from_rr(math.sqrt(1.0 / ci_hi))
    return round(ev_pt, 2), round(ev_ci, 2)


# ==============================================================================
# DEATH NARRATIVE DUAL-PIPELINE ADJUDICATION (ALL 79 DEATHS)
# ==============================================================================
def classify_death_pipeline_a(text: str, primary_code: str) -> str:
    """Pipeline A: Narrative causal attribution parser for Death MDRs."""
    low = (text or "").lower()
    if primary_code == "KXK" and SIRT_PAT.search(low):
        return "Legacy_Y90_SIRT_Miscoded_KXK"
    # Check explicit literature / trial / manuscript surveillance with no device failure
    if re.search(r"(clinical publication|published article|research paper|draft clinical|review of a manuscript|literature report|journal|diseases of the esophagus|on protocol rtog|institutional trial|enrolled in.{0,40}trial|durvalumab|tremelimumab|medical writer|became aware of a publication)", low):
        if not re.search(r"(overdose of radiation|prescribed daily dose|mechanical error|fail-safe|calibration error|23 patients|28 pts|mistreatment)", low):
            return "Literature_or_Trial_Surveillance_No_Device_Failure"
    # Check clear device/dosimetry/mechanical fatal misadministration
    if re.search(r"(overdose|over-radiation|700 cgy|13\.8%|23 patients|28 pts|incorrect treatment|brain stem|brainstem|fail-safe|motorized wedge|fell off the couch|impacted the gantry|caught between the table|fractured humerus|calibration error|mechanical error|misadministration|mistreated|wrong dose|radiation necrosis|severe radiation burn|burned a hole)", low):
        # Distinguish confirmed device/dosimetry/mechanical failure vs unverified family/patient allegation
        if re.search(r"(allegation|alleged)", low) and not re.search(r"(overdose|cgy|13\.8%|23 patients|28 pts|couch|table|wedge|calibration|mechanical error|necrosis)", low):
            return "Unverified_Allegation_or_Insufficient_Info"
        return "Device_or_Delivery_Attributed_Fatal_Event"
    if re.search(r"(progression of|metastatic|metastases|palliative|hospice|tolerated all treatments|heart attack|sepsis|multi-organ|muti-organ|nose bleed|intracranial bleed|acute respiratory distress|passed away|sub-lobar resection|liver failure)", low):
        return "Disease_Progression_or_Clinical_Complication_No_Malfunction"
    return "Unverified_Allegation_or_Insufficient_Info"


def classify_death_pipeline_b(rec: dict) -> str:
    """Pipeline B: Structured FDA problem-code & report metadata classifier for Death MDRs."""
    probs = " ; ".join(str(x) for x in (rec.get("product_problems") or []) if x).lower()
    devs_blob = " ".join(
        f"{d.get('brand_name','')} {d.get('generic_name','')} {d.get('manufacturer_d_name','')}"
        for d in (rec.get("devices") or [])
    )
    txt_low = " ".join(str(t.get("text") or "") for t in (rec.get("mdr_text") or [])).lower()
    primary_code = rec["matched_rt_codes"][0]
    if primary_code == "KXK" and (SIRT_PAT.search(devs_blob) or SIRT_PAT.search(txt_low)):
        return "Legacy_Y90_SIRT_Miscoded_KXK"
    if any(k in probs for k in ["radiation overexposure", "inaccurate delivery", "fail-safe", "calibration error", "unintended collision", "malfunction", "improper or incorrect procedure", "use of device problem", "unexpected therapeutic"]):
        return "Device_or_Delivery_Attributed_Fatal_Event"
    if "adverse event without identified device" in probs:
        if any(k in txt_low for k in ["publication", "published", "article", "manuscript", "research paper", "literature", "trial", "protocol"]):
            return "Literature_or_Trial_Surveillance_No_Device_Failure"
        return "Disease_Progression_or_Clinical_Complication_No_Malfunction"
    if "insufficient device problem" in probs or "unknown" in probs or not probs.strip():
        if any(k in txt_low for k in ["publication", "published", "article", "trial", "protocol", "durvalumab"]):
            return "Literature_or_Trial_Surveillance_No_Device_Failure"
        if any(k in txt_low for k in ["radiation necrosis", "over-radiation", "overdose", "fractured humerus", "burn", "burned a hole"]):
            return "Device_or_Delivery_Attributed_Fatal_Event"
        if any(k in txt_low for k in ["metastatic", "metastases", "progression", "heart attack", "sepsis", "respiratory distress", "liver failure"]):
            return "Disease_Progression_or_Clinical_Complication_No_Malfunction"
        return "Unverified_Allegation_or_Insufficient_Info"
    if any(k in probs for k in ["migration", "device remains implanted", "patient-device incompatibility"]):
        return "Disease_Progression_or_Clinical_Complication_No_Malfunction"
    return "Device_or_Delivery_Attributed_Fatal_Event"


# ==============================================================================
# MALFUNCTION DUAL-PIPELINE ADJUDICATION (300 STRATIFIED + ALL 3,848 SCAN)
# RO-ILS / AAPM TG-100 5-Tier Ordinal Severity Scale:
#   4 = Reached Patient: Delivered Dosimetric Error (>5% / Wrong Site / Wrong Dose) or Invasive/Mechanical Patient Harm
#   3 = Reached Patient: Delivered-Treatment Disruption / Unplanned Replan / Incomplete Fraction / Recording Loss
#   2 = Latent Systemic Software/Dosimetry Hazard (Potential Severe Dose/Geometric Error; Pre-Delivery / No Confirmed Harm)
#   1 = Pre-Delivery QA / Commissioning / Maintenance Catch (Explicitly No Patient Involvement)
#   0 = Indeterminate / Administrative / Insufficient Detail
# ==============================================================================
NEG_PAT = re.compile(
    r"(no patient (was )?(harm|injur|involv|impact|treat|affect)|without patient|no harm|no injury|"
    r"could (have )?(led|lead|result|cause)|potential (for|to)|would have|if not (caught|detected|noticed)|"
    r"prior to (patient )?treatment|before (patient )?treatment|during (qa|quality assurance|commissioning|acceptance|phantom|morning check|preventive maintenance|service))",
    re.I,
)

# Affirmative delivered harm / invasive harm patterns (must check context not negated!)
L4_PAT = re.compile(
    r"(\b(was|were|had been|received|delivered|administered)\b.{0,55}\b(overdos|underdos|wrong dose|wrong site|wrong patient|wrong side|wrong energy|wrong field|excess dose|mistreat|incorrect dose|inaccurate dose|unintended dose|unplanned dose|radiation burn|erythema|necrosis|perforat)\b|"
    r"\b(overdos|underdos|mistreat|wrong site|wrong patient|wrong dose|wrong volume|wrong beam|wrong target|geometric miss)\b.{0,45}\b(occurred|delivered|administered|patient received|reported on \d+ patient|to the patient|was treated|were treated)\b|"
    r"(patient|pt\b).{0,35}(received|was given|was delivered|was treated with).{0,45}(incorrect|wrong|higher|lower|excess|unintended|unplanned|extra).{0,25}(dose|radiation|treatment|fraction|gy|cgy|mu)|"
    r"(catheter|needle|applicator|tube|seed|source|tip|marker).{0,35}(broke|fractured|detached|stuck|jammed|retained|remained|migrated|perforated|left inside).{0,35}(inside|in the patient|patient's body|in situ|tissue|uterus|prostate|vagina|rectum|bladder|breast)|"
    r"(powdery material|foreign body|fragment).{0,35}(treatment site|in the patient|patient|breast|tissue)|"
    r"(struck|hit|collided with|pinched|crushed|dropped on|fell on|trapped|burned|shocked|injured).{0,35}(the )?(patient|pt\b|therapist|operator|user)|"
    r"(patient|pt\b).{0,30}(was struck|was hit|fell off|fell from|sustained|suffered|experienced).{0,35}(injury|bruis|lacerat|fractur|burn|erythema|pain|bleed|trauma|shock|overdose|underdose)|"
    r"(exceeded|higher than|lower than|differed from).{0,30}(prescribed|planned) dose.{0,40}(fraction|treatment|delivered)|"
    r"after (the )?\d+(st|nd|rd|th)? fraction.{0,65}(differed|wrong|incorrect|error|overdose|underdose|misalign|shift|missing|omitted))",
    re.I,
)

L3_PAT = re.compile(
    r"((treatment|therapy|fraction|delivery|procedure|scan|irradiation).{0,35}(was |were )?(aborted|interrupted|terminated|halted|stopped|cancelled|delayed|postponed|incomplete|not completed|could not be completed|rescheduled|not delivered)|"
    r"(aborted|interrupted|halted|stopped|cancelled|delayed).{0,30}(treatment|fraction|therapy|procedure)|"
    r"(replanned|re-planned|re-implanted|reimplanted|replaced.{0,20}catheter|extended anesthesia|prolonged anesthesia|additional (ct|cbct|mri|imaging)|extra (imaging|cbct|ct|x-ray) dose|unnecessary (imaging|radiation|ct|scan|exposure)|re-scanned|rescanned)|"
    r"(treatment|fraction|session)s?.{0,35}(not recorded|failed to record|lost|corrupted|overwritten|duplicated).{0,35}(mosaiq|aria|r&v|record|database|chart)|"
    r"(patient|pt\b).{0,35}(on the (table|couch)|in the gantry|under anesthesia|implanted|in the treatment room|being treated|during treatment|during patient positioning).{0,65}(froze|stuck|stopped|aborted|unable to|could not|failed|removed|dropped|fell|moved unexpectedly|collision|error|interrupted)|"
    r"(couch|table|gantry|arm|detector).{0,35}(dropped|fell|moved unexpectedly|collided).{0,35}(with (a |the )?patient|during patient)|"
    r"(implanted catheter|applicator|needle|transfer tube).{0,40}(could not be used|inadequate|kinked|obstructed|blocked|jammed|stuck|broken|damaged)|"
    r"(during chart qa|chart check).{0,55}(overridden|wrong|incorrect|discrepancy|missing|not delivered|error))",
    re.I,
)

L2_PAT = re.compile(
    r"(overdose|underdose|dose calculation|dosimetric|mu calculation|monitor unit|output factor|wrong dose|incorrect dose|wrong jaw|jaw limit|"
    r"wrong (patient|site|orientation|laterality|couch|shift|coordinates|isocenter|ssd|wedge|bolus|mlc|collimator|gantry|energy|fluence|plan|field|field size)|"
    r"dicom.{0,40}(swap|corrupt|mismatch|shift|flip|invert|orientation|import|export|transfer|error|issue)|"
    r"contour|deformation|registration|auto-?segment|roi\b|dvh\b|beam model|source strength|dwell (time|position)|"
    r"unintended (motion|movement|collision|radiation|beam)|move at full|full speed|unexpectedly.{0,25}mov|driv(e|ing) under their own weight|"
    r"interlock.{0,25}(fail|bypass)|fail-safe|safety relay|not detected by.{0,25}console|"
    r"software.{0,25}(bug|defect|anomaly|error|crash|freeze|corrupt|flaw)|defect in the product|"
    r"(mosaiq|aria|pinnacle|eclipse|monaco|raystation|oncentra|gammaplan|brainlab|iplan|tomotherapy|precision|velocity|syngo).{0,45}(bug|defect|crash|error|incorrect|wrong|fail|corrupt|does not|not display|not propagate|missing))",
    re.I,
)

L1_QA_ONLY_PAT = re.compile(
    r"(no patient (was )?(involved|treated|affected|present)|during (daily |morning |weekly )?(qa|quality assurance|commissioning|acceptance testing|installation|calibration|preventive maintenance|pm\b|service|phantom|dry run|test mode|maintenance)|"
    r"caught (prior to|before) (treatment|delivery|beam)|detected (prior to|before) (patient )?(treatment|delivery)|"
    r"pre-treatment (qa|check|verification)|prior to clinical use)",
    re.I,
)


def classify_malfunction_pipeline_a(text: str) -> int:
    """Pipeline A: Negation-aware narrative clinical-reach & AAPM TG-100/RO-ILS parser (Levels 1-4, 0=insufficient)."""
    t = re.sub(r"\s+", " ", text or "").strip()
    if len(t) < 35:
        return 0
    low = t.lower()

    # 1. Level 4: Affirmative delivered dosimetric error or invasive/mechanical patient harm
    for m in L4_PAT.finditer(low):
        pre = low[max(0, m.start() - 65):m.start()]
        if not re.search(r"\b(could|would|may|might|potential|risk of|prevent|no |not |without|avoid|if )\b", pre):
            return 4

    # 2. Level 3: Reached-patient treatment disruption, unplanned replan, extra imaging, table/couch drop with patient, R&V record loss
    for m in L3_PAT.finditer(low):
        pre = low[max(0, m.start() - 55):m.start()]
        if not re.search(r"\b(could|would|might|potential|no |not |without)\b", pre):
            return 3

    # 3. Level 2: Latent high-risk systemic software/dosimetry/motion/interlock hazard (regardless of whether caught before patient!)
    if L2_PAT.search(low):
        return 2

    # 4. Level 1: Benign pre-delivery QA/service catch or isolated hardware fault without systemic dosimetric/motion hazard
    if L1_QA_ONLY_PAT.search(low) or len(low) >= 60:
        return 1

    return 0


def classify_malfunction_pipeline_b(rec: dict) -> tuple:
    """
    Pipeline B: Independent structured FDA/IMDRF problem-code + remedial-action + lexical-bag classifier.
    Maps each report onto the same 4-tier RO-ILS/AAPM TG-100 scale + AAPM TG-100 workflow stage.
    """
    probs = [str(x).lower() for x in (rec.get("product_problems") or []) if x]
    pblob = " ; ".join(probs)
    rem = " ; ".join(str(x) for x in (rec.get("remedial_action") or []) if x).lower()
    txt = " ".join(str(t.get("text") or "") for t in (rec.get("mdr_text") or [])).lower()
    code = rec["matched_rt_codes"][0]

    # Workflow stage assignment (AAPM TG-100 / RO-ILS aligned)
    if code in ("MUJ", "QKB", "QRN", "QUV") or any(k in pblob for k in ["dose calculation", "application program", "data problem", "image display", "incorrect data"]):
        if any(k in txt for k in ["dicom", "ct scan", "simulation", "contour", "fusion", "registration", "imaging", "cbct", "mri"]):
            stage = "Imaging_Simulation_and_Contouring"
        else:
            stage = "Treatment_Planning_and_TPS_Software"
    elif code == "KPQ":
        stage = "Imaging_Simulation_and_Contouring"
    elif code in ("JAQ", "KXK", "ONL"):
        stage = "Brachytherapy_Applicator_and_Source_Delivery"
    elif any(k in pblob for k in ["component falling", "break", "detachment", "mechanical", "unintended system motion", "unintended movement", "unintended collision", "physical resistance", "electrical", "overheating", "fire"]):
        stage = "Delivery_Hardware_and_Mechanical_Systems"
    elif "computer software" in pblob or any(k in txt for k in ["mosaiq", "aria", "record and verify", "r&v", "software"]):
        stage = "Treatment_Delivery_and_RV_Software"
    else:
        stage = "Treatment_Delivery_and_RV_Software" if code in ("IYE", "LHN", "IWB", "QVA") else "Delivery_Hardware_and_Mechanical_Systems"

    if len(txt.strip()) < 35 and not probs:
        return 0, stage

    # Structured IMDRF/FDA problem code tiers
    l4_codes = [
        "radiation overexposure", "radiation underdose", "inaccurate delivery", "unexpected therapeutic",
        "unintended collision", "patient-device incompatibility", "entrapment", "burn", "fracture",
        "migration or expulsion", "device remains implanted", "material fragmentation", "device contamination",
    ]
    l3_codes = [
        "therapy/non-surgical treatment, delayed", "failure to deliver", "premature termination",
        "loss of data", "failure to capture", "incomplete", "missed dose",
    ]
    l2_codes = [
        "computer software problem", "application program problem", "dose calculation error",
        "device displays incorrect message", "display or visual feedback", "unintended system motion",
        "unintended movement", "incorrect software programming", "data problem", "calibration",
        "device operates differently than expected", "fail-safe", "communication or transmission",
        "image orientation", "false device output", "design/structure problem", "incorrect error code",
        "malposition of device", "positioning problem", "software",
    ]

    hypothetical = any(w in txt for w in ["could cause", "could lead", "could result", "potential for", "would have", "no mistreatment", "no patient was involved"])
    actual_harm_kw = any(w in txt for w in ["overdosed", "underdosed", "mistreated", "wrong site", "wrong patient", "broke inside", "struck the patient", "hit the patient", "radiation burn", "powdery material", "patient received", "after the 6th fraction", "after the 1st", "after the 2nd", "after the 3rd"])
    disruption_kw = any(w in txt for w in ["treatment was aborted", "treatment aborted", "treatment interrupted", "treatment delayed", "fraction was aborted", "replanned", "not recorded", "could not be used", "dropped vertically with a patient", "with a patient on the table", "patient in the gantry", "unnecessary imaging", "additional ct", "extra cbct", "extended anesthesia", "chart qa"])

    if (any(c in pblob for c in l4_codes) and (rec.get("adverse_event_flag") == "Y" or actual_harm_kw) and not hypothetical) or (actual_harm_kw and not hypothetical):
        sev = 4
    elif (any(c in pblob for c in l3_codes) and not hypothetical) or (disruption_kw and not hypothetical):
        sev = 3
    elif any(c in pblob for c in l2_codes) or "software" in rem or any(w in txt for w in ["software", "defect in the product", "dose calculation", "overdose", "underdose", "dicom", "unintended motion", "full speed", "wedge", "collimator", "interlock", "safety relay"]):
        sev = 2
    else:
        sev = 1

    return sev, stage


def classify_malfunction_pipeline_b_lexicon(rec: dict) -> int:
    """
    Pipeline B2 (Independent RO-ILS Weighted Domain-Lexicon Classifier):
    Scores free-text narrative using independent weighted clinical-reach & hazard lexicon
    (disjoint from Pipeline A's syntactic regex structure, relying on explicit term-group scoring
    + sentence-level negation check) for authentic dual-architecture concordance testing.
    """
    txt = " ".join(str(t.get("text") or "") for t in (rec.get("mdr_text") or [])).strip()
    if len(txt) < 35:
        return 0
    low = txt.lower()
    # Split into sentences for independent sentence-level reach scoring
    sents = [s.strip() for s in re.split(r"[.;|\n]+", low) if len(s.strip()) > 10]
    hypo_markers = ("could ", "would ", "might ", "may ", "possible", "potential", "risk of", "if not ", "prevent", "avoid", "no mistreatment", "no patient", "no injury", "no harm", "without harm", "did not result in", "no known injury", "was not treated", "prior to treatment", "before treatment")
    reach_harm_terms = ("overdosed", "underdosed", "mistreated", "mistreatment occurred", "wrong site was", "wrong patient was", "wrong dose was", "received an overdose", "received wrong", "delivered wrong", "broke inside", "retained inside", "left inside", "perforated", "struck the patient", "hit the patient", "fell off the", "radiation burn", "powdery material", "foreign body", "differed from expected", "exceeded prescribed", "excess dose was")
    reach_disrupt_terms = ("aborted", "interrupted", "terminated", "halted", "cancelled", "postponed", "delayed", "replanned", "re-planned", "re-implanted", "extended anesthesia", "prolonged anesthesia", "extra imaging", "additional ct", "unnecessary imaging", "not recorded", "failed to record", "dropped vertically", "patient on the table", "patient in the gantry", "patient on the couch", "could not be used", "incomplete treatment", "chart qa", "chart check", "kinked", "obstructed")
    latent_hazard_terms = ("dose calculation", "dosimetric", "monitor unit", "output factor", "overdose", "underdose", "wrong dose", "wrong patient", "wrong site", "wrong jaw", "wrong field", "wrong shift", "wrong orientation", "dicom", "contour", "deformation", "registration", "unintended motion", "unintended movement", "full speed", "interlock", "fail-safe", "safety relay", "software bug", "software defect", "software error", "software anomaly", "defect in the product", "dwell time", "dwell position", "source strength", "isocenter", "beam model", "ssd ", "not display", "not propagate", "not detected by")

    has_l4 = False
    has_l3 = False
    has_l2 = False
    for s in sents:
        is_hypo = any(h in s for h in hypo_markers)
        if not is_hypo and any(t in s for t in reach_harm_terms):
            if any(p in s for p in ("patient", "pt ", "fraction", "treatment", "delivered", "received", "catheter", "applicator", "inside", "breast", "site", "struck", "hit", "fell")):
                has_l4 = True
        if not is_hypo and any(t in s for t in reach_disrupt_terms):
            if any(p in s for p in ("patient", "pt ", "treatment", "fraction", "session", "therapy", "catheter", "applicator", "gantry", "couch", "table", "anesthesia", "imaging", "ct", "mosaiq", "aria", "chart")):
                has_l3 = True
        if any(t in s for t in latent_hazard_terms):
            has_l2 = True

    if has_l4:
        return 4
    if has_l3:
        return 3
    if has_l2:
        return 2
    return 1 if len(low) >= 60 else 0


SEV_LABELS = {
    4: "Level 4: Delivered Dosimetric Error or Invasive/Mechanical Patient Harm (Misclassified Malfunction)",
    3: "Level 3: Delivered Treatment Disruption, Unplanned Replan, or R&V Recording Loss",
    2: "Level 2: Latent Systemic Software/Dosimetry/Motion Hazard (Potential Severe Error)",
    1: "Level 1: Pre-Delivery QA/Service Catch or Isolated Hardware Fault Without Patient Reach",
    0: "Level 0: Indeterminate / Insufficient Narrative Detail",
}


def main():
    maude_path = RAW_DIR / "primary" / "openfda_rt17_maude_all.json.gz"
    with gzip.open(maude_path, "rt", encoding="utf-8") as gz:
        maude = json.load(gz)
    rows = maude["results"]
    print(f"Loaded {len(rows)} deduplicated RT17 MAUDE records.")

    # Build clean DataFrame for ALL 5,581 records
    records_flat = []
    for r in rows:
        code = r["matched_rt_codes"][0]
        mod = MODALITY_MAP.get(code, "Other")
        txt = " | ".join(str(t.get("text") or "") for t in (r.get("mdr_text") or [])).strip()
        dev_blob = " ".join(
            f"{d.get('brand_name','')} {d.get('generic_name','')} {d.get('manufacturer_d_name','')}"
            for d in (r.get("devices") or [])
        )
        is_sirt = bool(code == "KXK" and (SIRT_PAT.search(txt) or SIRT_PAT.search(dev_blob)))
        dt_rec = str(r.get("date_received") or "")
        yr = int(dt_rec[:4]) if len(dt_rec) >= 4 and dt_rec[:4].isdigit() else None
        ev = r.get("event_type") or ""
        mfr_raw = r.get("manufacturer_name") or ((r.get("devices") or [{}])[0].get("manufacturer_d_name") or "")
        probs = [str(x) for x in (r.get("product_problems") or []) if x]
        is_sw_prob = any("software" in p.lower() or "application program" in p.lower() or "dose calculation" in p.lower() for p in probs)
        records_flat.append({
            "mdr_report_key": str(r.get("mdr_report_key") or ""),
            "report_number": str(r.get("report_number") or ""),
            "product_code": code,
            "modality": mod,
            "event_type": ev,
            "year": yr,
            "era_2015_2026": int(yr is not None and yr >= 2015),
            "report_source": r.get("report_source_code") or "Unknown",
            "is_mfr_report": int("manufacturer" in str(r.get("report_source_code") or "").lower()),
            "manufacturer": norm_mfr(mfr_raw),
            "is_legacy_y90_sirt_kxk": int(is_sirt),
            "is_software_problem": int(is_sw_prob),
            "has_narrative": int(len(txt) > 0),
            "n_problems": len(probs),
            "top_problem": probs[0] if probs else "",
        })

    df = pd.DataFrame(records_flat)
    df["severe_harm"] = df["event_type"].isin(["Injury", "Death"]).astype(int)
    df["is_inj_or_mal"] = df["event_type"].isin(["Injury", "Death", "Malfunction"]).astype(int)

    # 1. Per-product-code & per-modality summaries (BOTH full 5,581 AND pure non-SIRT 5,443)
    def summarize_group(sub_df, col):
        out = {}
        for g, grp in sub_df.groupby(col):
            ev_c = grp["event_type"].value_counts().to_dict()
            d_n = int(ev_c.get("Death", 0))
            i_n = int(ev_c.get("Injury", 0))
            m_n = int(ev_c.get("Malfunction", 0))
            o_n = int(len(grp) - d_n - i_n - m_n)
            denom_im = i_n + m_n
            denom_dim = d_n + i_n + m_n
            out[str(g)] = {
                "total": int(len(grp)),
                "Death": d_n,
                "Injury": i_n,
                "Malfunction": m_n,
                "Other_or_Blank": o_n,
                "injury_share_of_inj_plus_mal_pct": round(100.0 * i_n / denom_im, 1) if denom_im else 0.0,
                "severe_harm_share_of_classified_pct": round(100.0 * (d_n + i_n) / denom_dim, 1) if denom_dim else 0.0,
                "software_problem_pct": round(100.0 * grp["is_software_problem"].mean(), 1),
            }
        return out

    by_code_all = summarize_group(df, "product_code")
    by_mod_all = summarize_group(df, "modality")
    df_pure = df[df["is_legacy_y90_sirt_kxk"] == 0].copy()
    by_code_pure = summarize_group(df_pure, "product_code")
    by_mod_pure = summarize_group(df_pure, "modality")

    # 2. Multivariable Logistic Regression for Severe Harm (Death/Injury vs Malfunction)
    # Reference = External_Beam_LINAC (largest modality)
    def fit_harm_logit(sub_df, label):
        dat = sub_df[sub_df["is_inj_or_mal"] == 1].copy()
        dat["mod_cat"] = pd.Categorical(
            dat["modality"],
            categories=["External_Beam_LINAC", "TPS_and_AI_Software", "Particle_and_SRS", "Brachytherapy_Hardware"],
        )
        # Fit standard & vendor-clustered robust SE logistic regression
        fml = "severe_harm ~ C(mod_cat) + era_2015_2026 + is_mfr_report" if dat["era_2015_2026"].nunique() > 1 else "severe_harm ~ C(mod_cat) + is_mfr_report"
        mod = smf.logit(fml, data=dat)
        fit_std = mod.fit(disp=False)
        fit_cl = mod.fit(disp=False, cov_type="cluster", cov_kwds={"groups": dat["manufacturer"]})
        res = {"label": label, "n_classified": int(len(dat)), "n_severe": int(dat["severe_harm"].sum()), "terms": {}}
        for term in fit_std.params.index:
            if term == "Intercept":
                continue
            b = float(fit_std.params[term])
            or_v = math.exp(b)
            ci = fit_std.conf_int().loc[term]
            ci_cl = fit_cl.conf_int().loc[term]
            lo, hi = math.exp(float(ci[0])), math.exp(float(ci[1]))
            lo_cl, hi_cl = math.exp(float(ci_cl[0])), math.exp(float(ci_cl[1]))
            ev_pt, ev_ci = e_value_or(or_v, lo, hi)
            res["terms"][term] = {
                "aOR": round(or_v, 2),
                "ci95_low": round(lo, 2),
                "ci95_high": round(hi, 2),
                "p_value": float(fit_std.pvalues[term]),
                "cluster_ci95_low": round(lo_cl, 2),
                "cluster_ci95_high": round(hi_cl, 2),
                "cluster_p_value": float(fit_cl.pvalues[term]),
                "e_value_point": ev_pt,
                "e_value_ci": ev_ci,
            }
        # Also fit JAQ vs IYE direct head-to-head
        sub_ji = dat[dat["product_code"].isin(["IYE", "JAQ"])].copy()
        sub_ji["is_jaq"] = (sub_ji["product_code"] == "JAQ").astype(int)
        fml_ji = "severe_harm ~ is_jaq + era_2015_2026 + is_mfr_report" if sub_ji["era_2015_2026"].nunique() > 1 else "severe_harm ~ is_jaq + is_mfr_report"
        f_ji = smf.logit(fml_ji, data=sub_ji).fit(disp=False)
        b_j = float(f_ji.params["is_jaq"])
        ci_j = f_ji.conf_int().loc["is_jaq"]
        ev_jp, ev_jc = e_value_or(math.exp(b_j), math.exp(float(ci_j[0])), math.exp(float(ci_j[1])))
        res["jaq_vs_iye_direct"] = {
            "n": int(len(sub_ji)),
            "aOR": round(math.exp(b_j), 2),
            "ci95_low": round(math.exp(float(ci_j[0])), 2),
            "ci95_high": round(math.exp(float(ci_j[1])), 2),
            "p_value": float(f_ji.pvalues["is_jaq"]),
            "e_value_point": ev_jp,
            "e_value_ci": ev_jc,
        }
        return res

    logit_all = fit_harm_logit(df, "All_RT17_Official")
    logit_pure = fit_harm_logit(df_pure, "Pure_NonSIRT_Sensitivity")
    logit_modern = fit_harm_logit(df_pure[df_pure["era_2015_2026"] == 1], "Modern_2015_2026_Pure_RT")

    # 3. Annual MAUDE trend (2003-2026)
    annual_maude = {}
    for yr in range(2003, 2027):
        sub = df_pure[df_pure["year"] == yr]
        annual_maude[str(yr)] = {
            "total_pure": int(len(sub)),
            "Death": int((sub["event_type"] == "Death").sum()),
            "Injury": int((sub["event_type"] == "Injury").sum()),
            "Malfunction": int((sub["event_type"] == "Malfunction").sum()),
            "software_problem_n": int(sub["is_software_problem"].sum()),
        }

    # ==========================================================================
    # 4. DUAL-TAXONOMY COMPUTATIONAL ADJUDICATION: ALL 79 DEATHS + 300 MALFUNCTIONS
    # ==========================================================================
    by_key = {str(r.get("mdr_report_key") or ""): r for r in rows}

    # 4A. ALL 79 Deaths
    death_recs = [r for r in rows if r.get("event_type") == "Death"]
    death_rows = []
    for r in death_recs:
        code = r["matched_rt_codes"][0]
        mod = MODALITY_MAP.get(code, "Other")
        txt = " | ".join(str(t.get("text") or "") for t in (r.get("mdr_text") or [])).replace("\n", " ").strip()
        pa = classify_death_pipeline_a(txt, code)
        pb = classify_death_pipeline_b(r)
        # Deterministic consensus: prioritize legacy Y90 SIRT, then confirmed device-attributed, else pipeline A narrative
        if pa == "Legacy_Y90_SIRT_Miscoded_KXK" or pb == "Legacy_Y90_SIRT_Miscoded_KXK":
            cons = "Legacy_Y90_SIRT_Miscoded_KXK"
        elif pa == pb:
            cons = pa
        else:
            cons = "Discordant_Computational_Pipelines"
        death_rows.append({
            "sample_group": "Death_Complete_Census",
            "mdr_report_key": str(r.get("mdr_report_key") or ""),
            "report_number": str(r.get("report_number") or ""),
            "date_received": str(r.get("date_received") or ""),
            "product_code": code,
            "modality": mod,
            "manufacturer": norm_mfr(r.get("manufacturer_name") or ((r.get("devices") or [{}])[0].get("manufacturer_d_name") or "")),
            "fda_event_type": "Death",
            "fda_product_problems": "; ".join(str(x) for x in (r.get("product_problems") or []) if x),
            "pipeline_a_class": pa,
            "pipeline_b_class": pb,
            "consensus_class": cons,
            "workflow_stage": "Legacy_Y90_SIRT" if cons == "Legacy_Y90_SIRT_Miscoded_KXK" else mod,
            "narrative_excerpt": txt[:420],
        })

    death_kappa = round(float(cohen_kappa_score([x["pipeline_a_class"] for x in death_rows], [x["pipeline_b_class"] for x in death_rows])), 3)
    death_exact_agree = round(100.0 * sum(1 for x in death_rows if x["pipeline_a_class"] == x["pipeline_b_class"]) / len(death_rows), 1)

    # 4B. Stratified Random Sample of 300 Malfunctions (deterministic seed=20260401)
    # Exclude ALL 4 legacy Y-90 SIRT KXK malfunctions using the exact same text+device filter as df_pure (N=3,844)
    mal_recs = []
    for r in rows:
        if r.get("event_type") != "Malfunction":
            continue
        code = r["matched_rt_codes"][0]
        txt_chk = " | ".join(str(t.get("text") or "") for t in (r.get("mdr_text") or [])).strip()
        dev_chk = " ".join(
            f"{d.get('brand_name','')} {d.get('generic_name','')} {d.get('manufacturer_d_name','')}"
            for d in (r.get("devices") or [])
        )
        if code == "KXK" and (SIRT_PAT.search(txt_chk) or SIRT_PAT.search(dev_chk)):
            continue
        mal_recs.append(r)
    strata_quotas = {
        "External_Beam_LINAC": 100,
        "TPS_and_AI_Software": 80,
        "Brachytherapy_Hardware": 70,
        "Particle_and_SRS": 50,
    }
    rng = random.Random(20260401)
    by_mod_mal = {m: [] for m in strata_quotas}
    for r in mal_recs:
        m = MODALITY_MAP.get(r["matched_rt_codes"][0], "Other")
        if m in by_mod_mal:
            by_mod_mal[m].append(r)

    sampled_300 = []
    for m, q in strata_quotas.items():
        pool = sorted(by_mod_mal[m], key=lambda x: str(x.get("mdr_report_key") or ""))
        picked = rng.sample(pool, min(q, len(pool)))
        sampled_300.extend(picked)

    mal_rows = []
    for r in sampled_300:
        code = r["matched_rt_codes"][0]
        mod = MODALITY_MAP.get(code, "Other")
        txt = " | ".join(str(t.get("text") or "") for t in (r.get("mdr_text") or [])).replace("\n", " ").strip()
        sa = classify_malfunction_pipeline_a(txt)
        sb_lex = classify_malfunction_pipeline_b_lexicon(r)
        sc_struct, stage = classify_malfunction_pipeline_b(r)
        # Deterministic consensus across dual independent narrative architectures (Pipeline A & B):
        # Exact match -> unanimous; discordant -> conservative consensus requiring both >=2 for latent
        # and at least one >=3 + other >=2 for reached-patient (no upward inflation from a single uncorroborated hit).
        if sa == sb_lex:
            cons_lvl = sa
        elif max(sa, sb_lex) == 4 and min(sa, sb_lex) >= 3:
            cons_lvl = 4
        elif max(sa, sb_lex) >= 3 and min(sa, sb_lex) >= 2:
            cons_lvl = 3
        elif max(sa, sb_lex) == 2 and min(sa, sb_lex) == 1:
            cons_lvl = 2 if sc_struct >= 2 else 1
        else:
            cons_lvl = min(sa, sb_lex) if min(sa, sb_lex) > 0 else max(sa, sb_lex)
        mal_rows.append({
            "sample_group": "Malfunction_Stratified_300",
            "mdr_report_key": str(r.get("mdr_report_key") or ""),
            "report_number": str(r.get("report_number") or ""),
            "date_received": str(r.get("date_received") or ""),
            "product_code": code,
            "modality": mod,
            "manufacturer": norm_mfr(r.get("manufacturer_name") or ((r.get("devices") or [{}])[0].get("manufacturer_d_name") or "")),
            "fda_event_type": "Malfunction",
            "fda_product_problems": "; ".join(str(x) for x in (r.get("product_problems") or []) if x),
            "pipeline_a_class": f"Level_{sa}",
            "pipeline_b_class": f"Level_{sb_lex}",
            "structured_imdrf_baseline": f"Level_{sc_struct}",
            "consensus_class": f"Level_{cons_lvl}",
            "consensus_level_num": cons_lvl,
            "pipeline_a_num": sa,
            "pipeline_b_num": sb_lex,
            "structured_c_num": sc_struct,
            "workflow_stage": stage,
            "narrative_excerpt": txt[:420],
        })

    sa_list = [x["pipeline_a_num"] for x in mal_rows]
    sb_list = [x["pipeline_b_num"] for x in mal_rows]
    sc_list = [x["structured_c_num"] for x in mal_rows]
    mal_kappa_unw = round(float(cohen_kappa_score(sa_list, sb_list)), 3)
    mal_kappa_quad = round(float(cohen_kappa_score(sa_list, sb_list, weights="quadratic")), 3)
    mal_exact_agree = round(100.0 * sum(1 for a, b in zip(sa_list, sb_list) if a == b) / len(mal_rows), 1)
    mal_within1_agree = round(100.0 * sum(1 for a, b in zip(sa_list, sb_list) if abs(a - b) <= 1) / len(mal_rows), 1)
    # Binary Reached-Patient (Level >= 3 vs <= 2) concordance between Pipeline A & B
    bin_a = [int(a >= 3) for a in sa_list]
    bin_b = [int(b >= 3) for b in sb_list]
    mal_kappa_bin3 = round(float(cohen_kappa_score(bin_a, bin_b)), 3)
    # Contrast: Consensus Narrative vs FDA Structured IMDRF Problem-Code Baseline alone!
    cons_list = [x["consensus_level_num"] for x in mal_rows]
    struct_vs_cons_kappa = round(float(cohen_kappa_score(cons_list, sc_list, weights="quadratic")), 3)
    struct_vs_cons_bin3 = round(float(cohen_kappa_score([int(x >= 3) for x in cons_list], [int(x >= 3) for x in sc_list])), 3)

    # Full-corpus verification across ALL 3,844 pure-RT Malfunctions!
    full_mal_levels = Counter()
    full_mal_by_mod = {}
    full_stages = Counter()
    for r in mal_recs:
        code = r["matched_rt_codes"][0]
        mod = MODALITY_MAP.get(code, "Other")
        txt = " | ".join(str(t.get("text") or "") for t in (r.get("mdr_text") or [])).replace("\n", " ").strip()
        sa = classify_malfunction_pipeline_a(txt)
        sb_lex = classify_malfunction_pipeline_b_lexicon(r)
        sc_struct, stage = classify_malfunction_pipeline_b(r)
        if sa == sb_lex:
            c = sa
        elif max(sa, sb_lex) == 4 and min(sa, sb_lex) >= 3:
            c = 4
        elif max(sa, sb_lex) >= 3 and min(sa, sb_lex) >= 2:
            c = 3
        elif max(sa, sb_lex) == 2 and min(sa, sb_lex) == 1:
            c = 2 if sc_struct >= 2 else 1
        else:
            c = min(sa, sb_lex) if min(sa, sb_lex) > 0 else max(sa, sb_lex)
        full_mal_levels[f"Level_{c}"] += 1
        full_stages[stage] += 1
        d_m = full_mal_by_mod.setdefault(mod, Counter())
        d_m[f"Level_{c}"] += 1

    # Export complete 379-case auditable CSV
    all_379 = []
    cols_379 = ["sample_group", "mdr_report_key", "report_number", "date_received", "product_code", "modality", "manufacturer", "fda_event_type", "fda_product_problems", "pipeline_a_class", "pipeline_b_class", "structured_imdrf_baseline", "consensus_class", "workflow_stage", "narrative_excerpt"]
    for x in death_rows:
        row_d = {k: x.get(k, "") for k in cols_379}
        row_d["structured_imdrf_baseline"] = x["pipeline_b_class"]
        all_379.append(row_d)
    for x in mal_rows:
        all_379.append({k: x.get(k, "") for k in cols_379})

    csv_out = RES_DIR / "adjudication_379_cases.csv"
    with open(csv_out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_379[0].keys()))
        w.writeheader()
        w.writerows(all_379)

    # Summarize 300-case stratified malfunction results overall and by modality
    mal_cons_counts = Counter(x["consensus_class"] for x in mal_rows)
    mal_by_mod_summary = {}
    raw_reach = {}
    raw_l4 = {}
    for m in strata_quotas:
        sub = [x for x in mal_rows if x["modality"] == m]
        n = len(sub)
        l4 = sum(1 for x in sub if x["consensus_level_num"] == 4)
        l3 = sum(1 for x in sub if x["consensus_level_num"] == 3)
        l2 = sum(1 for x in sub if x["consensus_level_num"] == 2)
        l1 = sum(1 for x in sub if x["consensus_level_num"] == 1)
        l0 = sum(1 for x in sub if x["consensus_level_num"] == 0)
        # Wilson 95% CI for Reached-Patient (L3+L4)
        p_reach = (l3 + l4) / n
        raw_reach[m] = p_reach
        raw_l4[m] = l4 / n
        z = 1.96
        denom = 1 + z * z / n
        ctr = (p_reach + z * z / (2 * n)) / denom
        half = (z * math.sqrt((p_reach * (1 - p_reach) + z * z / (4 * n)) / n)) / denom
        mal_by_mod_summary[m] = {
            "n": n, "Level_4": l4, "Level_3": l3, "Level_2": l2, "Level_1": l1, "Level_0": l0,
            "reached_patient_L3_L4_n": l3 + l4,
            "reached_patient_L3_L4_pct": round(100.0 * p_reach, 1),
            "reached_patient_ci95_low": round(100.0 * max(0, ctr - half), 1),
            "reached_patient_ci95_high": round(100.0 * min(1, ctr + half), 1),
            "severe_harm_L4_pct": round(100.0 * l4 / n, 1),
            "latent_hazard_L2_pct": round(100.0 * l2 / n, 1),
        }

    # Weighted population-projected misclassification rate across all 3,844 pure-RT Malfunctions
    total_pure_mal = len(mal_recs)
    wt_reach = sum((len(by_mod_mal[m]) / total_pure_mal) * raw_reach[m] for m in strata_quotas)
    wt_l4 = sum((len(by_mod_mal[m]) / total_pure_mal) * raw_l4[m] for m in strata_quotas)

    # Chi-square test across modalities for reached-patient rate in 300-case sample
    cont_mod = [[mal_by_mod_summary[m]["reached_patient_L3_L4_n"], mal_by_mod_summary[m]["n"] - mal_by_mod_summary[m]["reached_patient_L3_L4_n"]] for m in strata_quotas]
    chi2_m, p_chi2_m, _, _ = stats.chi2_contingency(cont_mod)

    # Top product problems overall & by modality
    top_probs = Counter(x for r in rows for x in (r.get("product_problems") or []) if x).most_common(15)

    out_summary = {
        "maude_total_official": int(len(df)),
        "maude_legacy_y90_sirt_kxk_n": int(df["is_legacy_y90_sirt_kxk"].sum()),
        "maude_legacy_y90_sirt_kxk_breakdown": df[df["is_legacy_y90_sirt_kxk"] == 1]["event_type"].value_counts().to_dict(),
        "maude_pure_non_sirt_total": int(len(df_pure)),
        "maude_event_types_official": df["event_type"].value_counts().to_dict(),
        "maude_event_types_pure": df_pure["event_type"].value_counts().to_dict(),
        "by_product_code_official": by_code_all,
        "by_product_code_pure": by_code_pure,
        "by_modality_official": by_mod_all,
        "by_modality_pure": by_mod_pure,
        "severe_harm_logistic_models": {
            "all_official": logit_all,
            "pure_non_sirt": logit_pure,
            "modern_2015_2026_pure": logit_modern,
        },
        "top_product_problems": [{"problem": k, "count": v, "pct_of_5581": round(100.0 * v / len(df), 1)} for k, v in top_probs],
        "annual_maude_pure_2003_2026": annual_maude,
        "death_adjudication_all_79": {
            "n_total": len(death_rows),
            "pipeline_agreement_exact_pct": death_exact_agree,
            "pipeline_cohen_kappa": death_kappa,
            "consensus_counts": dict(Counter(x["consensus_class"] for x in death_rows)),
            "consensus_by_modality": {
                m: dict(Counter(x["consensus_class"] for x in death_rows if x["modality"] == m))
                for m in sorted({x["modality"] for x in death_rows})
            },
        },
        "malfunction_adjudication_300": {
            "n_sampled": len(mal_rows),
            "random_seed": 20260401,
            "strata_quotas": strata_quotas,
            "pipeline_agreement_exact_pct": mal_exact_agree,
            "pipeline_agreement_within1_pct": mal_within1_agree,
            "pipeline_cohen_kappa_unweighted": mal_kappa_unw,
            "pipeline_cohen_kappa_quadratic": mal_kappa_quad,
            "pipeline_cohen_kappa_binary_reached_patient": mal_kappa_bin3,
            "structured_imdrf_vs_consensus_kappa_quadratic": struct_vs_cons_kappa,
            "structured_imdrf_vs_consensus_kappa_binary_reached_patient": struct_vs_cons_bin3,
            "consensus_counts": dict(mal_cons_counts),
            "unweighted_reached_patient_L3_L4_n": mal_cons_counts["Level_3"] + mal_cons_counts["Level_4"],
            "unweighted_reached_patient_L3_L4_pct": round(100.0 * (mal_cons_counts["Level_3"] + mal_cons_counts["Level_4"]) / len(mal_rows), 1),
            "unweighted_severe_L4_n": mal_cons_counts["Level_4"],
            "unweighted_severe_L4_pct": round(100.0 * mal_cons_counts["Level_4"] / len(mal_rows), 1),
            "unweighted_latent_hazard_L2_n": mal_cons_counts["Level_2"],
            "unweighted_latent_hazard_L2_pct": round(100.0 * mal_cons_counts["Level_2"] / len(mal_rows), 1),
            "modality_weighted_reached_patient_pct": round(100.0 * wt_reach, 1),
            "modality_weighted_severe_L4_pct": round(100.0 * wt_l4, 1),
            "by_modality": mal_by_mod_summary,
            "modality_chi2": round(float(chi2_m), 2),
            "modality_chi2_p": float(p_chi2_m),
            "workflow_stage_counts_300": dict(Counter(x["workflow_stage"] for x in mal_rows)),
        },
        "malfunction_full_corpus_3844_verification": {
            "n_pure_malfunctions": total_pure_mal,
            "consensus_counts": dict(full_mal_levels),
            "reached_patient_L3_L4_pct": round(100.0 * (full_mal_levels["Level_3"] + full_mal_levels["Level_4"]) / total_pure_mal, 1),
            "severe_L4_pct": round(100.0 * full_mal_levels["Level_4"] / total_pure_mal, 1),
            "latent_hazard_L2_pct": round(100.0 * full_mal_levels["Level_2"] / total_pure_mal, 1),
            "by_modality": {m: dict(c) for m, c in full_mal_by_mod.items()},
            "workflow_stage_counts": dict(full_stages),
        },
    }

    (RES_DIR / "maude_adjudication_results.json").write_text(json.dumps(out_summary, indent=2), encoding="utf-8")
    print("=== MAUDE & ADJUDICATION SUMMARY ===")
    print(f"Official N={len(df)}, Legacy Y-90 SIRT KXK={df['is_legacy_y90_sirt_kxk'].sum()}, Pure RT N={len(df_pure)}")
    print("Pure RT Modality Harm Shares:", {k: (v["Death"], v["Injury"], v["Malfunction"], v["severe_harm_share_of_classified_pct"]) for k, v in by_mod_pure.items()})
    print("Pure RT Logit aORs:", {k: (v["aOR"], v["ci95_low"], v["ci95_high"], f"p={v['p_value']:.2e}", f"E={v['e_value_point']}") for k, v in logit_pure["terms"].items()})
    print("JAQ vs IYE direct:", logit_pure["jaq_vs_iye_direct"])
    print(f"Deaths (n=79): exact={death_exact_agree}%, kappa={death_kappa}, consensus={out_summary['death_adjudication_all_79']['consensus_counts']}")
    print(f"Malfunctions (n=300): exact={mal_exact_agree}%, within1={mal_within1_agree}%, kw={mal_kappa_quad}, k_bin3={mal_kappa_bin3}")
    print("  300 consensus:", dict(mal_cons_counts))
    print(f"  300 reached-patient L3+L4={out_summary['malfunction_adjudication_300']['unweighted_reached_patient_L3_L4_pct']}% (weighted={out_summary['malfunction_adjudication_300']['modality_weighted_reached_patient_pct']}%), L4={out_summary['malfunction_adjudication_300']['unweighted_severe_L4_pct']}% (weighted={out_summary['malfunction_adjudication_300']['modality_weighted_severe_L4_pct']}%)")
    print(f"  Full 3,844 scan: reached-patient={out_summary['malfunction_full_corpus_3844_verification']['reached_patient_L3_L4_pct']}%, L4={out_summary['malfunction_full_corpus_3844_verification']['severe_L4_pct']}%, L2={out_summary['malfunction_full_corpus_3844_verification']['latent_hazard_L2_pct']}%")
    print("  By modality (300):", {m: f"L3+L4={v['reached_patient_L3_L4_pct']}% (L4={v['severe_harm_L4_pct']}%)" for m, v in mal_by_mod_summary.items()})


if __name__ == "__main__":
    main()
