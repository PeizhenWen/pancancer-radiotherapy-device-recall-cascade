#!/usr/bin/env python3
"""
Stage 1D — Tri-National Cross-Border Regulatory Triangulation (US FDA ↔ UK MHRA ↔ Health Canada)
& Master Frozen Results Assembly (_WORK/03_results/master_results.json + _WORK/05_tables/*.csv)
Radiotherapy Device Regulatory Lifecycle Study — 100% Real Public Data, Deterministic Matching, Zero Fabrication.
"""
import csv
import gzip
import json
import math
import random
import re
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ARTICLE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = ARTICLE_DIR / "_WORK" / "01_raw_data"
PRI_DIR = RAW_DIR / "primary"
VAL_DIR = RAW_DIR / "validation"
RES_DIR = ARTICLE_DIR / "_WORK" / "03_results"
TAB_DIR = ARTICLE_DIR / "_WORK" / "05_tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)

# Strict exclusion of non-RT surgical navigation / diagnostic devices in UK MHRA & HC
NON_RT_SURG_PAT = re.compile(
    r"(spine & trauma|cranial navigation|knee|hip|orthop|ent navigation|neuro-?navigation|surgical navigation|"
    r"breast biopsy|mammograph|ultrasound|endoscop|dialysis|pacemaker|defibrillator|chromatograph|spectrometer|vacuum)",
    re.I,
)

# Canonical RT Manufacturer + Product-Family normalizers for exact deterministic cross-agency matching
MFR_PATTERNS = [
    ("Elekta / Nucletron", r"\b(elekta|nucletron|impac|leksell)\b"),
    ("Varian Medical Systems", r"\b(varian|truebeam|halcyon|ethos|clinac|vitalbeam|eclipse|aria|bravos|varisource|gammamed|trilogy)\b"),
    ("Accuray / TomoTherapy", r"\b(accuray|cyberknife|tomotherapy|radixact|precision)\b"),
    ("RaySearch Laboratories", r"\b(raysearch|raystation|raycare)\b"),
    ("Brainlab", r"\b(brainlab|exactrac|novalis|iplan|elements)\b"),
    ("Siemens Healthineers", r"\b(siemens|oncor|artiste|primus|mevatron|syngo\.via rt)\b"),
    ("Philips Medical Systems", r"\b(philips|pinnacle|adac|marlin)\b"),
    ("IBA / Ion Beam Applications", r"\b(iba|ion beam applications|proteus)\b"),
    ("ViewRay", r"\b(viewray|mridian)\b"),
    ("Mevion Medical Systems", r"\b(mevion|s250)\b"),
    ("Eckert & Ziegler / BEBIG", r"\b(eckert|bebig|saginova|multisource)\b"),
    ("Vision RT / C-RAD / SGRT", r"\b(vision rt|alignrt|c-rad|catalyst|sentinel)\b"),
    ("Carl Zeiss / Xoft / Xstrahl", r"\b(zeiss|intrabeam|xoft|xstrahl|wox)\b"),
    ("MIM / Sun Nuclear / Standard Imaging", r"\b(mim software|sun nuclear|standard imaging|lap laser)\b"),
]

# Specific RT product-family signatures (higher-specificity cross-border matching!)
FAMILY_PATTERNS = [
    ("Elekta_Unity_MRL", r"\b(unity|mr-?linac|marlin)\b"),
    ("Elekta_LINAC_Platform", r"\b(versa\s*hd|synergy|infinity|precise|axesse|harmony|evo|digital\s*(linear\s*)?accelerator|elekta\s*linac|iviewgt|xvi|agility|hexapod|modulator)\b"),
    ("Elekta_MOSAIQ_OIS", r"\b(mosaiq)\b"),
    ("Elekta_Monaco_TPS", r"\b(monaco)\b"),
    ("Elekta_GammaKnife", r"\b(gamma\s*knife|gammaplan|leksell|icon|perfexion|esprit)\b"),
    ("Elekta_Brachy_Oncentra", r"\b(flexitron|microselectron|oncentra|nucletron|intrauterine|brachytherapy|afterload|applicator|transfer tube|interstitial)\b"),
    ("Varian_TrueBeam_Edge", r"\b(truebeam|edge\b|vitalbeam|clinac|trilogy|unique|novalis\s*tx|mlc\s*120|millennium|high-?definition\s*mlc)\b"),
    ("Varian_Halcyon_Ethos", r"\b(halcyon|ethos)\b"),
    ("Varian_Eclipse_ARIA", r"\b(eclipse|aria\b|velocity|identify|portal\s*dosimetry|acuros|smartsegmentation)\b"),
    ("Varian_Brachy", r"\b(bravos|varisource|gammamed|brachyvision|afterload|applicator)\b"),
    ("Varian_ProBeam", r"\b(probeam)\b"),
    ("RaySearch_RayStation", r"\b(raystation|raycare|raysearch)\b"),
    ("Accuray_CyberKnife", r"\b(cyberknife)\b"),
    ("Accuray_Tomo_Radixact", r"\b(tomotherapy|radixact|hi-?art|tomoedge|tomohd|precision)\b"),
    ("Brainlab_RT", r"\b(exactrac|iplan|elements|novalis|brainlab)\b"),
    ("Siemens_RT", r"\b(oncor|artiste|primus|mevatron|syngo|coherence|lantis)\b"),
    ("Philips_Pinnacle", r"\b(pinnacle)\b"),
    ("IBA_Proton", r"\b(proteus|iba)\b"),
    ("ViewRay_MRIdian", r"\b(mridian|viewray)\b"),
    ("Mevion_Proton", r"\b(mevion|s250)\b"),
    ("SGRT_AlignRT_Catalyst", r"\b(alignrt|vision\s*rt|catalyst|c-rad)\b"),
    ("Brachy_Other", r"\b(brachy|afterload|iridium|ir-192|i-125|seed|applicator|catheter|intrabeam|xoft|bebig|saginova)\b"),
]

SW_PAT_XBORDER = re.compile(
    r"\b(software|tps|planning|eclipse|raystation|monaco|mosaiq|aria|pinnacle|gammaplan|oncentra|iplan|elements|"
    r"precision|velocity|dicom|algorithm|calculation|contour|firmware|version|upgrade|update|patch|r&v|record and verify|marlin)\b",
    re.I,
)


def parse_dt(s: str):
    if not s:
        return None
    s = str(s).strip()
    for fmt in ("%Y-%m-%d", "%d %B %Y", "%d %b %Y", "%B %d, %Y", "%b %d, %Y"):
        try:
            return datetime.strptime(s[:20], fmt)
        except Exception:
            pass
    m = re.search(r"(20\d{2}-\d{2}-\d{2})", s)
    if m:
        try:
            return datetime.strptime(m.group(1), "%Y-%m-%d")
        except Exception:
            pass
    return None


def norm_mfr_xb(text: str) -> str:
    low = (text or "").lower()
    for canon, pat in MFR_PATTERNS:
        if re.search(pat, low):
            return canon
    return "Other_RT_Vendor"


def norm_families(text: str) -> set:
    low = (text or "").lower()
    fams = set()
    for fam, pat in FAMILY_PATTERNS:
        if re.search(pat, low):
            fams.add(fam)
    return fams


def tokenize_defect(text: str) -> set:
    stop = {
        "the", "and", "for", "with", "that", "this", "from", "are", "was", "were", "has", "have",
        "may", "can", "not", "all", "into", "when", "during", "using", "system", "device", "medical",
        "radiation", "therapy", "radiotherapy", "patient", "treatment", "field", "safety", "notice",
        "mhra", "reference", "elekta", "varian", "limited", "systems", "inc", "ab", "ltd", "linear",
        "accelerator", "digital", "solutions", "health", "canada", "performance", "devices",
    }
    toks = set(re.findall(r"[a-z0-9]{4,}", (text or "").lower()))
    return toks - stop


def main():
    with gzip.open(PRI_DIR / "openfda_rt17_recalls_all.json.gz", "rt", encoding="utf-8") as gz:
        fda_raw = json.load(gz)["results"]
    with gzip.open(VAL_DIR / "uk_mhra_rt_full_details.json.gz", "rt", encoding="utf-8") as gz:
        uk_raw = json.load(gz)
    with gzip.open(VAL_DIR / "health_canada_rt_recalls_all.json.gz", "rt", encoding="utf-8") as gz:
        hc_raw = json.load(gz)

    # 1. Deduplicate FDA recalls to distinct recall events (res_event_number) in 2014–2026 common tri-national window
    fda_events_map = {}
    for r in fda_raw:
        ev_id = str(r.get("res_event_number") or r.get("cfres_id"))
        dt_init = parse_dt(r.get("event_date_initiated"))
        dt_pub = parse_dt(r.get("event_date_created"))
        if not dt_init:
            continue
        blob = f"{r.get('recalling_firm','')} {r.get('product_description','')} {r.get('reason_for_recall','')} {r.get('action','')}"
        if ev_id not in fda_events_map:
            fda_events_map[ev_id] = {
                "fda_event_id": ev_id,
                "date_initiated": dt_init,
                "date_published": dt_pub,
                "posting_observed": dt_pub is not None,
                "year": dt_init.year,
                "mfr": norm_mfr_xb(blob),
                "families": norm_families(blob),
                "is_software": bool("software" in (r.get("root_cause_description") or "").lower() or SW_PAT_XBORDER.search(blob)),
                "root_cause": r.get("root_cause_description") or "",
                "product_codes": {r.get("product_code", "")},
                "text": blob[:1200],
                "tokens": tokenize_defect(blob),
            }
        else:
            fda_events_map[ev_id]["product_codes"].add(r.get("product_code", ""))
            fda_events_map[ev_id]["families"] |= norm_families(blob)
            if dt_init < fda_events_map[ev_id]["date_initiated"]:
                fda_events_map[ev_id]["date_initiated"] = dt_init
            if dt_pub and (not fda_events_map[ev_id]["date_published"] or dt_pub < fda_events_map[ev_id]["date_published"]):
                fda_events_map[ev_id]["date_published"] = dt_pub
                fda_events_map[ev_id]["posting_observed"] = True

    fda_events_all = list(fda_events_map.values())
    # Common tri-national observation window: 2014-01-01 to 2026-11-25 (when GOV.UK MHRA & Health Canada archives operate!)
    fda_2014 = [e for e in fda_events_all if e["year"] >= 2014]

    # 2. Clean UK MHRA RT FSNs (strictly exclude non-RT surgical navigation!)
    uk_clean = []
    seen_uk_ref = set()
    uk_excluded_non_rt = 0
    for x in uk_raw["rt_fsn_entries"]:
        blob = f"{x.get('manufacturer_raw','')} {x.get('device_raw','')} {x.get('full_text','')}"
        if NON_RT_SURG_PAT.search(blob) and not re.search(r"\b(radiotherapy|radiation therapy|linac|linear accelerator|brachytherapy|exactrac|novalis|gamma knife|tomotherapy|cyberknife|raystation|mosaiq|monaco|eclipse|truebeam|versa hd|unity)\b", blob, re.I):
            uk_excluded_non_rt += 1
            continue
        pub_dt = parse_dt(x.get("mhra_first_published"))
        if not pub_dt:
            continue
        ref = x.get("mhra_ref") or x.get("uk_entry_id")
        if ref in seen_uk_ref:
            continue
        seen_uk_ref.add(ref)
        # Exact FSN date if day-month-year present (for internal MHRA posting delay!)
        fsn_dt_exact = parse_dt(x.get("fsn_date_text")) if re.match(r"^\d{1,2}\s+[A-Za-z]+\s+\d{4}", x.get("fsn_date_text") or "") else None
        uk_clean.append({
            "uk_id": ref,
            "date_published": pub_dt,
            "date_fsn_exact": fsn_dt_exact,
            "internal_lag_days": (pub_dt - fsn_dt_exact).days if (fsn_dt_exact and 0 <= (pub_dt - fsn_dt_exact).days <= 365) else None,
            "year": pub_dt.year,
            "alert_category": x.get("alert_category"),
            "mfr": norm_mfr_xb(blob),
            "families": norm_families(blob),
            "is_software": bool(SW_PAT_XBORDER.search(blob)),
            "device_raw": x.get("device_raw", ""),
            "text": blob[:1000],
            "tokens": tokenize_defect(blob),
        })

    # 3. Clean Health Canada RT recalls (extract ISO date from title parentheses when original_published_date blank!)
    hc_clean = []
    hc_excluded_non_rt = 0
    for x in hc_raw["rt_recalls"]:
        blob = f"{x.get('title','')} {x.get('brands','')} {x.get('companies','')} {x.get('issue_text','')}"
        if NON_RT_SURG_PAT.search(blob) and not re.search(r"\b(radiotherapy|radiation therapy|linac|linear accelerator|brachytherapy|exactrac|novalis|gamma knife|tomotherapy|cyberknife|raystation|mosaiq|monaco|eclipse|truebeam|versa hd|unity|flexitron|nucletron)\b", blob, re.I):
            hc_excluded_non_rt += 1
            continue
        dt_obs = parse_dt(x.get("original_published_date"))
        dt_title = parse_dt(x.get("title"))
        dt_start = parse_dt(x.get("recall_start_date"))
        dt_pub = dt_obs or dt_title
        if not dt_pub:
            continue
        hc_clean.append({
            "hc_id": x.get("ra_id") or x.get("hc_path"),
            "title": x.get("title", ""),
            "recall_class": x.get("recall_class") or "Archived/Unspecified",
            "date_published": dt_pub,
            "date_start": dt_start,
            "internal_lag_days": (dt_pub - dt_start).days if (dt_start and 0 <= (dt_pub - dt_start).days <= 365) else None,
            "year": dt_pub.year,
            "mfr": norm_mfr_xb(blob),
            "families": norm_families(blob),
            "is_software": bool(SW_PAT_XBORDER.search(blob)),
            "text": blob[:1000],
            "tokens": tokenize_defect(blob),
        })

    print(f"[Tri-National Cleaned Counts 2014–2026] FDA distinct events={len(fda_2014)} (all years={len(fda_events_all)}) | UK MHRA RT FSNs={len(uk_clean)} (excl non-RT={uk_excluded_non_rt}) | Health Canada RT recalls={len(hc_clean)} (excl non-RT={hc_excluded_non_rt})")

    # 4. Deterministic Cross-Border Matching (Primary window = ±180 days, Tight sensitivity = ±90 days)
    # Match criteria: SAME canonical manufacturer AND (overlapping specific product family OR >=2 shared non-generic defect tokens)
    # Greedy optimal 1-to-1 matching by smallest |delta_days| (preferring family overlap!)
    def match_two_agencies(src_list, tgt_list, src_date_key, tgt_date_key, max_days=180):
        """Identity is frozen on manufacturer, product family, and defect tokens.
        Calendar distance is an eligibility window, not the ranking score."""
        cands = []
        for i, s in enumerate(src_list):
            for j, t in enumerate(tgt_list):
                if s["mfr"] != t["mfr"] or s["mfr"] == "Other_RT_Vendor":
                    continue
                if s.get(src_date_key) is None or t.get(tgt_date_key) is None:
                    continue
                delta = (t[tgt_date_key] - s[src_date_key]).days
                if abs(delta) > max_days:
                    continue
                fam_ov = s["families"] & t["families"]
                tok_ov = s["tokens"] & t["tokens"]
                if not fam_ov and len(tok_ov) < 2:
                    continue
                score = (1000 if fam_ov else 0) + 50 * len(tok_ov)
                cands.append((score, len(tok_ov), i, j, abs(delta), delta, sorted(fam_ov)))
        cands.sort(key=lambda x: (-x[0], -x[1], x[2], x[3]))
        used_s, used_t = set(), set()
        matches = []
        for score, ntok, i, j, ad, delta, fam_ov in cands:
            if i in used_s or j in used_t:
                continue
            used_s.add(i); used_t.add(j)
            matches.append({
                "src_idx": i, "tgt_idx": j, "delta_days": delta, "abs_days": ad,
                "mfr": src_list[i]["mfr"], "shared_families": ";".join(fam_ov),
                "n_shared_tokens": ntok,
            })
        return matches

    # 4A. UK MHRA FSNs vs FDA Recalls (both FDA event_date_initiated AND FDA event_date_created [public posting date]!)
    m_uk_fda_pub_180 = match_two_agencies(uk_clean, fda_2014, "date_published", "date_published", max_days=180)
    m_uk_fda_pub_90  = match_two_agencies(uk_clean, fda_2014, "date_published", "date_published", max_days=90)
    m_uk_fda_init_180 = match_two_agencies(uk_clean, fda_2014, "date_published", "date_initiated", max_days=180)

    # 4B. Health Canada RT recalls vs FDA Recalls
    m_hc_fda_pub_180 = match_two_agencies(hc_clean, fda_2014, "date_published", "date_published", max_days=180)
    m_hc_fda_pub_90  = match_two_agencies(hc_clean, fda_2014, "date_published", "date_published", max_days=90)
    m_hc_fda_init_180 = match_two_agencies(hc_clean, fda_2014, "date_published", "date_initiated", max_days=180)

    # 4C. Health Canada vs UK MHRA direct
    m_hc_uk_180 = match_two_agencies(hc_clean, uk_clean, "date_published", "date_published", max_days=180)

    def summarize_lag(matches, n_src, n_tgt, label, src_name, tgt_name):
        # delta_days = tgt_date - src_date
        # Positive delta_days means src_name published FIRST (earlier), tgt_name lagged by +delta_days!
        # Negative delta_days means tgt_name published FIRST (earlier), src_name lagged by |delta_days|!
        if not matches:
            return {"label": label, "n_matched": 0}
        deltas = np.array([m["delta_days"] for m in matches], dtype=float)
        abs_d = np.abs(deltas)
        src_first = int(np.sum(deltas > 0))
        tgt_first = int(np.sum(deltas < 0))
        same_day  = int(np.sum(deltas == 0))
        # Wilcoxon signed-rank test vs 0
        try:
            w_stat, w_p = stats.wilcoxon(deltas[deltas != 0]) if np.any(deltas != 0) else (0.0, 1.0)
        except Exception:
            w_stat, w_p = 0.0, 1.0
        # KM synchronization rate at 30, 60, 90, 180 days among matched pairs
        sync_30  = round(100.0 * np.mean(abs_d <= 30), 1)
        sync_60  = round(100.0 * np.mean(abs_d <= 60), 1)
        sync_90  = round(100.0 * np.mean(abs_d <= 90), 1)
        sync_180 = round(100.0 * np.mean(abs_d <= 180), 1)
        return {
            "label": label,
            "n_src": n_src, "n_tgt": n_tgt, "n_matched": len(matches),
            "src_matched_pct": round(100.0 * len(matches) / max(1, n_src), 1),
            "tgt_matched_pct": round(100.0 * len(matches) / max(1, n_tgt), 1),
            "src_unmatched_blindspot_n": n_src - len(matches),
            "src_unmatched_blindspot_pct": round(100.0 * (n_src - len(matches)) / max(1, n_src), 1),
            "median_signed_delta_tgt_minus_src_days": round(float(np.median(deltas)), 1),
            "iqr_signed_delta": [round(float(np.percentile(deltas, 25)), 1), round(float(np.percentile(deltas, 75)), 1)],
            "median_abs_lag_days": round(float(np.median(abs_d)), 1),
            "iqr_abs_lag_days": [round(float(np.percentile(abs_d, 25)), 1), round(float(np.percentile(abs_d, 75)), 1)],
            "src_earlier_n": src_first, "src_earlier_pct": round(100.0 * src_first / len(matches), 1),
            "tgt_earlier_n": tgt_first, "tgt_earlier_pct": round(100.0 * tgt_first / len(matches), 1),
            "same_day_n": same_day,
            "wilcoxon_p": float(w_p),
            "sync_within_30d_pct": sync_30, "sync_within_60d_pct": sync_60,
            "sync_within_90d_pct": sync_90, "sync_within_180d_pct": sync_180,
            "signed_deltas_list": [int(x) for x in deltas],
            "abs_lags_list": [int(x) for x in abs_d],
        }

    n_fda_posted = sum(1 for e in fda_2014 if e.get("date_published") is not None)
    n_fda_missing_post = len(fda_2014) - n_fda_posted
    sum_uk_fda_pub = summarize_lag(m_uk_fda_pub_180, len(uk_clean), n_fda_posted, "UK_MHRA_vs_FDA_PublicPost_180d", "UK_MHRA", "US_FDA_Posted")
    sum_uk_fda_pub90 = summarize_lag(m_uk_fda_pub_90, len(uk_clean), n_fda_posted, "UK_MHRA_vs_FDA_PublicPost_90d", "UK_MHRA", "US_FDA_Posted")
    sum_uk_fda_init = summarize_lag(m_uk_fda_init_180, len(uk_clean), len(fda_2014), "UK_MHRA_vs_FDA_Initiated_180d", "UK_MHRA", "US_FDA_Initiated")
    sum_hc_fda_pub = summarize_lag(m_hc_fda_pub_180, len(hc_clean), n_fda_posted, "HealthCanada_vs_FDA_PublicPost_180d", "Health_Canada", "US_FDA_Posted")
    sum_hc_fda_pub90 = summarize_lag(m_hc_fda_pub_90, len(hc_clean), n_fda_posted, "HealthCanada_vs_FDA_PublicPost_90d", "Health_Canada", "US_FDA_Posted")
    sum_hc_fda_init = summarize_lag(m_hc_fda_init_180, len(hc_clean), len(fda_2014), "HealthCanada_vs_FDA_Initiated_180d", "Health_Canada", "US_FDA_Initiated")
    sum_hc_uk = summarize_lag(m_hc_uk_180, len(hc_clean), len(uk_clean), "HealthCanada_vs_UK_MHRA_180d", "Health_Canada", "UK_MHRA")

    # Sensitivity that repeats the previous error: missing FDA posting dates filled with initiation dates.
    fda_imputed = []
    for e in fda_2014:
        ee = dict(e)
        if ee["date_published"] is None:
            ee["date_published"] = ee["date_initiated"]
            ee["posting_observed"] = False
        fda_imputed.append(ee)
    m_uk_imputed = match_two_agencies(uk_clean, fda_imputed, "date_published", "date_published", max_days=180)
    sum_uk_imputed = summarize_lag(m_uk_imputed, len(uk_clean), len(fda_imputed), "UK_vs_FDA_imputed_posting_sensitivity", "UK_MHRA", "US_FDA_Imputed")
    imputed_only = [m for m in m_uk_imputed if not fda_imputed[m["tgt_idx"]].get("posting_observed")]
    observed_only = [m for m in m_uk_imputed if fda_imputed[m["tgt_idx"]].get("posting_observed")]
    sum_uk_imputed_subset = summarize_lag(imputed_only, len(uk_clean), n_fda_missing_post, "UK_pairs_using_imputed_FDA_date", "UK_MHRA", "US_FDA_Imputed")
    sum_uk_observed_subset = summarize_lag(observed_only, len(uk_clean), n_fda_posted, "UK_pairs_with_observed_FDA_posting_inside_imputed_match", "UK_MHRA", "US_FDA_Posted")

    def permutation_null(src_list, tgt_list, observed_n, n_perm=500):
        rng = random.Random(20261214)
        posted = [t for t in tgt_list if t.get("date_published") is not None]
        base_dates = [t["date_published"] for t in posted]
        counts = []
        for _ in range(n_perm):
            shuf = base_dates[:]
            rng.shuffle(shuf)
            alt = []
            for t, d in zip(posted, shuf):
                tt = dict(t)
                tt["date_published"] = d
                alt.append(tt)
            counts.append(len(match_two_agencies(src_list, alt, "date_published", "date_published", 180)))
        arr = np.array(counts, dtype=float)
        return {
            "n_perm": n_perm,
            "observed_matches": int(observed_n),
            "null_median_matches": round(float(np.median(arr)), 1),
            "null_p95_matches": round(float(np.percentile(arr, 95)), 1),
            "fraction_null_ge_observed": round(float(np.mean(arr >= observed_n)), 4),
            "perm_p_exact_plus1": round(float((np.sum(arr >= observed_n) + 1.0) / (n_perm + 1.0)), 4),
        }

    perm_uk = permutation_null(uk_clean, fda_2014, len(m_uk_fda_pub_180), n_perm=500)
    perm_hc = permutation_null(hc_clean, fda_2014, len(m_hc_fda_pub_180), n_perm=500)
    print(f"[Cross-border] FDA missing posting dates={n_fda_missing_post}/{len(fda_2014)} | UK observed matches={len(m_uk_fda_pub_180)} (perm null med={perm_uk['null_median_matches']}, p={perm_uk['perm_p_exact_plus1']}) | HC observed matches={len(m_hc_fda_pub_180)} (perm null med={perm_hc['null_median_matches']}, p={perm_hc['perm_p_exact_plus1']})")

    # Internal agency posting delays (Initiation/FSN Date -> Public Portal Posting Date)
    fda_internal_lags = [
        (e["date_published"] - e["date_initiated"]).days
        for e in fda_2014
        if e["date_published"] and e["date_initiated"] and 0 <= (e["date_published"] - e["date_initiated"]).days <= 730
    ]
    uk_internal_lags = [x["internal_lag_days"] for x in uk_clean if x["internal_lag_days"] is not None]
    hc_internal_lags = [x["internal_lag_days"] for x in hc_clean if x["internal_lag_days"] is not None]

    def med_iqr(arr):
        if not arr:
            return {"n": 0, "median": None, "iqr": [None, None]}
        a = np.array(arr, dtype=float)
        return {"n": len(a), "median": round(float(np.median(a)), 1), "iqr": [round(float(np.percentile(a, 25)), 1), round(float(np.percentile(a, 75)), 1)]}

    # Export matched pairs CSV for complete auditability!
    matched_csv_rows = []
    for m in m_uk_fda_pub_180:
        u = uk_clean[m["src_idx"]]; f = fda_2014[m["tgt_idx"]]
        matched_csv_rows.append({
            "pair_type": "UK_MHRA_vs_US_FDA", "manufacturer": m["mfr"], "shared_families": m["shared_families"],
            "n_shared_tokens": m["n_shared_tokens"],
            "agency_a_id": u["uk_id"], "agency_a_pub_date": u["date_published"].strftime("%Y-%m-%d"),
            "agency_a_device": u["device_raw"][:90],
            "agency_b_id": f["fda_event_id"], "agency_b_init_date": f["date_initiated"].strftime("%Y-%m-%d"),
            "agency_b_pub_date": f["date_published"].strftime("%Y-%m-%d"),
            "delta_fda_pub_minus_a_days": m["delta_days"],
            "delta_fda_init_minus_a_days": (f["date_initiated"] - u["date_published"]).days,
        })
    for m in m_hc_fda_pub_180:
        h = hc_clean[m["src_idx"]]; f = fda_2014[m["tgt_idx"]]
        matched_csv_rows.append({
            "pair_type": "Health_Canada_vs_US_FDA", "manufacturer": m["mfr"], "shared_families": m["shared_families"],
            "n_shared_tokens": m["n_shared_tokens"],
            "agency_a_id": h["hc_id"], "agency_a_pub_date": h["date_published"].strftime("%Y-%m-%d"),
            "agency_a_device": h["title"][:90],
            "agency_b_id": f["fda_event_id"], "agency_b_init_date": f["date_initiated"].strftime("%Y-%m-%d"),
            "agency_b_pub_date": f["date_published"].strftime("%Y-%m-%d"),
            "delta_fda_pub_minus_a_days": m["delta_days"],
            "delta_fda_init_minus_a_days": (f["date_initiated"] - h["date_published"]).days,
        })
    pd.DataFrame(matched_csv_rows).to_csv(RES_DIR / "tri_national_matched_pairs.csv", index=False)

    # Software composition across the 3 countries (2014-2026)
    sw_tri = {
        "US_FDA_2014_2026": {"n": len(fda_2014), "sw_n": sum(1 for e in fda_2014 if e["is_software"]), "sw_pct": round(100.0 * sum(1 for e in fda_2014 if e["is_software"]) / max(1, len(fda_2014)), 1)},
        "UK_MHRA_2014_2026": {"n": len(uk_clean), "sw_n": sum(1 for e in uk_clean if e["is_software"]), "sw_pct": round(100.0 * sum(1 for e in uk_clean if e["is_software"]) / max(1, len(uk_clean)), 1)},
        "Health_Canada_2014_2026": {"n": len(hc_clean), "sw_n": sum(1 for e in hc_clean if e["is_software"]), "sw_pct": round(100.0 * sum(1 for e in hc_clean if e["is_software"]) / max(1, len(hc_clean)), 1)},
    }

    # Manufacturer counts across 3 countries (2014-2026)
    mfr_tri = {
        "US_FDA": dict(Counter(e["mfr"] for e in fda_2014).most_common(10)),
        "UK_MHRA": dict(Counter(e["mfr"] for e in uk_clean).most_common(10)),
        "Health_Canada": dict(Counter(e["mfr"] for e in hc_clean).most_common(10)),
    }

    xb_results = {
        "window": "2014-01-01 to 2026-11-25",
        "counts": {
            "fda_distinct_events_all_years": len(fda_events_all),
            "fda_distinct_events_2014_2026": len(fda_2014),
            "uk_mhra_raw_pages": uk_raw["core_pages_count"],
            "uk_mhra_raw_parsed_entries": uk_raw["parsed_rt_fsn_count"],
            "uk_mhra_excluded_non_rt_surgical": uk_excluded_non_rt,
            "uk_mhra_confirmed_rt_fsns": len(uk_clean),
            "hc_candidate_pages": hc_raw["candidate_pages_discovered"],
            "hc_confirmed_rt_recalls": len(hc_clean),
            "hc_excluded_non_rt": hc_excluded_non_rt,
        },
        "internal_posting_lag_days": {
            "US_FDA_init_to_public_post": med_iqr(fda_internal_lags),
            "UK_MHRA_fsn_to_public_post": med_iqr(uk_internal_lags),
            "Health_Canada_start_to_public_post": med_iqr(hc_internal_lags),
        },
        "cross_border_matching": {
            "uk_vs_fda_public_post_180d": sum_uk_fda_pub,
            "uk_vs_fda_public_post_90d": sum_uk_fda_pub90,
            "uk_vs_fda_initiated_180d": sum_uk_fda_init,
            "hc_vs_fda_public_post_180d": sum_hc_fda_pub,
            "hc_vs_fda_public_post_90d": sum_hc_fda_pub90,
            "hc_vs_fda_initiated_180d": sum_hc_fda_init,
            "hc_vs_uk_public_post_180d": sum_hc_uk,
            "uk_vs_fda_imputed_posting_sensitivity": sum_uk_imputed,
            "uk_imputed_date_subset": sum_uk_imputed_subset,
            "uk_observed_date_subset_of_imputed_match": sum_uk_observed_subset,
            "uk_vs_fda_date_permutation": perm_uk,
            "hc_vs_fda_date_permutation": perm_hc,
            "fda_missing_public_posting_n": n_fda_missing_post,
            "fda_observed_public_posting_n": n_fda_posted,
        },
        "software_composition_tri_national": sw_tri,
        "manufacturer_distribution_tri_national": mfr_tri,
    }
    (RES_DIR / "stage1d_cross_border_results.json").write_text(json.dumps(xb_results, indent=2), encoding="utf-8")

    # ==========================================================================
    # ASSEMBLE FROZEN MASTER TRUTH JSON & PUBLICATION CSV TABLES (_WORK/05_tables/)
    # ==========================================================================
    maude_res = json.loads((RES_DIR / "maude_adjudication_results.json").read_text(encoding="utf-8"))
    dag_res   = json.loads((RES_DIR / "stage1c_descriptive_and_dag.json").read_text(encoding="utf-8"))
    surv_res  = json.loads((RES_DIR / "stage1c_survival_r_results.json").read_text(encoding="utf-8"))

    master = {
        "study_id": "Radiotherapy Device Regulatory Lifecycle Study",
        "data_cutoff": "2026-11-25",
        "maude_and_adjudication": maude_res,
        "lifecycle_and_predicate_dag": dag_res,
        "survival_and_competing_risks": surv_res,
        "tri_national_cross_border": xb_results,
    }
    (RES_DIR / "master_results.json").write_text(json.dumps(master, indent=2), encoding="utf-8")

    # Export Publication Table 1 CSV (17 Pure RT Product Codes Full Lifecycle)
    cls_list = json.loads((PRI_DIR / "openfda_rt17_classification.json").read_text(encoding="utf-8"))
    cls_name = {c["product_code"]: c["device_name"] for c in cls_list}
    cls_class = {c["product_code"]: c.get("device_class", "2") for c in cls_list}
    MOD_LABELS = {
        "External_Beam_LINAC": "External-Beam LINAC & Delivery",
        "TPS_and_AI_Software": "TPS & AI Imaging Software",
        "Particle_and_SRS": "Particle Therapy & SRS/Teletherapy",
        "Brachytherapy_Hardware": "Brachytherapy Hardware & Sources",
    }
    MOD_MAP = {
        "IYE": "External_Beam_LINAC", "JAI": "External_Beam_LINAC", "IXI": "External_Beam_LINAC", "QVA": "External_Beam_LINAC",
        "MUJ": "TPS_and_AI_Software", "KPQ": "TPS_and_AI_Software", "QKB": "TPS_and_AI_Software", "QRN": "TPS_and_AI_Software", "QUV": "TPS_and_AI_Software",
        "LHN": "Particle_and_SRS", "IWB": "Particle_and_SRS", "IWD": "Particle_and_SRS", "IWH": "Particle_and_SRS", "IWL": "Particle_and_SRS",
        "JAQ": "Brachytherapy_Hardware", "KXK": "Brachytherapy_Hardware", "ONL": "Brachytherapy_Hardware",
    }
    t1_rows = []
    for pc in sorted(MOD_MAP.keys(), key=lambda c: (-dag_res["by_product_code"][c]["k510_all"], c)):
        dc = dag_res["by_product_code"][pc]
        mo = maude_res["by_product_code_official"].get(pc, {"total": 0, "Death": 0, "Injury": 0, "Malfunction": 0, "severe_harm_share_of_classified_pct": 0.0})
        mp = maude_res["by_product_code_pure"].get(pc, mo)
        t1_rows.append({
            "Product_Code": pc,
            "FDA_Device_Name": cls_name.get(pc, ""),
            "FDA_Class": cls_class.get(pc, "2"),
            "Modality_Stack": MOD_LABELS[MOD_MAP[pc]],
            "K510_All_1976_2026": dc["k510_all"],
            "K510_Primary_2003_2026": dc["k510_ge2003"],
            "K510_Modern_2015_2026": dc["k510_2015_2026"],
            "Recalls_Total_Records": dc["recalls_total"],
            "Recalls_Distinct_Events": dc["distinct_events"],
            "Recall_Software_Pct_Finalized": dc["sw_pct_of_finalized"],
            "Recall_Software_Pct_Augmented": dc["sw_pct_augmented"],
            "MAUDE_Total_Official": mo["total"],
            "MAUDE_Deaths_Official": mo["Death"],
            "MAUDE_Injuries_Official": mo["Injury"],
            "MAUDE_Malfunctions_Official": mo["Malfunction"],
            "MAUDE_SevereHarm_Pct_PureRT": mp["severe_harm_share_of_classified_pct"],
        })
    pd.DataFrame(t1_rows).to_csv(TAB_DIR / "Table1_RT17_Lifecycle_Overview.csv", index=False)

    # Export Publication Table 2 CSV (Survival Models Summary)
    t2_rows = []
    def add_t2(model_lbl, pred_key, d_entry, metric="sHR"):
        if not d_entry: return
        t2_rows.append({
            "Model": model_lbl, "Covariate": pred_key, "Metric": metric,
            "Estimate": d_entry.get(metric) or d_entry.get("HR") or d_entry.get("sHR"),
            "CI95_Low": d_entry["ci95_low"], "CI95_High": d_entry["ci95_high"],
            "P_Value": d_entry["p_value"], "E_Value_Point": d_entry["e_value_point"], "E_Value_CI": d_entry["e_value_ci"],
        })
    fg = surv_res["fine_gray_models"]
    cx = surv_res["cox_and_ag_models"]
    for cov in ("pred_prior", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026"):
        add_t2("Fine-Gray Software Recall (Primary >=2003, N=1,077)", cov, fg["full_ge2003_sw_augmented"].get(cov), "sHR")
        add_t2("Fine-Gray Hardware/Non-SW Recall (Primary >=2003, N=1,077)", cov, fg["full_ge2003_hw_augmented"].get(cov), "sHR")
        add_t2("Cause-Specific Cox Any Recall (Primary >=2003, N=1,077)", cov, cx["cox_full_any"].get(cov), "HR")
        add_t2("Andersen-Gill Recurrent Recalls (711 Events, Device-Clustered)", cov, cx["ag_recurrent_full_device_clustered"].get(cov), "HR")
    add_t2("Time-Varying Post-Clearance Predicate Recall (Known-Pred N=875)", "post_pred_recalled_tvc", cx["cox_tvc_post_clearance_any"].get("post_pred_recalled_tvc"), "HR")
    add_t2("Time-Varying Post-Clearance Predicate Recall — Software", "post_pred_recalled_tvc", cx["cox_tvc_post_clearance_sw"].get("post_pred_recalled_tvc"), "HR")
    add_t2("Dose-Response: 1 Prior-Recalled Predicate vs 0", "pred_cnt_1", cx["cox_dose_response_any"].get("pred_cnt_1"), "HR")
    add_t2("Dose-Response: >=2 Prior-Recalled Predicates vs 0", "pred_cnt_2p", cx["cox_dose_response_any"].get("pred_cnt_2p"), "HR")
    add_t2("Modern 2015–2026 Co-Primary Cox Any Recall (N=502)", "pred_prior", cx["cox_modern_2015_2026_any"].get("pred_prior"), "HR")
    add_t2("Modern 2015–2026 Converged Fine-Gray Software Recall (Excl. Brachytherapy, n=396)", "pred_prior", fg["modern_2015_2026_kn_sw_no_brachy"].get("pred_prior"), "sHR")
    add_t2("Vendor-Clustered Sensitivity Cox Any Recall", "pred_prior", cx["cox_full_any_vendor_clustered"].get("pred_prior"), "HR")
    add_t2("Vendor-Frailty Sensitivity Cox Any Recall", "pred_prior", cx["cox_full_any_frailty"].get("pred_prior"), "HR")
    add_t2("Official 3-Cause Fine-Gray Software Recall (Excl. Under-Inv Reclass)", "pred_prior", fg["full_ge2003_sw_official"].get("pred_prior"), "sHR")
    add_t2("Post-2019 Modern Sensitivity Cox (2019–2026)", "pred_prior", cx["cox_post2019_asr_free"].get("pred_prior"), "HR")
    add_t2("Within-Manufacturer Stratified Cox, Any Recall", "pred_prior", cx.get("cox_full_manufacturer_stratified", {}).get("pred_prior"), "HR")
    add_t2("Within-Manufacturer + Modality Adjusted Cox, Any Recall", "pred_prior", cx.get("cox_full_manufacturer_modality_stratified", {}).get("pred_prior"), "HR")
    add_t2("Within-Manufacturer + Modality + Predicate Count + Year Spline Cox", "pred_prior", cx.get("cox_full_mfr_mod_npred_nsyr", {}).get("pred_prior"), "HR")
    add_t2("Within-Manufacturer Stratified Cox, Modern 2015–2026", "pred_prior", cx.get("cox_modern_manufacturer_stratified", {}).get("pred_prior"), "HR")
    add_t2("Within-Manufacturer + Modality Adjusted Cox, Modern 2015–2026", "pred_prior", cx.get("cox_modern_manufacturer_modality_stratified", {}).get("pred_prior"), "HR")
    add_t2("Named-Manufacturer Stratified Cox", "pred_prior", cx.get("cox_named_manufacturer_stratified", {}).get("pred_prior"), "HR")
    add_t2("Software Cause-Specific Cox, Modality Stratified", "pred_prior", cx.get("cox_software_modality_stratified", {}).get("pred_prior"), "HR")
    add_t2("Software Cause-Specific Cox, Manufacturer x Modality Stratified", "pred_prior", cx.get("cox_software_manufacturer_modality_stratified", {}).get("pred_prior"), "HR")
    add_t2("Modern Software Cause-Specific Cox, Modality Stratified", "pred_prior", cx.get("cox_modern_software_modality_stratified", {}).get("pred_prior"), "HR")
    add_t2("Andersen-Gill Recurrent Software Recalls, Modality Stratified", "pred_prior", cx.get("ag_recurrent_full_sw_modality_stratified", {}).get("pred_prior"), "HR")
    add_t2("Clearance-Year Spline Cox", "pred_prior", cx.get("cox_clearance_year_spline", {}).get("pred_prior"), "HR")
    add_t2("Predicate-Count Adjusted Cox", "pred_prior", cx.get("cox_full_npred_adjusted", {}).get("pred_prior"), "HR")
    if cx.get("cox_lineage_clustered"):
        add_t2("Predicate-Lineage Clustered Cox", "pred_prior", cx["cox_lineage_clustered"].get("pred_prior"), "HR")
    firth = cx.get("firth_modern_software_excluding_brachy") or {}
    if isinstance(firth, dict) and firth.get("pred_prior"):
        add_t2("Firth Penalized Modern Software Cox (Brachytherapy Excluded)", "pred_prior", firth.get("pred_prior"), "HR")
    pd.DataFrame(t2_rows).to_csv(TAB_DIR / "Table2_Survival_CompetingRisk_Models.csv", index=False)

    # Export Publication Table 3 CSV (MAUDE Dual-Taxonomy Adjudication + Tri-National Latency)
    t3_rows = [
        {"Domain": "MAUDE Deaths Census (N=79)", "Metric": "Confirmed Device/Delivery-Attributed Fatal Events", "Value": f"{maude_res['death_adjudication_all_79']['consensus_counts'].get('Device_or_Delivery_Attributed_Fatal_Event',0)}/79 ({round(100*maude_res['death_adjudication_all_79']['consensus_counts'].get('Device_or_Delivery_Attributed_Fatal_Event',0)/79,1)}%)"},
        {"Domain": "MAUDE Deaths Census (N=79)", "Metric": "Legacy Y-90 SIRT Miscoded Under KXK", "Value": f"{maude_res['death_adjudication_all_79']['consensus_counts'].get('Legacy_Y90_SIRT_Miscoded_KXK',0)}/79 ({round(100*maude_res['death_adjudication_all_79']['consensus_counts'].get('Legacy_Y90_SIRT_Miscoded_KXK',0)/79,1)}%)"},
        {"Domain": "MAUDE Deaths Census (N=79)", "Metric": "Literature/Trial Surveillance Without Device Failure", "Value": f"{maude_res['death_adjudication_all_79']['consensus_counts'].get('Literature_or_Trial_Surveillance_No_Device_Failure',0)}/79 ({round(100*maude_res['death_adjudication_all_79']['consensus_counts'].get('Literature_or_Trial_Surveillance_No_Device_Failure',0)/79,1)}%)"},
        {"Domain": "MAUDE Deaths Census (N=79)", "Metric": "Inter-Pipeline Agreement (Cohen kappa)", "Value": f"Exact {maude_res['death_adjudication_all_79']['pipeline_agreement_exact_pct']}%, kappa={maude_res['death_adjudication_all_79']['pipeline_cohen_kappa']}"},
        {"Domain": "MAUDE Malfunctions Stratified (N=300)", "Metric": "Reached Patient (Level 3+4: Disruption or Harm)", "Value": f"{maude_res['malfunction_adjudication_300']['unweighted_reached_patient_L3_L4_n']}/300 ({maude_res['malfunction_adjudication_300']['unweighted_reached_patient_L3_L4_pct']}% unweighted; {maude_res['malfunction_adjudication_300']['modality_weighted_reached_patient_pct']}% weighted; {maude_res['malfunction_full_corpus_3844_verification']['reached_patient_L3_L4_pct']}% full-corpus N=3,844)"},
        {"Domain": "MAUDE Malfunctions Stratified (N=300)", "Metric": "Latent High-Risk Systemic Software/Dosimetry Hazard (Level 2)", "Value": f"{maude_res['malfunction_adjudication_300']['unweighted_latent_hazard_L2_n']}/300 ({maude_res['malfunction_adjudication_300']['unweighted_latent_hazard_L2_pct']}%; {maude_res['malfunction_full_corpus_3844_verification']['latent_hazard_L2_pct']}% full-corpus)"},
        {"Domain": "MAUDE Malfunctions Stratified (N=300)", "Metric": "Dual-Narrative Concordance (Exact / Within-1 / Weighted kappa)", "Value": f"Exact {maude_res['malfunction_adjudication_300']['pipeline_agreement_exact_pct']}%, Within-1 {maude_res['malfunction_adjudication_300']['pipeline_agreement_within1_pct']}%, kappa_w={maude_res['malfunction_adjudication_300']['pipeline_cohen_kappa_quadratic']}"},
        {"Domain": "Cross-Border US FDA vs UK MHRA (2014-2026)", "Metric": "UK MHRA Confirmed RT FSNs Matched to FDA (±180d)", "Value": f"{sum_uk_fda_pub['n_matched']}/{sum_uk_fda_pub['n_src']} ({sum_uk_fda_pub['src_matched_pct']}%); UK-only blind spot {sum_uk_fda_pub['src_unmatched_blindspot_pct']}%"},
        {"Domain": "Cross-Border US FDA vs UK MHRA (2014-2026)", "Metric": "Public Posting Lag (FDA Posted - UK MHRA Posted)", "Value": f"Median {sum_uk_fda_pub['median_signed_delta_tgt_minus_src_days']}d (IQR {sum_uk_fda_pub['iqr_signed_delta'][0]} to {sum_uk_fda_pub['iqr_signed_delta'][1]}d); Abs lag {sum_uk_fda_pub['median_abs_lag_days']}d; UK earlier {sum_uk_fda_pub['src_earlier_pct']}%"},
        {"Domain": "Cross-Border US FDA vs Health Canada (2014-2026)", "Metric": "Health Canada RT Recalls Matched to FDA (±180d)", "Value": f"{sum_hc_fda_pub['n_matched']}/{sum_hc_fda_pub['n_src']} ({sum_hc_fda_pub['src_matched_pct']}%); Canada-only blind spot {sum_hc_fda_pub['src_unmatched_blindspot_pct']}%"},
        {"Domain": "Cross-Border US FDA vs Health Canada (2014-2026)", "Metric": "Public Posting Lag (FDA Posted - Health Canada Posted)", "Value": f"Median {sum_hc_fda_pub['median_signed_delta_tgt_minus_src_days']}d (IQR {sum_hc_fda_pub['iqr_signed_delta'][0]} to {sum_hc_fda_pub['iqr_signed_delta'][1]}d); Abs lag {sum_hc_fda_pub['median_abs_lag_days']}d"},
    ]
    pd.DataFrame(t3_rows).to_csv(TAB_DIR / "Table3_Adjudication_and_TriNational_Latency.csv", index=False)

    print("=== STAGE 1D TRI-NATIONAL CROSS-BORDER SUMMARY ===")
    print("Internal Posting Lags (days):", xb_results["internal_posting_lag_days"])
    print("UK MHRA vs FDA Public Post (±180d):", {k: v for k, v in sum_uk_fda_pub.items() if "list" not in k})
    print("UK MHRA vs FDA Initiated (±180d):", {k: v for k, v in sum_uk_fda_init.items() if "list" not in k})
    print("Health Canada vs FDA Public Post (±180d):", {k: v for k, v in sum_hc_fda_pub.items() if "list" not in k})
    print("Health Canada vs UK MHRA (±180d):", {k: v for k, v in sum_hc_uk.items() if "list" not in k})
    print("Software Composition Tri-National:", sw_tri)
    print("Saved master_results.json + Table1..Table3 CSVs!")


if __name__ == "__main__":
    main()
