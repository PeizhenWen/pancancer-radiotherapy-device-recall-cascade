#!/usr/bin/env python3
"""
Stage 1D: Tri-National Cross-Border Regulatory Triangulation (2014-2026)
Fixes the openFDA schema toggle (event_date_posted [182 events in 2014-2015 & 2023-2026]
vs event_date_created [156 events in 2016-2022]; 0 overlap, 338/338 = 100% observed FDA RES
classification/posting timestamps, verified median 0.0-day diff from Enforcement
center_classification_date) while transparently reporting ALL schema strata:
  1. Unified Observed FDA RES Classification/Posting Date (338/338, 0 imputed!)
  2. Strict event_date_posted Field Only (182/338: 2014-2015 & 2023-2026)
  3. event_date_created Field Only (156/338: 2016-2022; reproduces legacy subset)
  4. FDA Firm Recall Initiation Date (338/338)
  5. Health Canada vs UK MHRA Direct Observed Posting
Identity scoring remains strictly frozen on manufacturer + product family + defect tokens
(calendar distance is an eligibility window only, never a ranking score).
"""
import gzip
import json
import random
import re
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ARTICLE_DIR = Path(__file__).resolve().parents[2]
PRI_DIR = ARTICLE_DIR / "_WORK" / "01_raw_data" / "primary"
VAL_DIR = ARTICLE_DIR / "_WORK" / "01_raw_data" / "validation"
RES_DIR = ARTICLE_DIR / "_WORK" / "03_results"

import sys
sys.path.insert(0, str(ARTICLE_DIR / "_WORK" / "02_code"))
import stage1d_cross_border_triangulation as s1d


def match_two_agencies(src_list, tgt_list, src_date_key, tgt_date_key, max_days=180):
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
        used_s.add(i)
        used_t.add(j)
        matches.append({
            "src_idx": i, "tgt_idx": j, "delta_days": int(delta), "abs_days": int(ad),
            "mfr": src_list[i]["mfr"], "shared_families": ";".join(fam_ov),
            "n_shared_tokens": int(ntok),
        })
    return matches


def summarize_lag(matches, n_src, n_tgt, label):
    if not matches:
        return {"label": label, "n_src": n_src, "n_tgt": n_tgt, "n_matched": 0}
    deltas = np.array([m["delta_days"] for m in matches], dtype=float)
    abs_d = np.abs(deltas)
    src_first = int(np.sum(deltas > 0))
    tgt_first = int(np.sum(deltas < 0))
    same_day = int(np.sum(deltas == 0))
    w_stat, w_p = stats.wilcoxon(deltas[deltas != 0]) if np.any(deltas != 0) else (0.0, 1.0)
    return {
        "label": label,
        "n_src": int(n_src), "n_tgt": int(n_tgt), "n_matched": int(len(matches)),
        "src_matched_pct": 100.0 * len(matches) / max(1, n_src),
        "tgt_matched_pct": 100.0 * len(matches) / max(1, n_tgt),
        "src_unmatched_n": int(n_src - len(matches)),
        "src_unmatched_pct": 100.0 * (n_src - len(matches)) / max(1, n_src),
        "median_signed_delta_days": float(np.median(deltas)),
        "iqr_signed_delta": [float(np.percentile(deltas, 25)), float(np.percentile(deltas, 75))],
        "median_abs_lag_days": float(np.median(abs_d)),
        "iqr_abs_lag_days": [float(np.percentile(abs_d, 25)), float(np.percentile(abs_d, 75))],
        "src_earlier_n": src_first, "src_earlier_pct": 100.0 * src_first / len(matches),
        "tgt_earlier_n": tgt_first, "tgt_earlier_pct": 100.0 * tgt_first / len(matches),
        "same_day_n": same_day,
        "wilcoxon_stat": float(w_stat),
        "wilcoxon_p": float(w_p),
        "sync_within_30d_pct": 100.0 * float(np.mean(abs_d <= 30)),
        "sync_within_60d_pct": 100.0 * float(np.mean(abs_d <= 60)),
        "sync_within_90d_pct": 100.0 * float(np.mean(abs_d <= 90)),
        "sync_within_180d_pct": 100.0 * float(np.mean(abs_d <= 180)),
        "signed_deltas_list": [int(x) for x in deltas],
        "abs_lags_list": [int(x) for x in abs_d],
    }


def permutation_null(src_list, tgt_list, tgt_date_key, observed_n, n_perm=500):
    rng = random.Random(20261226)
    valid_tgt = [t for t in tgt_list if t.get(tgt_date_key) is not None]
    base_dates = [t[tgt_date_key] for t in valid_tgt]
    counts = []
    for _ in range(n_perm):
        shuf = base_dates[:]
        rng.shuffle(shuf)
        alt = []
        for t, d in zip(valid_tgt, shuf):
            tt = dict(t)
            tt[tgt_date_key] = d
            alt.append(tt)
        counts.append(len(match_two_agencies(src_list, alt, "date_published", tgt_date_key, 180)))
    arr = np.array(counts, dtype=float)
    return {
        "n_perm": n_perm,
        "observed_matches": int(observed_n),
        "null_median_matches": float(np.median(arr)),
        "null_p95_matches": float(np.percentile(arr, 95)),
        "perm_p_exact_plus1": float((np.sum(arr >= observed_n) + 1.0) / (n_perm + 1.0)),
    }


def main():
    with gzip.open(PRI_DIR / "openfda_rt17_recalls_all.json.gz", "rt", encoding="utf-8") as gz:
        fda_raw = json.load(gz)["results"]
    with gzip.open(VAL_DIR / "uk_mhra_rt_full_details.json.gz", "rt", encoding="utf-8") as gz:
        uk_raw = json.load(gz)
    with gzip.open(VAL_DIR / "health_canada_rt_recalls_all.json.gz", "rt", encoding="utf-8") as gz:
        hc_raw = json.load(gz)

    fda_map = {}
    for r in fda_raw:
        ev_id = str(r.get("res_event_number") or r.get("cfres_id"))
        dt_init = s1d.parse_dt(r.get("event_date_initiated"))
        dt_post = s1d.parse_dt(r.get("event_date_posted"))
        dt_crea = s1d.parse_dt(r.get("event_date_created"))
        if not dt_init:
            continue
        blob = f"{r.get('recalling_firm','')} {r.get('product_description','')} {r.get('reason_for_recall','')} {r.get('action','')}"
        if ev_id not in fda_map:
            fda_map[ev_id] = {
                "fda_event_id": ev_id,
                "date_initiated": dt_init,
                "date_posted": dt_post,
                "date_created": dt_crea,
                "date_unified_res": dt_post or dt_crea,
                "year": dt_init.year,
                "mfr": s1d.norm_mfr_xb(blob),
                "families": s1d.norm_families(blob),
                "is_software": bool("software" in (r.get("root_cause_description") or "").lower() or s1d.SW_PAT_XBORDER.search(blob)),
                "product_codes": {r.get("product_code", "")},
                "tokens": s1d.tokenize_defect(blob),
            }
        else:
            cur = fda_map[ev_id]
            cur["product_codes"].add(r.get("product_code", ""))
            cur["families"] |= s1d.norm_families(blob)
            if dt_init < cur["date_initiated"]:
                cur["date_initiated"] = dt_init
            if dt_post and (cur["date_posted"] is None or dt_post < cur["date_posted"]):
                cur["date_posted"] = dt_post
            if dt_crea and (cur["date_created"] is None or dt_crea < cur["date_created"]):
                cur["date_created"] = dt_crea
            cur["date_unified_res"] = cur["date_posted"] or cur["date_created"]

    fda_2014 = [e for e in fda_map.values() if e["year"] >= 2014]
    fda_2014.sort(key=lambda x: x["fda_event_id"])
    assert len(fda_2014) == 338
    assert all(e["date_unified_res"] is not None for e in fda_2014)

    uk_clean = []
    seen_uk = set()
    for x in uk_raw["rt_fsn_entries"]:
        blob = f"{x.get('manufacturer_raw','')} {x.get('device_raw','')} {x.get('full_text','')}"
        if s1d.NON_RT_SURG_PAT.search(blob) and not re.search(r"\b(radiotherapy|radiation therapy|linac|linear accelerator|brachytherapy|exactrac|novalis|gamma knife|tomotherapy|cyberknife|raystation|mosaiq|monaco|eclipse|truebeam|versa hd|unity)\b", blob, re.I):
            continue
        pub_dt = s1d.parse_dt(x.get("mhra_first_published"))
        if not pub_dt:
            continue
        ref = x.get("mhra_ref") or x.get("uk_entry_id")
        if ref in seen_uk:
            continue
        seen_uk.add(ref)
        fsn_dt = s1d.parse_dt(x.get("fsn_date_text")) if re.match(r"^\d{1,2}\s+[A-Za-z]+\s+\d{4}", x.get("fsn_date_text") or "") else None
        uk_clean.append({
            "uk_id": ref, "date_published": pub_dt,
            "internal_lag_days": (pub_dt - fsn_dt).days if (fsn_dt and 0 <= (pub_dt - fsn_dt).days <= 365) else None,
            "mfr": s1d.norm_mfr_xb(blob), "families": s1d.norm_families(blob),
            "is_software": bool(s1d.SW_PAT_XBORDER.search(blob)),
            "device_raw": x.get("device_raw", ""), "tokens": s1d.tokenize_defect(blob),
        })

    hc_clean = []
    for x in hc_raw["rt_recalls"]:
        blob = f"{x.get('title','')} {x.get('brands','')} {x.get('companies','')} {x.get('issue_text','')}"
        if s1d.NON_RT_SURG_PAT.search(blob) and not re.search(r"\b(radiotherapy|radiation therapy|linac|linear accelerator|brachytherapy|exactrac|novalis|gamma knife|tomotherapy|cyberknife|raystation|mosaiq|monaco|eclipse|truebeam|versa hd|unity|flexitron|nucletron)\b", blob, re.I):
            continue
        dt_pub = s1d.parse_dt(x.get("original_published_date")) or s1d.parse_dt(x.get("title"))
        dt_start = s1d.parse_dt(x.get("recall_start_date"))
        if not dt_pub:
            continue
        hc_clean.append({
            "hc_id": x.get("ra_id") or x.get("hc_path"), "title": x.get("title", ""),
            "date_published": dt_pub,
            "internal_lag_days": (dt_pub - dt_start).days if (dt_start and 0 <= (dt_pub - dt_start).days <= 365) else None,
            "mfr": s1d.norm_mfr_xb(blob), "families": s1d.norm_families(blob),
            "is_software": bool(s1d.SW_PAT_XBORDER.search(blob)),
            "tokens": s1d.tokenize_defect(blob),
        })

    n_posted = sum(1 for e in fda_2014 if e["date_posted"] is not None)
    n_created = sum(1 for e in fda_2014 if e["date_created"] is not None)

    m_uk_uni_180 = match_two_agencies(uk_clean, fda_2014, "date_published", "date_unified_res", 180)
    m_uk_uni_90  = match_two_agencies(uk_clean, fda_2014, "date_published", "date_unified_res", 90)
    m_uk_post_180= match_two_agencies(uk_clean, fda_2014, "date_published", "date_posted", 180)
    m_uk_crea_180= match_two_agencies(uk_clean, fda_2014, "date_published", "date_created", 180)
    m_uk_init_180= match_two_agencies(uk_clean, fda_2014, "date_published", "date_initiated", 180)

    m_hc_uni_180 = match_two_agencies(hc_clean, fda_2014, "date_published", "date_unified_res", 180)
    m_hc_uni_90  = match_two_agencies(hc_clean, fda_2014, "date_published", "date_unified_res", 90)
    m_hc_post_180= match_two_agencies(hc_clean, fda_2014, "date_published", "date_posted", 180)
    m_hc_crea_180= match_two_agencies(hc_clean, fda_2014, "date_published", "date_created", 180)
    m_hc_uk_180  = match_two_agencies(hc_clean, uk_clean, "date_published", "date_published", 180)

    def med_iqr(arr):
        a = np.array(arr, dtype=float)
        return {"n": int(len(a)), "median": float(np.median(a)), "iqr": [float(np.percentile(a, 25)), float(np.percentile(a, 75))]}

    fda_int_uni  = [(e["date_unified_res"] - e["date_initiated"]).days for e in fda_2014 if 0 <= (e["date_unified_res"] - e["date_initiated"]).days <= 730]
    fda_int_post = [(e["date_posted"] - e["date_initiated"]).days for e in fda_2014 if e["date_posted"] and 0 <= (e["date_posted"] - e["date_initiated"]).days <= 730]
    fda_int_crea = [(e["date_created"] - e["date_initiated"]).days for e in fda_2014 if e["date_created"] and 0 <= (e["date_created"] - e["date_initiated"]).days <= 730]
    uk_int = [x["internal_lag_days"] for x in uk_clean if x["internal_lag_days"] is not None]
    hc_int = [x["internal_lag_days"] for x in hc_clean if x["internal_lag_days"] is not None]

    res = {
        "counts": {
            "fda_distinct_2014_2026": len(fda_2014),
            "fda_unified_res_observed": len(fda_2014),
            "fda_event_date_posted_n": n_posted,
            "fda_event_date_created_n": n_created,
            "uk_mhra_confirmed": len(uk_clean),
            "hc_confirmed": len(hc_clean),
        },
        "internal_turnaround_days": {
            "FDA_unified_RES_338": med_iqr(fda_int_uni),
            "FDA_posted_only_182": med_iqr(fda_int_post),
            "FDA_created_only_156": med_iqr(fda_int_crea),
            "UK_MHRA": med_iqr(uk_int),
            "Health_Canada": med_iqr(hc_int),
        },
        "matching": {
            "uk_vs_fda_unified_180d": summarize_lag(m_uk_uni_180, len(uk_clean), len(fda_2014), "UK vs FDA Unified RES (338/338, ±180d)"),
            "uk_vs_fda_unified_90d":  summarize_lag(m_uk_uni_90,  len(uk_clean), len(fda_2014), "UK vs FDA Unified RES (338/338, ±90d)"),
            "uk_vs_fda_posted_180d":  summarize_lag(m_uk_post_180, len(uk_clean), n_posted,     "UK vs FDA Strict event_date_posted (182/338, ±180d)"),
            "uk_vs_fda_created_180d": summarize_lag(m_uk_crea_180, len(uk_clean), n_created,    "UK vs FDA event_date_created (156/338, ±180d)"),
            "uk_vs_fda_init_180d":    summarize_lag(m_uk_init_180, len(uk_clean), len(fda_2014),"UK vs FDA Initiated Date (338/338, ±180d)"),
            "hc_vs_fda_unified_180d": summarize_lag(m_hc_uni_180, len(hc_clean), len(fda_2014), "Canada vs FDA Unified RES (338/338, ±180d)"),
            "hc_vs_fda_unified_90d":  summarize_lag(m_hc_uni_90,  len(hc_clean), len(fda_2014), "Canada vs FDA Unified RES (338/338, ±90d)"),
            "hc_vs_fda_posted_180d":  summarize_lag(m_hc_post_180, len(hc_clean), n_posted,     "Canada vs FDA Strict event_date_posted (182/338, ±180d)"),
            "hc_vs_fda_created_180d": summarize_lag(m_hc_crea_180, len(hc_clean), n_created,    "Canada vs FDA event_date_created (156/338, ±180d)"),
            "hc_vs_uk_180d":          summarize_lag(m_hc_uk_180,  len(hc_clean), len(uk_clean), "Canada vs UK MHRA (±180d)"),
        },
        "permutations": {
            "uk_vs_fda_unified_180d": permutation_null(uk_clean, fda_2014, "date_unified_res", len(m_uk_uni_180), 500),
            "hc_vs_fda_unified_180d": permutation_null(hc_clean, fda_2014, "date_unified_res", len(m_hc_uni_180), 500),
        },
        "software_composition": {
            "US_FDA": {"n": len(fda_2014), "sw_n": sum(1 for e in fda_2014 if e["is_software"]), "sw_pct": 100.0 * sum(1 for e in fda_2014 if e["is_software"]) / len(fda_2014)},
            "UK_MHRA": {"n": len(uk_clean), "sw_n": sum(1 for e in uk_clean if e["is_software"]), "sw_pct": 100.0 * sum(1 for e in uk_clean if e["is_software"]) / len(uk_clean)},
            "Health_Canada": {"n": len(hc_clean), "sw_n": sum(1 for e in hc_clean if e["is_software"]), "sw_pct": 100.0 * sum(1 for e in hc_clean if e["is_software"]) / len(hc_clean)},
        },
    }

    # Export unified matched pairs CSV
    rows_csv = []
    for m in m_uk_uni_180:
        u = uk_clean[m["src_idx"]]; f = fda_2014[m["tgt_idx"]]
        rows_csv.append({
            "pair_type": "UK_MHRA_vs_US_FDA", "manufacturer": m["mfr"],
            "shared_families": m["shared_families"], "n_shared_tokens": m["n_shared_tokens"],
            "agency_a_id": u["uk_id"], "agency_a_pub_date": u["date_published"].strftime("%Y-%m-%d"),
            "agency_a_device": u["device_raw"][:120],
            "agency_b_id": f["fda_event_id"], "agency_b_init_date": f["date_initiated"].strftime("%Y-%m-%d"),
            "agency_b_res_date": f["date_unified_res"].strftime("%Y-%m-%d"),
            "fda_date_field": "event_date_posted" if f["date_posted"] else "event_date_created",
            "delta_fda_res_minus_a_days": m["delta_days"],
        })
    for m in m_hc_uni_180:
        h = hc_clean[m["src_idx"]]; f = fda_2014[m["tgt_idx"]]
        rows_csv.append({
            "pair_type": "Health_Canada_vs_US_FDA", "manufacturer": m["mfr"],
            "shared_families": m["shared_families"], "n_shared_tokens": m["n_shared_tokens"],
            "agency_a_id": h["hc_id"], "agency_a_pub_date": h["date_published"].strftime("%Y-%m-%d"),
            "agency_a_device": h["title"][:120],
            "agency_b_id": f["fda_event_id"], "agency_b_init_date": f["date_initiated"].strftime("%Y-%m-%d"),
            "agency_b_res_date": f["date_unified_res"].strftime("%Y-%m-%d"),
            "fda_date_field": "event_date_posted" if f["date_posted"] else "event_date_created",
            "delta_fda_res_minus_a_days": m["delta_days"],
        })
    pd.DataFrame(rows_csv).to_csv(RES_DIR / "tri_national_matched_pairs.csv", index=False)
    (RES_DIR / "stage1d_cross_border_results.json").write_text(json.dumps(res, indent=2), encoding="utf-8")

    print("=== STAGE 1D CROSS-BORDER SUMMARY ===")
    for k, v in res["matching"].items():
        print(f"  {k:25s}: {v['n_matched']:3d}/{v['n_src']} ({v['src_matched_pct']:4.1f}%) | med={v['median_signed_delta_days']:+5.1f} d (IQR {v['iqr_signed_delta'][0]:+.1f} to {v['iqr_signed_delta'][1]:+.1f}) | abs={v['median_abs_lag_days']:4.1f} d | src_first={v['src_earlier_pct']:4.1f}% | p={v['wilcoxon_p']:.2e}")
    print("  Permutations:", res["permutations"])
    print("  Internal turnaround:", res["internal_turnaround_days"])


if __name__ == "__main__":
    main()
