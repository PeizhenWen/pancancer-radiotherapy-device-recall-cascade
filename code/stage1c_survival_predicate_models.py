#!/usr/bin/env python3
"""
Stage 1C (Part 1: Data Assembly, External Predicate Recall Lookup, 100-Case Audit,
Software Trend Tests, and Survival Table Export for R cmprsk/survival) — Radiotherapy Device Regulatory Lifecycle Study.
"""
import csv
import gzip
import json
import math
import random
import re
import subprocess
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ARTICLE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = ARTICLE_DIR / "_WORK" / "01_raw_data"
PRI_DIR = RAW_DIR / "primary"
RES_DIR = ARTICLE_DIR / "_WORK" / "03_results"

CENSOR_DATE = datetime(2026, 11, 25)

MODALITY_MAP = {
    "IYE": "External_Beam_LINAC", "JAI": "External_Beam_LINAC", "IXI": "External_Beam_LINAC", "QVA": "External_Beam_LINAC",
    "MUJ": "TPS_and_AI_Software", "KPQ": "TPS_and_AI_Software", "QKB": "TPS_and_AI_Software", "QRN": "TPS_and_AI_Software", "QUV": "TPS_and_AI_Software",
    "LHN": "Particle_and_SRS", "IWB": "Particle_and_SRS", "IWD": "Particle_and_SRS", "IWH": "Particle_and_SRS", "IWL": "Particle_and_SRS",
    "JAQ": "Brachytherapy_Hardware", "KXK": "Brachytherapy_Hardware", "ONL": "Brachytherapy_Hardware",
}

UA = {"User-Agent": "Mozilla/5.0 AcademicSafetyAudit/1.0"}


def parse_dt(s: str):
    if not s:
        return None
    s = str(s).strip()[:10]
    for fmt in ("%Y-%m-%d", "%Y%m%d"):
        try:
            return datetime.strptime(s, fmt)
        except Exception:
            pass
    return None


def norm_mfr(raw_name: str) -> str:
    """Resolve applicant strings to a stable manufacturer. Longer tokens precede short ones."""
    s = (raw_name or "").upper()
    for canon, pats in [
        ("Varian", ["VARIAN"]),
        ("Elekta_Nucletron", ["ELEKTA", "NUCLETRON", "IMPAC"]),
        ("Accuray_Tomo", ["ACCURAY", "TOMOTHERAPY"]),
        ("Brainlab", ["BRAINLAB", "BRAIN LAB"]),
        ("RaySearch", ["RAYSEARCH"]),
        ("Siemens", ["SIEMENS"]),
        ("Philips_ADAC", ["PHILIPS", "ADAC"]),
        ("IBA", ["ION BEAM", "IBA"]),
        ("ViewRay", ["VIEWRAY"]),
        ("Mevion", ["MEVION"]),
        ("Eckert_Ziegler", ["ECKERT", "BEBIG"]),
        ("VisionRT_CRAD", ["VISION RT", "C-RAD", "C RAD"]),
        ("MIM_SunNuclear", ["MIM SOFTWARE", "SUN NUCLEAR", "STANDARD IMAGING"]),
        ("Radformation", ["RADFORMATION"]),
        ("Manteia", ["MANTEIA"]),
        ("Orfit", ["ORFIT"]),
        ("Qfix", ["QFIX", "Q-FIX"]),
        ("MacroMedics", ["MACROMEDICS"]),
        ("SPEC", ["SOURCE PRODUCTION"]),
        ("DotDecimal", ["DECIMAL"]),
        ("ScandiDos", ["SCANDIDOS"]),
        ("Hitachi", ["HITACHI"]),
        ("Therapanacea", ["THERAPANACEA"]),
        ("Mick_RadioNuclear", ["MICK RADIO"]),
        ("Best_Nomos", ["BEST NOMOS"]),
        ("Prowess", ["PROWESS"]),
        ("LAP", ["LAP GMBH", "LAP LASER"]),
        ("Klarity", ["KLARITY"]),
        ("Oncospace", ["ONCOSPACE"]),
        ("Adaptiiv", ["ADAPTIIV"]),
        ("Reflexion", ["REFLEXION"]),
        ("Akesis", ["AKESIS"]),
        ("GT_Medical", ["GT MEDICAL"]),
        ("EverFortune", ["EVER FORTUNE"]),
        ("Naslund", ["NASLUND"]),
        ("OurUnited", ["OUR UNITED"]),
        ("PTW", ["PTW-FREIBURG", "PTW FREIBURG"]),
        ("Aktina", ["AKTINA"]),
        ("GMV", ["GMV SOLUC"]),
        ("Vysioneer", ["VYSIONEER"]),
        ("Zap", ["ZAP SURGICAL"]),
        ("Panacea", ["PANACEA MEDICAL"]),
        ("DosiSoft", ["DOSISOFT"]),
        ("IsoRay", ["ISORAY"]),
        ("Xcision", ["XCISION"]),
        ("PCure", ["P-CURE"]),
        ("Wisdom", ["WISDOM TECH"]),
        ("AlphaOmega", ["ALPHA-OMEGA", "ALPHA OMEGA"]),
        ("MedicalPrecision", ["MEDICAL PRECISION"]),
    ]:
        if any(p in s for p in pats):
            return canon
    return "Other_Vendor"


def classify_recall_root_official(rc: str) -> str:
    low = (rc or "").lower()
    if "software" in low:
        return "Software"
    if "under investigation" in low or "pending" in low or "unknown" in low or not low.strip():
        return "Under_Investigation"
    return "Hardware_NonSoftware"


SW_REASON_PAT = re.compile(
    r"\b(software|firmware|algorithm|tps|treatment planning|eclipse|raystation|monaco|pinnacle|mosaiq|aria|"
    r"dicom|database|version\s*\d|v\d+\.\d|calculation|dose calculat|contour|auto-?segment|registration|"
    r"bug|anomaly|display|gui|user interface|screen|crash|freeze|corrupt|memory|patch|upgrade|update|"
    r"record and verify|r&v|import|export|network|cybersecurity|script|mu calculation|beam model|workflow|plan approval)\b",
    re.I,
)


def classify_recall_root_augmented(rc: str, reason: str, action: str) -> str:
    off = classify_recall_root_official(rc)
    if off in ("Software", "Hardware_NonSoftware"):
        return off
    blob = f"{reason or ''} {action or ''}"
    return "Software" if SW_REASON_PAT.search(blob) else "Hardware_NonSoftware"


def fetch_external_predicate_recalls(ext_k_list: list) -> dict:
    """Query openFDA device/recall.json for predicate K-numbers outside RT17 (100% real lookup)."""
    cache_path = PRI_DIR / "openfda_external_predicate_recalls.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    ext_recalls = {}
    batch_size = 20
    for i in range(0, len(ext_k_list), batch_size):
        batch = ext_k_list[i:i+batch_size]
        q = "(" + "+OR+".join(f'k_numbers:"{k}"' for k in batch) + ")"
        url = f"https://api.fda.gov/device/recall.json?search={urllib.parse.quote(q, safe=':+[]()')}&limit=1000"
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=30) as r:
                d = json.loads(r.read().decode("utf-8"))
                for rec in d.get("results", []):
                    dt = rec.get("event_date_initiated") or ""
                    for kn in (rec.get("k_numbers") or []):
                        if kn in batch and dt:
                            ext_recalls.setdefault(kn, []).append({
                                "event_date_initiated": dt,
                                "res_event_number": rec.get("res_event_number"),
                                "root_cause": rec.get("root_cause_description"),
                                "product_code": rec.get("product_code"),
                            })
        except urllib.error.HTTPError as e:
            if e.code != 404:
                print(f"  Ext predicate batch {i} HTTP {e.code}")
        except Exception as e:
            print(f"  Ext predicate batch {i} err {e}")
        time.sleep(0.15)

    cache_path.write_text(json.dumps(ext_recalls, indent=2), encoding="utf-8")
    return ext_recalls


def main():
    with gzip.open(PRI_DIR / "openfda_rt17_510k_all.json.gz", "rt", encoding="utf-8") as gz:
        k_all = json.load(gz)["results"]
    with gzip.open(PRI_DIR / "openfda_rt17_recalls_all.json.gz", "rt", encoding="utf-8") as gz:
        r_all = json.load(gz)["results"]
    with gzip.open(PRI_DIR / "openfda_rt_enforcement_all.json.gz", "rt", encoding="utf-8") as gz:
        e_all = json.load(gz)["results"]

    edges_df = pd.read_csv(RES_DIR / "predicate_edges.csv")
    feats_df = pd.read_csv(RES_DIR / "k510_pdf_features.csv")

    k_map = {r["k_number"]: r for r in k_all if r.get("k_number")}

    # 1. Validate reason_for_recall classifier accuracy on recalls with KNOWN official FDA root causes!
    known_recs = [r for r in r_all if classify_recall_root_official(r.get("root_cause_description")) != "Under_Investigation"]
    y_true = [int(classify_recall_root_official(r.get("root_cause_description")) == "Software") for r in known_recs]
    y_pred = [int(bool(SW_REASON_PAT.search(f"{r.get('reason_for_recall','')} {r.get('action','')}"))) for r in known_recs]
    tp = sum(1 for a, b in zip(y_true, y_pred) if a == 1 and b == 1)
    tn = sum(1 for a, b in zip(y_true, y_pred) if a == 0 and b == 0)
    fp = sum(1 for a, b in zip(y_true, y_pred) if a == 0 and b == 1)
    fn = sum(1 for a, b in zip(y_true, y_pred) if a == 1 and b == 0)
    sw_clf_acc = round(100.0 * (tp + tn) / len(known_recs), 1)
    sw_clf_sens = round(100.0 * tp / max(1, tp + fn), 1)
    sw_clf_spec = round(100.0 * tn / max(1, tn + fp), 1)
    sw_clf_ppv = round(100.0 * tp / max(1, tp + fp), 1)
    print(f"[Reason-for-Recall Validator on {len(known_recs)} known FDA recalls] Acc={sw_clf_acc}%, Sens={sw_clf_sens}%, Spec={sw_clf_spec}%, PPV={sw_clf_ppv}%")

    # 2. Check external predicate K-numbers in openFDA recall database
    ext_ks = sorted({pk for pk in edges_df["predicate_k_number"].dropna().unique() if pk not in k_map and str(pk).startswith("K")})
    ext_recalls = fetch_external_predicate_recalls(ext_ks)
    print(f"[External Predicates] Checked {len(ext_ks)} non-RT17 predicate K-numbers -> {len(ext_recalls)} have FDA recall history")

    # 3. Clean chronological edge audit: remove any bogus self-edge or future K-number (predicate_decision_date > child_decision_date)
    # Infer K-number year from KYY#### if external
    def k_approx_year(kn: str) -> int:
        if kn in k_map and k_map[kn].get("decision_date"):
            return int(str(k_map[kn]["decision_date"])[:4])
        if kn.startswith("K") and len(kn) == 7 and kn[1:3].isdigit():
            yy = int(kn[1:3])
            return 1900 + yy if yy >= 76 else 2000 + yy
        return 2000

    valid_edges = []
    n_future_removed = 0
    for _, row in edges_df.iterrows():
        ck = str(row["child_k_number"])
        pk = str(row["predicate_k_number"])
        cdt = str(row["child_decision_date"])
        if ck == pk:
            continue
        if pk in k_map and str(k_map[pk].get("decision_date", "")) > cdt:
            n_future_removed += 1
            continue
        if pk not in k_map and k_approx_year(pk) > int(cdt[:4]) + 1:
            n_future_removed += 1
            continue
        valid_edges.append(row.to_dict())

    valid_edges_df = pd.DataFrame(valid_edges)
    valid_edges_df.to_csv(RES_DIR / "predicate_edges_verified.csv", index=False)
    print(f"[Predicate DAG] Valid edges={len(valid_edges_df)} (removed {n_future_removed} chronologically invalid edges)")

    def parent_clearance_dt(pk: str):
        """Lower bound for a predicate recall: the predicate's own clearance, never a pre-clearance date."""
        if pk in k_map and k_map[pk].get("decision_date"):
            return parse_dt(k_map[pk]["decision_date"])
        if isinstance(pk, str) and pk.startswith("K") and len(pk) == 7 and pk[1:3].isdigit():
            yy = int(pk[1:3])
            yr = 1900 + yy if yy >= 76 else 2000 + yy
            return datetime(yr, 1, 1)
        return None

    def pdf_text_for(kn: str) -> str:
        pdf = PRI_DIR / "cdrh_510k_summary_pdfs" / f"{kn}.pdf"
        if not pdf.exists():
            return ""
        try:
            out = subprocess.run(["pdftotext", "-q", str(pdf), "-"], capture_output=True, timeout=40)
            return out.stdout.decode("utf-8", errors="ignore")
        except Exception:
            return ""

    # 4. 100-clearance audit against the full CDRH PDF, not the truncated snippet.
    # The stored 320-character window often ends before the K-number, so a snippet
    # search cannot confirm the identifier. Chronology is exact only when the parent
    # decision date is in the RT17 510(k) file; year-proxy dates are not auto-passed.
    rng = random.Random(20260402)
    audit_pool = sorted(valid_edges_df["child_k_number"].unique())
    audit_ks = rng.sample(audit_pool, min(100, len(audit_pool)))
    PRED_CUE = re.compile(r"(predicate|substantial|equivalen|previously cleared|reference device|legally marketed|510\(k\))", re.I)
    pdf_cache = {}
    audit_rows = []
    negative_hits = 0
    negative_n = 0
    all_k_choices = sorted(k_map.keys())
    for ck in audit_ks:
        sub = valid_edges_df[valid_edges_df["child_k_number"] == ck]
        if ck not in pdf_cache:
            pdf_cache[ck] = pdf_text_for(ck)
        full_txt = pdf_cache[ck]
        listed = set(sub["predicate_k_number"].astype(str))
        neg_pool = [k for k in all_k_choices if k != ck and k not in listed]
        neg_k = rng.choice(neg_pool) if neg_pool else ""
        neg_in_pdf = int(bool(neg_k) and neg_k in full_txt)
        negative_n += int(bool(neg_k) and bool(full_txt))
        negative_hits += neg_in_pdf if full_txt else 0
        for _, r in sub.iterrows():
            pk = str(r["predicate_k_number"])
            in_rt17 = int(pk in k_map and bool(k_map[pk].get("decision_date")))
            pdt_exact = str(k_map[pk].get("decision_date", ""))[:10] if in_rt17 else ""
            pdt_display = pdt_exact or f"~{k_approx_year(pk)}"
            child_dt = str(r["child_decision_date"])[:10]
            if in_rt17 and pdt_exact:
                chrono_exact = int(pdt_exact < child_dt)
            else:
                chrono_exact = ""
            idx = full_txt.find(pk) if full_txt else -1
            in_full = int(idx >= 0)
            window = full_txt[max(0, idx - 400): idx + 80] if idx >= 0 else ""
            near_cue = int(bool(window) and bool(PRED_CUE.search(window)))
            snip = str(r.get("context_snippet") or "")
            audit_rows.append({
                "child_k_number": ck,
                "child_product_code": r["child_product_code"],
                "child_decision_date": child_dt,
                "predicate_k_number": pk,
                "predicate_in_rt17": int(pk in k_map),
                "predicate_decision_date": pdt_display,
                "chronologically_valid": chrono_exact if chrono_exact != "" else "",
                "chronology_exact_available": in_rt17,
                "chronology_exact_valid": chrono_exact if chrono_exact != "" else "",
                "pdf_text_available": int(bool(full_txt)),
                "predicate_id_in_full_pdf": in_full,
                "predicate_id_near_equivalence_cue": near_cue,
                "negative_control_k": neg_k,
                "negative_control_found_in_pdf": neg_in_pdf if full_txt else "",
                "context_anchored": int(r["context_anchored"]),
                "explicit_predicate_context_verified": near_cue,
                "context_snippet": (window or snip)[:260],
            })
    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(RES_DIR / "predicate_extraction_audit_100.csv", index=False)
    exact_chrono = audit_df[audit_df["chronology_exact_available"] == 1]
    pdf_rows = audit_df[audit_df["pdf_text_available"] == 1]
    print(
        f"[100-Clearance PDF Audit] edges={len(audit_df)} pdf_rows={len(pdf_rows)} "
        f"id_in_pdf={100*pdf_rows['predicate_id_in_full_pdf'].mean() if len(pdf_rows) else 0:.1f}% "
        f"near_cue={100*pdf_rows['predicate_id_near_equivalence_cue'].mean() if len(pdf_rows) else 0:.1f}% "
        f"exact_chrono={100*exact_chrono['chronology_exact_valid'].astype(float).mean() if len(exact_chrono) else 0:.1f}% "
        f"neg_fp={negative_hits}/{negative_n}"
    )

    # 5. Build complete recall-event lookup per K-number (deduplicating multiple product_res_number rows within same res_event_number!)
    # Combine RT17 recalls + external predicate recalls
    k_events = {}  # kn -> list of unique recall events (by res_event_number)
    seen_k_ev = set()
    for r in r_all:
        dt = parse_dt(r.get("event_date_initiated"))
        if not dt:
            continue
        ev_id = str(r.get("res_event_number") or r.get("cfres_id"))
        rc_off = classify_recall_root_official(r.get("root_cause_description"))
        rc_aug = classify_recall_root_augmented(r.get("root_cause_description"), r.get("reason_for_recall"), r.get("action"))
        for kn in (r.get("k_numbers") or []):
            key = (kn, ev_id)
            if key in seen_k_ev:
                continue
            seen_k_ev.add(key)
            k_events.setdefault(kn, []).append({
                "res_event_number": ev_id,
                "date": dt,
                "date_str": dt.strftime("%Y-%m-%d"),
                "root_official": rc_off,
                "root_augmented": rc_aug,
                "root_raw": r.get("root_cause_description") or "",
                "firm": r.get("recalling_firm") or "",
            })
    # Add external predicate recalls
    for kn, evlist in ext_recalls.items():
        for ev in evlist:
            dt = parse_dt(ev.get("event_date_initiated"))
            if not dt:
                continue
            ev_id = str(ev.get("res_event_number") or f"ext_{kn}_{ev.get('event_date_initiated')}")
            if (kn, ev_id) in seen_k_ev:
                continue
            seen_k_ev.add((kn, ev_id))
            k_events.setdefault(kn, []).append({
                "res_event_number": ev_id,
                "date": dt,
                "date_str": dt.strftime("%Y-%m-%d"),
                "root_official": classify_recall_root_official(ev.get("root_cause")),
                "root_augmented": classify_recall_root_official(ev.get("root_cause")),
                "root_raw": ev.get("root_cause") or "",
                "firm": "",
            })
    for kn in k_events:
        k_events[kn].sort(key=lambda x: x["date"])

    # 6. Build parent lookup, 2-hop ancestry, and device-lineage clusters
    parents_of = {}
    for _, row in valid_edges_df.iterrows():
        parents_of.setdefault(str(row["child_k_number"]), []).append(str(row["predicate_k_number"]))

    uf_parent = {}

    def uf_find(x):
        uf_parent.setdefault(x, x)
        if uf_parent[x] != x:
            uf_parent[x] = uf_find(uf_parent[x])
        return uf_parent[x]

    def uf_union(a, b):
        ra, rb = uf_find(a), uf_find(b)
        if ra != rb:
            uf_parent[rb] = ra

    for child, preds in parents_of.items():
        for pk in preds:
            uf_union(child, pk)
    lineage_members = defaultdict(set)
    for node in list(uf_parent.keys()):
        lineage_members[uf_find(node)].add(node)
    lineage_of = {}
    for mems in lineage_members.values():
        lid = min(mems)
        for m in mems:
            lineage_of[m] = lid

    # 7. Construct Primary >=2003 Survival Cohort (N=1,077), Andersen-Gill Recurrent Table, & Time-Varying Covariate Table
    feat_by_k = feats_df.set_index("k_number").to_dict("index")
    surv_rows = []
    ag_rows = []
    tvc_rows = []

    k_ge2003 = [r for r in k_all if str(r.get("decision_date", "")) >= "2003-01-01"]
    k_ge2003.sort(key=lambda x: (x.get("decision_date", ""), x.get("k_number", "")))

    for r in k_ge2003:
        kn = r["k_number"]
        pc = r.get("product_code", "")
        mod = MODALITY_MAP.get(pc, "Other")
        t0 = parse_dt(r.get("decision_date"))
        if not t0 or t0 >= CENSOR_DATE:
            continue
        followup_days = max(1, (CENSOR_DATE - t0).days)
        followup_yr = followup_days / 365.25
        yr = t0.year
        era = "2015_2026" if yr >= 2015 else "2003_2014"
        mfr = norm_mfr(r.get("applicant"))
        finfo = feat_by_k.get(kn, {})
        has_summary = int(r.get("statement_or_summary") == "Summary")
        text_ok = int(finfo.get("is_text_extractable", 0))
        preds = parents_of.get(kn, [])
        n_preds = len(preds)

        # Baseline exposure: a predicate recall counts only if it is on or after that
        # predicate's own clearance and strictly before the child's decision date.
        # Pre-clearance dates on the parent K-number are linkage errors, not history.
        # Time-varying exposure uses the earliest predicate recall STRICTLY AFTER t0
        # that is not the same FDA event as the child's own recall. Taking the minimum
        # before that filter dropped later eligible recalls (for example K183034).
        prior_rec_preds = set()
        prior_sw_rec_preds = set()
        post_rec_pred_dates = []
        own_events = k_events.get(kn, [])
        own_ids = {e["res_event_number"] for e in own_events}
        own_dates = {e["date"] for e in own_events}
        for pk in preds:
            lb = parent_clearance_dt(pk)
            for e in k_events.get(pk, []):
                if lb is None or e["date"] < lb:
                    continue
                if e["res_event_number"] in own_ids:
                    continue
                if e["date"] < t0:
                    prior_rec_preds.add(pk)
                    if e["root_augmented"] == "Software":
                        prior_sw_rec_preds.add(pk)
                elif t0 < e["date"] < CENSOR_DATE and e["date"] not in own_dates:
                    post_rec_pred_dates.append(e["date"])

        anc2 = set()
        for pk in preds:
            for gpk in parents_of.get(pk, []):
                anc2.add(gpk)

        def ancestor_recalled_before(gpk):
            lb = parent_clearance_dt(gpk)
            if lb is None:
                return False
            return any(lb <= e["date"] < t0 and e["res_event_number"] not in own_ids for e in k_events.get(gpk, []))

        prior_rec_2hop = int(len(prior_rec_preds) > 0 or any(ancestor_recalled_before(gpk) for gpk in anc2))

        prior_rec_bin = int(len(prior_rec_preds) > 0)
        prior_rec_cnt = len(prior_rec_preds)
        if n_preds == 0:
            pred_status_3cat = "Unknown_or_No_Predicate"
        elif prior_rec_bin == 1:
            pred_status_3cat = "Prior_Recalled_Predicate"
        else:
            pred_status_3cat = "Clean_Predicate"

        # Device's OWN post-clearance recall events (strictly >= t0; unique res_event_number)
        own_evs = [e for e in k_events.get(kn, []) if t0 <= e["date"] <= CENSOR_DATE]
        n_own_evs = len(own_evs)
        n_own_sw_off = sum(1 for e in own_evs if e["root_official"] == "Software")
        n_own_sw_aug = sum(1 for e in own_evs if e["root_augmented"] == "Software")

        if own_evs:
            first_ev = own_evs[0]
            time_days = max(1, (first_ev["date"] - t0).days)
            time_yr = time_days / 365.25
            event_any = 1
            # Official 3-state competing risk: 1=Software, 2=Hardware/NonSoftware, 3=Under_Investigation
            cr_off = 1 if first_ev["root_official"] == "Software" else (3 if first_ev["root_official"] == "Under_Investigation" else 2)
            # Reason-augmented 2-state competing risk: 1=Software, 2=Hardware/NonSoftware
            cr_aug = 1 if first_ev["root_augmented"] == "Software" else 2
        else:
            time_days = followup_days
            time_yr = followup_yr
            event_any = 0
            cr_off = 0
            cr_aug = 0

        surv_rows.append({
            "k_number": kn,
            "product_code": pc,
            "modality": mod,
            "is_sw_intensive_mod": int(mod in ("External_Beam_LINAC", "TPS_and_AI_Software", "Particle_and_SRS")),
            "decision_date": t0.strftime("%Y-%m-%d"),
            "decision_year": yr,
            "era": era,
            "era_2015_2026": int(yr >= 2015),
            "manufacturer": mfr,
            "lineage_id": lineage_of.get(kn, kn),
            "has_summary_pdf": has_summary,
            "text_extractable": text_ok,
            "n_predicates": n_preds,
            "pred_status_3cat": pred_status_3cat,
            "prior_recalled_pred": prior_rec_bin,
            "prior_recalled_pred_count": prior_rec_cnt,
            "prior_recalled_pred_tier": "2+" if prior_rec_cnt >= 2 else ("1" if prior_rec_cnt == 1 else "0"),
            "prior_sw_recalled_pred": int(len(prior_sw_rec_preds) > 0),
            "prior_recalled_2hop": prior_rec_2hop,
            "mentions_software": int(finfo.get("mentions_software", 0)),
            "mentions_ai_ml": int(finfo.get("mentions_ai_ml", 0)),
            "mentions_adaptive_igrt": int(finfo.get("mentions_adaptive_igrt", 0)),
            "mentions_cybersecurity": int(finfo.get("mentions_cybersecurity", 0)),
            "time_days": time_days,
            "time_yr": round(time_yr, 5),
            "followup_yr": round(followup_yr, 5),
            "event_any": event_any,
            "cr_status_official": cr_off,
            "cr_status_augmented": cr_aug,
            "n_total_recalls": n_own_evs,
            "n_sw_recalls_official": n_own_sw_off,
            "n_sw_recalls_augmented": n_own_sw_aug,
        })

        # Andersen-Gill counting-process intervals for ALL recurrent recalls (strictly tstart < tstop)
        cur_t = 0.0
        # Deduplicate same-day distinct events by adding tiny epsilon (0.5 day = 0.00137 yr) cleanly
        for idx_e, ev in enumerate(own_evs):
            ev_t = max(cur_t + 0.0015, (ev["date"] - t0).days / 365.25)
            if ev_t > followup_yr + 0.01:
                ev_t = followup_yr + 0.0015 * (idx_e + 1)
            ag_rows.append({
                "k_number": kn, "modality": mod, "era_2015_2026": int(yr >= 2015),
                "manufacturer": mfr, "lineage_id": lineage_of.get(kn, kn),
                "res_event_number": ev["res_event_number"],
                "pred_status_3cat": pred_status_3cat,
                "prior_recalled_pred": prior_rec_bin, "prior_recalled_pred_count": prior_rec_cnt,
                "n_predicates": n_preds, "mentions_software": int(finfo.get("mentions_software", 0)),
                "mentions_ai_ml": int(finfo.get("mentions_ai_ml", 0)),
                "tstart": round(cur_t, 5), "tstop": round(ev_t, 5), "event": 1,
                "event_sw_aug": int(ev["root_augmented"] == "Software"),
            })
            cur_t = ev_t
        if cur_t < followup_yr:
            ag_rows.append({
                "k_number": kn, "modality": mod, "era_2015_2026": int(yr >= 2015),
                "manufacturer": mfr, "lineage_id": lineage_of.get(kn, kn),
                "res_event_number": "",
                "pred_status_3cat": pred_status_3cat,
                "prior_recalled_pred": prior_rec_bin, "prior_recalled_pred_count": prior_rec_cnt,
                "n_predicates": n_preds, "mentions_software": int(finfo.get("mentions_software", 0)),
                "mentions_ai_ml": int(finfo.get("mentions_ai_ml", 0)),
                "tstart": round(cur_t, 5), "tstop": round(followup_yr, 5), "event": 0,
                "event_sw_aug": 0,
            })

        # Time-Varying Post-Clearance Predicate Recall intervals (First-Recall Cause-Specific Cox per Austin Stat Med 2020)
        first_post_pred_yr = None
        if post_rec_pred_dates:
            dt_pp = min(post_rec_pred_dates)
            pp_yr = (dt_pp - t0).days / 365.25
            if 0 < pp_yr < time_yr:
                first_post_pred_yr = pp_yr

        if first_post_pred_yr is not None:
            tvc_rows.append({
                "k_number": kn, "modality": mod, "era_2015_2026": int(yr >= 2015),
                "manufacturer": mfr, "n_predicates": n_preds,
                "prior_recalled_pred": prior_rec_bin, "post_pred_recalled_tvc": 0,
                "tstart": 0.0, "tstop": round(first_post_pred_yr, 5),
                "event_any": 0, "event_sw_aug": 0, "event_hw_aug": 0,
            })
            tvc_rows.append({
                "k_number": kn, "modality": mod, "era_2015_2026": int(yr >= 2015),
                "manufacturer": mfr, "n_predicates": n_preds,
                "prior_recalled_pred": prior_rec_bin, "post_pred_recalled_tvc": 1,
                "tstart": round(first_post_pred_yr, 5), "tstop": round(time_yr, 5),
                "event_any": event_any, "event_sw_aug": int(cr_aug == 1), "event_hw_aug": int(cr_aug == 2),
            })
        else:
            tvc_rows.append({
                "k_number": kn, "modality": mod, "era_2015_2026": int(yr >= 2015),
                "manufacturer": mfr, "n_predicates": n_preds,
                "prior_recalled_pred": prior_rec_bin, "post_pred_recalled_tvc": 0,
                "tstart": 0.0, "tstop": round(time_yr, 5),
                "event_any": event_any, "event_sw_aug": int(cr_aug == 1), "event_hw_aug": int(cr_aug == 2),
            })

    surv_df = pd.DataFrame(surv_rows)
    ag_df = pd.DataFrame(ag_rows)
    tvc_df = pd.DataFrame(tvc_rows)
    surv_df.to_csv(RES_DIR / "survival_cohort_ge2003.csv", index=False)
    ag_df.to_csv(RES_DIR / "survival_recurrent_ag.csv", index=False)
    tvc_df.to_csv(RES_DIR / "survival_tvc_cox.csv", index=False)

    # 8. Secular Software Recall Trend Analysis (2003-2026) — BOTH Official & Augmented + Accountability Lag
    rec_rows = []
    for r in r_all:
        dt = parse_dt(r.get("event_date_initiated"))
        if not dt:
            continue
        pc = r.get("product_code", "")
        rc_off = classify_recall_root_official(r.get("root_cause_description"))
        rc_aug = classify_recall_root_augmented(r.get("root_cause_description"), r.get("reason_for_recall"), r.get("action"))
        rec_rows.append({
            "cfres_id": r.get("cfres_id"),
            "res_event_number": r.get("res_event_number"),
            "product_code": pc,
            "modality": MODALITY_MAP.get(pc, "Other"),
            "year": dt.year,
            "date": dt.strftime("%Y-%m-%d"),
            "era_3bin": "2003_2014" if dt.year <= 2014 else ("2015_2020" if dt.year <= 2020 else "2021_2026"),
            "root_raw": r.get("root_cause_description") or "",
            "root_official": rc_off,
            "root_augmented": rc_aug,
            "has_k_number": int(bool(r.get("k_numbers"))),
            "firm": norm_mfr(r.get("recalling_firm")),
        })
    rec_df = pd.DataFrame(rec_rows)

    # Cochran-Armitage / Spearman / OLS trend on annual software share (2003-2026)
    ann_rec = []
    for yr in range(2003, 2027):
        sub = rec_df[rec_df["year"] == yr]
        n = len(sub)
        n_sw_off = int((sub["root_official"] == "Software").sum())
        n_inv = int((sub["root_official"] == "Under_Investigation").sum())
        n_fin = n - n_inv
        n_sw_aug = int((sub["root_augmented"] == "Software").sum())
        ann_rec.append({
            "year": yr, "n_recalls": n, "n_distinct_events": int(sub["res_event_number"].nunique()),
            "n_sw_official": n_sw_off, "n_under_inv": n_inv, "n_finalized": n_fin,
            "sw_pct_of_finalized": round(100.0 * n_sw_off / n_fin, 1) if n_fin else None,
            "under_inv_pct": round(100.0 * n_inv / n, 1) if n else None,
            "n_sw_augmented": n_sw_aug,
            "sw_pct_augmented": round(100.0 * n_sw_aug / n, 1) if n else None,
        })
    ann_df = pd.DataFrame(ann_rec)

    # Cochran-Armitage trend test across 3 eras (2003-2014, 2015-2020, 2021-2026) for finalized software share & augmented software share
    def cochran_armitage_3bin(df_in, num_cond, denom_cond=None):
        eras = ["2003_2014", "2015_2020", "2021_2026"]
        scores = np.array([0.0, 1.0, 2.0])
        ns, xs = [], []
        by_era = {}
        for e in eras:
            s = df_in[df_in["era_3bin"] == e]
            if denom_cond is not None:
                s = s[denom_cond(s)]
            n_e = len(s)
            x_e = int(num_cond(s).sum())
            ns.append(n_e); xs.append(x_e)
            by_era[e] = {"n": n_e, "x": x_e, "pct": round(100.0 * x_e / max(1, n_e), 1)}
        ns = np.array(ns, dtype=float); xs = np.array(xs, dtype=float)
        N = ns.sum(); X = xs.sum(); p = X / N
        t_bar = np.sum(ns * scores) / N
        num = np.sum(xs * (scores - t_bar))
        den = math.sqrt(p * (1 - p) * np.sum(ns * (scores - t_bar) ** 2))
        z = float(num / den) if den > 0 else 0.0
        pval = float(math.erfc(abs(z) / math.sqrt(2.0)))
        return {"by_era": by_era, "z_trend": round(z, 3), "p_trend": pval}

    trend_sw_fin = cochran_armitage_3bin(rec_df, lambda s: s["root_official"] == "Software", lambda s: s["root_official"] != "Under_Investigation")
    trend_sw_aug = cochran_armitage_3bin(rec_df, lambda s: s["root_augmented"] == "Software")
    trend_inv = cochran_armitage_3bin(rec_df, lambda s: s["root_official"] == "Under_Investigation")

    # Product-code rows from one FDA event are not independent. Repeat the trend
    # test on one row per res_event_number.
    ev_rows = []
    for ev_id, grp in rec_df.groupby("res_event_number"):
        fin = grp[grp["root_official"] != "Under_Investigation"]
        if len(fin) == 0:
            root = "Under_Investigation"
            root_aug = "Hardware_NonSoftware" if (grp["root_augmented"] == "Hardware_NonSoftware").all() else (
                "Software" if (grp["root_augmented"] == "Software").any() else "Hardware_NonSoftware"
            )
        elif (fin["root_official"] == "Software").any() and not (fin["root_official"] == "Hardware_NonSoftware").any():
            root = "Software"
            root_aug = "Software"
        elif (fin["root_official"] == "Hardware_NonSoftware").any() and not (fin["root_official"] == "Software").any():
            root = "Hardware_NonSoftware"
            root_aug = "Hardware_NonSoftware"
        else:
            root = fin["root_official"].mode().iloc[0]
            root_aug = "Software" if root == "Software" else "Hardware_NonSoftware"
        dt0 = grp["date"].min()
        year0 = int(grp["year"].min())
        ev_rows.append({
            "res_event_number": ev_id,
            "year": year0,
            "date": dt0,
            "era_3bin": "2003_2014" if year0 <= 2014 else ("2015_2020" if year0 <= 2020 else "2021_2026"),
            "root_official": root,
            "root_augmented": root_aug,
        })
    ev_df = pd.DataFrame(ev_rows)
    trend_sw_fin_distinct = cochran_armitage_3bin(ev_df, lambda s: s["root_official"] == "Software", lambda s: s["root_official"] != "Under_Investigation")
    trend_inv_distinct = cochran_armitage_3bin(ev_df, lambda s: s["root_official"] == "Under_Investigation")

    # By product code summary across 510(k) (all 1,709 & >=2003 1,077), Recalls (1,025), and Enforcement (514)
    k_by_code_all = Counter(r.get("product_code") for r in k_all)
    k_by_code_ge03 = Counter(r.get("product_code") for r in k_ge2003)
    k_by_code_ge15 = Counter(r.get("product_code") for r in k_all if str(r.get("decision_date", "")) >= "2015-01-01")
    rec_by_code = {}
    for pc, grp in rec_df.groupby("product_code"):
        fin = grp[grp["root_official"] != "Under_Investigation"]
        rec_by_code[pc] = {
            "recalls_total": int(len(grp)),
            "distinct_events": int(grp["res_event_number"].nunique()),
            "sw_official": int((grp["root_official"] == "Software").sum()),
            "hw_official": int((grp["root_official"] == "Hardware_NonSoftware").sum()),
            "under_inv": int((grp["root_official"] == "Under_Investigation").sum()),
            "sw_pct_of_finalized": round(100.0 * (fin["root_official"] == "Software").sum() / max(1, len(fin)), 1),
            "sw_augmented": int((grp["root_augmented"] == "Software").sum()),
            "sw_pct_augmented": round(100.0 * (grp["root_augmented"] == "Software").sum() / max(1, len(grp)), 1),
        }

    # Annual 510(k) clearances & AI/software penetration (2003-2026)
    ann_510k = {}
    for yr in range(2003, 2027):
        s = surv_df[surv_df["decision_year"] == yr]
        st = s[s["text_extractable"] == 1]
        ann_510k[str(yr)] = {
            "n_510k": int(len(s)),
            "n_recalled": int(s["event_any"].sum()),
            "pct_mentions_sw": round(100.0 * st["mentions_software"].mean(), 1) if len(st) else 0.0,
            "pct_mentions_ai": round(100.0 * st["mentions_ai_ml"].mean(), 1) if len(st) else 0.0,
            "pct_mentions_cyber": round(100.0 * st["mentions_cybersecurity"].mean(), 1) if len(st) else 0.0,
        }

    # Recall-level summary stats
    rec_summary = {
        "k510_total_all_years": len(k_all),
        "k510_pre2003": sum(1 for r in k_all if str(r.get("decision_date", "")) < "2003-01-01"),
        "k510_ge2003_primary": len(surv_df),
        "k510_2015_2026_modern": int((surv_df["era_2015_2026"] == 1).sum()),
        "k510_ge2003_recalled_unique": int(surv_df["event_any"].sum()),
        "k510_ge2003_total_distinct_recall_events_in_ag": int(ag_df["event"].sum()),
        "ag_distinct_fda_event_numbers": int(ag_df.loc[ag_df["event"] == 1, "res_event_number"].nunique()),
        "manufacturer_resolved_ge2003": {k: int(v) for k, v in surv_df["manufacturer"].value_counts().items()},
        "manufacturer_other_share_modern_pct": round(100.0 * (surv_df.loc[surv_df["era_2015_2026"] == 1, "manufacturer"] == "Other_Vendor").mean(), 1),
        "k510_2015_2026_recalled_unique": int(surv_df[surv_df["era_2015_2026"] == 1]["event_any"].sum()),
        "recalls_total_records": len(r_all),
        "recalls_distinct_events": int(rec_df["res_event_number"].nunique()),
        "recalls_with_k_numbers": int(rec_df["has_k_number"].sum()),
        "recalls_with_k_numbers_pct": round(100.0 * rec_df["has_k_number"].mean(), 1),
        "recalls_root_official_counts": rec_df["root_official"].value_counts().to_dict(),
        "recalls_root_augmented_counts": rec_df["root_augmented"].value_counts().to_dict(),
        "enforcement_total": len(e_all),
        "enforcement_classes": dict(Counter(x.get("classification") for x in e_all)),
        "reason_for_recall_validator": {
            "n_known_fda_recalls": len(known_recs),
            "accuracy_pct": sw_clf_acc, "sensitivity_pct": sw_clf_sens,
            "specificity_pct": sw_clf_spec, "ppv_pct": sw_clf_ppv,
        },
        "predicate_dag_summary": {
            "ge2003_summary_pdfs": int(surv_df["has_summary_pdf"].sum()),
            "ge2003_text_extractable": int(surv_df["text_extractable"].sum()),
            "ge2003_with_ge1_predicate": int((surv_df["n_predicates"] > 0).sum()),
            "modern_2015_2026_summary_pdfs": int(surv_df[surv_df["era_2015_2026"] == 1]["has_summary_pdf"].sum()),
            "modern_2015_2026_text_extractable": int(surv_df[surv_df["era_2015_2026"] == 1]["text_extractable"].sum()),
            "modern_2015_2026_with_ge1_predicate": int((surv_df[surv_df["era_2015_2026"] == 1]["n_predicates"] > 0).sum()),
            "verified_edges_total": int(len(valid_edges_df)),
            "chronologically_invalid_removed": n_future_removed,
            "context_anchored_edges_pct": round(100.0 * valid_edges_df["context_anchored"].mean(), 1),
            "external_non_rt17_predicates_checked": len(ext_ks),
            "external_predicates_with_recalls": len(ext_recalls),
            "audit_100_clearances_edges": int(len(audit_df)),
            "audit_100_chrono_valid_pct": round(100.0 * pd.to_numeric(exact_chrono["chronology_exact_valid"], errors="coerce").mean(), 1) if len(exact_chrono) else None,
            "audit_100_context_verified_pct": round(100.0 * pdf_rows["predicate_id_near_equivalence_cue"].mean(), 1) if len(pdf_rows) else None,
            "audit_100_pdf_rows": int(len(pdf_rows)),
            "audit_100_predicate_id_in_pdf_pct": round(100.0 * pdf_rows["predicate_id_in_full_pdf"].mean(), 1) if len(pdf_rows) else None,
            "audit_100_exact_chrono_n": int(len(exact_chrono)),
            "audit_100_negative_control_false_positives": int(negative_hits),
            "audit_100_negative_control_n": int(negative_n),
            "ge2003_prior_recalled_predicate_n": int(surv_df["prior_recalled_pred"].sum()),
            "ge2003_clean_predicate_n": int((surv_df["pred_status_3cat"] == "Clean_Predicate").sum()),
            "ge2003_unknown_predicate_n": int((surv_df["pred_status_3cat"] == "Unknown_or_No_Predicate").sum()),
            "tvc_post_clearance_pred_recall_transitions": int((tvc_df["post_pred_recalled_tvc"] == 1).sum()),
        },
        "pdf_era_features_ge2003": {
            "era_2003_2014": {
                "n_text_ok": int(surv_df[(surv_df["era_2015_2026"] == 0) & (surv_df["text_extractable"] == 1)].shape[0]),
                "software_pct": round(100.0 * surv_df[(surv_df["era_2015_2026"] == 0) & (surv_df["text_extractable"] == 1)]["mentions_software"].mean(), 1),
                "ai_ml_pct": round(100.0 * surv_df[(surv_df["era_2015_2026"] == 0) & (surv_df["text_extractable"] == 1)]["mentions_ai_ml"].mean(), 1),
                "adaptive_igrt_pct": round(100.0 * surv_df[(surv_df["era_2015_2026"] == 0) & (surv_df["text_extractable"] == 1)]["mentions_adaptive_igrt"].mean(), 1),
                "cybersecurity_pct": round(100.0 * surv_df[(surv_df["era_2015_2026"] == 0) & (surv_df["text_extractable"] == 1)]["mentions_cybersecurity"].mean(), 1),
            },
            "era_2015_2026": {
                "n_text_ok": int(surv_df[(surv_df["era_2015_2026"] == 1) & (surv_df["text_extractable"] == 1)].shape[0]),
                "software_pct": round(100.0 * surv_df[(surv_df["era_2015_2026"] == 1) & (surv_df["text_extractable"] == 1)]["mentions_software"].mean(), 1),
                "ai_ml_pct": round(100.0 * surv_df[(surv_df["era_2015_2026"] == 1) & (surv_df["text_extractable"] == 1)]["mentions_ai_ml"].mean(), 1),
                "adaptive_igrt_pct": round(100.0 * surv_df[(surv_df["era_2015_2026"] == 1) & (surv_df["text_extractable"] == 1)]["mentions_adaptive_igrt"].mean(), 1),
                "cybersecurity_pct": round(100.0 * surv_df[(surv_df["era_2015_2026"] == 1) & (surv_df["text_extractable"] == 1)]["mentions_cybersecurity"].mean(), 1),
            },
        },
        "secular_trends": {
            "software_share_of_finalized_root_causes": trend_sw_fin,
            "software_share_augmented_all_recalls": trend_sw_aug,
            "under_investigation_accountability_lag": trend_inv,
            "software_share_distinct_events": trend_sw_fin_distinct,
            "under_investigation_distinct_events": trend_inv_distinct,
            "distinct_event_n": int(len(ev_df)),
        },
        "annual_recalls_2003_2026": ann_rec,
        "annual_510k_2003_2026": ann_510k,
        "by_product_code": {
            pc: {
                "k510_all": int(k_by_code_all.get(pc, 0)),
                "k510_ge2003": int(k_by_code_ge03.get(pc, 0)),
                "k510_2015_2026": int(k_by_code_ge15.get(pc, 0)),
                **rec_by_code.get(pc, {"recalls_total": 0, "distinct_events": 0, "sw_official": 0, "hw_official": 0, "under_inv": 0, "sw_pct_of_finalized": 0.0, "sw_augmented": 0, "sw_pct_augmented": 0.0}),
            }
            for pc in sorted(MODALITY_MAP.keys())
        },
    }

    (RES_DIR / "stage1c_descriptive_and_dag.json").write_text(json.dumps(rec_summary, indent=2), encoding="utf-8")
    print("=== STAGE 1C PART 1 SUMMARY ===")
    print("Software finalized trend:", trend_sw_fin)
    print("Software augmented trend:", trend_sw_aug)
    print("Under Investigation lag:", trend_inv)
    print("Surv cohort N=", len(surv_df), "events=", int(surv_df["event_any"].sum()), "AG total events=", int(ag_df["event"].sum()), "TVC switches=", int((tvc_df["post_pred_recalled_tvc"]==1).sum()))


if __name__ == "__main__":
    main()
