#!/usr/bin/env python3
"""
Stage 1A — Complete Real Public Data Pull & Deterministic Extraction for Radiotherapy Device Regulatory Lifecycle Study
100% Instant-Open Public Regulatory Data:
  1. ALL 5,581 FDA MAUDE adverse event records across 17 pure Radiation Oncology product codes
  2. ALL >=2003-01-01 FDA CDRH 510(k) Summary PDFs (N=1,020; incl. 486 in 2015–2026) + pdftotext predicate extraction
  3. Complete UK MHRA GOV.UK Content API details & parsed individual RT FSNs (core 154 + expanded RT vendor query)
  4. Complete Health Canada Medical Device Recalls (recalls-rappels.canada.ca) for RT systems
"""
import concurrent.futures
import csv
import gzip
import hashlib
import json
import re
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from bs4 import BeautifulSoup

ARTICLE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = ARTICLE_DIR / "_WORK" / "01_raw_data"
PRI_DIR = RAW_DIR / "primary"
VAL_DIR = RAW_DIR / "validation"
PDF_DIR = PRI_DIR / "cdrh_510k_summary_pdfs"
RES_DIR = ARTICLE_DIR / "_WORK" / "03_results"

for d in (PRI_DIR, VAL_DIR, PDF_DIR, RES_DIR):
    d.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AcademicSafetyAudit/1.0"}

RT17 = [
    "IYE", "MUJ", "JAQ", "KXK", "IWB", "KPQ", "LHN", "JAI",
    "QVA", "IXI", "IWD", "QKB", "IWH", "IWL", "QRN", "ONL", "QUV",
]

# Strict radiation-oncology manufacturer / device keyword filter for UK MHRA & Health Canada
RT_STRONG_KEYWORDS = [
    "radiotherapy", "radiation therapy", "radiation oncology", "linear accelerator", "linac",
    "brachytherapy", "afterloader", "treatment planning", "teletherapy", "proton therapy",
    "charged-particle", "charged particle", "radiosurgery", "gamma knife", "gammaplan",
    "cyberknife", "tomotherapy", "mr-linac", "mrl", "multileaf collimator", "mlc",
    "varian", "elekta", "raysearch", "raystation", "accuray", "brainlab", "nucletron",
    "eckert & ziegler", "eckert and ziegler", "bebig", "mevion", "viewray", "reflexion",
    "vision rt", "c-rad", "sun nuclear", "standard imaging", "mim software", "lap laser",
    "mosaiq", "aria oncology", "eclipse treatment", "truebeam", "halcyon", "ethos",
    "clinac", "vitalbeam", "edge radiosurgery", "trilogy", "novalis", "versa hd",
    "elekta synergy", "elekta infinity", "elekta unity", "elekta axesse", "elekta precise",
    "monaco treatment", "oncentra", "flexitron", "microselectron", "bravos", "varisource",
    "gammamed", "leksell", "radixact", "mridian", "zap-x", "proteus", "iba dosimetry",
    "ion beam applications", "pinnacle", "oncor", "artiste", "primus", "mevatron",
    "xoft", "intrabeam", "savi scout", "theraseed", "isotopes", "iridium-192", "ir-192",
    "cobalt-60", "co-60", "i-125", "pd-103", "cs-131", "strontium-90", "exacTrac".lower(),
    "alignrt", "catalyst hd", "sentinel", "hexapod", "ivie", "xvi", "iviewgt",
    "mobetron", "liac", "probeam", "sumitomo", "hitachi proton", "optivus", "dosimetry",
    "contouring", "autocontour", "auto-contour", "syngo.via rt", "rt image", "rtog",
    "flattening filter", "beam shaping", "portal imaging", "epids", "record and verify",
    "r&v", "oncology information system", "brachy", "applicator", "tandem and ovoid",
    "intrauterine tube", "interstitial needle", "fiducial marker", "radiopaque marker",
    "orthovoltage", "superficial x-ray", "xstrahl", "wox", "gulmay", "pantak",
]

# Non-RT false-positive exclusions (e.g., Varian NMR/chromatography, Brainlab purely cranial neurosurgery navigation without RT, diagnostic X-ray)
NON_RT_EXCLUDE = [
    "gas chromatograph", "spectrometer", "mass spec", "vacuum pump", "hplc",
    "dental x-ray", "mammography", "ultrasound probe", "pacemaker", "defibrillator",
    "stent", "catheter ablation", "blood glucose", "insulin pump", "ventilator",
    "infusion pump", "dialysis", "contact lens", "hip stem", "knee prosthesis",
    "surgical stapler", "endoscope", "colonoscope", "breast implant", "suture",
    "covid-19", "rapid antigen", "pcr assay", "assay kit", "reagent",
]


def is_rt_text(text: str) -> bool:
    low = (text or "").lower()
    if any(ex in low for ex in NON_RT_EXCLUDE):
        # Allow override only if explicit radiation-therapy term is present
        if not any(k in low for k in ["radiotherapy", "radiation therapy", "brachytherapy", "linear accelerator", "linac", "proton therapy", "radiosurgery", "gamma knife", "cyberknife", "tomotherapy", "afterloader", "treatment planning"]):
            return False
    return any(k in low for k in RT_STRONG_KEYWORDS)


def http_get_bytes(url: str, timeout: int = 40, retries: int = 3):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code in (404, 410):
                return e.code, None
            if attempt == retries - 1:
                return e.code, None
            time.sleep(1.0 * (attempt + 1))
        except Exception:
            if attempt == retries - 1:
                return 0, None
            time.sleep(1.2 * (attempt + 1))
    return 0, None


def http_get_json(url: str, timeout: int = 45, retries: int = 3):
    st, data = http_get_bytes(url, timeout=timeout, retries=retries)
    if st == 200 and data:
        return json.loads(data.decode("utf-8", errors="ignore"))
    return None


# ==============================================================================
# PART 1: PULL ALL 5,581 FDA MAUDE ADVERSE EVENT RECORDS (PER PRODUCT CODE)
# ==============================================================================
def pull_all_maude():
    out_path = PRI_DIR / "openfda_rt17_maude_all.json.gz"
    if out_path.exists() and out_path.stat().st_size > 500_000:
        with gzip.open(out_path, "rt", encoding="utf-8") as gz:
            d = json.load(gz)
        print(f"[MAUDE] Cached: {len(d['results'])} deduplicated MDRs")
        return d

    print("[MAUDE] Pulling complete 17-code FDA MAUDE dataset...")
    by_key = {}
    per_code_counts = {}
    last_updated = None

    for code in RT17:
        search = urllib.parse.quote(f'device.device_report_product_code:"{code}"', safe=':+[]()')
        skip = 0
        total = None
        fetched = 0
        while True:
            url = f"https://api.fda.gov/device/event.json?search={search}&limit=100&skip={skip}"
            res = http_get_json(url, timeout=60)
            if not res:
                break
            if last_updated is None:
                last_updated = res.get("meta", {}).get("last_updated")
            if total is None:
                total = int(res["meta"]["results"]["total"])
            batch = res.get("results", [])
            if not batch:
                break
            for row in batch:
                key = str(row.get("mdr_report_key") or row.get("report_number") or f"{code}_{skip}_{fetched}")
                if key not in by_key:
                    # Keep compact essential fields to keep file clean & fast
                    devs = []
                    for dv in row.get("device", []) or []:
                        devs.append({
                            "product_code": dv.get("device_report_product_code"),
                            "brand_name": dv.get("brand_name"),
                            "generic_name": dv.get("generic_name"),
                            "manufacturer_d_name": dv.get("manufacturer_d_name"),
                            "model_number": dv.get("model_number"),
                            "device_operator": dv.get("device_operator"),
                            "openfda_device_name": (dv.get("openfda") or {}).get("device_name"),
                        })
                    texts = [
                        {"type": t.get("text_type_code"), "text": t.get("text")}
                        for t in (row.get("mdr_text") or [])
                        if t.get("text")
                    ]
                    by_key[key] = {
                        "mdr_report_key": row.get("mdr_report_key"),
                        "report_number": row.get("report_number"),
                        "event_type": row.get("event_type"),
                        "date_received": row.get("date_received"),
                        "date_of_event": row.get("date_of_event"),
                        "date_report": row.get("date_report"),
                        "report_source_code": row.get("report_source_code"),
                        "adverse_event_flag": row.get("adverse_event_flag"),
                        "product_problem_flag": row.get("product_problem_flag"),
                        "product_problems": row.get("product_problems") or [],
                        "remedial_action": row.get("remedial_action") or [],
                        "manufacturer_name": row.get("manufacturer_name"),
                        "manufacturer_country": row.get("manufacturer_country"),
                        "source_type": row.get("source_type") or [],
                        "event_location": row.get("event_location"),
                        "type_of_report": row.get("type_of_report") or [],
                        "summary_report_flag": row.get("summary_report_flag"),
                        "devices": devs,
                        "mdr_text": texts,
                        "matched_rt_codes": [code],
                    }
                else:
                    if code not in by_key[key]["matched_rt_codes"]:
                        by_key[key]["matched_rt_codes"].append(code)
            fetched += len(batch)
            skip += len(batch)
            if len(batch) < 100 or skip >= total:
                break
            time.sleep(0.15)
        per_code_counts[code] = {"api_total": total or 0, "fetched": fetched}
        print(f"  {code}: {fetched}/{total or 0}")
        time.sleep(0.08)

    results = list(by_key.values())
    payload = {
        "last_updated": last_updated,
        "total_dedup_mdrs": len(results),
        "per_code_counts": per_code_counts,
        "event_type_counts": dict(Counter(r.get("event_type") or "" for r in results)),
        "results": results,
    }
    with gzip.open(out_path, "wt", encoding="utf-8") as gz:
        json.dump(payload, gz)
    print(f"[MAUDE] Saved {len(results)} deduplicated MDRs -> {out_path.name} ({out_path.stat().st_size/1e6:.2f} MB)")
    return payload


# ==============================================================================
# PART 2: DOWNLOAD ALL >=2003 CDRH 510(k) SUMMARY PDFs & EXTRACT PREDICATES
# ==============================================================================
def extract_predicates_from_text(txt: str, self_k: str):
    """
    Two-tier deterministic predicate extraction from FDA CDRH 510(k) Summary PDFs:
    - Tier A (Context-anchored): K/DEN/P numbers appearing near predicate/substantial equivalence sections or tables
    - Tier B (Document-wide): All unique K/DEN/P numbers in the document excluding self_k
    Also extracts software/AI/MR-Linac/adaptive/proton technical flags.
    """
    self_k_u = self_k.upper()
    # Normalize line breaks and spacing issues like "K 123456" -> "K123456"
    norm = re.sub(r"\s+", " ", txt or "")
    # Find all K###### (6 digits) or DEN######
    all_matches = list(re.finditer(r"\b((?:K|DEN)\d{6})\b", norm, re.I))
    doc_wide = []
    anchored = []
    snippets = {}

    pred_kw = re.compile(
        r"(predicate|substantial(?:ly)?\s+equivalen|legally\s+marketed|reference\s+device|cleared\s+under|"
        r"previously\s+cleared|prior\s+clearance|primary\s+predicate|secondary\s+predicate|510\(k\)\s*(?:number|no\.?|#))",
        re.I,
    )
    # Exclude obvious false-positive citations (e.g., ISO/IEC standards rarely look like K\d{6}, but FDA guidance or boilerplate can)
    for m in all_matches:
        cand = m.group(1).upper()
        if cand == self_k_u:
            continue
        # Basic sanity check on K-number year: 1976-2026 => YY in 76..99 or 00..26
        if cand.startswith("K"):
            yy = int(cand[1:3])
            if not (yy >= 76 or yy <= 26):
                continue
        if cand not in doc_wide:
            doc_wide.append(cand)
        s0 = max(0, m.start() - 350)
        s1 = min(len(norm), m.end() + 250)
        ctx = norm[s0:s1]
        if cand not in snippets:
            snippets[cand] = ctx[:320]
        if pred_kw.search(ctx):
            if cand not in anchored:
                anchored.append(cand)

    # Also detect if PDF text is scanned image (very low char count)
    low = norm.lower()
    flags = {
        "char_count": len(norm),
        "is_text_extractable": len(norm) >= 300,
        "mentions_software": bool(re.search(r"\b(software|firmware|algorithm|dicom|tps|treatment planning|record and verify|r&v)\b", low)),
        "mentions_ai_ml": bool(re.search(r"\b(artificial intelligence|machine learning|deep learning|neural network|convolutional|auto-?contour|auto-?segment|ai-based|ai algorithm)\b", low)),
        "mentions_adaptive_igrt": bool(re.search(r"\b(adaptive radiotherapy|adaptive radiation|online adaptive|cbct|cone-?beam|igrt|surface-?guided|sgrt|mr-?linac|mri-?guided|biology-?guided)\b", low)),
        "mentions_cybersecurity": bool(re.search(r"\b(cybersecurity|iec 62304|software level of concern|major level of concern|moderate level of concern)\b", low)),
    }
    # Primary predicates: prefer context-anchored if found; fallback to doc-wide if small clear list (<=8)
    primary_preds = anchored if anchored else (doc_wide if len(doc_wide) <= 8 else doc_wide[:8])
    return primary_preds, anchored, doc_wide, snippets, flags


def download_and_parse_one_pdf(item):
    kn, pc, ddt, dname, stmt = item
    if stmt != "Summary" or not kn.startswith("K"):
        return {
            "k_number": kn, "product_code": pc, "decision_date": ddt,
            "statement_or_summary": stmt, "pdf_status": "no_summary",
            "predicates_primary": [], "predicates_anchored": [], "predicates_docwide": [],
            "snippets": {}, "char_count": 0, "is_text_extractable": False,
            "mentions_software": False, "mentions_ai_ml": False,
            "mentions_adaptive_igrt": False, "mentions_cybersecurity": False,
        }
    yy = kn[1:3]
    # FDA CDRH uses pdf{yy}/{K}.pdf for 2002+, and pdf/{K}.pdf or pdf{yy} without leading zero for 2000-2009!
    # Specifically for K03xxxx -> pdf3/K03xxxx.pdf! Let's check both pdf{int(yy)} and pdf{yy}!
    yy_int = str(int(yy))
    urls = [f"https://www.accessdata.fda.gov/cdrh_docs/pdf{yy_int}/{kn}.pdf"]
    if yy_int != yy:
        urls.append(f"https://www.accessdata.fda.gov/cdrh_docs/pdf{yy}/{kn}.pdf")
    urls.append(f"https://www.accessdata.fda.gov/cdrh_docs/pdf/{kn}.pdf")

    dest = PDF_DIR / f"{kn}.pdf"
    status_str = "cached"
    if not dest.exists() or dest.stat().st_size < 1000:
        got = False
        for u in urls:
            st, data = http_get_bytes(u, timeout=30, retries=2)
            if st == 200 and data and data[:4] == b"%PDF":
                dest.write_bytes(data)
                status_str = f"downloaded:{u}"
                got = True
                break
        if not got:
            status_str = "http_not_found"
            return {
                "k_number": kn, "product_code": pc, "decision_date": ddt,
                "statement_or_summary": stmt, "pdf_status": status_str,
                "predicates_primary": [], "predicates_anchored": [], "predicates_docwide": [],
                "snippets": {}, "char_count": 0, "is_text_extractable": False,
                "mentions_software": False, "mentions_ai_ml": False,
                "mentions_adaptive_igrt": False, "mentions_cybersecurity": False,
            }

    try:
        proc = subprocess.run(["pdftotext", str(dest), "-"], capture_output=True, text=True, timeout=20)
        txt = proc.stdout or ""
    except Exception:
        txt = ""

    prim, anch, docw, snips, flags = extract_predicates_from_text(txt, kn)
    return {
        "k_number": kn, "product_code": pc, "decision_date": ddt,
        "statement_or_summary": stmt, "pdf_status": status_str,
        "predicates_primary": prim, "predicates_anchored": anch, "predicates_docwide": docw,
        "snippets": snips, **flags,
    }


def pull_cdrh_pdfs_and_predicates():
    out_json = RES_DIR / "k510_pdf_predicate_extraction.json.gz"
    with gzip.open(PRI_DIR / "openfda_rt17_510k_all.json.gz", "rt", encoding="utf-8") as gz:
        k_rows = json.load(gz)["results"]

    targets = [
        (r["k_number"], r.get("product_code", ""), r.get("decision_date", ""), r.get("device_name", ""), r.get("statement_or_summary", ""))
        for r in k_rows
        if str(r.get("decision_date", "")) >= "2003-01-01"
    ]
    print(f"[CDRH PDFs] Processing {len(targets)} >=2003 510(k) clearances ({sum(1 for x in targets if x[4]=='Summary')} Summaries)...")
    t0 = time.time()
    records = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(download_and_parse_one_pdf, item) for item in targets]
        done_n = 0
        for fut in concurrent.futures.as_completed(futs):
            records.append(fut.result())
            done_n += 1
            if done_n % 150 == 0 or done_n == len(targets):
                n_ok = sum(1 for r in records if r["is_text_extractable"])
                n_pred = sum(1 for r in records if r["predicates_primary"])
                print(f"  progress {done_n}/{len(targets)} ({time.time()-t0:.1f}s) | text_ok={n_ok} | with_preds={n_pred}")

    records.sort(key=lambda x: (x["decision_date"], x["k_number"]))
    with gzip.open(out_json, "wt", encoding="utf-8") as gz:
        json.dump(records, gz)

    # Save clean edge CSV & features CSV
    edge_rows = []
    feat_rows = []
    for r in records:
        feat_rows.append({
            "k_number": r["k_number"],
            "product_code": r["product_code"],
            "decision_date": r["decision_date"],
            "statement_or_summary": r["statement_or_summary"],
            "pdf_status": r["pdf_status"].split(":")[0],
            "char_count": r["char_count"],
            "is_text_extractable": int(r["is_text_extractable"]),
            "n_predicates_primary": len(r["predicates_primary"]),
            "n_predicates_anchored": len(r["predicates_anchored"]),
            "n_predicates_docwide": len(r["predicates_docwide"]),
            "predicates_list": ";".join(r["predicates_primary"]),
            "mentions_software": int(r["mentions_software"]),
            "mentions_ai_ml": int(r["mentions_ai_ml"]),
            "mentions_adaptive_igrt": int(r["mentions_adaptive_igrt"]),
            "mentions_cybersecurity": int(r["mentions_cybersecurity"]),
        })
        for p in r["predicates_primary"]:
            edge_rows.append({
                "child_k_number": r["k_number"],
                "child_product_code": r["product_code"],
                "child_decision_date": r["decision_date"],
                "predicate_k_number": p,
                "context_anchored": int(p in r["predicates_anchored"]),
                "context_snippet": (r["snippets"].get(p) or "").replace("\n", " "),
            })

    with open(RES_DIR / "k510_pdf_features.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(feat_rows[0].keys()))
        w.writeheader()
        w.writerows(feat_rows)

    with open(RES_DIR / "predicate_edges.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["child_k_number", "child_product_code", "child_decision_date", "predicate_k_number", "context_anchored", "context_snippet"])
        w.writeheader()
        w.writerows(edge_rows)

    print(f"[CDRH PDFs] Done in {time.time()-t0:.1f}s: {len(records)} clearances, {len(edge_rows)} predicate edges")
    return records


# ==============================================================================
# PART 3: UK MHRA FULL CONTENT API PULL & INDIVIDUAL RT FSN PARSER
# ==============================================================================
def pull_uk_mhra_details():
    out_path = VAL_DIR / "uk_mhra_rt_full_details.json.gz"
    core_uk = json.loads((VAL_DIR / "uk_mhra_rt_alerts_all.json").read_text(encoding="utf-8"))
    pages_by_link = {}
    for x in core_uk.get("results", []):
        lnk = x.get("link")
        if lnk:
            pages_by_link[lnk] = {"source": "core_154", "title": x.get("title"), "public_timestamp": x.get("public_timestamp"), "description": x.get("description")}

    # Also query expanded RT manufacturer terms on GOV.UK Search API to avoid missing RaySearch/Accuray/Brainlab/Nucletron/IBA/ViewRay
    extra_q = 'RaySearch+OR+Accuray+OR+Brainlab+OR+Tomotherapy+OR+CyberKnife+OR+"Gamma+Knife"+OR+Nucletron+OR+ViewRay+OR+Mevion+OR+RayStation'
    extra_url = f"https://www.gov.uk/api/search.json?filter_content_store_document_type=medical_safety_alert&q={extra_q}&count=500"
    extra_res = http_get_json(extra_url) or {}
    n_extra_new = 0
    for x in extra_res.get("results", []):
        lnk = x.get("link")
        if lnk and lnk not in pages_by_link:
            pages_by_link[lnk] = {"source": "expanded_rt_vendors", "title": x.get("title"), "public_timestamp": x.get("public_timestamp"), "description": x.get("description")}
            n_extra_new += 1

    print(f"[UK MHRA] Fetching GOV.UK Content API for {len(pages_by_link)} pages (core={len(core_uk.get('results',[]))}, extra_new={n_extra_new})...")

    def fetch_one(lnk):
        u = f"https://www.gov.uk/api/content{lnk}"
        d = http_get_json(u, timeout=30)
        return lnk, d

    raw_pages = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for lnk, d in ex.map(fetch_one, list(pages_by_link.keys())):
            if d:
                raw_pages[lnk] = d

    # Parse individual RT FSN entries from weekly FSN pages AND standalone alerts
    rt_fsn_entries = []
    for lnk, d in raw_pages.items():
        meta_src = pages_by_link[lnk]["source"]
        title = d.get("title") or ""
        first_pub = (d.get("first_published_at") or d.get("public_updated_at") or "")[:10]
        pub_upd = (d.get("public_updated_at") or "")[:10]
        body_html = (d.get("details") or {}).get("body") or ""
        soup = BeautifulSoup(body_html, "lxml")

        is_weekly = "field safety notice" in title.lower()
        if is_weekly:
            # Each FSN is usually headed by <h3> or <h2> or table rows
            h3s = soup.find_all(["h3", "h4"])
            if h3s:
                for h in h3s:
                    heading = h.get_text(" ", strip=True)
                    parts = [heading]
                    sib = h.find_next_sibling()
                    while sib and sib.name not in ("h2", "h3", "h4"):
                        parts.append(sib.get_text(" ", strip=True))
                        sib = sib.find_next_sibling()
                    block = " | ".join(p for p in parts if p)
                    if is_rt_text(block):
                        # Extract manufacturer (before colon) and MHRA ref
                        mfr = heading.split(":")[0].strip() if ":" in heading else ""
                        dev = heading.split(":", 1)[1].strip() if ":" in heading else heading
                        ref_m = re.search(r"MHRA reference[:\s]+([0-9/A-Za-z-]+)", block, re.I)
                        # Extract FSN date (e.g. "May 2021" or "12 May 2021")
                        dt_m = re.search(r"\b(\d{1,2}\s+)?(January|February|March|April|May|June|July|August|September|October|November|December)\s+(20\d{2}|19\d{2})\b", block, re.I)
                        rt_fsn_entries.append({
                            "uk_entry_id": f"{lnk}#{re.sub(r'[^a-z0-9]+','_',heading.lower())[:40]}",
                            "source_query": meta_src,
                            "alert_category": "Weekly_FSN_Entry",
                            "page_link": lnk,
                            "page_title": title,
                            "mhra_first_published": first_pub,
                            "mhra_public_updated": pub_upd,
                            "manufacturer_raw": mfr,
                            "device_raw": dev,
                            "mhra_ref": ref_m.group(1) if ref_m else "",
                            "fsn_date_text": dt_m.group(0) if dt_m else "",
                            "full_text": block[:1200],
                        })
            else:
                # Fallback: check table rows or paragraphs
                rows = soup.find_all("tr")
                for idx, tr in enumerate(rows):
                    txt = " | ".join(td.get_text(" ", strip=True) for td in tr.find_all(["td", "th"]))
                    if is_rt_text(txt):
                        rt_fsn_entries.append({
                            "uk_entry_id": f"{lnk}#tr_{idx}",
                            "source_query": meta_src,
                            "alert_category": "Weekly_FSN_TableRow",
                            "page_link": lnk,
                            "page_title": title,
                            "mhra_first_published": first_pub,
                            "mhra_public_updated": pub_upd,
                            "manufacturer_raw": "",
                            "device_raw": txt[:140],
                            "mhra_ref": "",
                            "fsn_date_text": "",
                            "full_text": txt[:1200],
                        })
        else:
            # Standalone alert (MDA, DSI, NatPSA, etc.)
            full_txt = f"{title} | {d.get('description','')} | " + soup.get_text(" ", strip=True)
            if is_rt_text(full_txt):
                ref_m = re.search(r"\b(MDA/\d{4}/\d+|DSI/\d{4}/\d+|NatPSA/\d{4}/\d+/\w+)\b", full_txt, re.I)
                rt_fsn_entries.append({
                    "uk_entry_id": lnk,
                    "source_query": meta_src,
                    "alert_category": "Standalone_MHRA_Alert",
                    "page_link": lnk,
                    "page_title": title,
                    "mhra_first_published": first_pub,
                    "mhra_public_updated": pub_upd,
                    "manufacturer_raw": "",
                    "device_raw": title,
                    "mhra_ref": ref_m.group(1) if ref_m else "",
                    "fsn_date_text": first_pub,
                    "full_text": full_txt[:1500],
                })

    payload = {
        "core_pages_count": len(core_uk.get("results", [])),
        "total_unique_pages_fetched": len(raw_pages),
        "parsed_rt_fsn_count": len(rt_fsn_entries),
        "rt_fsn_entries": rt_fsn_entries,
    }
    with gzip.open(out_path, "wt", encoding="utf-8") as gz:
        json.dump(payload, gz)
    print(f"[UK MHRA] Fetched {len(raw_pages)} pages -> parsed {len(rt_fsn_entries)} confirmed RT FSN/alert entries")
    return payload


# ==============================================================================
# PART 4: HEALTH CANADA RADIOTHERAPY RECALLS PULL
# ==============================================================================
def pull_health_canada_recalls():
    out_path = VAL_DIR / "health_canada_rt_recalls_all.json.gz"
    if out_path.exists() and out_path.stat().st_size > 20_000:
        with gzip.open(out_path, "rt", encoding="utf-8") as gz:
            d = json.load(gz)
        print(f"[Health Canada] Cached: {len(d['rt_recalls'])} confirmed RT recalls")
        return d

    queries = [
        "radiotherapy", "radiation therapy", "linear accelerator", "brachytherapy",
        "Varian", "Elekta", "RaySearch", "Accuray", "Brainlab", "Tomotherapy",
        "Gamma Knife", "CyberKnife", "Nucletron", "MOSAIQ", "RayStation",
        "Eclipse Varian", "ViewRay", "Mevion", "Vision RT", "Eckert Ziegler",
    ]
    alert_links = set()
    print(f"[Health Canada] Searching {len(queries)} RT terms on recalls-rappels.canada.ca...")
    for q in queries:
        for page in range(0, 12):
            u = f"https://recalls-rappels.canada.ca/en/search/site?search_api_fulltext={urllib.parse.quote(q)}&f%5B0%5D=category%3A144&page={page}"
            st, data = http_get_bytes(u, timeout=30, retries=2)
            if st != 200 or not data:
                break
            soup = BeautifulSoup(data.decode("utf-8", errors="ignore"), "lxml")
            found_here = set()
            for a in soup.find_all("a", href=True):
                href = a["href"]
                if href.startswith("/en/alert-recall/"):
                    found_here.add(href.split("?")[0])
            new_links = found_here - alert_links
            alert_links |= found_here
            # Stop paging if fewer than 15 results on page
            if len(found_here) < 15:
                break
            time.sleep(0.15)
        time.sleep(0.1)

    print(f"[Health Canada] Discovered {len(alert_links)} unique candidate device recall pages; fetching details...")

    def parse_hc_page(href):
        url = f"https://recalls-rappels.canada.ca{href}"
        st, data = http_get_bytes(url, timeout=30, retries=2)
        if st != 200 or not data:
            return None
        soup = BeautifulSoup(data.decode("utf-8", errors="ignore"), "lxml")
        h1 = soup.find("h1")
        title = h1.get_text(" ", strip=True) if h1 else ""
        main = soup.find("main") or soup
        text = "\n".join(line.strip() for line in main.get_text("\n").splitlines() if line.strip())

        def grab_after(label_pat):
            m = re.search(label_pat + r"\s*\n\s*([^\n]+)", text, re.I)
            return m.group(1).strip() if m else ""

        ra_id = grab_after(r"Identification number")
        rec_class = grab_after(r"Recall class")
        orig_pub = grab_after(r"Original published date:?")
        last_upd = grab_after(r"Last updated")
        brands = grab_after(r"Brand\(s\)")
        companies = grab_after(r"Companies")
        category = grab_after(r"Category")
        start_m = re.search(r"Recall start date:\s*([A-Za-z]+\s+\d{1,2},\s+\d{4}|\d{4}-\d{2}-\d{2})", text, re.I)
        start_raw = start_m.group(1).strip() if start_m else ""
        start_iso = ""
        if start_raw:
            for fmt in ("%B %d, %Y", "%b %d, %Y", "%Y-%m-%d"):
                try:
                    start_iso = datetime.strptime(start_raw, fmt).strftime("%Y-%m-%d")
                    break
                except Exception:
                    pass

        # Extract Issue paragraph
        issue_m = re.search(r"\nIssue\n(.+?)(?:\nRecall start date|\nAdditional information|\nWhat to do)", text, re.S)
        issue_txt = re.sub(r"\s+", " ", issue_m.group(1)).strip() if issue_m else ""

        combined = f"{title} {brands} {companies} {category} {issue_txt}"
        return {
            "hc_path": href,
            "url": url,
            "ra_id": ra_id,
            "title": title,
            "brands": brands,
            "companies": companies,
            "category": category,
            "recall_class": rec_class,
            "recall_start_date": start_iso,
            "recall_start_raw": start_raw,
            "original_published_date": orig_pub[:10] if orig_pub else "",
            "last_updated": last_upd[:10] if last_upd else "",
            "issue_text": issue_txt[:1500],
            "is_confirmed_rt": is_rt_text(combined),
        }

    all_parsed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for res in ex.map(parse_hc_page, sorted(alert_links)):
            if res:
                all_parsed.append(res)

    rt_recalls = [r for r in all_parsed if r["is_confirmed_rt"]]
    payload = {
        "candidate_pages_discovered": len(alert_links),
        "pages_parsed": len(all_parsed),
        "confirmed_rt_recalls_count": len(rt_recalls),
        "recall_class_counts": dict(Counter(r["recall_class"] for r in rt_recalls)),
        "rt_recalls": rt_recalls,
    }
    with gzip.open(out_path, "wt", encoding="utf-8") as gz:
        json.dump(payload, gz)
    print(f"[Health Canada] Parsed {len(all_parsed)} pages -> {len(rt_recalls)} confirmed RT recalls (classes={payload['recall_class_counts']})")
    return payload


def update_manifest():
    files = []
    for p in sorted(RAW_DIR.rglob("*")):
        if p.is_file() and p.name not in ("DATA_MANIFEST.json", "SHA256SUMS.txt") and "cdrh_510k_summary_pdfs" not in p.parts:
            sha = hashlib.sha256(p.read_bytes()).hexdigest()
            files.append({
                "rel_path": str(p.relative_to(RAW_DIR)),
                "bytes": p.stat().st_size,
                "sha256": sha,
            })
    # Summarize PDF directory cleanly
    pdf_files = sorted(PDF_DIR.glob("*.pdf"))
    pdf_bytes = sum(p.stat().st_size for p in pdf_files)
    total_bytes = sum(f["bytes"] for f in files) + pdf_bytes
    (RAW_DIR / "DATA_MANIFEST_STAGE1.json").write_text(json.dumps({
        "study_slug": "pancancer-radiotherapy-device-recall-cascade",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "core_files_count": len(files),
        "cdrh_pdf_count": len(pdf_files),
        "cdrh_pdf_mb": round(pdf_bytes / 1e6, 2),
        "total_mb": round(total_bytes / 1e6, 2),
        "files": files,
    }, indent=2), encoding="utf-8")
    (RAW_DIR / "SHA256SUMS.txt").write_text(
        "\n".join(f"{f['sha256']}  {f['rel_path']}" for f in files) + "\n", encoding="utf-8"
    )
    print(f"[MANIFEST] Updated: {len(files)} core files + {len(pdf_files)} CDRH PDFs = {total_bytes/1e6:.2f} MB total")


def main():
    t0 = time.time()
    pull_all_maude()
    pull_cdrh_pdfs_and_predicates()
    pull_uk_mhra_details()
    pull_health_canada_recalls()
    update_manifest()
    print(f"=== STAGE 1A COMPLETE in {time.time()-t0:.1f}s ===")


if __name__ == "__main__":
    main()
