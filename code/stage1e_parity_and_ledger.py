#!/usr/bin/env python3
"""
Stage 1E: Deterministic Python 3.10 x R 4.5.3 Dual-Engine Parity Audit
& Single-Step Decimal ROUND_HALF_UP Master Statistical Ledger (`stats_ledger.json`).
"""
from decimal import Decimal, ROUND_HALF_UP
import json
import math
from pathlib import Path

ARTICLE_DIR = Path(__file__).resolve().parents[2]
RES_DIR = ARTICLE_DIR / "_WORK" / "03_results"


def d_round(val, ndigits=2):
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    q = Decimal("1") if ndigits == 0 else Decimal("1." + "0" * ndigits)
    return str(Decimal(repr(float(val))).quantize(q, rounding=ROUND_HALF_UP))


def fmt_p(p):
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "—"
    if p < 0.0001:
        return "<0.0001"
    if p < 0.001:
        return "<0.001"
    if p < 0.01:
        return d_round(p, 4)
    if p < 0.05:
        return d_round(p, 3)
    return d_round(p, 2)


def fmt_est_ci(est, lo, hi, nd=2):
    return f"{d_round(est, nd)} ({d_round(lo, nd)}–{d_round(hi, nd)})"


def main():
    py = json.loads((RES_DIR / "stage1c_python_summary.json").read_text(encoding="utf-8"))
    r  = json.loads((RES_DIR / "stage1c_r_results.json").read_text(encoding="utf-8"))
    xb = json.loads((RES_DIR / "stage1d_cross_border_results.json").read_text(encoding="utf-8"))
    md = json.loads((RES_DIR / "maude_adjudication_results.json").read_text(encoding="utf-8"))
    import csv as _csv
    with open(RES_DIR / "survival_cohort_ge2003.csv", encoding="utf-8") as _f:
        surv_rows_raw = list(_csv.DictReader(_f))

    # 1. Check ZERO model separation in R results
    sep_hits = []
    for sec in ["fine_gray_models", "cox_models"]:
        for mname, mdict in r[sec].items():
            if not isinstance(mdict, dict) or mname == "ph_diagnostics":
                continue
            for k, v in mdict.items():
                if isinstance(v, dict) and v.get("separated"):
                    sep_hits.append(f"{sec}.{mname}.{k}")
    assert len(sep_hits) == 0, f"Separated models found: {sep_hits}"

    # 2. Formal Python 3.10 vs R 4.5.3 Dual-Engine Parity Matrix
    checks = []

    def add_chk(name, r_val, py_val, tol=1e-5):
        diff = abs(float(r_val) - float(py_val))
        ok = diff <= tol
        checks.append({
            "check": name, "r_value": float(r_val), "py_value": float(py_val),
            "abs_diff": diff, "tol": tol, "pass": ok,
        })
        assert ok, f"PARITY FAIL on {name}: R={r_val}, Py={py_val}, diff={diff} > {tol}"

    # 2A. Aalen-Johansen CIF (Official 3-Cause, Clock 1 & Clock 2A: 12 checks)
    r_cif = r["cif_landmarks"]
    p_cif = py["python_independent_benchmarks"]["aj_cif_official_init"]
    p_cif_v = py["python_independent_benchmarks"]["aj_cif_official_fda_vis"]
    for lbl, rk1, rk2, pdict, pk in [
        ("AJ_CIF_Init_Clean_SW", "official_sw_clock1_init", "clean", p_cif, "clean_sw"),
        ("AJ_CIF_Init_Prior_SW", "official_sw_clock1_init", "prior", p_cif, "prior_sw"),
        ("AJ_CIF_Init_Clean_HW", "official_hw_clock1_init", "clean", p_cif, "clean_hw"),
        ("AJ_CIF_Init_Prior_HW", "official_hw_clock1_init", "prior", p_cif, "prior_hw"),
        ("AJ_CIF_Init_Clean_UI", "official_ui_clock1_init", "clean", p_cif, "clean_ui"),
        ("AJ_CIF_Init_Prior_UI", "official_ui_clock1_init", "prior", p_cif, "prior_ui"),
        ("AJ_CIF_Vis_Clean_SW",  "official_sw_clock2a_vis", "clean", p_cif_v, "clean_sw"),
        ("AJ_CIF_Vis_Prior_SW",  "official_sw_clock2a_vis", "prior", p_cif_v, "prior_sw"),
    ]:
        for yr in ("yr_3", "yr_5", "yr_10"):
            add_chk(f"{lbl}_{yr}", r_cif[rk1][rk2][yr]["est_pct"], pdict[pk][yr]["est_pct"], tol=1e-9)

    # 2B. R survival::survfit AJ vs R cmprsk::cuminc (4 checks at 10 yr)
    for lbl, rk1, rk2, sk in [
        ("R_survfit_vs_cuminc_Init_Clean_SW_10y", "official_sw_clock1_init", "clean", "init_clean_sw"),
        ("R_survfit_vs_cuminc_Init_Prior_SW_10y", "official_sw_clock1_init", "prior", "init_prior_sw"),
        ("R_survfit_vs_cuminc_Vis_Clean_SW_10y",  "official_sw_clock2a_vis", "clean", "vis_clean_sw"),
        ("R_survfit_vs_cuminc_Vis_Prior_SW_10y",  "official_sw_clock2a_vis", "prior", "vis_prior_sw"),
    ]:
        add_chk(lbl, r_cif[rk1][rk2]["yr_10"]["est_pct"], r["aj_survfit_crosscheck"][sk]["yr_10"]["est_pct"], tol=1e-9)

    # 2C. Cause-Specific Cox PH HRs AND SEs (R survival::coxph vs Python lifelines CoxPHFitter)
    pb = py["python_independent_benchmarks"]
    for lbl, rm, rk, pm, pk in [
        ("Cox_Official_SW_Init_Lineage", "cox_off_sw_init_lin", "pred_init", "cox_official_sw_init_lineage", "pred_init"),
        ("Cox_Official_SW_Vis_Lineage",  "cox_off_sw_vis3_lin", "pred_vis",  "cox_official_sw_vis_lineage", "pred_vis"),
        ("Cox_Any_Init_Lineage",         "cox_any_init_lin",    "pred_init", "cox_any_init_lineage", "pred_init"),
        ("Cox_Any_Init_MfrStrata",       "cox_any_mfr_strata",  "pred_init", "cox_any_init_mfr_strata", "pred_init"),
        ("Cox_Official_SW_MfrModStrata", "cox_off_sw_mfr_mod_strata", "pred_init", "cox_official_sw_init_mfr_mod_strata", "pred_init"),
    ]:
        add_chk(f"{lbl}_HR", r["cox_models"][rm][rk]["HR"], pb[pm][pk]["HR"], tol=1e-5)
        add_chk(f"{lbl}_SE", r["cox_models"][rm][rk]["se"], pb[pm][pk]["se"], tol=1e-4)

    # 2D. Fine-Gray cmprsk::crr vs survival::finegray point sHR parity
    add_chk("FG_crr_vs_finegray_OffSW_Init", r["fine_gray_models"]["crr_off_sw_init_npred"]["pred_init"]["sHR"], r["fine_gray_models"]["survival_fg_off_sw_init_lin"]["pred_init"]["HR"], tol=5e-4)
    add_chk("FG_crr_vs_finegray_OffSW_Vis",  r["fine_gray_models"]["crr_off_sw_vis3_npred"]["pred_vis"]["sHR"],  r["fine_gray_models"]["survival_fg_off_sw_vis3_lin"]["pred_vis"]["HR"], tol=5e-4)

    # 2E. MAUDE Logistic Regression (R stats::glm vs Python statsmodels Logit)
    mr = r["maude_r_verify"]
    for lbl, rm, pm, term in [
        ("MAUDE_Pure_Brachy_aOR", "pure_all", "maude_logit_pure_all", "mod_Brachy"),
        ("MAUDE_Pure_Particle_aOR", "pure_all", "maude_logit_pure_all", "mod_Particle"),
        ("MAUDE_Pure_TPS_aOR", "pure_all", "maude_logit_pure_all", "mod_TPS"),
        ("MAUDE_Pure_MfrSrc_aOR", "pure_all", "maude_logit_pure_all", "is_mfr_source"),
        ("MAUDE_Official_Brachy_aOR", "official_all", "maude_logit_official_all", "mod_Brachy"),
        ("MAUDE_JAQ_vs_IYE_All_aOR", "jaq_vs_iye_all", "maude_logit_jaq_vs_iye_all", "is_JAQ"),
        ("MAUDE_JAQ_vs_IYE_Mod_aOR", "jaq_vs_iye_modern", "maude_logit_jaq_vs_iye_modern", "is_JAQ"),
    ]:
        add_chk(lbl, mr[rm][term]["aOR"], pb[pm][term]["aOR"], tol=1e-5)
        add_chk(lbl + "_SE", mr[rm][term]["se"], pb[pm][term]["se"], tol=1e-5)

    # 2F. Cross-Border Wilcoxon & Medians (R wilcox.test vs Python scipy.stats.wilcoxon)
    xbr = r["cross_border_r_verify"]
    add_chk("XB_UK_FDA_Unified_Median", xbr["UK_MHRA_vs_US_FDA"]["median"], xb["matching"]["uk_vs_fda_unified_180d"]["median_signed_delta_days"], tol=1e-9)
    add_chk("XB_UK_FDA_Unified_WilcoxonP", xbr["UK_MHRA_vs_US_FDA"]["wilcoxon_p_asymp"], xb["matching"]["uk_vs_fda_unified_180d"]["wilcoxon_p"], tol=1e-6)
    add_chk("XB_HC_FDA_Unified_Median", xbr["Health_Canada_vs_US_FDA"]["median"], xb["matching"]["hc_vs_fda_unified_180d"]["median_signed_delta_days"], tol=1e-9)

    max_diff_cif = max(c["abs_diff"] for c in checks if c["check"].startswith(("AJ_", "R_survfit")))
    max_diff_cox_hr = max(c["abs_diff"] for c in checks if c["check"].startswith("Cox_") and c["check"].endswith("_HR"))
    max_diff_maude_or = max(c["abs_diff"] for c in checks if c["check"].startswith("MAUDE_") and c["check"].endswith("_aOR"))
    print(f"[DUAL-ENGINE PARITY] {len(checks)}/{len(checks)} CHECKS PASSED! (0 separated models)")
    print(f"  Max |diff| AJ CIF: {max_diff_cif:.2e} | Cox HR: {max_diff_cox_hr:.2e} | MAUDE aOR: {max_diff_maude_or:.2e}")

    # 3. Build single-step Decimal ROUND_HALF_UP formatted publication ledger!
    def pack_hr(d, key_est="HR"):
        est = d.get(key_est, d.get("sHR", d.get("HR")))
        return {
            "raw_est": est, "raw_lo": d["ci95_low"], "raw_hi": d["ci95_high"], "raw_p": d["p_value"],
            "est_2dp": d_round(est, 2),
            "ci_2dp": f"{d_round(d['ci95_low'], 2)}–{d_round(d['ci95_high'], 2)}",
            "est_ci": fmt_est_ci(est, d["ci95_low"], d["ci95_high"], 2),
            "p_str": fmt_p(d["p_value"]),
            "e_common_pt": d_round(d.get("e_value_common_point"), 2) if d.get("e_value_common_point") is not None else None,
            "e_common_ci": d_round(d.get("e_value_common_ci"), 2) if d.get("e_value_common_ci") is not None else None,
        }

    def pack_cif(c):
        return {
            "raw_pct": c["est_pct"], "raw_lo": c["ci95_low"], "raw_hi": c["ci95_high"],
            "pct_1dp": d_round(c["est_pct"], 1),
            "ci_1dp": f"{d_round(c['ci95_low'], 1)}%–{d_round(c['ci95_high'], 1)}%",
            "pct_ci": f"{d_round(c['est_pct'], 1)}% ({d_round(c['ci95_low'], 1)}%–{d_round(c['ci95_high'], 1)}%)",
        }

    # Compute exact unrounded PDF era features & lineage stats directly from survival_cohort_ge2003.csv
    from collections import Counter as _Counter
    lin_sw_counts = _Counter()
    gcomp_counts = _Counter()
    gcomp_sw_counts = _Counter()
    resolved_vendors = set()
    resolved_vendor_n = 0
    for row in surv_rows_raw:
        if row["cr_status_official"] == "1":
            lin_sw_counts[row["lineage_id"]] += 1
            gcomp_sw_counts[row["global_component_id"]] += 1
        gcomp_counts[row["global_component_id"]] += 1
        if row["manufacturer"] != "Other_Vendor":
            resolved_vendors.add(row["manufacturer"])
            resolved_vendor_n += 1
    top_gcomp = gcomp_counts.most_common(1)[0][0]
    lineage_stats = {
        "n_lineages": len({row["lineage_id"] for row in surv_rows_raw}),
        "max_sw_in_lineage": max(lin_sw_counts.values()),
        "global_comp_max_id": top_gcomp,
        "global_comp_max_n": gcomp_counts[top_gcomp],
        "global_comp_max_sw": gcomp_sw_counts[top_gcomp],
        "n_resolved_vendors": len(resolved_vendors),
        "n_resolved_vendor_clearances": resolved_vendor_n,
    }

    txt_rows = [row for row in surv_rows_raw if row["text_extractable"] == "1"]
    e1_rows = [row for row in txt_rows if row["era"] == "2003_2014"]
    e2_rows = [row for row in txt_rows if row["era"] == "2015_2026"]
    pdf_era_exact = {"n_2003_2014": len(e1_rows), "n_2015_2026": len(e2_rows), "features": {}}
    for col in ("mentions_software", "mentions_cybersecurity", "mentions_adaptive_igrt", "mentions_ai_ml"):
        x1 = sum(1 for row in e1_rows if row[col] == "1")
        x2 = sum(1 for row in e2_rows if row[col] == "1")
        p1 = 100.0 * x1 / len(e1_rows)
        p2 = 100.0 * x2 / len(e2_rows)
        ratio = (x2 / len(e2_rows)) / (x1 / len(e1_rows))
        pdf_era_exact["features"][col] = {
            "x_2003_2014": x1, "pct_2003_2014_raw": p1, "pct_2003_2014_1dp": d_round(p1, 1),
            "x_2015_2026": x2, "pct_2015_2026_raw": p2, "pct_2015_2026_1dp": d_round(p2, 1),
            "ratio_raw": ratio,
            "ratio_str": f"{d_round(ratio, 1)}\u00d7" if ratio < 50 else f"{d_round(ratio, 0)}\u00d7",
        }

    def fmt_signed_num(val, nd=1, plus=False):
        s = d_round(abs(val), nd)
        if val < 0:
            return f"\u2212{s}"
        if plus and val > 0:
            return f"+{s}"
        return s

    fg = r["fine_gray_models"]
    cx = r["cox_models"]
    srd = r["standardized_risk_differences"]

    ledger = {
        "schema_version": "dual_engine_verified_ledger",
        "dual_engine_parity": {
            "total_checks": len(checks),
            "passed_checks": len(checks),
            "separated_models_count": 0,
            "max_abs_diff_aj_cif": max_diff_cif,
            "max_abs_diff_cox_hr": max_diff_cox_hr,
            "max_abs_diff_maude_aor": max_diff_maude_or,
            "checks": checks,
        },
        "assertions": py["assertions"],
        "backfill_139_audit": py["proxy_139_backfill_audit"],
        "audit_100": py["audit_100"],
        "cohort_counts": r["cohort_counts"],
        "lineage_stats": lineage_stats,
        "pdf_era_exact": pdf_era_exact,
        "ph_diagnostics_formatted": {
            "any_global_p": fmt_p(cx["ph_diagnostics"]["any_global_p"]),
            "any_pred_init_p": fmt_p(cx["ph_diagnostics"]["any_pred_init_p"]),
            "sw_global_p": fmt_p(cx["ph_diagnostics"]["sw_global_p"]),
            "sw_pred_init_p": fmt_p(cx["ph_diagnostics"]["sw_pred_init_p"]),
        },
        "formatted_cif": {
            "off_sw_init_prior_3y": pack_cif(r_cif["official_sw_clock1_init"]["prior"]["yr_3"]),
            "off_sw_init_prior_5y": pack_cif(r_cif["official_sw_clock1_init"]["prior"]["yr_5"]),
            "off_sw_init_prior_10y": pack_cif(r_cif["official_sw_clock1_init"]["prior"]["yr_10"]),
            "off_sw_init_clean_3y": pack_cif(r_cif["official_sw_clock1_init"]["clean"]["yr_3"]),
            "off_sw_init_clean_5y": pack_cif(r_cif["official_sw_clock1_init"]["clean"]["yr_5"]),
            "off_sw_init_clean_10y": pack_cif(r_cif["official_sw_clock1_init"]["clean"]["yr_10"]),
            "off_sw_init_gray_p": fmt_p(r_cif["official_sw_clock1_init"]["gray_p"]),
            "off_hw_init_prior_10y": pack_cif(r_cif["official_hw_clock1_init"]["prior"]["yr_10"]),
            "off_hw_init_clean_10y": pack_cif(r_cif["official_hw_clock1_init"]["clean"]["yr_10"]),
            "off_hw_init_gray_p": fmt_p(r_cif["official_hw_clock1_init"]["gray_p"]),
            "off_ui_init_prior_10y": pack_cif(r_cif["official_ui_clock1_init"]["prior"]["yr_10"]),
            "off_ui_init_clean_10y": pack_cif(r_cif["official_ui_clock1_init"]["clean"]["yr_10"]),
            "off_sw_vis_prior_10y": pack_cif(r_cif["official_sw_clock2a_vis"]["prior"]["yr_10"]),
            "off_sw_vis_clean_10y": pack_cif(r_cif["official_sw_clock2a_vis"]["clean"]["yr_10"]),
            "off_sw_vis_shifted_10y": pack_cif(r_cif["official_sw_clock2a_3grp"]["init_not_yet_visible"]["yr_10"]),
            "off_sw_vis_gray_p": fmt_p(r_cif["official_sw_clock2a_vis"]["gray_p"]),
            "any_init_prior_3y": pack_cif(r_cif["any_clock1_init"]["prior"]["yr_3"]),
            "any_init_prior_5y": pack_cif(r_cif["any_clock1_init"]["prior"]["yr_5"]),
            "any_init_prior_10y": pack_cif(r_cif["any_clock1_init"]["prior"]["yr_10"]),
            "any_init_clean_3y": pack_cif(r_cif["any_clock1_init"]["clean"]["yr_3"]),
            "any_init_clean_5y": pack_cif(r_cif["any_clock1_init"]["clean"]["yr_5"]),
            "any_init_clean_10y": pack_cif(r_cif["any_clock1_init"]["clean"]["yr_10"]),
            "any_init_gray_p": fmt_p(r_cif["any_clock1_init"]["gray_p"]),
            "aug_sw_init_prior_10y": pack_cif(r_cif["augmented_sw_clock1_init"]["prior"]["yr_10"]),
            "aug_sw_init_clean_10y": pack_cif(r_cif["augmented_sw_clock1_init"]["clean"]["yr_10"]),
            "mod_off_sw_tps_10y": pack_cif(r_cif["modality_official_sw"]["TPS_and_AI_Software"]["yr_10"]),
            "mod_off_sw_part_10y": pack_cif(r_cif["modality_official_sw"]["Particle_and_SRS"]["yr_10"]),
            "mod_off_sw_linac_10y": pack_cif(r_cif["modality_official_sw"]["External_Beam_LINAC"]["yr_10"]),
            "mod_off_sw_brachy_10y": pack_cif(r_cif["modality_official_sw"]["Brachytherapy_Hardware"]["yr_10"]),
            "mod_off_sw_gray_p": fmt_p(r_cif["modality_official_sw"]["gray_p"]),
            "mod_off_hw_linac_10y": pack_cif(r_cif["modality_official_hw"]["External_Beam_LINAC"]["yr_10"]),
            "mod_off_hw_part_10y": pack_cif(r_cif["modality_official_hw"]["Particle_and_SRS"]["yr_10"]),
            "mod_off_hw_tps_10y": pack_cif(r_cif["modality_official_hw"]["TPS_and_AI_Software"]["yr_10"]),
            "mod_off_hw_brachy_10y": pack_cif(r_cif["modality_official_hw"]["Brachytherapy_Hardware"]["yr_10"]),
            "mod_off_hw_gray_p": fmt_p(r_cif["modality_official_hw"]["gray_p"]),
            "modern_any_prior_3y": pack_cif(r_cif["modern_any_init"]["prior"]["yr_3"]),
            "modern_any_clean_3y": pack_cif(r_cif["modern_any_init"]["clean"]["yr_3"]),
            "modern_off_sw_prior_5y": pack_cif(r_cif["modern_official_sw_init"]["prior"]["yr_5"]),
            "modern_off_sw_clean_5y": pack_cif(r_cif["modern_official_sw_init"]["clean"]["yr_5"]),
        },
        "formatted_models": {
            "fg_off_sw_init_crr": pack_hr(fg["crr_off_sw_init_npred"]["pred_init"], "sHR"),
            "fg_off_sw_init_lin": pack_hr(fg["survival_fg_off_sw_init_lin"]["pred_init"], "HR"),
            "fg_off_sw_init_tps": pack_hr(fg["crr_off_sw_init_npred"]["mod_TPS"], "sHR"),
            "fg_off_sw_init_part": pack_hr(fg["crr_off_sw_init_npred"]["mod_Particle"], "sHR"),
            "fg_off_sw_init_linac": pack_hr(fg["crr_off_sw_init_npred"]["mod_LINAC"], "sHR"),
            "fg_off_hw_init_crr": pack_hr(fg["crr_off_hw_init_npred"]["pred_init"], "sHR"),
            "fg_off_sw_vis3_vis": pack_hr(fg["crr_off_sw_vis3_npred"]["pred_vis"], "sHR"),
            "fg_off_sw_vis3_notvis": pack_hr(fg["crr_off_sw_vis3_npred"]["pred_init_not_vis"], "sHR"),
            "fg_off_sw_vis_lin": pack_hr(fg["survival_fg_off_sw_vis3_lin"]["pred_vis"], "HR"),
            "fg_off_sw_vis_bin": pack_hr(fg["crr_off_sw_vis_bin"]["pred_vis"], "sHR"),
            "fg_off_sw_sp_before": pack_hr(fg["crr_off_sw_sp_npred"]["pred_sp_before"], "sHR"),
            "fg_off_sw_sp_ge_t0": pack_hr(fg["crr_off_sw_sp_npred"]["pred_sp_ge_t0"], "sHR"),
            "fg_off_sw_sp_unver": pack_hr(fg["crr_off_sw_sp_npred"]["pred_sp_unver"], "sHR"),
            "fg_aug_sw_init_crr": pack_hr(fg["crr_aug_sw_init_npred"]["pred_init"], "sHR"),
            "fg_aug_hw_init_crr": pack_hr(fg["crr_aug_hw_init_npred"]["pred_init"], "sHR"),
            "fg_kn_off_sw_init": pack_hr(fg["crr_kn_off_sw_init"]["pred_init"], "sHR"),
            "fg_boundA_excl2": pack_hr(fg["crr_boundA_excl_unk_off_sw"]["pred_init"], "sHR"),
            "fg_boundB_clean": pack_hr(fg["crr_boundB_unk_clean_off_sw"]["pred_init_b"], "sHR"),
            "fg_boundC_exposed": pack_hr(fg["crr_boundC_unk_exposed_off_sw"]["pred_init_c"], "sHR"),
            "fg_dose_1": pack_hr(fg["crr_dose_off_sw"]["pred_cnt_1"], "sHR"),
            "fg_dose_2p": pack_hr(fg["crr_dose_off_sw"]["pred_cnt_2p"], "sHR"),
            "fg_modern_off_sw_nb_init": pack_hr(fg["crr_modern_off_sw_nb_init"]["pred_init"], "sHR"),
            "fg_modern_off_sw_nb_vis": pack_hr(fg["crr_modern_off_sw_nb_vis"]["pred_vis"], "sHR"),
            "fg_modern_aug_sw_nb_init": pack_hr(fg["crr_modern_aug_sw_nb_init"]["pred_init"], "sHR"),
            "fg_modern_off_hw_full": pack_hr(fg["crr_modern_off_hw_full"]["pred_init"], "sHR"),
            "cox_off_sw_init_lin": pack_hr(cx["cox_off_sw_init_lin"]["pred_init"]),
            "cox_off_hw_init_lin": pack_hr(cx["cox_off_hw_init_lin"]["pred_init"]),
            "cox_off_sw_vis3_vis": pack_hr(cx["cox_off_sw_vis3_lin"]["pred_vis"]),
            "cox_off_sw_vis3_notvis": pack_hr(cx["cox_off_sw_vis3_lin"]["pred_init_not_vis"]),
            "cox_off_sw_sp_before": pack_hr(cx["cox_off_sw_sp_lin"]["pred_sp_before"]),
            "cox_aug_sw_init_lin": pack_hr(cx["cox_aug_sw_init_lin"]["pred_init"]),
            "cox_any_init_lin": pack_hr(cx["cox_any_init_lin"]["pred_init"]),
            "cox_any_init_vendor_cl": pack_hr(cx["cox_any_init_vendor_cl"]["pred_init"]),
            "cox_off_sw_mod_strata": pack_hr(cx["cox_off_sw_mod_strata"]["pred_init"]),
            "cox_off_sw_vis_mod_strata": pack_hr(cx["cox_off_sw_vis_mod_strata"]["pred_vis"]),
            "cox_off_sw_mfr_mod_strata": pack_hr(cx["cox_off_sw_mfr_mod_strata"]["pred_init"]),
            "cox_off_sw_vis_mfr_mod": pack_hr(cx["cox_off_sw_vis_mfr_mod"]["pred_vis"]),
            "cox_aug_sw_mfr_mod_strata": pack_hr(cx["cox_aug_sw_mfr_mod_strata"]["pred_init"]),
            "cox_any_mfr_strata": pack_hr(cx["cox_any_mfr_strata"]["pred_init"]),
            "cox_any_mfr_nsyr": pack_hr(cx["cox_any_mfr_nsyr"]["pred_init"]),
            "cox_any_mfr_frailty": pack_hr(cx["cox_any_mfr_frailty"]["pred_init"]),
            "cox15_any_lin": pack_hr(cx["cox15_any_lin"]["pred_init"]),
            "cox15_any_mfr": pack_hr(cx["cox15_any_mfr"]["pred_init"]),
            "cox15_off_sw_mod": pack_hr(cx["cox15_off_sw_mod"]["pred_init"]),
            "cox15_off_sw_vis_mod": pack_hr(cx["cox15_off_sw_vis_mod"]["pred_vis"]),
            "cox15_aug_sw_mod": pack_hr(cx["cox15_aug_sw_mod"]["pred_init"]),
            "firth15_off_sw": pack_hr(cx["firth15_off_sw"]["pred_init"]),
            "firth15_aug_sw": pack_hr(cx["firth15_aug_sw"]["pred_init"]),
            "cox15_ai_flag": pack_hr(cx["cox15_ai_flags"]["mentions_ai_ml"]),
            "cox_dose_off_sw_1": pack_hr(cx["cox_dose_off_sw"]["pred_cnt_1"]),
            "cox_dose_off_sw_2p": pack_hr(cx["cox_dose_off_sw"]["pred_cnt_2p"]),
            "cox_dose_any_1": pack_hr(cx["cox_dose_any"]["pred_cnt_1"]),
            "cox_dose_any_2p": pack_hr(cx["cox_dose_any"]["pred_cnt_2p"]),
            "cox_early_0_3_any": pack_hr(cx["cox_early_0_3_any"]["pred_init"]),
            "cox_late_gt3_any": pack_hr(cx["cox_late_gt3_any"]["pred_init"]),
            "cox_early_0_3_sw": pack_hr(cx["cox_early_0_3_sw"]["pred_init"]),
            "cox_late_gt3_sw": pack_hr(cx["cox_late_gt3_sw"]["pred_init"]),
            "cox_2hop_any": pack_hr(cx["cox_2hop_any"]["prior_rec_2hop_init"]),
            "cox_2hop_sw": pack_hr(cx["cox_2hop_sw"]["prior_rec_2hop_init"]),
            "cox19_any": pack_hr(cx["cox19_any"]["pred_init"]),
            "tvc_init_any": pack_hr(cx["cox_tvc_init_any"]["post_pred_recalled_tvc"]),
            "tvc_init_sw": pack_hr(cx["cox_tvc_init_sw"]["post_pred_recalled_tvc"]),
            "tvc_init_hw": pack_hr(cx["cox_tvc_init_hw"]["post_pred_recalled_tvc"]),
            "tvc_vis_any": pack_hr(cx["cox_tvc_vis_any"]["post_pred_recalled_tvc"]),
            "tvc_vis_sw": pack_hr(cx["cox_tvc_vis_sw"]["post_pred_recalled_tvc"]),
            "ag_any_lin": pack_hr(cx["ag_any_lin"]["pred_init"]),
            "ag_sw_off_mod": pack_hr(cx["ag_sw_off_mod"]["pred_init"]),
            "ag_sw_aug_mod": pack_hr(cx["ag_sw_aug_mod"]["pred_init"]),
        },
        "formatted_std_rd": {
            k: {
                "pp_1dp": d_round(v["estimate_pp"], 1),
                "pp_2dp": d_round(v["estimate_pp"], 2),
                "dev_ci_2dp": f"{d_round(v['device_ci95_low'], 2)}–{d_round(v['device_ci95_high'], 2)}",
                "lin_ci_2dp": f"{d_round(v['lineage_ci95_low'], 2)}–{d_round(v['lineage_ci95_high'], 2)}",
                "dev_ci_1dp": f"{d_round(v['device_ci95_low'], 1)}–{d_round(v['device_ci95_high'], 1)}",
                "lin_ci_1dp": f"{d_round(v['lineage_ci95_low'], 1)}–{d_round(v['lineage_ci95_high'], 1)}",
            }
            for k, v in srd.items()
        },
        "formatted_maude_logit": {
            "pure_brachy": pack_hr(mr["pure_all"]["mod_Brachy"], "aOR"),
            "pure_particle": pack_hr(mr["pure_all"]["mod_Particle"], "aOR"),
            "pure_tps": pack_hr(mr["pure_all"]["mod_TPS"], "aOR"),
            "pure_mfr_src": pack_hr(mr["pure_all"]["is_mfr_source"], "aOR"),
            "pure_era": pack_hr(mr["pure_all"]["era_2015_2026"], "aOR"),
            "official_brachy": pack_hr(mr["official_all"]["mod_Brachy"], "aOR"),
            "modern_pure_brachy": pack_hr(mr["pure_modern_2015_2026"]["mod_Brachy"], "aOR"),
            "jaq_vs_iye_all": pack_hr(mr["jaq_vs_iye_all"]["is_JAQ"], "aOR"),
            "jaq_vs_iye_modern": pack_hr(mr["jaq_vs_iye_modern"]["is_JAQ"], "aOR"),
        },
        "cross_border_formatted": {
            k: {
                "matched": f"{v['n_matched']}/{v['n_src']} ({d_round(v['src_matched_pct'], 1)}%)",
                "med_iqr": f"{fmt_signed_num(v['median_signed_delta_days'], 1, plus=True)} d ({fmt_signed_num(v['iqr_signed_delta'][0], 1, plus=False)} to {fmt_signed_num(v['iqr_signed_delta'][1], 1, plus=False)})",
                "abs_med": f"{d_round(v['median_abs_lag_days'], 1)} d",
                "src_first_pct": d_round(v["src_earlier_pct"], 1),
                "sync_30_90": f"{d_round(v['sync_within_30d_pct'], 1)}% / {d_round(v['sync_within_90d_pct'], 1)}%",
                "p_str": fmt_p(v["wilcoxon_p"]),
            }
            for k, v in xb["matching"].items()
        },
    }

    (RES_DIR / "stats_ledger.json").write_text(json.dumps(ledger, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\n=== MASTER LEDGER (stats_ledger.json) KEY PUBLICATION ESTIMATES ===")
    fm = ledger["formatted_models"]
    fc = ledger["formatted_cif"]
    print(f"  Official SW 10-yr CIF (Clock1 init): {fc['off_sw_init_prior_10y']['pct_ci']} vs {fc['off_sw_init_clean_10y']['pct_ci']} (Gray P {fc['off_sw_init_gray_p']})")
    print(f"  Official SW 10-yr CIF (Clock2A vis): {fc['off_sw_vis_prior_10y']['pct_ci']} vs {fc['off_sw_vis_clean_10y']['pct_ci']} (Gray P {fc['off_sw_vis_gray_p']})")
    print(f"  Official HW 10-yr CIF (Clock1 init): {fc['off_hw_init_prior_10y']['pct_1dp']}% vs {fc['off_hw_init_clean_10y']['pct_1dp']}% (Gray P {fc['off_hw_init_gray_p']})")
    print(f"  Any Recall 5-yr / 10-yr CIF (Clock1): {fc['any_init_prior_5y']['pct_1dp']}% / {fc['any_init_prior_10y']['pct_1dp']}% vs {fc['any_init_clean_5y']['pct_1dp']}% / {fc['any_init_clean_10y']['pct_1dp']}%")
    print(f"  Modality 10-yr Official SW CIF: TPS={fc['mod_off_sw_tps_10y']['pct_1dp']}%, Part={fc['mod_off_sw_part_10y']['pct_1dp']}%, LINAC={fc['mod_off_sw_linac_10y']['pct_1dp']}%, Brachy={fc['mod_off_sw_brachy_10y']['pct_1dp']}%")
    for k in [
        "fg_off_sw_init_crr", "fg_off_sw_init_lin", "fg_off_sw_vis3_vis", "fg_off_sw_vis3_notvis",
        "fg_off_sw_sp_before", "fg_off_sw_sp_ge_t0", "fg_off_sw_sp_unver", "fg_off_hw_init_crr",
        "fg_aug_sw_init_crr", "fg_kn_off_sw_init", "fg_boundA_excl2", "fg_boundB_clean", "fg_boundC_exposed",
        "cox_off_sw_init_lin", "cox_off_sw_vis3_vis", "cox_off_sw_mod_strata", "cox_off_sw_mfr_mod_strata",
        "cox_any_init_lin", "cox_any_mfr_strata", "cox_any_mfr_nsyr",
        "cox15_any_lin", "cox15_any_mfr", "cox15_off_sw_mod", "fg_modern_off_sw_nb_init", "firth15_off_sw",
        "cox_early_0_3_any", "cox_late_gt3_any", "cox_early_0_3_sw", "cox_late_gt3_sw",
        "cox_dose_off_sw_1", "cox_dose_off_sw_2p", "tvc_init_any", "tvc_init_sw", "tvc_vis_any", "tvc_vis_sw",
        "ag_any_lin", "ag_sw_off_mod", "cox15_ai_flag",
    ]:
        m = fm[k]
        print(f"  {k:28s}: {m['est_ci']:18s} P={m['p_str']:8s} E_com={m['e_common_pt']}/{m['e_common_ci']}")
    print("  Std RD:", json.dumps(ledger["formatted_std_rd"], indent=2))
    print("  MAUDE Logit:", {k: v["est_ci"] + " P=" + v["p_str"] for k, v in ledger["formatted_maude_logit"].items()})
    print("  Cross-border:", {k: f"{v['matched']} | {v['med_iqr']} | P={v['p_str']}" for k, v in ledger["cross_border_formatted"].items()})


if __name__ == "__main__":
    main()
