#!/usr/bin/env python3
"""
Stage 2 v3.2 (Publication Figure Suite):
Publication-Grade Vector Figures for Radiotherapy and Oncology (Green Journal)
  Main Figures (3F + 2T layout):
    - Figure_1.pdf: 50-Year US Regulatory Architecture, Secular Software Shift, 510(k) Digital Evolution & OpenFDA Backfill
    - Figure_2.pdf: Competing-Risk Software Recall Cascades Under Dual Regulatory Visibility Clocks & Forest Summary
    - Figure_3.pdf: Orthogonal SW-vs-HW Safety Dissociation & Dual-Pipeline MAUDE Severity Audit
  Supplementary Figures (300 DPI PNG and vector PDF):
    - Figure_S1.png/.pdf: 18-Specification Survival Sensitivity Matrix & Modality Hardware CIF
    - Figure_S2.png/.pdf: 510(k) Predicate Backfill Audit Funnel & Top 10 Informative FDA/IMDRF Problem Codes
    - Figure_S3.png/.pdf: Malfunction Dual-Pipeline Confusion Matrix & Modern 2015–2026 CIF Curves
    - Figure_S4.png/.pdf: Tri-National Cross-Border Notice Concordance & Posting Latency (US FDA / UK MHRA / Health Canada)
"""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

ARTICLE_DIR = Path(__file__).resolve().parents[2]
RES_DIR = ARTICLE_DIR / "_WORK" / "03_results"
FIG_DIR = ARTICLE_DIR / "_WORK" / "04_figures_v32"
PREV_DIR = FIG_DIR / "previews"
FIG_DIR.mkdir(parents=True, exist_ok=True)
PREV_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic",
    "mathtext.bf": "Times New Roman:bold",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": True,
    "axes.linewidth": 0.9,
    "axes.edgecolor": "#222222",
    "axes.labelcolor": "#111111",
    "text.color": "#111111",
    "xtick.color": "#111111",
    "ytick.color": "#111111",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.labelsize": 9.3,
    "ytick.labelsize": 9.3,
    "axes.titlesize": 10.8,
    "axes.labelsize": 9.8,
    "legend.fontsize": 8.4,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})

NAVY    = "#1B365D"
CRIMSON = "#B91C1C"
AMBER   = "#D97706"
TEAL    = "#0F766E"
SLATE   = "#475569"
STEEL   = "#2563EB"
LIGHTBG = "#F8FAFC"
GRAY    = "#94A3B8"
PURPLE  = "#6D28D9"


def d_round(val, nd=1):
    q = Decimal("1") if nd == 0 else Decimal("1." + "0" * nd)
    return str(Decimal(repr(float(val))).quantize(q, rounding=ROUND_HALF_UP))


def clean_spines(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def panel_tag(ax, letter, title, x=-0.12, y=1.05):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=13.5, fontweight="bold",
            va="bottom", ha="left", color="#000000")
    ax.set_title(title, loc="left", fontsize=10.6, fontweight="bold", pad=10, color="#111111")


def load_all():
    ledger = json.loads((RES_DIR / "stats_ledger_v32.json").read_text())
    r_res  = json.loads((RES_DIR / "stage1c_v32_r_results.json").read_text())
    py_res = json.loads((RES_DIR / "stage1c_v32_python_summary.json").read_text())
    desc   = json.loads((RES_DIR / "stage1c_descriptive_and_dag.json").read_text())
    maude  = json.loads((RES_DIR / "maude_adjudication_results.json").read_text())
    xb     = json.loads((RES_DIR / "stage1d_v32_cross_border_results.json").read_text())
    surv   = pd.read_csv(RES_DIR / "survival_cohort_ge2003_v32.csv")
    adj    = pd.read_csv(RES_DIR / "adjudication_379_cases.csv")
    return ledger, r_res, py_res, desc, maude, xb, surv, adj


def save_fig(fig, name, save_pdf=True, save_png=True):
    if save_pdf:
        fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight", pad_inches=0.20)
    if save_png:
        fig.savefig(PREV_DIR / f"{name}.png", dpi=300, bbox_inches="tight", pad_inches=0.20)
    plt.close(fig)


# ==============================================================================
# FIGURE 1: 50-Year Regulatory Architecture, Secular Software Shift & Backfill
# ==============================================================================
def make_figure_1(ledger, py_res, desc, maude, surv):
    fig, axes = plt.subplots(2, 2, figsize=(14.6, 10.6))
    plt.subplots_adjust(wspace=0.30, hspace=0.36)

    # --- Panel A: Top 10 of 17 RT product codes ---
    ax = axes[0, 0]
    by_code = desc["by_product_code"]
    m_off = maude["by_product_code_official"]
    code_labels = {
        "IYE": "IYE (LINAC)", "MUJ": "MUJ (TPS)", "JAQ": "JAQ (HDR Brachy)",
        "KXK": "KXK (Brachy Source)", "LHN": "LHN (Proton/Particle)", "KPQ": "KPQ (RT Simulator)",
        "IXI": "IXI (Beam Block)", "QKB": "QKB (RT AI/Image SW)", "IWB": "IWB (Radionuclide Tele.)",
        "JAI": "JAI (Powered Couch)",
    }
    top10 = sorted(code_labels.keys(), key=lambda c: by_code[c]["k510_all"], reverse=True)
    y = np.arange(len(top10))[::-1]
    h = 0.25
    v_k = [by_code[c]["k510_all"] for c in top10]
    v_r = [by_code[c]["recalls_total"] for c in top10]
    v_m = [m_off.get(c, {}).get("total", 0) for c in top10]

    def xlog(vals):
        return [np.log10(v + 1.0) for v in vals]

    ax.barh(y + h, xlog(v_k), height=h, color=NAVY, label="510(k) clearances (N = 1,709; 0 PMAs)")
    ax.barh(y,     xlog(v_r), height=h, color=CRIMSON, label="FDA recall records (N = 1,025)")
    ax.barh(y - h, xlog(v_m), height=h, color=TEAL, alpha=0.88, label="MAUDE reports (N = 5,581)")

    for i in range(len(top10)):
        yi = y[i]
        if v_k[i] > 0:
            ax.text(np.log10(v_k[i] + 1) + 0.05, yi + h, f"{v_k[i]:,}", va="center", ha="left", fontsize=7.8, color=NAVY)
        if v_r[i] > 0:
            ax.text(np.log10(v_r[i] + 1) + 0.05, yi, f"{v_r[i]:,}", va="center", ha="left", fontsize=7.8, color=CRIMSON)
        if v_m[i] > 0:
            ax.text(np.log10(v_m[i] + 1) + 0.05, yi - h, f"{v_m[i]:,}", va="center", ha="left", fontsize=7.8, color=TEAL)

    ax.set_yticks(y)
    ax.set_yticklabels([code_labels[c] for c in top10], fontsize=8.8)
    ticks_raw = [0, 10, 100, 1000, 3000]
    ax.set_xticks([np.log10(t + 1) for t in ticks_raw])
    ax.set_xticklabels(["0", "10", "100", "1,000", "3,000"])
    ax.set_xlim(0, 4.95)
    ax.set_xlabel(r"Record count ($\mathrm{log}_{10}$[count + 1] scale)")
    ax.grid(axis="x", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_axisbelow(True)
    # Put legend cleanly in lower-right open space (x ~ 2.75..4.90, well right of IWB 214 at x=2.60)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.8)
    clean_spines(ax)
    panel_tag(ax, "A", "Top 10 of 17 pure radiation oncology product codes (1976–2026)", x=-0.24)

    # --- Panel B: Annual FDA Recalls (2003–2026) + Distinct-Event Software Share Trend ---
    ax = axes[0, 1]
    ann = pd.DataFrame(desc["annual_recalls_2003_2026"])
    yrs = ann["year"].values
    sw_off = ann["n_sw_official"].values
    hw_off = (ann["n_finalized"] - ann["n_sw_official"]).values
    ui_off = ann["n_under_inv"].values

    ax.bar(yrs, sw_off, color=CRIMSON, alpha=0.88, width=0.72, label="Official Software recall records")
    ax.bar(yrs, hw_off, bottom=sw_off, color=NAVY, alpha=0.85, width=0.72, label="Official Hardware/Non-Software")
    ax.bar(yrs, ui_off, bottom=sw_off + hw_off, color=AMBER, alpha=0.88, width=0.72, label="Under Investigation / Pending")
    ax.set_ylabel("Annual FDA recall records (n)")
    ax.set_xlabel("Recall initiation year")
    ax.set_xlim(2002.2, 2026.8)
    ax.set_ylim(0, 146)
    ax.set_xticks([2003, 2007, 2011, 2015, 2019, 2023, 2026])
    ax.grid(axis="y", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_axisbelow(True)

    ax2 = ax.twinx()
    era_x = [2008.5, 2017.5, 2023.5]
    tr = py_res["secular_trends"]["software_share_distinct_events"]["by_era"]
    era_sw = [tr["2003_2014"]["pct"], tr["2015_2020"]["pct"], tr["2021_2026"]["pct"]]
    ax2.plot(era_x, era_sw, color="#000000", marker="o", markersize=6.2, linewidth=2.0,
             markerfacecolor="white", markeredgewidth=2.0, zorder=5, label="Distinct-event finalized SW share (%)")
    for ex, ey in zip(era_x, era_sw):
        ax2.text(ex, ey + 4.5, f"{d_round(ey, 1)}%", ha="center", va="bottom",
                 fontsize=8.6, fontweight="bold", color="#000000",
                 bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#CBD5E1", alpha=0.95), zorder=6)
    ax2.set_ylim(0, 122)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_ylabel("Finalized distinct-event software share (%)")
    ax2.spines["top"].set_visible(False)

    ax.text(0.02, 0.97,
            "Finalized distinct-event SW: 51.6% → 58.0% → 65.7%\n"
            "(Cochran–Armitage Z = 2.41, P = 0.016)\n"
            "2021–2026 Under Inv.: 26.3% events (53.7% records)",
            transform=ax.transAxes, va="top", ha="left", fontsize=7.8,
            bbox=dict(boxstyle="round,pad=0.28", facecolor=LIGHTBG, edgecolor="#CBD5E1"))

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", bbox_to_anchor=(0.99, 0.98),
              frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.5)
    ax.spines["top"].set_visible(False)
    panel_tag(ax, "B", "Secular software recall shift and accountability lag (2003–2026)", x=-0.13)

    # --- Panel C: 510(k) Summary Digital & AI Penetration (Exact unrounded counts -> single-pass ROUND_HALF_UP!) ---
    ax = axes[1, 0]
    pf = ledger["pdf_era_exact"]
    feat_keys = ["mentions_software", "mentions_cybersecurity", "mentions_adaptive_igrt", "mentions_ai_ml"]
    cats = ["Software /\nFirmware", "Cybersecurity /\nIEC 62304", "Adaptive /\nIGRT / MR-linac", "AI / Machine\nLearning"]
    v1 = [pf["features"][k]["pct_2003_2014_raw"] for k in feat_keys]
    v2 = [pf["features"][k]["pct_2015_2026_raw"] for k in feat_keys]
    l1_txt = [pf["features"][k]["pct_2003_2014_1dp"] for k in feat_keys]
    l2_txt = [pf["features"][k]["pct_2015_2026_1dp"] for k in feat_keys]
    folds = [pf["features"][k]["ratio_str"] for k in feat_keys]

    x = np.arange(len(cats))
    w = 0.34
    ax.bar(x - w/2, v1, width=w, color=SLATE, alpha=0.82, label=f"2003–2014 (n = {pf['n_2003_2014']})")
    ax.bar(x + w/2, v2, width=w, color=STEEL, alpha=0.92, label=f"2015–2026 (n = {pf['n_2015_2026']})")

    for i in range(len(cats)):
        ax.text(x[i] - w/2, v1[i] + 1.8, f"{l1_txt[i]}%", ha="center", va="bottom", fontsize=8.4, color=SLATE, fontweight="bold")
        ax.text(x[i] + w/2, v2[i] + 1.8, f"{l2_txt[i]}%", ha="center", va="bottom", fontsize=8.4, color=NAVY, fontweight="bold")
        ax.text(x[i], max(v1[i], v2[i]) + 10.5, folds[i], ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=CRIMSON,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="#FEF2F2", edgecolor="#FECACA"))

    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.9)
    ax.set_ylim(0, 106)
    ax.set_ylabel("510(k) summaries mentioning feature (%)")
    ax.grid(axis="y", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.5)
    clean_spines(ax)
    panel_tag(ax, "C", "Digital complexity across 992 text-extractable CDRH 510(k) summaries", x=-0.13)

    # --- Panel D: Annual 510(k) Clearances by Modality + Exact-Date Backfill Callout ---
    ax = axes[1, 1]
    yr_range = np.arange(2003, 2027)
    mods = [
        ("External_Beam_LINAC", "External-Beam LINAC", NAVY),
        ("TPS_and_AI_Software", "TPS & AI Software", CRIMSON),
        ("Brachytherapy_Hardware", "Brachytherapy Hardware", TEAL),
        ("Particle_and_SRS", "Particle & SRS", AMBER),
    ]
    bottom = np.zeros(len(yr_range))
    ax.axvspan(2014.5, 2026.5, color="#EFF6FF", alpha=0.75, zorder=0)
    for mkey, mlab, col in mods:
        cnts = np.array([int(((surv["decision_year"] == yr) & (surv["modality"] == mkey)).sum()) for yr in yr_range])
        ax.bar(yr_range, cnts, bottom=bottom, width=0.74, color=col, alpha=0.88, label=mlab, zorder=2)
        bottom += cnts

    ax.axvline(2014.5, color=STEEL, linestyle="--", linewidth=1.1, zorder=3)
    ax.text(2015.0, 62.5, "Modern era (2015–2026)\nn = 502 clearances", fontsize=8.3, color=NAVY, fontweight="bold", va="top")
    ax.text(2002.9, 93.5,
            "Live openFDA 510(k) backfill:\n"
            "• 136/139 proxy edges exact-dated\n"
            "• 1 OCR self-citation removed\n"
            "• 2 unindexed set to Unknown\n"
            "• 0 Jan-1 proxies; 1,519/1,519 valid",
            fontsize=7.9, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CBD5E1", alpha=0.96))

    ax.set_xlim(2002.2, 2026.8)
    ax.set_ylim(0, 97)
    ax.set_xticks([2003, 2007, 2011, 2015, 2019, 2023, 2026])
    ax.set_xlabel("FDA 510(k) clearance year")
    ax.set_ylabel("Annual 510(k) clearances (n)")
    ax.grid(axis="y", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.0)
    clean_spines(ax)
    panel_tag(ax, "D", "Primary survival cohort clearances (N = 1,077) and exact-date audit", x=-0.13)

    save_fig(fig, "Figure_1")


# ==============================================================================
# FIGURE 2: Competing-Risk CIF Under Dual Visibility Clocks + Forest Summary
# ==============================================================================
def plot_cif_step(ax, curve, color, label, ls="-", lw=2.0, shade=True, max_t=10.5):
    t = np.asarray(curve["time"], dtype=float)
    e = np.asarray(curve["est"], dtype=float)
    se = np.asarray(curve["se"], dtype=float)
    mask = t <= max_t
    t, e, se = t[mask], e[mask], se[mask]
    if len(t) == 0 or t[0] > 0:
        t = np.concatenate(([0.0], t))
        e = np.concatenate(([0.0], e))
        se = np.concatenate(([0.0], se))
    if t[-1] < 10.0:
        t = np.concatenate((t, [10.0]))
        e = np.concatenate((e, [e[-1]]))
        se = np.concatenate((se, [se[-1]]))
    ax.step(t, e, where="post", color=color, linestyle=ls, linewidth=lw, label=label)
    if shade:
        lo = np.maximum(0.0, e - 1.96 * se)
        hi = np.minimum(100.0, e + 1.96 * se)
        ax.fill_between(t, lo, hi, step="post", color=color, alpha=0.12)


def make_figure_2(ledger, r_res):
    fig = plt.figure(figsize=(15.4, 11.4))
    # Separate top and bottom GridSpecs so Panel D's y-labels have ample dedicated gutter!
    gs_top = GridSpec(1, 2, figure=fig, left=0.07, right=0.97, top=0.95, bottom=0.53, wspace=0.26)
    gs_bot = GridSpec(1, 2, figure=fig, left=0.07, right=0.90, top=0.43, bottom=0.06, wspace=0.78, width_ratios=[1.0, 1.0])

    curves = r_res["cif_plot_curves"]
    fc = ledger["formatted_cif"]
    fm = ledger["formatted_models"]
    rt = r_res["risk_tables"]
    times = [0, 2, 4, 6, 8, 10]

    # --- Panel A: Official 3-Cause CIF (Clock 1) + aligned risk table ---
    gs_a = gs_top[0, 0].subgridspec(2, 1, height_ratios=[4.3, 1.1], hspace=0.06)
    ax = fig.add_subplot(gs_a[0])
    ax_rt = fig.add_subplot(gs_a[1], sharex=ax)

    plot_cif_step(ax, curves["init_off"]["1 1"], CRIMSON, f"Prior-recalled: Official SW (10-yr {fc['off_sw_init_prior_10y']['pct_1dp']}%)", "-", 2.2, True)
    plot_cif_step(ax, curves["init_off"]["0 1"], NAVY,    f"No prior recall: Official SW (10-yr {fc['off_sw_init_clean_10y']['pct_1dp']}%)", "-", 2.0, True)
    plot_cif_step(ax, curves["init_off"]["1 2"], CRIMSON, f"Prior-recalled: Official HW (10-yr {fc['off_hw_init_prior_10y']['pct_1dp']}%)", "--", 1.5, False)
    plot_cif_step(ax, curves["init_off"]["0 2"], NAVY,    f"No prior recall: Official HW (10-yr {fc['off_hw_init_clean_10y']['pct_1dp']}%)", "--", 1.5, False)

    p_sw_lbl = fc['off_sw_init_gray_p'].replace("<0.", "< 0.")
    ax.text(0.02, 0.97,
            f"Official 3-cause CIF curves (n = 874 exact-date)\n"
            f"SW Gray's P {p_sw_lbl} | HW Gray's P = {fc['off_hw_init_gray_p']}\n"
            f"Full-cohort SW sHR (N = 1,077): {fm['fg_off_sw_init_crr']['est_ci']}\n"
            f"Complete-case SW sHR (n = 874): {fm['fg_kn_off_sw_init']['est_ci']}",
            transform=ax.transAxes, va="top", ha="left", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.25", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax.set_xlim(0, 10.2)
    ax.set_ylim(0, 41)
    ax.set_ylabel("Cumulative incidence (%)")
    ax.grid(True, linestyle=":", alpha=0.45, color=GRAY)
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.98), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.3)
    plt.setp(ax.get_xticklabels(), visible=False)
    clean_spines(ax)
    panel_tag(ax, "A", r"Official 3-cause CIF by prior-recalled predicate (Clock 1: initiated < $t_0$)", x=-0.12)

    ax_rt.axis("off")
    ax_rt.set_xlim(0, 10.2)
    ax_rt.set_ylim(0, 3.0)
    ax_rt.text(-0.65, 2.35, "At risk", ha="right", va="center", fontsize=8.1, fontweight="bold")
    ax_rt.text(-0.65, 1.40, "Prior", ha="right", va="center", fontsize=8.1, color=CRIMSON, fontweight="bold")
    ax_rt.text(-0.65, 0.45, "No prior", ha="right", va="center", fontsize=8.1, color=NAVY, fontweight="bold")
    for idx_t, tv in enumerate(times):
        ax_rt.text(tv, 2.35, f"{tv} yr", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#333333")
        ax_rt.text(tv, 1.40, f"{rt['known_init']['1'][idx_t]}", ha="center", va="center", fontsize=8.1, color=CRIMSON)
        ax_rt.text(tv, 0.45, f"{rt['known_init']['0'][idx_t]}", ha="center", va="center", fontsize=8.1, color=NAVY)
    ax_rt.text(5.1, -0.45, "Years after FDA 510(k) clearance", ha="center", va="top", fontsize=9.4)

    # --- Panel B: Official Software CIF by Modality Stack ---
    gs_b = gs_top[0, 1].subgridspec(2, 1, height_ratios=[4.3, 1.3], hspace=0.06)
    ax = fig.add_subplot(gs_b[0])
    ax_rtb = fig.add_subplot(gs_b[1], sharex=ax)

    mod_specs = [
        ("TPS_and_AI_Software 1",    "TPS & AI Software",      CRIMSON, fc["mod_off_sw_tps_10y"]["pct_1dp"]),
        ("Particle_and_SRS 1",       "Particle & SRS",         AMBER,   fc["mod_off_sw_part_10y"]["pct_1dp"]),
        ("External_Beam_LINAC 1",    "External-Beam LINAC",    NAVY,    fc["mod_off_sw_linac_10y"]["pct_1dp"]),
        ("Brachytherapy_Hardware 1", "Brachytherapy Hardware", TEAL,    fc["mod_off_sw_brachy_10y"]["pct_1dp"]),
    ]
    for k_c, lab, col, p10 in mod_specs:
        plot_cif_step(ax, curves["mod_off"][k_c], col, f"{lab} (10-yr {p10}%)", "-", 2.0, False)

    p_mod_lbl = fc['mod_off_sw_gray_p'].replace("<0.", "< 0.")
    ax.text(0.02, 0.97,
            f"All post-2002 clearances (N = 1,077)\n"
            f"Between-modality Gray's P {p_mod_lbl}\n"
            f"Predicate-history SW csHR (modality-\n"
            f"stratified): {fm['cox_off_sw_mod_strata']['est_ci']}",
            transform=ax.transAxes, va="top", ha="left", fontsize=7.3,
            bbox=dict(boxstyle="round,pad=0.25", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax.set_xlim(0, 10.2)
    ax.set_ylim(0, 30)
    ax.set_ylabel("Official software recall CIF (%)")
    ax.grid(True, linestyle=":", alpha=0.45, color=GRAY)
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.98), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.6)
    plt.setp(ax.get_xticklabels(), visible=False)
    clean_spines(ax)
    panel_tag(ax, "B", "Official software recall cumulative incidence by modality stack", x=-0.12)

    ax_rtb.axis("off")
    ax_rtb.set_xlim(0, 10.2)
    ax_rtb.set_ylim(0, 4.4)
    short_m = [("TPS_and_AI_Software", "TPS/AI", CRIMSON, 3.2),
               ("Particle_and_SRS", "Particle", AMBER, 2.2),
               ("External_Beam_LINAC", "LINAC", NAVY, 1.2),
               ("Brachytherapy_Hardware", "Brachy", TEAL, 0.25)]
    for tv in times:
        ax_rtb.text(tv, 4.1, f"{tv} yr", ha="center", va="center", fontsize=7.8, fontweight="bold", color="#333333")
    for mk, sl, col, yrow in short_m:
        ax_rtb.text(-0.65, yrow, sl, ha="right", va="center", fontsize=7.8, color=col, fontweight="bold")
        for idx_t, tv in enumerate(times):
            ax_rtb.text(tv, yrow, f"{rt['modality'][mk][idx_t]}", ha="center", va="center", fontsize=7.8, color=col)
    ax_rtb.text(5.1, -0.65, "Years after FDA 510(k) clearance", ha="center", va="top", fontsize=9.4)

    # --- Panel C: Dual Regulatory Visibility Clock Decomposition ---
    ax = fig.add_subplot(gs_bot[0, 0])
    ax.plot([], [])  # no-op spacer
    plot_cif_step(ax, curves["vis3_off"]["Prior_FDA_Visible_Before_t0 1"], CRIMSON,
                  rf"Clock 2A: FDA RES < $t_0$ (n = 216; {fc['off_sw_vis_prior_10y']['pct_1dp']}%)", "-", 2.2, True)
    plot_cif_step(ax, curves["vis3_off"]["Prior_Initiated_NotYetVisible_At_t0 1"], AMBER,
                  rf"Shifted: init < $t_0$, RES ≥ $t_0$ (n = 23; {fc['off_sw_vis_shifted_10y']['pct_1dp']}%)", "-.", 1.9, False)
    plot_cif_step(ax, curves["vis3_off"]["Clean_Predicate 1"], NAVY,
                  f"No prior recall (n = 635; {fc['off_sw_init_clean_10y']['pct_1dp']}%)", "-", 2.0, True)

    ax.text(0.02, 0.97,
            "Fine–Gray SW sHR vs no prior recall (N = 1,077):\n"
            f"• Clock 1 (init < $t_0$, n = 239): {fm['fg_off_sw_init_crr']['est_ci']}\n"
            f"• Clock 2A (FDA RES < $t_0$, n = 216): {fm['fg_off_sw_vis3_vis']['est_ci']}\n"
            f"• Clock 2B (posted < $t_0$, n = 185): {fm['fg_off_sw_sp_before']['est_ci']}\n"
            f"  (33 creation-only/unverified: sHR {fm['fg_off_sw_sp_unver']['est_2dp']})",
            transform=ax.transAxes, va="top", ha="left", fontsize=6.6,
            bbox=dict(boxstyle="round,pad=0.22", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax.set_xlim(0, 10.2)
    ax.set_ylim(0, 50)
    ax.set_xlabel("Years after FDA 510(k) clearance")
    ax.set_ylabel("Official software recall CIF (%)")
    ax.grid(True, linestyle=":", alpha=0.45, color=GRAY)
    # Place compact legend in completely empty upper-right space (wide gutter from sHR box, zero ribbon overlap!)
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.98), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.6)
    clean_spines(ax)
    panel_tag(ax, "C", r"Dual regulatory clocks: initiation vs FDA RES timestamp at $t_0$", x=-0.12)

    # --- Panel D: Core Multivariable Forest Plot (12 specifications, explicit denominators!) ---
    ax = fig.add_subplot(gs_bot[0, 1])
    rows = [
        (r"Official SW Fine–Gray (Clock 1: init < $t_0$, N = 1,077)",    fm["fg_off_sw_init_crr"],       CRIMSON),
        (r"Official SW Fine–Gray (Clock 2A: FDA RES < $t_0$)",         fm["fg_off_sw_vis3_vis"],       CRIMSON),
        (r"Official SW Fine–Gray (Clock 2B: website posted < $t_0$)",  fm["fg_off_sw_sp_before"],      CRIMSON),
        ("Official SW Cox (within-vendor lineage, N = 1,077)",         fm["cox_off_sw_init_lin"],      CRIMSON),
        ("Official SW Cox (Mfr \u00d7 Modality strata, N = 1,077)",    fm["cox_off_sw_mfr_mod_strata"],CRIMSON),
        ("Modern 2015–2026 SW Fine–Gray (excl. brachy, n = 396)",      fm["fg_modern_off_sw_nb_init"], AMBER),
        (r"Official HW Fine–Gray (Clock 1: init < $t_0$, N = 1,077)",  fm["fg_off_hw_init_crr"],       TEAL),
        ("All-cause within-mfr strata (2003–2026, N = 1,077)",         fm["cox_any_mfr_strata"],       NAVY),
        ("All-cause within-mfr strata (2015–2026, N = 502)",           fm["cox15_any_mfr"],            SLATE),
        ("Post-clearance predicate TVC (Official SW, n = 874)",        fm["tvc_init_sw"],              PURPLE),
        ("Piecewise 0–3 yr (Any recall, early, N = 1,077)",            fm["cox_early_0_3_any"],        STEEL),
        ("Piecewise >3 yr (Any recall, late, N = 1,077)",              fm["cox_late_gt3_any"],         SLATE),
    ]
    yp = np.arange(len(rows))[::-1]
    ax.axvline(1.0, color="#333333", linestyle="--", linewidth=1.0, zorder=1)
    for i, (lab, m, col) in enumerate(rows):
        yi = yp[i]
        est, lo, hi = m["raw_est"], m["raw_lo"], m["raw_hi"]
        ax.errorbar(est, yi, xerr=[[est - lo], [hi - est]], fmt="o", color=col,
                    ecolor=col, elinewidth=1.6, capsize=2.8, markersize=5.2, zorder=3)
        ax.text(9.8, yi, m["est_ci"], va="center", ha="left", fontsize=8.0, color="#111111")

    ax.set_xscale("log")
    ax.set_xlim(0.55, 9.2)
    ax.set_xticks([0.5, 1.0, 2.0, 4.0, 8.0])
    ax.set_xticklabels(["0.5", "1.0", "2.0", "4.0", "8.0"])
    ax.set_yticks(yp)
    ax.set_yticklabels([r[0] for r in rows], fontsize=7.7)
    ax.set_xlabel("Adjusted sHR or csHR (95% CI, log scale)")
    ax.text(9.8, len(rows) - 0.15, "Estimate (95% CI)", va="bottom", ha="left", fontsize=8.1, fontweight="bold")
    ax.grid(axis="x", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_ylim(-0.7, len(rows) - 0.1)
    clean_spines(ax)
    panel_tag(ax, "D", "Competing-risk, confounding, and TVC hazard models", x=-0.52)

    save_fig(fig, "Figure_2")


# ==============================================================================
# FIGURE 3: Orthogonal SW-vs-HW Dissociation & Dual-Pipeline MAUDE Audit
# ==============================================================================
def make_figure_3(ledger, maude):
    fig = plt.figure(figsize=(15.4, 10.6))
    gs_top = GridSpec(1, 2, figure=fig, left=0.07, right=0.90, top=0.94, bottom=0.54, wspace=0.68, width_ratios=[1.05, 0.95])
    gs_bot = GridSpec(1, 2, figure=fig, left=0.14, right=0.96, top=0.43, bottom=0.07, wspace=0.30, width_ratios=[1.0, 1.05])
    fc = ledger["formatted_cif"]
    ml = ledger["formatted_maude_logit"]

    # --- Panel A: Orthogonal Modality Bubble Plot (explicit classified & total denominators) ---
    ax = fig.add_subplot(gs_top[0, 0])
    mp = maude["by_modality_pure"]
    def mod_cls(k):
        d = mp[k]
        num = d["Death"] + d["Injury"]
        den = d["Death"] + d["Injury"] + d["Malfunction"]
        return num, den, d["total"]

    pts = [
        ("Brachytherapy Hardware", float(fc["mod_off_sw_brachy_10y"]["raw_pct"]), mp["Brachytherapy_Hardware"]["severe_harm_share_of_classified_pct"], *mod_cls("Brachytherapy_Hardware"), TEAL,    (-0.2, 24.5), "left"),
        ("Particle & SRS",         float(fc["mod_off_sw_part_10y"]["raw_pct"]),   mp["Particle_and_SRS"]["severe_harm_share_of_classified_pct"],       *mod_cls("Particle_and_SRS"),       AMBER,   (14.0, 31.0), "center"),
        ("TPS & AI Software",      float(fc["mod_off_sw_tps_10y"]["raw_pct"]),    mp["TPS_and_AI_Software"]["severe_harm_share_of_classified_pct"],    *mod_cls("TPS_and_AI_Software"),    CRIMSON, (15.6, 19.3), "center"),
        ("External-Beam LINAC",    float(fc["mod_off_sw_linac_10y"]["raw_pct"]),  mp["External_Beam_LINAC"]["severe_harm_share_of_classified_pct"],    *mod_cls("External_Beam_LINAC"),    NAVY,    (13.8, 7.9),  "center"),
    ]
    for name, x_v, y_v, num, den, vol, col, (tx, ty), ha_al in pts:
        sz = 120 + 0.32 * vol
        ax.scatter(x_v, y_v, s=sz, color=col, alpha=0.78, edgecolors="#111111", linewidth=1.0, zorder=4)
        ax.text(tx, ty, f"{name}\nSW {d_round(x_v, 1)}% | {num}/{den:,} ({d_round(y_v, 1)}%)\nTotal KXK-SIRT-excl. N = {vol:,}",
                fontsize=7.3, fontweight="bold", color=col, va="center", ha=ha_al,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#E2E8F0", alpha=0.96), zorder=5)

    ax.text(0.02, 0.02, "Bubble area scaled to total KXK-SIRT-excl. reports (N);\n% uses classified (D + I + M) denominators.",
            transform=ax.transAxes, fontsize=6.9, color="#333333", va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.18", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax.set_xlim(-0.8, 20.6)
    ax.set_ylim(2.5, 39.0)
    ax.set_xlabel("10-year official software recall CIF (%)")
    ax.set_ylabel("MAUDE death/injury share among classified reports (%)")
    ax.grid(True, linestyle=":", alpha=0.45, color=GRAY)
    clean_spines(ax)
    panel_tag(ax, "A", "Software recall CIF vs MAUDE severe-report share", x=-0.12)

    # --- Panel B: MAUDE Multivariable Severe-Report Logistic Forest Plot ---
    ax = fig.add_subplot(gs_top[0, 1])
    m_rows = [
        ("Brachy vs LINAC (Official, N = 4,788)",         ml["official_brachy"],    SLATE),
        ("Brachy vs LINAC (KXK-SIRT-excl., N = 4,669)",   ml["pure_brachy"],        TEAL),
        ("Direct JAQ HDR vs IYE LINAC (All years)",       ml["jaq_vs_iye_all"],     TEAL),
        ("Direct JAQ HDR vs IYE LINAC (2015–2026)",       ml["jaq_vs_iye_modern"],  CRIMSON),
        ("Particle/SRS vs LINAC (KXK-SIRT-excl.)",        ml["pure_particle"],      AMBER),
        ("TPS/AI Software vs LINAC (KXK-SIRT-excl.)",     ml["pure_tps"],           NAVY),
        ("Brachy vs LINAC (Modern 2015–2026)",            ml["modern_pure_brachy"], SLATE),
        ("Manufacturer vs User report (KXK-SIRT-excl.)",  ml["pure_mfr_src"],       PURPLE),
    ]
    yp = np.arange(len(m_rows))[::-1]
    ax.axvline(1.0, color="#333333", linestyle="--", linewidth=1.0)
    for i, (lab, m, col) in enumerate(m_rows):
        yi = yp[i]
        est, lo, hi = m["raw_est"], m["raw_lo"], m["raw_hi"]
        ax.errorbar(est, yi, xerr=[[est - lo], [hi - est]], fmt="s", color=col,
                    ecolor=col, elinewidth=1.7, capsize=3.0, markersize=5.3, zorder=3)
        ax.text(6.6, yi, m["est_ci"], va="center", ha="left", fontsize=8.2)

    ax.set_xscale("log")
    ax.set_xlim(0.20, 6.2)
    ax.set_xticks([0.25, 0.5, 1.0, 2.0, 4.0])
    ax.set_xticklabels(["0.25", "0.5", "1.0", "2.0", "4.0"])
    ax.set_yticks(yp)
    ax.set_yticklabels([r[0] for r in m_rows], fontsize=8.1)
    ax.set_xlabel("Adjusted odds ratio of death/injury coding (95% CI, log scale)")
    ax.text(6.6, len(m_rows) - 0.15, "aOR (95% CI)", va="bottom", ha="left", fontsize=8.3, fontweight="bold")
    ax.grid(axis="x", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_ylim(-0.7, len(m_rows) - 0.1)
    clean_spines(ax)
    panel_tag(ax, "B", "Multivariable logistic regression for MAUDE severe-report odds", x=-0.46)

    # --- Panel C: Census of All 79 Death-Coded MAUDE Reports ---
    ax = fig.add_subplot(gs_bot[0, 0])
    dc = maude["death_adjudication_all_79"]["consensus_counts"]
    d_items = [
        ("Legacy Y-90 SIRT miscoded (KXK)",            dc["Legacy_Y90_SIRT_Miscoded_KXK"],                                AMBER),
        ("Flagged device/delivery (unanimous)",        dc["Device_or_Delivery_Attributed_Fatal_Event"],                   CRIMSON),
        ("Discordant computational pipelines",         dc["Discordant_Computational_Pipelines"],                          SLATE),
        ("Literature / trial surveillance only",       dc["Literature_or_Trial_Surveillance_No_Device_Failure"],          STEEL),
        ("Disease progression / clinical complication",dc["Disease_Progression_or_Clinical_Complication_No_Malfunction"], TEAL),
        ("Unverified allegation / insufficient detail",dc["Unverified_Allegation_or_Insufficient_Info"],                  GRAY),
    ]
    yd = np.arange(len(d_items))[::-1]
    vals = [x[1] for x in d_items]
    cols = [x[2] for x in d_items]
    ax.barh(yd, vals, height=0.60, color=cols, alpha=0.90)
    for i, (lab, v, col) in enumerate(d_items):
        pct = 100.0 * v / 79.0
        ax.text(v + 0.7, yd[i], f"{v}/79 ({pct:.1f}%)", va="center", ha="left", fontsize=8.4, fontweight="bold")
    ax.set_yticks(yd)
    ax.set_yticklabels([x[0] for x in d_items], fontsize=8.3)
    ax.set_xlim(0, 47)
    ax.set_xlabel("Death-coded MAUDE reports (n, out of N = 79)")
    ax.text(0.98, 0.06,
            "Exact agreement: 84.8% (67/79), \u03ba = 0.790\n"
            "11 discordant + 1 deterministic Y-90 override\n"
            "15 flagged reports include 2 clusters (23, ~28 pts)\n"
            "and 1 user/mfr duplicate pair (406526/419190)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.24", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax.grid(axis="x", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_axisbelow(True)
    clean_spines(ax)
    panel_tag(ax, "C", "Dual-pipeline attribution audit of all 79 death-coded MAUDE reports", x=-0.30)

    # --- Panel D: Malfunction Reclassification (300 Stratified vs 3,844 Full Corpus, incl. Level 0) ---
    ax = fig.add_subplot(gs_bot[0, 1])
    m300 = maude["malfunction_adjudication_300"]
    m38  = maude["malfunction_full_corpus_3844_verification"]
    tiers = ["Level 4\nDelivered harm", "Level 3\nDisruption", "Level 2\nLatent hazard", "Level 1\nPre-delivery QA", "Level 0\nIndet."]
    p_unw = [100*m300["consensus_counts"]["Level_4"]/300,
             100*m300["consensus_counts"]["Level_3"]/300,
             100*m300["consensus_counts"]["Level_2"]/300,
             100*m300["consensus_counts"]["Level_1"]/300,
             100*m300["consensus_counts"]["Level_0"]/300]
    p_cor = [100*m38["consensus_counts"]["Level_4"]/3844,
             100*m38["consensus_counts"]["Level_3"]/3844,
             100*m38["consensus_counts"]["Level_2"]/3844,
             100*m38["consensus_counts"]["Level_1"]/3844,
             100*m38["consensus_counts"]["Level_0"]/3844]
    x = np.arange(len(tiers))
    w = 0.36
    ax.bar(x - w/2, p_unw, width=w, color=NAVY, alpha=0.90, label="Stratified audit sample (n = 300, unweighted)")
    ax.bar(x + w/2, p_cor, width=w, color=CRIMSON, alpha=0.85, label="Full KXK-SIRT-excluded corpus (N = 3,844)")
    for i in range(len(tiers)):
        ax.text(x[i] - w/2, p_unw[i] + 1.3, f"{p_unw[i]:.1f}%", ha="center", va="bottom", fontsize=7.6, color=NAVY, fontweight="bold")
        ax.text(x[i] + w/2, p_cor[i] + 1.3, f"{p_cor[i]:.1f}%", ha="center", va="bottom", fontsize=7.6, color=CRIMSON, fontweight="bold")

    ax.text(0.02, 0.97,
            "Reached patient (L3 + L4): 4.7% unw. / 7.0% wt. / 6.5% corpus\n"
            "LINAC peak 10.0% (exact perm. P = 0.018; excl. Y-90: 0.0063)\n"
            "Inter-pipeline \u03ba = 0.567; IMDRF vs consensus \u03ba = 0.377\n"
            "All 3,844 malfunctions: Delivery/R&V 47.4%, TPS 18.1%",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.24", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax.set_xticks(x)
    ax.set_xticklabels(tiers, fontsize=8.2)
    ax.set_ylim(0, 92)
    ax.set_ylabel("Malfunction reports (%)")
    ax.grid(axis="y", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", bbox_to_anchor=(0.02, 0.69), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.5)
    clean_spines(ax)
    panel_tag(ax, "D", "Algorithmic clinical-reach tiers (adapted from TG-100 / RO-ILS)", x=-0.12)

    save_fig(fig, "Figure_3")


# ==============================================================================
# FIGURE S1: 510(k) Backfill Audit Funnel (S1A) & Modern 2015–2026 CIF (S1B)
# ==============================================================================
def make_figure_s1(ledger, r_res):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.5), gridspec_kw={"width_ratios": [1.08, 1.0], "wspace": 0.24})

    # Panel A: Clean flowchart funnel
    ax1.set_xlim(0, 10)
    ax1.set_ylim(0, 10.4)
    ax1.axis("off")
    boxes = [
        (5.0, 9.45, 9.4, 0.98, NAVY,    "17 Pure Radiation Oncology FDA Product Codes\n1,709 510(k) Clearances (1976–2026; 0 PMAs)"),
        (5.0, 7.80, 9.0, 0.98, STEEL,   "Primary Survival Cohort (2003–2026)\nN = 1,077 Clearances (1,020 Summary PDFs; 992 Text-Extractable)"),
        (5.0, 6.10, 8.8, 0.98, TEAL,    "Raw CDRH 510(k) Predicate Extraction\n1,524 Directed Edges (2 Future-Dated Removed; 1 OCR Self-Citation)"),
        (5.0, 4.25, 9.4, 1.25, AMBER,   "Live OpenFDA Backfill of 139 External Proxy Edges (95 K-Numbers)\n136 Exact-Dated | 1 OCR Removed (K061582→K051582) | 2 Unindexed Unknown"),
        (5.0, 2.35, 9.2, 1.20, CRIMSON, "Exact-Date Predicate Cohort: n = 874 (1,519 Exact Edges; 0 Jan-1 Proxies)\n" + r"Clock 1 (Init < $t_0$): 239 Exposed | Clock 2A (FDA RES < $t_0$): 216 (23 Shifted)"),
        (5.0, 0.68, 9.0, 0.92, SLATE,   "100-Clearance Full-PDF Audit (166 Edges)\n166/166 (100.0%) Exact Chronology | 0/100 Negative-Control FP"),
    ]
    for cx, cy, bw, bh, col, txt in boxes:
        rect = patches.FancyBboxPatch((cx - bw/2, cy - bh/2), bw, bh, boxstyle="round,pad=0.10",
                                      facecolor="white", edgecolor=col, linewidth=1.7)
        ax1.add_patch(rect)
        ax1.text(cx, cy, txt, ha="center", va="center", fontsize=7.9, fontweight="bold", color="#111111")
    for i in range(len(boxes) - 1):
        y_top = boxes[i][1] - boxes[i][3]/2 - 0.12
        y_bot = boxes[i+1][1] + boxes[i+1][3]/2 + 0.12
        ax1.annotate("", xy=(5.0, y_bot), xytext=(5.0, y_top),
                     arrowprops=dict(arrowstyle="->", color="#333333", lw=1.4))
    ax1.text(0.0, 1.03, "A", transform=ax1.transAxes, fontsize=13.5, fontweight="bold", va="bottom")
    ax1.set_title("CDRH 510(k) predicate extraction and openFDA backfill funnel", loc="left", x=0.05, fontsize=10.6, fontweight="bold", pad=10)

    # Panel B: Modern 2015–2026 Known-Predicate (n = 461) Any-Recall & Official SW CIF
    curves = r_res["cif_plot_curves"]
    fc = ledger["formatted_cif"]
    fm = ledger["formatted_models"]
    plot_cif_step(ax2, curves["modern_any_init"]["1 1"], CRIMSON, f"Prior: Any recall (3-yr {fc['modern_any_prior_3y']['pct_1dp']}%)", "-", 2.1, True, max_t=8.5)
    plot_cif_step(ax2, curves["modern_any_init"]["0 1"], NAVY,    f"No prior: Any recall (3-yr {fc['modern_any_clean_3y']['pct_1dp']}%)", "-", 2.0, True, max_t=8.5)
    plot_cif_step(ax2, curves["modern_off_init"]["1 1"], CRIMSON, f"Prior: Official SW (5-yr {fc['modern_off_sw_prior_5y']['pct_1dp']}%)", "--", 1.7, False, max_t=8.5)
    plot_cif_step(ax2, curves["modern_off_init"]["0 1"], NAVY,    f"No prior: Official SW (5-yr {fc['modern_off_sw_clean_5y']['pct_1dp']}%)", "--", 1.7, False, max_t=8.5)
    ax2.text(0.02, 0.97,
             "Curves: Modern exact-date (n = 461)\n"
             f"• Within-mfr any (N = 502): aHR {fm['cox15_any_mfr']['est_ci']}\n"
             f"• Modality SW (n = 461): csHR {fm['cox15_off_sw_mod']['est_ci']}\n"
             f"• Fine–Gray SW (excl. brachy, n = 396): {fm['fg_modern_off_sw_nb_init']['est_ci']}",
             transform=ax2.transAxes, va="top", ha="left", fontsize=6.9,
             bbox=dict(boxstyle="round,pad=0.22", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax2.set_xlim(0, 8.2)
    ax2.set_ylim(0, 65)
    ax2.set_xlabel("Years after FDA 510(k) clearance")
    ax2.set_ylabel("Cumulative incidence (%)")
    ax2.grid(True, linestyle=":", alpha=0.45, color=GRAY)
    ax2.legend(loc="upper right", bbox_to_anchor=(0.99, 0.98), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.0)
    clean_spines(ax2)
    panel_tag(ax2, "B", "Modern 2015–2026 any-recall and official software CIF curves", x=-0.12)

    save_fig(fig, "Figure_S1")


# ==============================================================================
# FIGURE S2: 18-Specification Sensitivity Matrix (S2A) & Modality Hardware CIF (S2B)
# ==============================================================================
def make_figure_s2(ledger, r_res):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 7.6), gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.34})
    fm = ledger["formatted_models"]
    fc = ledger["formatted_cif"]
    curves = r_res["cif_plot_curves"]

    specs = [
        ("Primary Official SW Fine–Gray (Clock 1, N = 1,077)",        fm["fg_off_sw_init_crr"],       CRIMSON),
        (r"Official SW Fine–Gray (Clock 2A: FDA RES < $t_0$)",        fm["fg_off_sw_vis3_vis"],       CRIMSON),
        (r"Official SW Fine–Gray (Clock 2B: strict posted < $t_0$)",  fm["fg_off_sw_sp_before"],      CRIMSON),
        ("Official SW Complete-Case Exact-Date (n = 874)",            fm["fg_kn_off_sw_init"],        CRIMSON),
        ("Missing-Date Bound A: Exclude 2 unindexed children",        fm["fg_boundA_excl2"],          CRIMSON),
        ("Missing-Date Bound B: Sole-unindexed as Clean",             fm["fg_boundB_clean"],          CRIMSON),
        ("Missing-Date Bound C: Adversarial Exposed",                 fm["fg_boundC_exposed"],        CRIMSON),
        ("Text-Augmented 2-Cause SW Fine–Gray (sensitivity)",         fm["fg_aug_sw_init_crr"],       AMBER),
        ("Modern 2015–2026 Firth Penalized Official SW (n = 396)",    fm["firth15_off_sw"],           AMBER),
        ("Modern 2015–2026 Modality-Stratified Official SW",          fm["cox15_off_sw_mod"],         AMBER),
        ("Dose–Response: 1 recalled predicate (Official SW)",         fm["cox_dose_off_sw_1"],        NAVY),
        ("Dose–Response: \u22652 recalled predicates (Official SW)",  fm["cox_dose_off_sw_2p"],       NAVY),
        ("2-Hop Ancestral Predicate Lineage (Official SW)",           fm["cox_2hop_sw"],              NAVY),
        ("Andersen–Gill Recurrent All Recalls (lineage-clustered)",   fm["ag_any_lin"],               TEAL),
        ("Andersen–Gill Recurrent Official SW (modality strata)",     fm["ag_sw_off_mod"],            TEAL),
        ("Within-Manufacturer + Modality + Pred. Count + Year Spline", fm["cox_any_mfr_nsyr"],         SLATE),
        ("Within-Vendor Shared-Frailty Cox (random effects)",         fm["cox_any_mfr_frailty"],      SLATE),
        ("Modern 2015–2026 AI/ML PDF Mention Flag (n = 482)",         fm["cox15_ai_flag"],            PURPLE),
    ]
    yp = np.arange(len(specs))[::-1]
    ax1.axvline(1.0, color="#333333", linestyle="--", linewidth=1.0)
    for i, (lab, m, col) in enumerate(specs):
        yi = yp[i]
        est, lo, hi = m["raw_est"], m["raw_lo"], m["raw_hi"]
        ax1.errorbar(est, yi, xerr=[[est - lo], [hi - est]], fmt="o", color=col,
                     ecolor=col, elinewidth=1.4, capsize=2.5, markersize=4.8, zorder=3)
        ax1.text(15.5, yi, m["est_ci"], va="center", ha="left", fontsize=7.9)
    ax1.set_xscale("log")
    ax1.set_xlim(0.16, 14.5)
    ax1.set_xticks([0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
    ax1.set_xticklabels(["0.25", "0.5", "1.0", "2.0", "4.0", "8.0"])
    ax1.set_yticks(yp)
    ax1.set_yticklabels([s[0] for s in specs], fontsize=8.0)
    ax1.set_xlabel("Adjusted sHR or aHR (95% CI, log scale)")
    ax1.text(15.5, len(specs) - 0.15, "Estimate (95% CI)", va="bottom", ha="left", fontsize=8.1, fontweight="bold")
    ax1.grid(axis="x", linestyle=":", alpha=0.45, color=GRAY)
    ax1.set_ylim(-0.7, len(specs) - 0.1)
    clean_spines(ax1)
    panel_tag(ax1, "A", "Eighteen-specification survival sensitivity matrix", x=-0.42)

    mod_hw = [
        ("Particle_and_SRS 2",       "Particle & SRS",         AMBER,   fc["mod_off_hw_part_10y"]["pct_1dp"]),
        ("External_Beam_LINAC 2",    "External-Beam LINAC",    NAVY,    fc["mod_off_hw_linac_10y"]["pct_1dp"]),
        ("TPS_and_AI_Software 2",    "TPS & AI Software",      CRIMSON, fc["mod_off_hw_tps_10y"]["pct_1dp"]),
        ("Brachytherapy_Hardware 2", "Brachytherapy Hardware", TEAL,    fc["mod_off_hw_brachy_10y"]["pct_1dp"]),
    ]
    for k_c, lab, col, p10 in mod_hw:
        plot_cif_step(ax2, curves["mod_off"][k_c], col, f"{lab} (10-yr {p10}%)", "-", 2.0, False)
    ax2.text(0.03, 0.96, f"Official Hardware/Non-Software CIF\n(N = 1,077; Gray's P = {fc['mod_off_hw_gray_p']})",
             transform=ax2.transAxes, va="top", ha="left", fontsize=8.4,
             bbox=dict(boxstyle="round,pad=0.28", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax2.set_xlim(0, 10.2)
    ax2.set_ylim(0, 22)
    ax2.set_xlabel("Years after FDA 510(k) clearance")
    ax2.set_ylabel("Official hardware/non-software recall CIF (%)")
    ax2.grid(True, linestyle=":", alpha=0.45, color=GRAY)
    ax2.legend(loc="upper left", bbox_to_anchor=(0.02, 0.80), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.3)
    clean_spines(ax2)
    panel_tag(ax2, "B", "Official hardware/non-software recall CIF by modality", x=-0.14)

    save_fig(fig, "Figure_S2")


# ==============================================================================
# FIGURE S3: Top 10 IMDRF Problem Codes (S3A) & Malfunction Confusion Matrix (S3B)
# ==============================================================================
def make_figure_s3(maude, adj):
    fig = plt.figure(figsize=(14.6, 6.2))
    gs = GridSpec(1, 2, figure=fig, left=0.18, right=0.97, top=0.90, bottom=0.15, width_ratios=[1.12, 0.92], wspace=0.34)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: Top 10 INFORMATIVE FDA/IMDRF Device Problem Codes
    def is_uninformative(lbl):
        low = lbl.lower()
        return (low.startswith("unknown") or low.startswith("other") or low.startswith("insufficient")
                or low.startswith("no known") or low.startswith("no device") or low == "none")

    probs = [p for p in maude["top_product_problems"] if not is_uninformative(p["problem"])][:10]
    short_map = {
        "Adverse Event Without Identified Device or Use Problem": "Adverse Event (No Device\nor Use Problem Identified)",
        "Application Program Problem: Dose Calculation Error": "Dose Calculation Error\n(Application Program Problem)",
        "Improper or Incorrect Procedure or Method": "Improper / Incorrect\nProcedure or Method",
        "Device Operates Differently Than Expected": "Device Operates Differently\nThan Expected",
        "Appropriate Term/Code Not Available": "Appropriate Term/Code\nNot Available",
    }
    labels = [short_map.get(p["problem"], p["problem"]) for p in probs]
    counts = [p["count"] for p in probs]
    pcts   = [p["pct_of_5581"] for p in probs]
    sw_kw  = ("software", "calculation", "display", "computer", "program", "algorithm", "data")
    cols   = [AMBER if any(k in p["problem"].lower() for k in sw_kw) else NAVY for p in probs]
    yp = np.arange(len(labels))[::-1]
    ax1.barh(yp, counts, height=0.60, color=cols, alpha=0.90)
    for i in range(len(labels)):
        ax1.text(counts[i] + 32, yp[i], f"{counts[i]:,} ({pcts[i]:.1f}%)", va="center", ha="left", fontsize=8.2, fontweight="bold")
    ax1.set_yticks(yp)
    ax1.set_yticklabels(labels, fontsize=8.2)
    ax1.set_xlim(0, 2550)
    ax1.set_xlabel("MAUDE report count (N = 5,581 official reports)")
    ax1.grid(axis="x", linestyle=":", alpha=0.45, color=GRAY)
    ax1.set_axisbelow(True)
    h_sw = patches.Patch(color=AMBER, label="Software, dose-calculation, or display problem")
    h_hw = patches.Patch(color=NAVY, label="Mechanical, operational, or other device problem")
    ax1.legend(handles=[h_sw, h_hw], loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.9)
    clean_spines(ax1)
    panel_tag(ax1, "A", "Top 10 informative FDA/IMDRF problem codes in MAUDE", x=-0.38)

    # Panel B: 4x4 Malfunction Confusion Matrix (298 classifiable of 300)
    mal = adj[adj["sample_group"] != "Death_Complete_Census"].copy()
    def to_lvl(v):
        s = str(v)
        for k in (1, 2, 3, 4):
            if str(k) in s:
                return k
        return 0

    la = mal["pipeline_a_class"].map(to_lvl)
    lb = mal["pipeline_b_class"].map(to_lvl)
    valid = (la > 0) & (lb > 0)
    mat = np.zeros((4, 4), dtype=int)
    for a, b in zip(la[valid], lb[valid]):
        mat[a - 1, b - 1] += 1

    ax2.imshow(mat, cmap="Blues", aspect="auto", vmin=0, vmax=max(1, mat.max()))
    for r_i in range(4):
        for c_i in range(4):
            val = mat[r_i, c_i]
            tc = "white" if val > mat.max() * 0.52 else "#111111"
            ax2.text(c_i, r_i, str(val), ha="center", va="center", fontsize=11.0, fontweight="bold", color=tc)
    tlabs = ["Level 1\n(QA Catch)", "Level 2\n(Latent)", "Level 3\n(Disruption)", "Level 4\n(Harm)"]
    ax2.set_xticks(range(4)); ax2.set_xticklabels(tlabs, fontsize=8.5)
    ax2.set_yticks(range(4)); ax2.set_yticklabels(tlabs, fontsize=8.5)
    ax2.set_xlabel("Pipeline B (RO-ILS domain-lexicon tier)")
    ax2.set_ylabel("Pipeline A (negation-aware syntactic tier)")
    ax2.text(0.5, -0.22, f"n = {int(valid.sum())} classifiable of 300 (2 concordant Level 0 omitted) | Full-300 exact 81.7% (245/300), within-1 96.3%, weighted \u03ba = 0.567",
             transform=ax2.transAxes, ha="center", va="top", fontsize=7.9)
    panel_tag(ax2, "B", "Dual-pipeline malfunction severity confusion matrix", x=-0.16)

    save_fig(fig, "Figure_S3")


# ==============================================================================
# FIGURE S4: Tri-National Cross-Border Notice Concordance & Posting Latency
# ==============================================================================
def make_figure_s4(xb):
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.0))
    plt.subplots_adjust(wspace=0.28, hspace=0.38)
    m = xb["matching"]
    it = xb["internal_turnaround_days"]

    # Panel A
    ax = axes[0, 0]
    cats = ["UK MHRA vs FDA\nUnified RES\n(338/338, \u00b1180d)",
            "UK MHRA vs FDA\nPosted Field Only\n(182/338)",
            "UK MHRA vs FDA\nCreated Field Only\n(156/338)",
            "Canada vs FDA\nUnified RES\n(338/338, \u00b1180d)",
            "Canada vs UK\nMHRA Direct\n(\u00b1180d)"]
    keys = ["uk_vs_fda_unified_180d", "uk_vs_fda_posted_180d", "uk_vs_fda_created_180d", "hc_vs_fda_unified_180d", "hc_vs_uk_180d"]
    pcts = [m[k]["src_matched_pct"] for k in keys]
    cols = [NAVY, STEEL, SLATE, TEAL, AMBER]
    x = np.arange(len(cats))
    ax.bar(x, pcts, width=0.58, color=cols, alpha=0.90)
    for i, k in enumerate(keys):
        ax.text(x[i], pcts[i] + 1.8, f"{pcts[i]:.1f}%\n({m[k]['n_matched']}/{m[k]['n_src']})",
                ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.0)
    ax.set_ylim(0, 98)
    ax.set_ylabel("Partner notices matched (%)")
    ax.text(0.98, 0.96, "500-iter permutation P = 0.002\nfor both UK and Canada unified matches",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.0,
            bbox=dict(boxstyle="round,pad=0.25", facecolor=LIGHTBG, edgecolor="#CBD5E1"))
    ax.grid(axis="y", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_axisbelow(True)
    clean_spines(ax)
    panel_tag(ax, "A", "Cross-agency match rate using observed FDA RES dates (2014–2026)", x=-0.12)

    # Panel B: Signed Lag Distributions (Med badges cleanly positioned in dedicated top band y=195!)
    ax = axes[0, 1]
    groups = [
        ("UK vs FDA\nUnified (\u00b1180d)", m["uk_vs_fda_unified_180d"]["signed_deltas_list"], CRIMSON),
        ("UK vs FDA\nUnified (\u00b190d)",  m["uk_vs_fda_unified_90d"]["signed_deltas_list"],  AMBER),
        ("Canada vs FDA\nUnified (\u00b1180d)", m["hc_vs_fda_unified_180d"]["signed_deltas_list"], TEAL),
        ("Canada vs FDA\nUnified (\u00b190d)",  m["hc_vs_fda_unified_90d"]["signed_deltas_list"],  STEEL),
        ("Canada vs UK\nMHRA (\u00b1180d)",     m["hc_vs_uk_180d"]["signed_deltas_list"],          NAVY),
    ]
    ax.axhline(0, color="#333333", linestyle="--", linewidth=1.0)
    bp = ax.boxplot([g[1] for g in groups], positions=range(len(groups)), widths=0.44,
                    patch_artist=True, showfliers=False, medianprops=dict(color="#000000", linewidth=2.0))
    rng = np.random.default_rng(20261226)
    for i, (lab, vals, col) in enumerate(groups):
        bp["boxes"][i].set_facecolor(col)
        bp["boxes"][i].set_alpha(0.32)
        bp["boxes"][i].set_edgecolor(col)
        jit = rng.normal(0, 0.06, size=len(vals))
        ax.scatter(np.full(len(vals), i) + jit, vals, s=10, color=col, alpha=0.52, zorder=3)
        med = float(np.median(vals))
        med_lbl = f"+{d_round(med, 1)} d" if med > 0 else (f"\u2212{d_round(abs(med), 1)} d" if med < 0 else "0.0 d")
        ax.text(i, 214, f"Med\n{med_lbl}", ha="center", va="center", fontsize=7.9, fontweight="bold", color=col,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=col, alpha=0.94))
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], fontsize=8.2)
    ax.set_ylim(-190, 248)
    ax.set_yticks([-150, -100, -50, 0, 50, 100, 150])
    ax.set_ylabel("Signed lag: FDA RES minus partner (days)")
    ax.grid(axis="y", linestyle=":", alpha=0.45, color=GRAY)
    clean_spines(ax)
    panel_tag(ax, "B", "Signed FDA RES minus partner lag distributions (+ = partner earlier)", x=-0.12)

    # Panel C: Cumulative Synchronization Curves
    ax = axes[1, 0]
    for k, lab, col, ls in [
        ("uk_vs_fda_unified_180d", f"UK MHRA vs US FDA (n = {m['uk_vs_fda_unified_180d']['n_matched']})", CRIMSON, "-"),
        ("hc_vs_fda_unified_180d", f"Health Canada vs US FDA (n = {m['hc_vs_fda_unified_180d']['n_matched']})", TEAL, "--"),
        ("hc_vs_uk_180d",          f"Health Canada vs UK MHRA (n = {m['hc_vs_uk_180d']['n_matched']})", NAVY, "-."),
    ]:
        arr = np.sort(np.asarray(m[k]["abs_lags_list"], dtype=float))
        cdf = 100.0 * np.arange(1, len(arr) + 1) / len(arr)
        ax.step(np.concatenate(([0.0], arr)), np.concatenate(([0.0], cdf)), where="post",
                color=col, linestyle=ls, linewidth=2.0, label=lab)
    ax.axvline(30, color=GRAY, linestyle=":", linewidth=1.2)
    ax.axvline(90, color=GRAY, linestyle=":", linewidth=1.2)
    ax.text(32, 28, "30 d", fontsize=8.5, color=SLATE, fontweight="bold")
    ax.text(92, 28, "90 d", fontsize=8.5, color=SLATE, fontweight="bold")
    ax.set_xlim(0, 182)
    ax.set_ylim(0, 104)
    ax.set_xlabel("Absolute inter-agency posting lag (days)")
    ax.set_ylabel("Matched pairs synchronized (%)")
    ax.grid(True, linestyle=":", alpha=0.45, color=GRAY)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.2)
    clean_spines(ax)
    panel_tag(ax, "C", "Cumulative cross-agency notice synchronization by absolute lag", x=-0.12)

    # Panel D: Software Share & Internal Agency Turnaround Delay
    ax = axes[1, 1]
    sw = xb["software_composition"]
    agencies = ["US FDA\n(n = 338)", "Health Canada\n(n = 46)", "UK MHRA\n(n = 165)"]
    sw_pcts = [sw["US_FDA"]["sw_pct"], sw["Health_Canada"]["sw_pct"], sw["UK_MHRA"]["sw_pct"]]
    med_lags = [it["FDA_unified_RES_338"]["median"], it["Health_Canada"]["median"], it["UK_MHRA"]["median"]]
    q75_lags = [it["FDA_unified_RES_338"]["iqr"][1], it["Health_Canada"]["iqr"][1], it["UK_MHRA"]["iqr"][1]]
    iqr_lo = [med_lags[0] - it["FDA_unified_RES_338"]["iqr"][0], med_lags[1] - it["Health_Canada"]["iqr"][0], med_lags[2] - it["UK_MHRA"]["iqr"][0]]
    iqr_hi = [q75_lags[i] - med_lags[i] for i in range(3)]

    x = np.arange(3)
    ax.bar(x - 0.16, sw_pcts, width=0.30, color=[NAVY, TEAL, STEEL], alpha=0.85, label="Text-augmented software share (%)")
    for i in range(3):
        ax.text(x[i] - 0.16, sw_pcts[i] + 2.0, f"{sw_pcts[i]:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=NAVY)
    ax.set_xticks(x)
    ax.set_xticklabels(agencies, fontsize=9.0)
    ax.set_xlim(-0.55, 2.65)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Software-related notices (%)")
    ax.grid(axis="y", linestyle=":", alpha=0.45, color=GRAY)
    ax.set_axisbelow(True)

    ax2 = ax.twinx()
    ax2.errorbar(x + 0.18, med_lags, yerr=[iqr_lo, iqr_hi], fmt="D", color=CRIMSON, ecolor=CRIMSON,
                 markersize=6.8, elinewidth=1.8, capsize=4.0, label="Internal posting turnaround (median, IQR)")
    for i in range(3):
        ax2.text(x[i] + 0.18, q75_lags[i] + 2.4, f"{med_lags[i]:.1f} d", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=CRIMSON)
    ax2.set_ylim(0, 82)
    ax2.set_ylabel("Internal turnaround to FDA RES / portal (days)", color=CRIMSON)
    ax2.spines["top"].set_visible(False)
    ax.spines["top"].set_visible(False)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.0)
    panel_tag(ax, "D", "Software notice share and internal agency turnaround", x=-0.12)

    save_fig(fig, "Figure_S4")


def main():
    ledger, r_res, py_res, desc, maude, xb, surv, adj = load_all()
    make_figure_1(ledger, py_res, desc, maude, surv)
    make_figure_2(ledger, r_res)
    make_figure_3(ledger, maude)
    make_figure_s1(ledger, r_res)
    make_figure_s2(ledger, r_res)
    make_figure_s3(maude, adj)
    make_figure_s4(xb)
    print(f"Regenerated all 7 zero-overlap v3.2 figures cleanly in {FIG_DIR}")


if __name__ == "__main__":
    main()
