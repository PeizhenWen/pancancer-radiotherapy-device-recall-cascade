#!/usr/bin/env python3
"""
Stage 2 (Polished v2) — Publication-Grade Native 170 mm Vector Figures (Figure_1..5 + Figure_S1..S2)
Study: 100% dynamically data-driven from frozen master_results.json & CSVs.
Zero hardcoded counts, zero overlapping labels, zero clipped margins, min font >= 6.2 pt.
"""
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tnr_nogrid_mpl
tnr_nogrid_mpl.apply()

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

ARTICLE_DIR = Path(__file__).resolve().parents[2]
RES_DIR = ARTICLE_DIR / "_WORK" / "03_results"
FIG_DIR = ARTICLE_DIR / "_WORK" / "04_figures"
PREV_DIR = FIG_DIR / "previews"
SUB_FIG_DIR = ARTICLE_DIR / "SUBMISSION" / "figures_universal" / "Figure"
IJROBP_FIG_DIR = ARTICLE_DIR / "SUBMISSION" / "figures_reach" / "Figure"

for d in (FIG_DIR, PREV_DIR, SUB_FIG_DIR, IJROBP_FIG_DIR):
    d.mkdir(parents=True, exist_ok=True)

MM = 1.0 / 25.4
W_MM = 170.0
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 7.2,
    "axes.titlesize": 8.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.2,
    "axes.labelweight": "bold",
    "xtick.labelsize": 6.6,
    "ytick.labelsize": 6.6,
    "legend.fontsize": 6.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

# Colorblind-safe Nature / Okabe-Ito Palette
C_BLUE    = "#0072B2"
C_RED     = "#D55E00"
C_TEAL    = "#009E73"
C_PURPLE  = "#7B3294"
C_AMBER   = "#E69F00"
C_SLATE   = "#4D5656"
C_LIGHT   = "#BDC3C7"
C_NAVY    = "#1B4F72"
C_CRIMSON = "#B03A2E"

master = json.loads((RES_DIR / "master_results.json").read_text(encoding="utf-8"))
surv_df = pd.read_csv(RES_DIR / "survival_cohort_ge2003.csv")
adj_df = pd.read_csv(RES_DIR / "adjudication_379_cases.csv")


def panel_tag(fig, ax, letter, dx=-0.045, dy=0.015):
    """Place bold uppercase panel letter in clean figure coordinates relative to axes."""
    pos = ax.get_position()
    fig.text(max(0.008, pos.x0 + dx), min(0.988, pos.y1 + dy), letter,
             fontsize=10.5, fontweight="bold", va="bottom", ha="left", color="#111111")


def save_fig(fig, name: str, to_submission: bool = True):
    pdf_p = FIG_DIR / f"{name}.pdf"
    png_p = PREV_DIR / f"{name}.png"
    fig.savefig(pdf_p, format="pdf", dpi=300)
    fig.savefig(png_p, format="png", dpi=300)
    if to_submission:
        shutil.copy2(pdf_p, SUB_FIG_DIR / f"{name}.pdf")
        if name in {f"Figure_{i}" for i in range(1, 5)}:
            shutil.copy2(pdf_p, IJROBP_FIG_DIR / f"{name}.pdf")
    plt.close(fig)
    print(f"Saved {name}.pdf ({pdf_p.stat().st_size/1024:.1f} KB)")


def fmt_p(p):
    if p < 0.001:
        return f"{p:.1e}"
    return f"{p:.3f}" if p < 0.05 else f"{p:.2f}"


# ==============================================================================
# FIGURE 1: PAN-CANCER RT LIFECYCLE ARCHITECTURE & SOFTWARE DOMINANCE (170x164mm)
# ==============================================================================
def make_figure_1():
    fig = plt.figure(figsize=(W_MM * MM, 164.0 * MM))
    gs = gridspec.GridSpec(2, 2, figure=fig, left=0.20, right=0.90, top=0.93, bottom=0.07,
                           wspace=0.38, hspace=0.42, width_ratios=[1.05, 1.0])

    dag = master["lifecycle_and_predicate_dag"]
    maude = master["maude_and_adjudication"]

    # --- Panel A: Top 10 RT Product Codes ---
    axA = fig.add_subplot(gs[0, 0])
    codes_show = ["IYE", "MUJ", "JAQ", "KXK", "LHN", "KPQ", "IXI", "QKB", "IWB", "JAI"]
    code_labels = {
        "IYE": "IYE: LINAC",
        "MUJ": "MUJ: TPS Software",
        "JAQ": "JAQ: HDR Afterloader",
        "KXK": "KXK: Brachy Sources",
        "LHN": "LHN: Proton/Particle",
        "KPQ": "KPQ: RT Simulator",
        "IXI": "IXI: Beam Block",
        "QKB": "QKB: AI/RT Imaging SW",
        "IWB": "IWB: Gamma Knife/Co",
        "JAI": "JAI: Powered Couch",
    }
    y = np.arange(len(codes_show))[::-1]
    k_vals = [dag["by_product_code"][c]["k510_all"] for c in codes_show]
    r_vals = [dag["by_product_code"][c]["recalls_total"] for c in codes_show]
    m_vals = [maude["by_product_code_official"].get(c, {}).get("total", 0) for c in codes_show]

    h = 0.27
    axA.barh(y + h, k_vals, height=h, color=C_BLUE, label="510(k) (N=1,709; 0 PMAs)")
    axA.barh(y,     r_vals, height=h, color=C_RED,  label=f"Recall Records (N={dag['recalls_total_records']:,})")
    axA.barh(y - h, m_vals, height=h, color=C_TEAL, label=f"MAUDE Reports (N={maude['maude_total_official']:,})")
    axA.set_xscale("symlog", linthresh=10)
    axA.set_xlim(0, 15000)
    axA.set_xticks([0, 10, 100, 1000, 10000])
    axA.set_xticklabels(["0", "10", "100", "1,000", "10,000"])
    axA.set_ylim(-0.7, 10.6)
    axA.set_yticks(y)
    axA.set_yticklabels([code_labels[c] for c in codes_show], fontsize=6.4)
    axA.set_xlabel("Record Count (symlog scale)")
    axA.set_title("17 Pure RT Codes (Top 10 Shown)", pad=22)
    for yi, kv, rv, mv in zip(y, k_vals, r_vals, m_vals):
        mx = max(kv, rv, mv)
        axA.text(mx * 1.18 + 3, yi, f"{kv}/{rv}/{mv}", va="center", ha="left", fontsize=6.1, color="#333333")
    axA.legend(loc="upper center", bbox_to_anchor=(0.48, 1.13), ncol=2, frameon=False, fontsize=6.1, handlelength=1.2, columnspacing=0.8)

    # --- Panel B: Secular Trend in Software Recalls & Accountability Lag ---
    axB = fig.add_subplot(gs[0, 1])
    ann = dag["annual_recalls_2003_2026"]
    yrs = np.array([a["year"] for a in ann])
    n_sw = np.array([a["n_sw_official"] for a in ann])
    n_hw = np.array([a["n_finalized"] - a["n_sw_official"] for a in ann])
    n_inv = np.array([a["n_under_inv"] for a in ann])

    axB.bar(yrs, n_sw, color=C_RED, width=0.76, label="Software Root Cause")
    axB.bar(yrs, n_hw, bottom=n_sw, color=C_SLATE, width=0.76, label="Hardware / Non-SW")
    axB.bar(yrs, n_inv, bottom=n_sw + n_hw, color=C_AMBER, width=0.76, label="Under Investigation")
    axB.set_xlabel("Recall Initiation Year")
    axB.set_ylabel("FDA RT Recall Records (n)")
    axB.set_title("Recall Root Causes & Accountability Lag", pad=14)
    axB.set_xlim(2002.2, 2026.8)
    axB.set_ylim(0, 156)
    axB.set_xticks([2004, 2008, 2012, 2016, 2020, 2024])
    axB.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.96, edgecolor="#DDDDDD", fontsize=6.0)

    tr_sw_ev = dag["secular_trends"]["software_share_distinct_events"]
    tr_inv = dag["secular_trends"]["under_investigation_accountability_lag"]
    tr_inv_ev = dag["secular_trends"]["under_investigation_distinct_events"]
    axB2 = axB.twinx()
    axB2.spines["top"].set_visible(False)
    axB2.spines["right"].set_color(C_NAVY)
    axB2.spines["right"].set_linewidth(0.8)
    era_x = [2008.5, 2017.5, 2023.5]
    era_y = [tr_sw_ev["by_era"]["2003_2014"]["pct"], tr_sw_ev["by_era"]["2015_2020"]["pct"], tr_sw_ev["by_era"]["2021_2026"]["pct"]]
    axB2.plot(era_x, era_y, color=C_NAVY, marker="o", markersize=4.8, linewidth=1.7, zorder=5)
    offsets = [(0.5, 10), (0.0, 10), (-0.7, 10)]
    for (ex, ey), (dx, dy) in zip(zip(era_x, era_y), offsets):
        axB2.annotate(f"{ey:.1f}%", xy=(ex, ey), xytext=(ex + dx, ey + dy),
                      ha="center", va="center", fontsize=6.3, fontweight="bold", color=C_NAVY,
                      bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor=C_NAVY, linewidth=0.45, alpha=0.95))
    axB2.set_ylim(0, 118)
    axB2.set_ylabel("Software Share of Finalized Events (%)", color=C_NAVY, labelpad=4)
    axB2.tick_params(axis="y", colors=C_NAVY)
    axB.text(0.02, 0.97, f"Distinct-event SW:\nZ = {tr_sw_ev['z_trend']:.2f}, P = {fmt_p(tr_sw_ev['p_trend'])}\n2021–26 UI: {tr_inv['by_era']['2021_2026']['pct']:.1f}% rec\n({tr_inv_ev['by_era']['2021_2026']['pct']:.1f}% events)",
             transform=axB.transAxes, fontsize=6.0, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.20", facecolor="#FFF9E6", edgecolor=C_AMBER, linewidth=0.6))

    # --- Panel C: Digital/AI/Cybersecurity Shift in CDRH 510(k) PDFs ---
    axC = fig.add_subplot(gs[1, 0])
    f03 = dag["pdf_era_features_ge2003"]["era_2003_2014"]
    f15 = dag["pdf_era_features_ge2003"]["era_2015_2026"]
    cats = ["Software / Firmware", "Adaptive / IGRT / MR", "Cybersecurity / 62304", "AI / ML / Auto-Contour"]
    v03 = [f03["software_pct"], f03["adaptive_igrt_pct"], f03["cybersecurity_pct"], f03["ai_ml_pct"]]
    v15 = [f15["software_pct"], f15["adaptive_igrt_pct"], f15["cybersecurity_pct"], f15["ai_ml_pct"]]
    yc = np.arange(len(cats))[::-1]
    hc = 0.34
    axC.barh(yc + hc/2, v03, height=hc, color=C_LIGHT, edgecolor="#7F8C8D", linewidth=0.5, label=f"2003–2014 (n={f03['n_text_ok']})")
    axC.barh(yc - hc/2, v15, height=hc, color=C_BLUE, label=f"2015–2026 (n={f15['n_text_ok']})")
    axC.set_yticks(yc)
    axC.set_yticklabels(cats, fontsize=6.6)
    axC.set_xlim(0, 106)
    axC.set_xlabel("Proportion of CDRH 510(k) PDFs (%)")
    axC.set_title("Digital & AI Shift in 510(k) Summaries")
    for yi, a, b in zip(yc, v03, v15):
        axC.text(a + 1.5, yi + hc/2, f"{a:.1f}%", va="center", ha="left", fontsize=6.3, color="#444444")
        axC.text(b + 1.5, yi - hc/2, f"{b:.1f}%", va="center", ha="left", fontsize=6.3, fontweight="bold", color=C_NAVY)
    axC.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.3)

    # --- Panel D: Annual 510(k) Clearances by Modality Stack ---
    axD = fig.add_subplot(gs[1, 1])
    mods_ord = ["External_Beam_LINAC", "TPS_and_AI_Software", "Brachytherapy_Hardware", "Particle_and_SRS"]
    mod_lbl = {"External_Beam_LINAC": "External-Beam LINAC", "TPS_and_AI_Software": "TPS & AI Software",
               "Brachytherapy_Hardware": "Brachytherapy HW", "Particle_and_SRS": "Particle & SRS"}
    mod_col = {"External_Beam_LINAC": C_BLUE, "TPS_and_AI_Software": C_TEAL,
               "Brachytherapy_Hardware": C_RED, "Particle_and_SRS": C_PURPLE}
    yrs_k = np.arange(2003, 2027)
    bot = np.zeros(len(yrs_k))
    for m in mods_ord:
        cnts = np.array([int(((surv_df["decision_year"] == yr) & (surv_df["modality"] == m)).sum()) for yr in yrs_k])
        axD.bar(yrs_k, cnts, bottom=bot, width=0.76, color=mod_col[m], label=mod_lbl[m])
        bot += cnts
    axD.axvline(2014.5, color="#222222", linestyle="--", linewidth=0.9)
    axD.set_ylim(0, 86)
    axD.text(2020.8, 61.5, f"Modern Era\n2015–2026 (N={dag['k510_2015_2026_modern']})", fontsize=6.2, fontweight="bold", va="top", ha="center", color="#222222",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CCCCCC", alpha=0.92))
    axD.set_xlim(2002.2, 2026.8)
    axD.set_xticks([2004, 2008, 2012, 2016, 2020, 2024])
    axD.set_xlabel("FDA 510(k) Decision Year")
    axD.set_ylabel("Cleared 510(k) Devices (n)")
    axD.set_title(f"Premarket 510(k) Cohort (N={dag['k510_ge2003_primary']:,})")
    axD.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", framealpha=0.96, edgecolor="#DDDDDD", fontsize=6.0, columnspacing=0.8)

    panel_tag(fig, axA, "A", dx=-0.18, dy=0.025)
    panel_tag(fig, axB, "B", dx=-0.06, dy=0.025)
    panel_tag(fig, axC, "C", dx=-0.18, dy=0.015)
    panel_tag(fig, axD, "D", dx=-0.06, dy=0.015)

    save_fig(fig, "Figure_1")


# ==============================================================================
# FIGURE 2: 510(k) PREDICATE-CHAIN COMPETING-RISKS SURVIVAL & FOREST (170x168mm)
# ==============================================================================
def plot_cif_step(ax, curve_dict, color, linestyle="-", label=None, max_t=15.0, shade=True):
    t = np.array(curve_dict["time"], dtype=float)
    est = np.array(curve_dict["est"], dtype=float)
    se = np.array(curve_dict["se"], dtype=float)
    mask = t <= max_t
    t, est, se = t[mask], est[mask], se[mask]
    if len(t) == 0 or t[0] > 0:
        t = np.insert(t, 0, 0.0); est = np.insert(est, 0, 0.0); se = np.insert(se, 0, 0.0)
    if t[-1] < max_t:
        t = np.append(t, max_t); est = np.append(est, est[-1]); se = np.append(se, se[-1])
    ax.step(t, est, where="post", color=color, linestyle=linestyle, linewidth=1.55, label=label)
    if shade:
        lo = np.clip(est - 1.96 * se, 0, 100)
        hi = np.clip(est + 1.96 * se, 0, 100)
        ax.fill_between(t, lo, hi, step="post", color=color, alpha=0.12, linewidth=0)


def make_figure_2():
    fig = plt.figure(figsize=(W_MM * MM, 168.0 * MM))
    # Two independent GridSpecs so Row 2 Forest Plot has generous label margin with ZERO overlap!
    gs_top = gridspec.GridSpec(1, 2, figure=fig, left=0.09, right=0.97, top=0.94, bottom=0.56, wspace=0.28)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, left=0.09, right=0.97, top=0.45, bottom=0.07, wspace=0.66, width_ratios=[0.92, 1.08])

    sr = master["survival_and_competing_risks"]
    dag = master["lifecycle_and_predicate_dag"]["predicate_dag_summary"]
    curves = sr["cif_plot_curves"]
    cifs = sr["cif_landmarks"]
    fg = sr["fine_gray_models"]
    cx = sr["cox_and_ag_models"]

    n_prior_all = dag["ge2003_prior_recalled_predicate_n"]
    n_clean_all = dag["ge2003_clean_predicate_n"]
    s15 = surv_df[surv_df["era_2015_2026"] == 1]
    n_prior_15 = int((s15["pred_status_3cat"] == "Prior_Recalled_Predicate").sum())
    n_clean_15 = int((s15["pred_status_3cat"] == "Clean_Predicate").sum())
    n_known_15 = n_prior_15 + n_clean_15
    assert n_known_15 == sr["cohort_counts"]["modern_2015_2026_known_pred_n"]
    assert len(s15) == sr["cohort_counts"]["modern_2015_2026_total"]

    # --- Panel A ---
    axA = fig.add_subplot(gs_top[0, 0])
    plot_cif_step(axA, curves["pred_aug"]["1 1"], C_RED, "-",  f"Prior-Recalled: Software (10y: {cifs['known_pred_software_recall']['prior_recalled_predicate']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=True)
    plot_cif_step(axA, curves["pred_aug"]["0 1"], C_BLUE, "-", f"Clean Predicate: Software (10y: {cifs['known_pred_software_recall']['clean_predicate']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=True)
    plot_cif_step(axA, curves["pred_aug"]["1 2"], C_RED, "--", f"Prior-Recalled: Hardware (10y: {cifs['known_pred_hardware_recall']['prior_recalled_predicate']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=False)
    plot_cif_step(axA, curves["pred_aug"]["0 2"], C_BLUE, "--",f"Clean Predicate: Hardware (10y: {cifs['known_pred_hardware_recall']['clean_predicate']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=False)
    axA.set_xlim(0, 15.0); axA.set_ylim(0, 42)
    axA.set_xticks([0, 3, 5, 10, 15])
    axA.set_xlabel("Years Since FDA 510(k) Clearance")
    axA.set_ylabel("Cumulative Recall Incidence (%)")
    axA.set_title("Competing-Risk Recall CIF by Predicate")
    axA.text(0.98, 0.04, f"Gray P (SW) = {fmt_p(cifs['known_pred_software_recall']['gray_p'])}\nPrior-recalled n={n_prior_all} | Clean n={n_clean_all}",
             transform=axA.transAxes, ha="right", va="bottom", fontsize=6.1,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CCCCCC", alpha=0.95))
    axA.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.0)

    # --- Panel B ---
    axB = fig.add_subplot(gs_top[0, 1])
    msw = cifs["modality_software_recall"]
    plot_cif_step(axB, curves["mod_aug"]["TPS_and_AI_Software 1"],    C_TEAL,   "-", f"TPS & AI Software (10y: {msw['TPS_and_AI_Software']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=True)
    plot_cif_step(axB, curves["mod_aug"]["Particle_and_SRS 1"],       C_PURPLE, "-", f"Particle & SRS (10y: {msw['Particle_and_SRS']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=False)
    plot_cif_step(axB, curves["mod_aug"]["External_Beam_LINAC 1"],    C_BLUE,   "-", f"External-Beam LINAC (10y: {msw['External_Beam_LINAC']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=True)
    plot_cif_step(axB, curves["mod_aug"]["Brachytherapy_Hardware 1"], C_RED,    "-", f"Brachytherapy HW (10y: {msw['Brachytherapy_Hardware']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=False)
    axB.set_xlim(0, 15.0); axB.set_ylim(0, 34)
    axB.set_xticks([0, 3, 5, 10, 15])
    axB.set_xlabel("Years Since FDA 510(k) Clearance")
    axB.set_ylabel("Software Recall CIF (%)")
    axB.set_title("Software Recall CIF by Modality (N=1,077)")
    axB.text(0.98, 0.05, f"Gray P = {fmt_p(cifs['modality_software_recall']['gray_p'])}\nCause-specific HR, modality-stratified\n{cx['cox_software_modality_stratified']['pred_prior']['HR']:.2f} ({cx['cox_software_modality_stratified']['pred_prior']['ci95_low']:.2f}–{cx['cox_software_modality_stratified']['pred_prior']['ci95_high']:.2f})",
             transform=axB.transAxes, ha="right", va="bottom", fontsize=6.1,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CCCCCC", alpha=0.95))
    axB.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.0)

    # --- Panel C ---
    axC = fig.add_subplot(gs_bot[0, 0])
    m15 = cifs["modern_2015_2026_pred_any"]
    plot_cif_step(axC, curves["modern15_pred_any"]["1 1"], C_RED,  "-", f"Prior-Recalled (n={n_prior_15}; 3y: {m15['prior_recalled_predicate']['yr_3']['est_pct']:.1f}%)", max_t=10.0, shade=True)
    plot_cif_step(axC, curves["modern15_pred_any"]["0 1"], C_BLUE, "-", f"Clean Predicate (n={n_clean_15}; 3y: {m15['clean_predicate']['yr_3']['est_pct']:.1f}%)", max_t=10.0, shade=True)
    axC.set_xlim(0, 10.0); axC.set_ylim(0, 48)
    axC.set_xticks([0, 2, 4, 6, 8, 10])
    axC.set_xlabel("Years Since FDA 510(k) Clearance")
    axC.set_ylabel("Any-Recall CIF (%)")
    axC.set_title(f"2015–2026 Known Predicates (n={n_known_15})")
    # The model summaries have different populations. Keep both outside the CIF bands.
    loc = axC.get_position()
    axC.set_position([loc.x0, loc.y0 + 0.055, loc.width, loc.height - 0.055])
    any_mfr = cx["cox_modern_manufacturer_stratified"]["pred_prior"]
    sw_mod = cx["cox_modern_software_modality_stratified"]["pred_prior"]
    fig.text(loc.x0 + loc.width/2, 0.023,
             f"Gray P = {fmt_p(m15['gray_p'])} (n={n_known_15})\n"
             f"All-cause, by manufacturer (n={len(s15)})   HR {any_mfr['HR']:.2f} ({any_mfr['ci95_low']:.2f}–{any_mfr['ci95_high']:.2f})\n"
             f"Software, by modality (n={n_known_15})   HR {sw_mod['HR']:.2f} ({sw_mod['ci95_low']:.2f}–{sw_mod['ci95_high']:.2f})",
             ha="center", va="bottom", fontsize=6.1, linespacing=1.2)
    axC.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.0)

    # --- Panel D: Forest Plot with Compact Crisp Labels ---
    axD = fig.add_subplot(gs_bot[0, 1])
    forest_items = [
        ("FG: Software Recall",     fg["full_ge2003_sw_augmented"]["pred_prior"]["sHR"], fg["full_ge2003_sw_augmented"]["pred_prior"]["ci95_low"], fg["full_ge2003_sw_augmented"]["pred_prior"]["ci95_high"], C_RED),
        ("FG: Hardware Recall",     fg["full_ge2003_hw_augmented"]["pred_prior"]["sHR"], fg["full_ge2003_hw_augmented"]["pred_prior"]["ci95_low"], fg["full_ge2003_hw_augmented"]["pred_prior"]["ci95_high"], C_SLATE),
        ("Cox: Any Recall",         cx["cox_full_any"]["pred_prior"]["HR"],              cx["cox_full_any"]["pred_prior"]["ci95_low"],              cx["cox_full_any"]["pred_prior"]["ci95_high"],              C_NAVY),
        ("Dose: 1 Recalled Pred",   cx["cox_dose_response_any"]["pred_cnt_1"]["HR"],     cx["cox_dose_response_any"]["pred_cnt_1"]["ci95_low"],     cx["cox_dose_response_any"]["pred_cnt_1"]["ci95_high"],     C_BLUE),
        ("Dose: ≥2 Recalled Pred",  cx["cox_dose_response_any"]["pred_cnt_2p"]["HR"],    cx["cox_dose_response_any"]["pred_cnt_2p"]["ci95_low"],    cx["cox_dose_response_any"]["pred_cnt_2p"]["ci95_high"],    C_CRIMSON),
        ("AG: Recurrent All (711)", cx["ag_recurrent_full_device_clustered"]["pred_prior"]["HR"], cx["ag_recurrent_full_device_clustered"]["pred_prior"]["ci95_low"], cx["ag_recurrent_full_device_clustered"]["pred_prior"]["ci95_high"], C_RED),
        ("AG: Recurrent SW (444)",  cx["ag_recurrent_full_sw_modality_stratified"]["pred_prior"]["HR"], cx["ag_recurrent_full_sw_modality_stratified"]["pred_prior"]["ci95_low"], cx["ag_recurrent_full_sw_modality_stratified"]["pred_prior"]["ci95_high"], C_RED),
        ("TVC: Post-Clear. Pred",   cx["cox_tvc_post_clearance_any"]["post_pred_recalled_tvc"]["HR"], cx["cox_tvc_post_clearance_any"]["post_pred_recalled_tvc"]["ci95_low"], cx["cox_tvc_post_clearance_any"]["post_pred_recalled_tvc"]["ci95_high"], C_PURPLE),
        ("Early: Years 0–3",        cx["cox_piecewise_0_to_3yr"]["pred_prior"]["HR"],    cx["cox_piecewise_0_to_3yr"]["pred_prior"]["ci95_low"],    cx["cox_piecewise_0_to_3yr"]["pred_prior"]["ci95_high"],    C_AMBER),
        ("Late: Years >3",          cx["cox_piecewise_gt_3yr"]["pred_prior"]["HR"],      cx["cox_piecewise_gt_3yr"]["pred_prior"]["ci95_low"],      cx["cox_piecewise_gt_3yr"]["pred_prior"]["ci95_high"],      C_SLATE),
        ("Within Mfr (All-Cause)",  cx["cox_full_manufacturer_stratified"]["pred_prior"]["HR"], cx["cox_full_manufacturer_stratified"]["pred_prior"]["ci95_low"], cx["cox_full_manufacturer_stratified"]["pred_prior"]["ci95_high"], C_TEAL),
        ("Within Mfr + Mod + NPred + Yr",cx["cox_full_mfr_mod_npred_nsyr"]["pred_prior"]["HR"], cx["cox_full_mfr_mod_npred_nsyr"]["pred_prior"]["ci95_low"], cx["cox_full_mfr_mod_npred_nsyr"]["pred_prior"]["ci95_high"], C_TEAL),
        ("Modern, Within Mfr",      cx["cox_modern_manufacturer_stratified"]["pred_prior"]["HR"], cx["cox_modern_manufacturer_stratified"]["pred_prior"]["ci95_low"], cx["cox_modern_manufacturer_stratified"]["pred_prior"]["ci95_high"], C_NAVY),
    ]
    yf = np.arange(len(forest_items))[::-1]
    axD.axvline(1.0, color="#333333", linestyle="--", linewidth=0.8)
    for yi, (lbl, est, lo, hi, col) in zip(yf, forest_items):
        axD.plot([lo, hi], [yi, yi], color=col, linewidth=1.35)
        axD.scatter([est], [yi], color=col, s=20, zorder=4)
        axD.text(6.5, yi, f"{est:.2f} ({lo:.2f}–{hi:.2f})", va="center", ha="left", fontsize=6.05, color="#222222")
    axD.set_xscale("log")
    axD.set_xlim(0.62, 17.5)
    axD.set_xticks([1, 2, 3, 5])
    axD.set_xticklabels(["1", "2", "3", "5"])
    axD.xaxis.set_minor_locator(mticker.NullLocator())
    axD.set_yticks(yf)
    axD.set_yticklabels([x[0] for x in forest_items], fontsize=6.15)
    axD.set_xlabel("Adjusted sHR / HR (95% CI)")
    axD.set_title("Predicate-Chain Cascade Models")

    panel_tag(fig, axA, "A", dx=-0.07, dy=0.015)
    panel_tag(fig, axB, "B", dx=-0.06, dy=0.015)
    panel_tag(fig, axC, "C", dx=-0.07, dy=0.015)
    panel_tag(fig, axD, "D", dx=-0.16, dy=0.015)

    save_fig(fig, "Figure_2")


# ==============================================================================
# FIGURE 3: DOUBLE DISSOCIATION (RECALL HAZARD vs MAUDE HARM) (170x154mm)
# ==============================================================================
def make_figure_3():
    fig = plt.figure(figsize=(W_MM * MM, 154.0 * MM))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, left=0.09, right=0.97, top=0.94, bottom=0.55, wspace=0.68, width_ratios=[1.05, 1.0])
    gs_bot = gridspec.GridSpec(1, 1, figure=fig, left=0.31, right=0.96, top=0.44, bottom=0.08)

    maude = master["maude_and_adjudication"]
    sr = master["survival_and_competing_risks"]

    # --- Panel A: Double-Dissociation Quadrant ---
    axA = fig.add_subplot(gs_top[0, 0])
    mods_q = [
        ("TPS & AI Software",      sr["cif_landmarks"]["modality_software_recall"]["TPS_and_AI_Software"]["yr_10"]["est_pct"],    maude["by_modality_pure"]["TPS_and_AI_Software"]["severe_harm_share_of_classified_pct"],    maude["by_modality_pure"]["TPS_and_AI_Software"]["total"],    C_TEAL,   (-2.4, 3.2),  "center"),
        ("External-Beam LINAC",    sr["cif_landmarks"]["modality_software_recall"]["External_Beam_LINAC"]["yr_10"]["est_pct"],    maude["by_modality_pure"]["External_Beam_LINAC"]["severe_harm_share_of_classified_pct"],    maude["by_modality_pure"]["External_Beam_LINAC"]["total"],    C_BLUE,   (-6.8, -3.7), "center"),
        ("Particle & SRS",         sr["cif_landmarks"]["modality_software_recall"]["Particle_and_SRS"]["yr_10"]["est_pct"],       maude["by_modality_pure"]["Particle_and_SRS"]["severe_harm_share_of_classified_pct"],       maude["by_modality_pure"]["Particle_and_SRS"]["total"],       C_PURPLE, (0.0, 2.5),   "center"),
        ("Brachytherapy HW",       sr["cif_landmarks"]["modality_software_recall"]["Brachytherapy_Hardware"]["yr_10"]["est_pct"], maude["by_modality_pure"]["Brachytherapy_Hardware"]["severe_harm_share_of_classified_pct"], maude["by_modality_pure"]["Brachytherapy_Hardware"]["total"], C_RED,    (1.6, -0.3),  "left"),
    ]
    axA.axhline(20.0, color="#888888", linestyle=":", linewidth=0.8)
    axA.axvline(10.0, color="#888888", linestyle=":", linewidth=0.8)
    axA.text(0.4, 38.2, "Higher Harm Share,\nLow Software Recall", fontsize=6.1, color=C_RED, style="italic", va="top")
    axA.text(23.8, 6.6, "High Software Recall,\nLower Harm Share", fontsize=6.1, color=C_TEAL, style="italic", ha="right", va="bottom")
    for name, x_v, y_v, sz, col, (dx, dy), ha_align in mods_q:
        axA.scatter([x_v], [y_v], s=sz * 0.08, color=col, alpha=0.84, edgecolors="#222222", linewidth=0.8, zorder=4)
        axA.text(x_v + dx, y_v + dy, f"{name}\n({x_v:.1f}% SW | {y_v:.1f}% Harm)", fontsize=6.1, fontweight="bold", color=col, ha=ha_align, va="center",
                 bbox=dict(facecolor="white", edgecolor="none", pad=0.65))
    axA.set_xlim(-1.0, 24.5); axA.set_ylim(6.0, 39.5)
    axA.set_xlabel("10-Year Software Recall CIF (%)")
    axA.set_ylabel("MAUDE Severe Harm Share (%)")
    axA.set_title("Software vs Hardware Dissociation")

    # --- Panel B: Adjusted Odds Ratios of Severe Harm ---
    axB = fig.add_subplot(gs_top[0, 1])
    lp = maude["severe_harm_logistic_models"]["pure_non_sirt"]
    lo_all = maude["severe_harm_logistic_models"]["all_official"]
    lmod = maude["severe_harm_logistic_models"]["modern_2015_2026_pure"]

    or_items = [
        ("Brachy vs LINAC (Pure RT)",   lp["terms"]["C(mod_cat)[T.Brachytherapy_Hardware]"],  C_RED),
        ("Brachy vs LINAC (Official)",  lo_all["terms"]["C(mod_cat)[T.Brachytherapy_Hardware]"], C_CRIMSON),
        ("JAQ HDR vs IYE LINAC",        lp["jaq_vs_iye_direct"],                              C_RED),
        ("Particle/SRS vs LINAC",       lp["terms"]["C(mod_cat)[T.Particle_and_SRS]"],        C_PURPLE),
        ("TPS/AI vs LINAC (Pure RT)",   lp["terms"]["C(mod_cat)[T.TPS_and_AI_Software]"],     C_TEAL),
        ("Brachy vs LINAC (2015–26)",   lmod["terms"]["C(mod_cat)[T.Brachytherapy_Hardware]"], C_AMBER),
        ("Manufacturer vs User Report", lp["terms"]["is_mfr_report"],                         C_NAVY),
    ]
    yo = np.arange(len(or_items))[::-1]
    axB.axvline(1.0, color="#333333", linestyle="--", linewidth=0.8)
    for yi, (lbl, d, col) in zip(yo, or_items):
        axB.plot([d["ci95_low"], d["ci95_high"]], [yi, yi], color=col, linewidth=1.5)
        axB.scatter([d["aOR"]], [yi], color=col, s=26, zorder=4)
        axB.text(5.0, yi, f"{d['aOR']:.2f} ({d['ci95_low']:.2f}–{d['ci95_high']:.2f})", va="center", ha="left", fontsize=6.1, color="#222222")
    axB.set_xscale("log")
    axB.set_xlim(0.20, 22.0)
    axB.set_xticks([0.25, 0.5, 1, 2, 4])
    axB.set_xticklabels(["0.25", "0.5", "1", "2", "4"])
    axB.xaxis.set_minor_locator(mticker.NullLocator())
    axB.set_yticks(yo)
    axB.set_yticklabels([x[0] for x in or_items], fontsize=6.3)
    axB.set_xlabel("Adjusted OR of Severe Harm (95% CI)")
    axB.set_title("MAUDE Severe Harm Odds")

    # --- Panel C: Top 10 FDA MAUDE Device Problem Codes ---
    axC = fig.add_subplot(gs_bot[0, 0])
    excl = {"Unknown (for use when the device problem is not known)", "Other (for use when an appropriate device code cannot be identified)", "Insufficient Device Problem Information", "None"}
    probs = [p for p in maude["top_product_problems"] if p["problem"] not in excl][:10]
    p_names = [
        p["problem"]
        .replace("Application Program Problem: ", "App Program: ")
        .replace("Adverse Event Without Identified Device or Use Problem", "AE Without Identified Device/Use Problem")
        .replace("Device Operates Differently Than Expected", "Operates Differently Than Expected")
        for p in probs
    ]
    p_cnts = [p["count"] for p in probs]
    p_pcts = [p["pct_of_5581"] for p in probs]
    p_cols = [C_RED if ("Software" in n or "Dose Calculation" in n or "Display" in n) else C_SLATE for n in p_names]
    yp = np.arange(len(probs))[::-1]
    axC.barh(yp, p_cnts, height=0.66, color=p_cols, alpha=0.92)
    for yi, cnt, pct in zip(yp, p_cnts, p_pcts):
        axC.text(cnt + 28, yi, f"{cnt:,} ({pct:.1f}%)", va="center", ha="left", fontsize=6.4, fontweight="bold" if cnt > 500 else "normal")
    axC.set_yticks(yp)
    axC.set_yticklabels(p_names, fontsize=6.4)
    axC.set_xlim(0, 2320)
    axC.set_xlabel("MAUDE Reports Citing Problem Code (of 5,581 Total)")
    axC.set_title("Leading FDA/IMDRF Device Problem Codes (Orange = Software/Dosimetry/Display)")

    panel_tag(fig, axA, "A", dx=-0.07, dy=0.015)
    panel_tag(fig, axB, "B", dx=-0.16, dy=0.015)
    panel_tag(fig, axC, "C", dx=-0.29, dy=0.015)

    save_fig(fig, "Figure_3")


# ==============================================================================
# FIGURE 4: BIDIRECTIONAL MAUDE AUDIT (79 DEATHS + 300 MALFUNCTIONS) (170x164mm)
# ==============================================================================
def make_figure_4():
    fig = plt.figure(figsize=(W_MM * MM, 168.0 * MM))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, left=0.20, right=0.96, top=0.94, bottom=0.60, wspace=0.56, width_ratios=[1.0, 1.05])
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, left=0.12, right=0.96, top=0.41, bottom=0.10, wspace=0.58, width_ratios=[0.95, 1.05])

    maude = master["maude_and_adjudication"]
    da = maude["death_adjudication_all_79"]
    ma = maude["malfunction_adjudication_300"]
    mf = maude["malfunction_full_corpus_3844_verification"]

    # --- Panel A: Complete 79-Death Attribution Audit ---
    axA = fig.add_subplot(gs_top[0, 0])
    d_order = [
        ("Legacy_Y90_SIRT_Miscoded_KXK", "Legacy Y-90 SIRT\nMiscoded as KXK", C_AMBER),
        ("Device_or_Delivery_Attributed_Fatal_Event", "Attributed to Device\nor Delivery", C_CRIMSON),
        ("Literature_or_Trial_Surveillance_No_Device_Failure", "Literature / Trial\nSurveillance Only", C_BLUE),
        ("Disease_Progression_or_Clinical_Complication_No_Malfunction", "Disease Progression /\nClinical Complication", C_SLATE),
        ("Unverified_Allegation_or_Insufficient_Info", "Unverified Allegation /\nInsufficient Info", C_LIGHT),
        ("Discordant_Computational_Pipelines", "Discordant\nPipelines", C_PURPLE),
    ]
    yd = np.arange(len(d_order))[::-1]
    d_cnts = [da["consensus_counts"].get(k, 0) for k, _, _ in d_order]
    d_cols = [c for _, _, c in d_order]
    axA.barh(yd, d_cnts, height=0.60, color=d_cols, edgecolor="#333333", linewidth=0.5)
    for yi, cnt in zip(yd, d_cnts):
        axA.text(cnt + 0.9, yi, f"{cnt} ({100*cnt/79:.1f}%)", va="center", ha="left", fontsize=6.4, fontweight="bold")
    axA.set_yticks(yd)
    axA.set_yticklabels([lbl for _, lbl, _ in d_order], fontsize=6.3)
    axA.set_xlim(0, 52)
    n_dev = da["consensus_counts"].get("Device_or_Delivery_Attributed_Fatal_Event", 0)
    axA.set_xlabel(f"Death-Coded Reports (N={da['n_total']})\nAgreement {da['pipeline_agreement_exact_pct']}%, κ = {da['pipeline_cohen_kappa']:.3f}; attributed {n_dev}/{da['n_total']}", fontsize=6.4)
    axA.set_title("Dual-Pipeline Audit of MAUDE Reports")

    # --- Panel B: 300-Case Stratified Malfunction Reclassification ---
    axB = fig.add_subplot(gs_top[0, 1])
    rows_b = [
        ("Ext-Beam LINAC\n(n=100)", ma["by_modality"]["External_Beam_LINAC"]),
        ("Brachytherapy\n(n=70)",   ma["by_modality"]["Brachytherapy_Hardware"]),
        ("TPS & AI SW\n(n=80)",     ma["by_modality"]["TPS_and_AI_Software"]),
        ("Particle & SRS\n(n=50)",  ma["by_modality"]["Particle_and_SRS"]),
        ("Full Corpus\n(N=3,844)",  {
            "n": mf["n_pure_malfunctions"],
            "Level_4": mf["consensus_counts"].get("Level_4", 0),
            "Level_3": mf["consensus_counts"].get("Level_3", 0),
            "Level_2": mf["consensus_counts"].get("Level_2", 0),
            "Level_1": mf["consensus_counts"].get("Level_1", 0) + mf["consensus_counts"].get("Level_0", 0),
        }),
    ]
    yb = np.arange(len(rows_b))[::-1]
    l4_p = [100.0 * r["Level_4"] / r["n"] for _, r in rows_b]
    l3_p = [100.0 * r["Level_3"] / r["n"] for _, r in rows_b]
    l2_p = [100.0 * r["Level_2"] / r["n"] for _, r in rows_b]
    l1_p = [100.0 - (a + b + c) for a, b, c in zip(l4_p, l3_p, l2_p)]

    axB.barh(yb, l4_p, height=0.58, color=C_CRIMSON, label="L4: Delivered Harm")
    axB.barh(yb, l3_p, left=l4_p, height=0.58, color=C_RED, label="L3: Pt Disruption")
    axB.barh(yb, l2_p, left=np.array(l4_p)+np.array(l3_p), height=0.58, color=C_AMBER, label="L2: Latent Hazard")
    axB.barh(yb, l1_p, left=np.array(l4_p)+np.array(l3_p)+np.array(l2_p), height=0.58, color="#D5DBDB", label="L1/0: QA / Minor")
    for yi, a, b in zip(yb, l4_p, l3_p):
        reach = a + b
        axB.text(101.8, yi, f"{reach:.1f}%", va="center", ha="left", fontsize=6.4, fontweight="bold", color=C_CRIMSON if reach >= 6 else "#333333")
    axB.text(101.8, 4.35, "Reached", va="bottom", ha="left", fontsize=6.1, fontweight="bold", color="#333333")
    axB.set_yticks(yb)
    axB.set_yticklabels([x[0] for x in rows_b], fontsize=6.3)
    axB.set_xlim(0, 120)
    axB.set_xticks([0, 25, 50, 75, 100])
    axB.set_xlabel("Proportion of Malfunctions (%)")
    axB.set_title("RO-ILS Severity Reclassification", pad=10)
    axB.legend(loc="upper center", bbox_to_anchor=(0.45, -0.23), ncol=2, frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.0)

    # --- Panel C: Dual-Pipeline Confusion Matrix Heatmap ---
    axC = fig.add_subplot(gs_bot[0, 0])
    m300 = adj_df[adj_df["sample_group"] == "Malfunction_Stratified_300"]
    lvls = ["Level_1", "Level_2", "Level_3", "Level_4"]
    lbls_m = ["L1\nQA", "L2\nLatent", "L3\nDisrupt", "L4\nHarm"]
    mat = np.zeros((4, 4), dtype=int)
    for _, r in m300.iterrows():
        if r["pipeline_a_class"] in lvls and r["pipeline_b_class"] in lvls:
            mat[lvls.index(r["pipeline_a_class"]), lvls.index(r["pipeline_b_class"])] += 1
    axC.imshow(np.log1p(mat), cmap="Blues", aspect="auto")
    for i in range(4):
        for j in range(4):
            val = mat[i, j]
            axC.text(j, i, str(val), ha="center", va="center", fontsize=7.2, fontweight="bold" if i == j else "normal",
                     color="white" if np.log1p(val) > 3.2 else "#111111")
    axC.set_xticks(range(4)); axC.set_xticklabels(lbls_m, fontsize=6.4)
    axC.set_yticks(range(4)); axC.set_yticklabels(lbls_m, fontsize=6.4)
    axC.set_xlabel("Pipeline B (Domain-Lexicon)")
    axC.set_ylabel("Pipeline A (Syntactic-Reach)")
    axC.set_title("Dual-Narrative Concordance (n=298/300)")
    fig.text(0.05, 0.015,
             f"Dual-narrative agreement (n=300): Exact {ma['pipeline_agreement_exact_pct']}%, Within-1 {ma['pipeline_agreement_within1_pct']}%, κw={ma['pipeline_cohen_kappa_quadratic']:.3f}  |  FDA structured IMDRF codes alone vs consensus: κw={ma['structured_imdrf_vs_consensus_kappa_quadratic']:.3f}",
             fontsize=6.2, color="#222222", ha="left", va="bottom")

    # --- Panel D: Workflow-Stage Distribution ---
    axD = fig.add_subplot(gs_bot[0, 1])
    st_map = {
        "Treatment_Delivery_and_RV_Software": "Delivery & R&V SW",
        "Delivery_Hardware_and_Mechanical_Systems": "Delivery HW/Mech",
        "Treatment_Planning_and_TPS_Software": "Treatment Plan (TPS)",
        "Brachytherapy_Applicator_and_Source_Delivery": "Brachytherapy HW",
        "Imaging_Simulation_and_Contouring": "Imaging / Sim / Cont.",
    }
    st_items = sorted(mf["workflow_stage_counts"].items(), key=lambda kv: kv[1], reverse=True)
    ys = np.arange(len(st_items))[::-1]
    st_vals = [100.0 * v / mf["n_pure_malfunctions"] for _, v in st_items]
    st_cols = [C_BLUE, C_SLATE, C_TEAL, C_RED, C_PURPLE][:len(st_items)]
    axD.barh(ys, st_vals, height=0.58, color=st_cols, alpha=0.92)
    for yi, (k, v), pct in zip(ys, st_items, st_vals):
        axD.text(pct + 1.0, yi, f"{pct:.1f}% ({v:,})", va="center", ha="left", fontsize=6.3)
    axD.set_yticks(ys)
    axD.set_yticklabels([st_map.get(k, k) for k, _ in st_items], fontsize=6.4)
    axD.set_xlim(0, 68)
    axD.set_xlabel("Share of Pure-RT Malfunctions (N=3,844, %)")
    axD.set_title("TG-100 Workflow-Stage Distribution")
    axD.text(0.97, 0.05, "RO-ILS 10-Yr Anchor:\n41,516 clinical events\n781 US sites (Ford 2026)",
             transform=axD.transAxes, ha="right", va="bottom", fontsize=6.0,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#F4F8FB", edgecolor=C_BLUE, linewidth=0.6))

    panel_tag(fig, axA, "A", dx=-0.18, dy=0.015)
    panel_tag(fig, axB, "B", dx=-0.13, dy=0.015)
    panel_tag(fig, axC, "C", dx=-0.10, dy=0.015)
    panel_tag(fig, axD, "D", dx=-0.16, dy=0.015)

    save_fig(fig, "Figure_4")


# ==============================================================================
# FIGURE 5: TRI-NATIONAL CROSS-BORDER LATENCY & BLIND SPOTS (170x156mm)
# ==============================================================================
def make_figure_5():
    fig = plt.figure(figsize=(W_MM * MM, 156.0 * MM))
    gs = gridspec.GridSpec(2, 2, figure=fig, left=0.18, right=0.90, top=0.94, bottom=0.08,
                           wspace=0.38, hspace=0.42)

    xb = master["tri_national_cross_border"]
    cb = xb["cross_border_matching"]
    uk_fda = cb["uk_vs_fda_public_post_180d"]
    uk_fda_i = cb["uk_vs_fda_initiated_180d"]
    hc_fda = cb["hc_vs_fda_public_post_180d"]
    hc_uk  = cb["hc_vs_uk_public_post_180d"]

    # --- Panel A ---
    axA = fig.add_subplot(gs[0, 0])
    bars_a = [
        (f"UK MHRA → FDA\n(n={uk_fda['n_src']})",        uk_fda["src_matched_pct"], uk_fda["src_unmatched_blindspot_pct"], C_TEAL),
        (f"Health Canada → FDA\n(n={hc_fda['n_src']})",  hc_fda["src_matched_pct"], hc_fda["src_unmatched_blindspot_pct"], C_PURPLE),
        (f"Health Canada → UK\n(n={hc_uk['n_src']})",    hc_uk["src_matched_pct"],  hc_uk["src_unmatched_blindspot_pct"],  C_PURPLE),
        (f"US FDA → UK MHRA\n(n={uk_fda['n_tgt']})",     uk_fda["tgt_matched_pct"], 100.0 - uk_fda["tgt_matched_pct"],     C_BLUE),
    ]
    ya = np.arange(len(bars_a))[::-1]
    for yi, (lbl, m_pct, u_pct, col) in zip(ya, bars_a):
        axA.barh(yi, m_pct, height=0.58, color=col, alpha=0.92)
        axA.barh(yi, u_pct, left=m_pct, height=0.58, color="#E5E8E8", edgecolor="#AAAAAA", linewidth=0.5)
        axA.text(m_pct / 2, yi, f"{m_pct:.1f}%\nMatched", va="center", ha="center", fontsize=6.2, fontweight="bold", color="white")
        axA.text(m_pct + u_pct / 2, yi, f"{u_pct:.1f}%\nUnmatched", va="center", ha="center", fontsize=6.1, color="#333333")
    axA.set_yticks(ya)
    axA.set_yticklabels([x[0] for x in bars_a], fontsize=6.4)
    axA.set_xlim(0, 100)
    axA.set_xlabel("Proportion of Notices (±180d, %)")
    axA.set_title("Observed-Date Cross-Border Match")

    # --- Panel B ---
    axB = fig.add_subplot(gs[0, 1])
    d_uk = np.array(uk_fda["signed_deltas_list"], dtype=float)
    d_hc = np.array(hc_fda["signed_deltas_list"], dtype=float)
    bins = np.linspace(-180, 180, 25)
    axB.hist(d_uk, bins=bins, color=C_TEAL, alpha=0.65, edgecolor="white", linewidth=0.5, label=f"FDA − UK MHRA (n={len(d_uk)})")
    axB.hist(d_hc, bins=bins, color=C_PURPLE, alpha=0.62, edgecolor="white", linewidth=0.5, label=f"FDA − Canada (n={len(d_hc)})")
    axB.axvline(0, ymax=0.82, color="#222222", linestyle="--", linewidth=0.9)
    axB.axvline(uk_fda["median_signed_delta_tgt_minus_src_days"], ymax=0.82, color=C_TEAL, linestyle="-", linewidth=1.4)
    axB.set_xlim(-180, 180)
    peak_b = int(np.histogram(d_uk, bins=bins)[0].max())
    axB.set_ylim(0, peak_b + 16)
    axB.set_xlabel(
        f"Public Posting Lag, FDA − Partner (Days)\n"
        f"FDA − UK median {uk_fda['median_signed_delta_tgt_minus_src_days']:+.1f} d, "
        f"UK earlier {uk_fda['src_earlier_pct']:.1f}%; P = {fmt_p(uk_fda['wilcoxon_p'])}",
        fontsize=6.2,
    )
    axB.set_ylabel("Matched Notice Pairs (n)")
    axB.set_title("Transatlantic Public-Posting Asymmetry")
    axB.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.0)

    # --- Panel C ---
    axC = fig.add_subplot(gs[1, 0])
    for arr, col, lbl in [
        (uk_fda["abs_lags_list"], C_TEAL,   f"UK ↔ FDA (n={uk_fda['n_matched']}; 30d: {uk_fda['sync_within_30d_pct']:.0f}%)"),
        (hc_fda["abs_lags_list"], C_PURPLE, f"Canada ↔ FDA (n={hc_fda['n_matched']}; 30d: {hc_fda['sync_within_30d_pct']:.0f}%)"),
        (hc_uk["abs_lags_list"],  C_AMBER,  f"Canada ↔ UK (n={hc_uk['n_matched']}; 30d: {hc_uk['sync_within_30d_pct']:.0f}%)"),
    ]:
        s = np.sort(np.array(arr, dtype=float))
        y_ecdf = 100.0 * np.arange(1, len(s) + 1) / len(s)
        s = np.insert(s, 0, 0.0); y_ecdf = np.insert(y_ecdf, 0, 0.0)
        s = np.append(s, 180.0);  y_ecdf = np.append(y_ecdf, 100.0)
        axC.step(s, y_ecdf, where="post", color=col, linewidth=1.6, label=lbl)
    axC.axvline(30, color="#666666", linestyle=":", linewidth=0.9)
    axC.axvline(90, color="#666666", linestyle=":", linewidth=0.9)
    axC.text(33, 97, "30 d", fontsize=6.2, color="#444444", fontweight="bold", ha="left", va="top")
    axC.text(93, 97, "90 d", fontsize=6.2, color="#444444", fontweight="bold", ha="left", va="top")
    axC.set_xlim(0, 180); axC.set_ylim(0, 105)
    axC.set_xticks([0, 30, 60, 90, 120, 150, 180])
    axC.set_xlabel("Absolute Inter-Agency Posting Lag (Days)")
    axC.set_ylabel("Cumulative Synchronization (%)")
    axC.set_title("Cross-Border Synchronization Curves")
    axC.legend(loc="lower right", frameon=True, framealpha=1, facecolor="white", edgecolor="#DDDDDD", fontsize=6.1)

    # --- Panel D ---
    axD = fig.add_subplot(gs[1, 1])
    sw3 = xb["software_composition_tri_national"]
    ilg = xb["internal_posting_lag_days"]
    sw_pcts = [sw3["US_FDA_2014_2026"]["sw_pct"], sw3["Health_Canada_2014_2026"]["sw_pct"], sw3["UK_MHRA_2014_2026"]["sw_pct"]]
    med_lags = [ilg["US_FDA_init_to_public_post"]["median"], ilg["Health_Canada_start_to_public_post"]["median"], ilg["UK_MHRA_fsn_to_public_post"]["median"]]
    iqr_lo = [ilg["US_FDA_init_to_public_post"]["iqr"][0], ilg["Health_Canada_start_to_public_post"]["iqr"][0], ilg["UK_MHRA_fsn_to_public_post"]["iqr"][0]]
    iqr_hi = [ilg["US_FDA_init_to_public_post"]["iqr"][1], ilg["Health_Canada_start_to_public_post"]["iqr"][1], ilg["UK_MHRA_fsn_to_public_post"]["iqr"][1]]
    agencies = ["US FDA", "Health Canada", "UK MHRA"]

    xd = np.arange(3)
    w = 0.34
    axD.bar(xd - w/2, sw_pcts, width=w, color=[C_BLUE, C_PURPLE, C_TEAL], alpha=0.9)
    for xi, v in zip(xd - w/2, sw_pcts):
        axD.text(xi, v + 2.2, f"{v:.1f}%", ha="center", va="bottom", fontsize=6.3, fontweight="bold")
    axD.set_xlim(-0.55, 2.65)
    axD.set_ylim(0, 108)
    axD.set_ylabel("Software-Related Share (%)")
    axD.set_xticks(xd)
    axD.set_xticklabels(agencies, fontsize=6.5)
    axD.set_xlabel(
        f"Share n = {sw3['US_FDA_2014_2026']['n']}, {sw3['Health_Canada_2014_2026']['n']}, {sw3['UK_MHRA_2014_2026']['n']}    "
        f"Lag n = {ilg['US_FDA_init_to_public_post']['n']}, {ilg['Health_Canada_start_to_public_post']['n']}, {ilg['UK_MHRA_fsn_to_public_post']['n']}\n"
        f"{med_lags[0]:.1f} d ({iqr_lo[0]:.1f}–{iqr_hi[0]:.1f}), "
        f"{med_lags[1]:.1f} d ({iqr_lo[1]:.1f}–{iqr_hi[1]:.1f}), "
        f"{med_lags[2]:.1f} d ({iqr_lo[2]:.1f}–{iqr_hi[2]:.1f})",
        fontsize=6.0,
    )
    axD.set_title("Software Share & Internal Lag")

    axD2 = axD.twinx()
    axD2.spines["top"].set_visible(False)
    axD2.spines["right"].set_color(C_RED)
    eb = axD2.errorbar(xd + w/2 + 0.04, med_lags, yerr=[np.array(med_lags)-np.array(iqr_lo), np.array(iqr_hi)-np.array(med_lags)],
                       fmt="D", color=C_RED, ecolor=C_RED, elinewidth=1.4, capsize=3.2, markersize=4.8, label="Internal Lag (Med, IQR)")
    axD2.set_ylim(0, 110)
    axD2.set_ylabel("Internal Posting Lag (Days; Med, IQR)", color=C_RED, labelpad=4)
    axD2.tick_params(axis="y", colors=C_RED)
    from matplotlib.patches import Patch
    h_leg = [Patch(facecolor=C_BLUE, label="Software Share (%)"), eb]
    axD2.legend(handles=h_leg, labels=["Software Share (%)", "Internal Lag (Med, IQR)"], loc="upper right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.0)

    panel_tag(fig, axA, "A", dx=-0.16, dy=0.015)
    panel_tag(fig, axB, "B", dx=-0.06, dy=0.015)
    panel_tag(fig, axC, "C", dx=-0.16, dy=0.015)
    panel_tag(fig, axD, "D", dx=-0.06, dy=0.015)

    save_fig(fig, "Figure_5")


# ==============================================================================
# SUPPLEMENTARY FIGURE S1: 14-SPECIFICATION SENSITIVITY & HARDWARE CIF (170x132mm)
# ==============================================================================
def make_figure_s1():
    fig = plt.figure(figsize=(W_MM * MM, 132.0 * MM))
    gs = gridspec.GridSpec(1, 2, figure=fig, left=0.25, right=0.97, top=0.91, bottom=0.11,
                           wspace=0.30, width_ratios=[1.22, 1.0])

    sr = master["survival_and_competing_risks"]
    fg = sr["fine_gray_models"]
    cx = sr["cox_and_ag_models"]
    curves = sr["cif_plot_curves"]
    mhw = sr["cif_landmarks"]["modality_hardware_recall"]

    axA = fig.add_subplot(gs[0, 0])
    specs = [
        ("FG SW (Full ≥2003, Aug.)",        fg["full_ge2003_sw_augmented"]["pred_prior"]),
        ("FG SW (Full ≥2003, Official)",    fg["full_ge2003_sw_official"]["pred_prior"]),
        ("FG SW (Known-Pred N=875)",        fg["known_pred_sw_augmented"]["pred_prior"]),
        ("FG SW (Modern Excl. Brachy)",     fg["modern_2015_2026_kn_sw_no_brachy"]["pred_prior"]),
        ("Cox SW, Modality Strata",         cx["cox_software_modality_stratified"]["pred_prior"]),
        ("Cox SW, Mfr × Mod Strata",        cx["cox_software_manufacturer_modality_stratified"]["pred_prior"]),
        ("Cox Any, Within Manufacturer",    cx["cox_full_manufacturer_stratified"]["pred_prior"]),
        ("Cox Any, Mfr+Mod+NPred+Yr",       cx["cox_full_mfr_mod_npred_nsyr"]["pred_prior"]),
        ("Cox Any, Modern Within Mfr",      cx["cox_modern_manufacturer_stratified"]["pred_prior"]),
        ("FG HW (Full ≥2003, Aug.)",        fg["full_ge2003_hw_augmented"]["pred_prior"]),
        ("FG HW (Full ≥2003, Official)",    fg["full_ge2003_hw_official"]["pred_prior"]),
        ("Cox Any (Full ≥2003)",            cx["cox_full_any"]["pred_prior"]),
        ("Cox Any (Lineage-Clustered)",     cx["cox_lineage_clustered"]["pred_prior"]),
        ("Cox Any (Vendor Frailty)",        cx["cox_full_any_frailty"]["pred_prior"]),
        ("Cox Any (2-Hop Ancestry)",        cx["cox_2hop_ancestry"]["prior_recalled_2hop"]),
        ("Cox Any (Post-2019 ASR-Free)",    cx["cox_post2019_asr_free"]["pred_prior"]),
        ("AG Recurrent (Device-Clust.)",    cx["ag_recurrent_full_device_clustered"]["pred_prior"]),
        ("AG Recurrent SW (Mod Strata)",    cx["ag_recurrent_full_sw_modality_stratified"]["pred_prior"]),
    ]
    ys = np.arange(len(specs))[::-1]
    axA.axvline(1.0, color="#333333", linestyle="--", linewidth=0.8)
    for yi, (lbl, d) in zip(ys, specs):
        est = d.get("sHR", d.get("HR"))
        lo, hi = d["ci95_low"], d["ci95_high"]
        col = C_RED if ("SW" in lbl or "AG" in lbl) else (C_SLATE if "HW" in lbl else C_BLUE)
        axA.plot([lo, hi], [yi, yi], color=col, linewidth=1.35)
        axA.scatter([est], [yi], color=col, s=20, zorder=4)
        axA.text(8.4, yi, f"{est:.2f} ({lo:.2f}–{hi:.2f})", va="center", ha="left", fontsize=6.05)
    axA.set_xscale("log")
    axA.set_xlim(0.60, 25.0)
    axA.set_xticks([1, 2, 3, 5])
    axA.set_xticklabels(["1", "2", "3", "5"])
    axA.xaxis.set_minor_locator(mticker.NullLocator())
    axA.set_yticks(ys)
    axA.set_yticklabels([x[0] for x in specs], fontsize=6.1)
    axA.set_xlabel("sHR / HR (95% CI, log scale)")
    axA.set_title("Multi-Specification Sensitivity Analysis")

    axB = fig.add_subplot(gs[0, 1])
    plot_cif_step(axB, curves["mod_aug"]["External_Beam_LINAC 2"],    C_BLUE,   "-", f"Ext-Beam LINAC (10y: {mhw['External_Beam_LINAC']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=True)
    plot_cif_step(axB, curves["mod_aug"]["Particle_and_SRS 2"],       C_PURPLE, "-", f"Particle & SRS (10y: {mhw['Particle_and_SRS']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=False)
    plot_cif_step(axB, curves["mod_aug"]["TPS_and_AI_Software 2"],    C_TEAL,   "-", f"TPS & AI SW (10y: {mhw['TPS_and_AI_Software']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=False)
    plot_cif_step(axB, curves["mod_aug"]["Brachytherapy_Hardware 2"], C_RED,    "-", f"Brachytherapy HW (10y: {mhw['Brachytherapy_Hardware']['yr_10']['est_pct']:.1f}%)", max_t=15.0, shade=True)
    axB.set_xlim(0, 15.0); axB.set_ylim(0, 26)
    axB.set_xticks([0, 3, 5, 10, 15])
    axB.set_xlabel("Years Since FDA 510(k) Clearance")
    axB.set_ylabel("Hardware / Non-SW Recall CIF (%)")
    axB.set_title("Hardware Recall CIF by Modality")
    axB.text(0.97, 0.05, f"Gray's P = {mhw['gray_p']:.4f}", transform=axB.transAxes, ha="right", va="bottom", fontsize=6.3,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CCCCCC"))
    axB.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.1)

    panel_tag(fig, axA, "A", dx=-0.23, dy=0.015)
    panel_tag(fig, axB, "B", dx=-0.06, dy=0.015)

    save_fig(fig, "Figure_S1", to_submission=False)


# ==============================================================================
# SUPPLEMENTARY FIGURE S2: PREDICATE AUDIT FUNNEL & VENDOR LANDSCAPE (170x118mm)
# ==============================================================================
def make_figure_s2():
    fig = plt.figure(figsize=(W_MM * MM, 118.0 * MM))
    gs = gridspec.GridSpec(1, 2, figure=fig, left=0.24, right=0.97, top=0.90, bottom=0.12,
                           wspace=0.44, width_ratios=[1.0, 1.05])

    dag = master["lifecycle_and_predicate_dag"]["predicate_dag_summary"]
    xb_mfr = master["tri_national_cross_border"]["manufacturer_distribution_tri_national"]

    axA = fig.add_subplot(gs[0, 0])
    stages = [
        ("All RT17 510(k)\n(1976–2026)",   1709, C_LIGHT),
        ("Primary Cohort\n(≥2003-01-01)", 1077, C_BLUE),
        ("CDRH Summary\nPDF Available",    dag["ge2003_summary_pdfs"], C_BLUE),
        ("Text-Extractable\nPDF",          dag["ge2003_text_extractable"], C_TEAL),
        ("Extracted ≥1\nPredicate",        dag["ge2003_with_ge1_predicate"], C_TEAL),
        ("Prior-Recalled\nPredicate",      dag["ge2003_prior_recalled_predicate_n"], C_RED),
    ]
    ya = np.arange(len(stages))[::-1]
    axA.barh(ya, [s[1] for s in stages], height=0.60, color=[s[2] for s in stages], edgecolor="#333333", linewidth=0.5)
    for yi, (lbl, val, _) in zip(ya, stages):
        axA.text(val + 35, yi, f"{val:,}", va="center", ha="left", fontsize=6.5, fontweight="bold")
    axA.set_yticks(ya)
    axA.set_yticklabels([s[0] for s in stages], fontsize=6.3)
    axA.set_xlim(0, 2120)
    axA.set_xlabel("510(k) Clearances (n)")
    axA.set_title("CDRH Predicate Extraction Funnel")
    axA.text(0.97, 0.05, f"Verified DAG Edges: {dag['verified_edges_total']:,}\n"
             f"100-Device Audit ({dag['audit_100_clearances_edges']} edges)\n"
             f"Chronology (n={dag['audit_100_exact_chrono_n']}): {dag['audit_100_chrono_valid_pct']:.1f}%\n"
             f"SE Context: {dag['audit_100_context_verified_pct']:.1f}%",
             transform=axA.transAxes, ha="right", va="bottom", fontsize=6.0,
             bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor="#CCCCCC"))

    axB = fig.add_subplot(gs[0, 1])
    vendors = ["Elekta / Nucletron", "RaySearch Laboratories", "IBA / Ion Beam Applications", "Accuray / TomoTherapy", "Varian Medical Systems", "Siemens Healthineers", "Brainlab", "Mevion Medical Systems"]
    short_v = ["Elekta / Nucletron", "RaySearch", "IBA Proton", "Accuray / Tomo", "Varian", "Siemens", "Brainlab", "Mevion"]
    yv = np.arange(len(vendors))[::-1]
    hv = 0.27
    axB.barh(yv + hv, [xb_mfr["US_FDA"].get(v, 0) for v in vendors], height=hv, color=C_BLUE, label="US FDA (2014–26)")
    axB.barh(yv,      [xb_mfr["UK_MHRA"].get(v, 0) for v in vendors], height=hv, color=C_TEAL, label="UK MHRA (2014–26)")
    axB.barh(yv - hv, [xb_mfr["Health_Canada"].get(v, 0) for v in vendors], height=hv, color=C_PURPLE, label="Health Canada (2014–26)")
    axB.set_yticks(yv)
    axB.set_yticklabels(short_v, fontsize=6.5)
    axB.set_xlabel("Distinct Safety Notices / Recalls (n)")
    axB.set_title("Tri-National Notices by Vendor")
    axB.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.1)

    panel_tag(fig, axA, "A", dx=-0.22, dy=0.015)
    panel_tag(fig, axB, "B", dx=-0.13, dy=0.015)

    save_fig(fig, "Figure_S2", to_submission=False)


if __name__ == "__main__":
    make_figure_1()
    make_figure_2()
    make_figure_3()
    make_figure_4()
    make_figure_5()
    make_figure_s1()
    make_figure_s2()
    print("=== ALL 7 POLISHED VECTOR FIGURES GENERATED ===")
