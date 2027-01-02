#!/usr/bin/env Rscript
# Stage 1C: Independent R 4.5.3 Survival, 3-Cause Competing-Risk,
# Dual Visibility Clock, MAUDE Logistic, & Cross-Border Verification Engine)
# CRITICAL RULE: Write full IEEE-754 double precision via jsonlite::write_json(..., digits = NA)!
# ZERO pre-rounding inside R; all display rounding is done downstream via Python Decimal ROUND_HALF_UP.

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(jsonlite)
  library(splines)
  library(coxphf)
  library(sandwich)
  library(lmtest)
})

args_t <- commandArgs(trailingOnly = TRUE)
if (length(args_t) >= 1) {
  art_dir <- args_t[1]
} else {
  args <- commandArgs(trailingOnly = FALSE)
  script_path <- gsub("~\\+~", " ", sub("--file=", "", args[grep("--file=", args)]))
  art_dir <- normalizePath(file.path(dirname(script_path), "..", ".."))
}
res_dir <- file.path(art_dir, "_WORK", "03_results")

surv     <- read.csv(file.path(res_dir, "survival_cohort_ge2003.csv"), stringsAsFactors = FALSE)
ag       <- read.csv(file.path(res_dir, "survival_recurrent_ag.csv"), stringsAsFactors = FALSE)
tvc_init <- read.csv(file.path(res_dir, "survival_tvc_init.csv"), stringsAsFactors = FALSE)
tvc_vis  <- read.csv(file.path(res_dir, "survival_tvc_vis.csv"), stringsAsFactors = FALSE)

# Hard structural assertions on counting-process inputs
stopifnot(all(ag$tstart < ag$tstop))
stopifnot(all(tvc_init$tstart < tvc_init$tstop))
stopifnot(all(tvc_vis$tstart < tvc_vis$tstop))
stopifnot(all(surv$time_yr > 0))

# VanderWeele & Ding E-value (unrounded full precision)
e_value_hr <- function(hr, ci_lo, ci_hi) {
  if (is.na(hr) || is.na(ci_lo) || is.na(ci_hi) || hr <= 0) {
    return(list(point = NA_real_, ci = NA_real_, common_point = NA_real_, common_ci = NA_real_))
  }
  rr <- if (hr >= 1) hr else 1 / hr
  ev_pt <- rr + sqrt(max(0, rr * (rr - 1)))
  if (hr >= 1) {
    ev_ci <- if (ci_lo <= 1) 1.0 else (ci_lo + sqrt(max(0, ci_lo * (ci_lo - 1))))
  } else {
    rr_c <- 1 / ci_hi
    ev_ci <- if (ci_hi >= 1) 1.0 else (rr_c + sqrt(max(0, rr_c * (rr_c - 1))))
  }
  conv_common <- function(h) {
    if (is.na(h) || h <= 0) return(NA_real_)
    h2 <- if (h >= 1) h else 1 / h
    rr_c <- (1 - 0.5^sqrt(h2)) / (1 - 0.5^(1 / sqrt(h2)))
    rr_c + sqrt(max(0, rr_c * (rr_c - 1)))
  }
  ev_cpt <- conv_common(hr)
  ev_cci <- if (hr >= 1) { if (ci_lo <= 1) 1.0 else conv_common(ci_lo) } else { if (ci_hi >= 1) 1.0 else conv_common(ci_hi) }
  list(point = ev_pt, ci = ev_ci, common_point = ev_cpt, common_ci = ev_cci)
}

extract_crr <- function(fit) {
  s <- summary(fit)
  coef_mat <- s$coef
  conv_flag <- isTRUE(fit$converged)
  out <- list(model_converged = conv_flag)
  for (rn in rownames(coef_mat)) {
    b  <- unname(coef_mat[rn, "coef"])
    se <- unname(coef_mat[rn, "se(coef)"])
    hr <- exp(b)
    lo <- exp(b - 1.96 * se)
    hi <- exp(b + 1.96 * se)
    z  <- b / se
    pv <- if (is.finite(z)) 2 * pnorm(-abs(z)) else NA_real_
    ev <- e_value_hr(hr, lo, hi)
    separated <- (!conv_flag) || !is.finite(hr) || !is.finite(se) || se > 5 || hr > 50 || hr < 0.02
    out[[rn]] <- list(
      coef = b, se = se,
      sHR = if (is.finite(hr)) hr else NA_real_,
      ci95_low = if (is.finite(lo)) lo else NA_real_,
      ci95_high = if (is.finite(hi)) hi else NA_real_,
      p_value = if (is.finite(pv) && pv > 0) pv else NA_real_,
      e_value_point = ev$point, e_value_ci = ev$ci,
      e_value_common_point = ev$common_point, e_value_common_ci = ev$common_ci,
      separated = separated
    )
  }
  out
}

extract_cox <- function(fit) {
  s <- summary(fit)
  cm <- s$coefficients
  ci <- s$conf.int
  out <- list()
  for (rn in rownames(ci)) {
    hr <- unname(ci[rn, "exp(coef)"])
    lo <- unname(ci[rn, "lower .95"])
    hi <- unname(ci[rn, "upper .95"])
    b  <- if ("coef" %in% colnames(cm)) unname(cm[rn, "coef"]) else log(hr)
    se_name <- if ("robust se" %in% colnames(cm)) "robust se" else if ("se(coef)" %in% colnames(cm)) "se(coef)" else NA_character_
    se <- if (!is.na(se_name)) unname(cm[rn, se_name]) else NA_real_
    z  <- if (is.finite(se) && se > 0) b / se else NA_real_
    pv <- if (is.finite(z)) 2 * pnorm(-abs(z)) else {
      raw <- if ("Pr(>|z|)" %in% colnames(cm)) unname(cm[rn, "Pr(>|z|)"]) else unname(cm[rn, ncol(cm)])
      if (is.finite(raw) && raw > 0) raw else NA_real_
    }
    ev <- e_value_hr(hr, lo, hi)
    separated <- !is.finite(hr) || hr > 50 || hr < 0.02 || (is.finite(se) && se > 5)
    out[[rn]] <- list(
      coef = b, se = se,
      HR = if (is.finite(hr)) hr else NA_real_,
      ci95_low = if (is.finite(lo)) lo else NA_real_,
      ci95_high = if (is.finite(hi)) hi else NA_real_,
      p_value = pv,
      e_value_point = ev$point, e_value_ci = ev$ci,
      e_value_common_point = ev$common_point, e_value_common_ci = ev$common_ci,
      separated = separated
    )
  }
  out
}

extract_firth <- function(fit) {
  if (inherits(fit, "error") || is.null(fit$coefficients)) {
    return(list(error = if (inherits(fit, "error")) conditionMessage(fit) else "fit failed"))
  }
  out <- list()
  nms <- names(fit$coefficients)
  for (i in seq_along(nms)) {
    b  <- unname(fit$coefficients[i])
    hr <- exp(b)
    lo <- unname(fit$ci.lower[i])
    hi <- unname(fit$ci.upper[i])
    if (is.finite(lo) && is.finite(hi) && lo > hi) { tmp <- lo; lo <- hi; hi <- tmp }
    pv <- unname(fit$prob[i])
    ev <- e_value_hr(hr, lo, hi)
    out[[nms[i]]] <- list(
      coef = b, HR = hr, ci95_low = lo, ci95_high = hi,
      p_value = if (is.finite(pv) && pv > 0) pv else NA_real_,
      e_value_point = ev$point, e_value_ci = ev$ci,
      e_value_common_point = ev$common_point, e_value_common_ci = ev$common_ci,
      separated = !is.finite(hr) || !is.finite(lo) || !is.finite(hi) || lo > hr || hi < hr,
      penalized = TRUE
    )
  }
  out
}

prep_df <- function(d) {
  d$mod_LINAC    <- as.numeric(d$modality == "External_Beam_LINAC")
  d$mod_TPS      <- as.numeric(d$modality == "TPS_and_AI_Software")
  d$mod_Particle <- as.numeric(d$modality == "Particle_and_SRS")
  d$pred_init    <- as.numeric(d$pred_status_init == "Prior_Recalled_Predicate")
  d$pred_unk     <- as.numeric(d$pred_status_init == "Unknown_or_No_Predicate")
  d$pred_vis     <- as.numeric(d$pred_status_vis == "Prior_FDA_Visible_Before_t0")
  d$pred_init_not_vis <- as.numeric(d$pred_status_vis == "Prior_Initiated_NotYetVisible_At_t0")
  if ("pred_status_strict_post" %in% names(d)) {
    d$pred_sp_before  <- as.numeric(d$pred_status_strict_post == "Prior_Posted_Before_t0")
    d$pred_sp_ge_t0   <- as.numeric(d$pred_status_strict_post == "Prior_Initiated_PostedOnOrAfter_t0")
    d$pred_sp_unver   <- as.numeric(d$pred_status_strict_post == "Prior_Initiated_UnverifiedPostingField")
  }
  if ("prior_rec_init_count" %in% names(d)) {
    d$pred_cnt_1  <- as.numeric(d$prior_rec_init_count == 1)
    d$pred_cnt_2p <- as.numeric(d$prior_rec_init_count >= 2)
  }
  if ("prior_rec_vis_count" %in% names(d)) {
    d$pred_vis_cnt_1  <- as.numeric(d$prior_rec_vis_count == 1)
    d$pred_vis_cnt_2p <- as.numeric(d$prior_rec_vis_count >= 2)
  }
  if ("cr_status_official" %in% names(d)) {
    d$ev_sw_off <- as.integer(d$cr_status_official == 1)
    d$ev_hw_off <- as.integer(d$cr_status_official == 2)
    d$ev_ui_off <- as.integer(d$cr_status_official == 3)
  }
  if ("cr_status_augmented" %in% names(d)) {
    d$ev_sw_aug <- as.integer(d$cr_status_augmented == 1)
    d$ev_hw_aug <- as.integer(d$cr_status_augmented == 2)
  }
  d
}

surv <- prep_df(surv)
ag   <- prep_df(ag)
for (nm in c("tvc_init", "tvc_vis")) {
  tmp <- get(nm)
  tmp$mod_LINAC    <- as.numeric(tmp$modality == "External_Beam_LINAC")
  tmp$mod_TPS      <- as.numeric(tmp$modality == "TPS_and_AI_Software")
  tmp$mod_Particle <- as.numeric(tmp$modality == "Particle_and_SRS")
  assign(nm, tmp)
}

surv_known <- surv[surv$n_predicates_exact > 0, ]
surv15 <- surv[surv$era_2015_2026 == 1, ]
surv15_known <- surv15[surv15$n_predicates_exact > 0, ]

# ==============================================================================
# 1. AALEN-JOHANSEN CIF (survival::survfit AND cmprsk::cuminc CROSS-CHECKED!)
# ==============================================================================
get_cif_at <- function(ci_obj, group_key, times = c(3, 5, 10)) {
  res <- list()
  obj <- ci_obj[[group_key]]
  for (t_val in times) {
    if (is.null(obj)) {
      res[[paste0("yr_", t_val)]] <- list(est_pct = NA_real_, se_pct = NA_real_, ci95_low = NA_real_, ci95_high = NA_real_)
      next
    }
    idx <- which(obj$time <= t_val)
    if (length(idx) == 0) {
      est <- 0; se <- 0
    } else {
      k <- max(idx)
      est <- obj$est[k]
      se  <- sqrt(max(0, obj$var[k]))
    }
    res[[paste0("yr_", t_val)]] <- list(
      est_pct = 100 * est,
      se_pct = 100 * se,
      ci95_low = 100 * max(0, est - 1.96 * se),
      ci95_high = 100 * min(1, est + 1.96 * se)
    )
  }
  res
}

# Independent survival::survfit Aalen-Johansen verification against cmprsk::cuminc
get_aj_survfit <- function(df_sub, cr_col, cause_label, times = c(3, 5, 10)) {
  st <- factor(df_sub[[cr_col]], levels = c(0, 1, 2, 3), labels = c("censor", "SW", "HW", "UI"))
  sf <- survfit(Surv(time_yr, st) ~ 1, data = df_sub)
  col_i <- which(sf$states == cause_label)
  out <- list()
  for (tv in times) {
    idx <- which(sf$time <= tv)
    if (length(idx) == 0) {
      est <- 0; se <- 0
    } else {
      k <- max(idx)
      est <- sf$pstate[k, col_i]
      se  <- sf$std.err[k, col_i]
    }
    out[[paste0("yr_", tv)]] <- list(est_pct = 100 * est, se_pct = 100 * se)
  }
  out
}

export_cif_curves <- function(ci_obj) {
  out <- list()
  for (nm in names(ci_obj)) {
    if (nm == "Tests") next
    obj <- ci_obj[[nm]]
    out[[nm]] <- list(
      time = as.numeric(obj$time),
      est  = as.numeric(100 * obj$est),
      se   = as.numeric(100 * sqrt(pmax(0, obj$var)))
    )
  }
  out
}

# Official 3-Cause CIF (PRIMARY: 1=Software, 2=Hardware/Non-SW, 3=Under Investigation)
ci_init_off <- cuminc(surv_known$time_yr, surv_known$cr_status_official, group = surv_known$prior_rec_init)
ci_vis_off  <- cuminc(surv_known$time_yr, surv_known$cr_status_official, group = surv_known$prior_rec_vis)
ci_vis3_off <- cuminc(surv_known$time_yr, surv_known$cr_status_official, group = surv_known$pred_status_vis)
ci_sp_off   <- cuminc(surv_known$time_yr, surv_known$cr_status_official, group = surv_known$pred_status_strict_post)
ci_init_any <- cuminc(surv_known$time_yr, surv_known$event_any, group = surv_known$prior_rec_init)
ci_vis_any  <- cuminc(surv_known$time_yr, surv_known$event_any, group = surv_known$prior_rec_vis)
ci_mod_off  <- cuminc(surv$time_yr, surv$cr_status_official, group = surv$modality)
ci_mod_aug  <- cuminc(surv$time_yr, surv$cr_status_augmented, group = surv$modality)
ci_mod_any  <- cuminc(surv$time_yr, surv$event_any, group = surv$modality)

# Augmented 2-Cause CIF (Sensitivity)
ci_init_aug <- cuminc(surv_known$time_yr, surv_known$cr_status_augmented, group = surv_known$prior_rec_init)
ci_vis_aug  <- cuminc(surv_known$time_yr, surv_known$cr_status_augmented, group = surv_known$prior_rec_vis)

# Modern 2015-2026 CIF
ci15_init_any <- cuminc(surv15_known$time_yr, surv15_known$event_any, group = surv15_known$prior_rec_init)
ci15_init_off <- cuminc(surv15_known$time_yr, surv15_known$cr_status_official, group = surv15_known$prior_rec_init)
ci15_vis_off  <- cuminc(surv15_known$time_yr, surv15_known$cr_status_official, group = surv15_known$prior_rec_vis)

# Cross-verify survfit AJ vs cmprsk cuminc
aj_survfit_check <- list(
  init_clean_sw = get_aj_survfit(surv_known[surv_known$prior_rec_init == 0, ], "cr_status_official", "SW"),
  init_prior_sw = get_aj_survfit(surv_known[surv_known$prior_rec_init == 1, ], "cr_status_official", "SW"),
  vis_clean_sw  = get_aj_survfit(surv_known[surv_known$prior_rec_vis == 0, ], "cr_status_official", "SW"),
  vis_prior_sw  = get_aj_survfit(surv_known[surv_known$prior_rec_vis == 1, ], "cr_status_official", "SW")
)

# Risk-table counts at t = 0, 2, 4, 6, 8, 10 years for plotting
risk_table_at <- function(df_sub, grp_col, times = c(0, 2, 4, 6, 8, 10)) {
  out <- list()
  for (g in sort(unique(df_sub[[grp_col]]))) {
    s <- df_sub[df_sub[[grp_col]] == g, ]
    out[[as.character(g)]] <- sapply(times, function(tv) sum(s$time_yr >= tv))
  }
  out
}

# ==============================================================================
# 2. MULTIVARIABLE FINE-GRAY COMPETING RISKS (cmprsk::crr + survival::finegray)
# ==============================================================================
# Primary covariate vector: modality + era + n_predicates_exact (+ pred_unk in full cohort)
cov_init_full_npred <- as.matrix(surv[, c("pred_init", "pred_unk", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_exact")])
cov_init_full_pars  <- as.matrix(surv[, c("pred_init", "pred_unk", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026")])
cov_vis_full_npred  <- as.matrix(surv[, c("pred_vis", "pred_init_not_vis", "pred_unk", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_exact")])
cov_vis_bin_npred   <- as.matrix(surv[, c("pred_vis", "pred_unk", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_exact")])
cov_sp_full_npred   <- as.matrix(surv[, c("pred_sp_before", "pred_sp_ge_t0", "pred_sp_unver", "pred_unk", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_exact")])

# Official 3-cause (PRIMARY!)
fg_off_sw_init_npred <- crr(surv$time_yr, surv$cr_status_official, cov_init_full_npred, failcode = 1, cencode = 0)
fg_off_hw_init_npred <- crr(surv$time_yr, surv$cr_status_official, cov_init_full_npred, failcode = 2, cencode = 0)
fg_off_sw_init_pars  <- crr(surv$time_yr, surv$cr_status_official, cov_init_full_pars,  failcode = 1, cencode = 0)
fg_off_hw_init_pars  <- crr(surv$time_yr, surv$cr_status_official, cov_init_full_pars,  failcode = 2, cencode = 0)

fg_off_sw_vis3_npred <- crr(surv$time_yr, surv$cr_status_official, cov_vis_full_npred,  failcode = 1, cencode = 0)
fg_off_sw_vis_bin    <- crr(surv$time_yr, surv$cr_status_official, cov_vis_bin_npred,   failcode = 1, cencode = 0)
fg_off_hw_vis_bin    <- crr(surv$time_yr, surv$cr_status_official, cov_vis_bin_npred,   failcode = 2, cencode = 0)
fg_off_sw_sp_npred   <- crr(surv$time_yr, surv$cr_status_official, cov_sp_full_npred,   failcode = 1, cencode = 0)

# Independent survival::finegray + lineage-clustered coxph cross-check for Official 3-Cause Software!
surv$cr_off_fac <- factor(surv$cr_status_official, levels = c(0, 1, 2, 3), labels = c("censor", "SW", "HW", "UI"))
fg_df_init <- finegray(Surv(time_yr, cr_off_fac) ~ ., data = surv, etype = "SW")
fg_surv_sw_init_npred <- coxph(Surv(fgstart, fgstop, fgstatus) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = fg_df_init, weights = fgwt)
fg_surv_sw_vis3_npred <- coxph(Surv(fgstart, fgstop, fgstatus) ~ pred_vis + pred_init_not_vis + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = fg_df_init, weights = fgwt)
fg_surv_sw_vis_bin    <- coxph(Surv(fgstart, fgstop, fgstatus) ~ pred_vis + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = fg_df_init, weights = fgwt)
fg_surv_sw_sp_npred   <- coxph(Surv(fgstart, fgstop, fgstatus) ~ pred_sp_before + pred_sp_ge_t0 + pred_sp_unver + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = fg_df_init, weights = fgwt)

# Augmented 2-cause Fine-Gray (Sensitivity)
fg_aug_sw_init_npred <- crr(surv$time_yr, surv$cr_status_augmented, cov_init_full_npred, failcode = 1, cencode = 0)
fg_aug_hw_init_npred <- crr(surv$time_yr, surv$cr_status_augmented, cov_init_full_npred, failcode = 2, cencode = 0)
fg_aug_sw_init_pars  <- crr(surv$time_yr, surv$cr_status_augmented, cov_init_full_pars,  failcode = 1, cencode = 0)
fg_aug_sw_vis3_npred <- crr(surv$time_yr, surv$cr_status_augmented, cov_vis_full_npred,  failcode = 1, cencode = 0)

# Complete-case exact-date known-predicate cohort (n = 874)
cov_kn_init <- as.matrix(surv_known[, c("pred_init", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_exact")])
cov_kn_vis  <- as.matrix(surv_known[, c("pred_vis", "pred_init_not_vis", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_exact")])
fg_kn_off_sw_init <- crr(surv_known$time_yr, surv_known$cr_status_official, cov_kn_init, failcode = 1, cencode = 0)
fg_kn_off_sw_vis  <- crr(surv_known$time_yr, surv_known$cr_status_official, cov_kn_vis,  failcode = 1, cencode = 0)
fg_kn_aug_sw_init <- crr(surv_known$time_yr, surv_known$cr_status_augmented, cov_kn_init, failcode = 1, cencode = 0)

# Missing-date sensitivity bounds (2 children with unindexed external predicates: K082775, K132908)
# Bound A: Exclude both children with any unindexed predicate edge (N = 1,075)
surv_no_unk <- surv[surv$has_any_unknown_pred == 0, ]
cov_boundA <- as.matrix(surv_no_unk[, c("pred_init", "pred_unk", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_exact")])
fg_boundA_off_sw <- crr(surv_no_unk$time_yr, surv_no_unk$cr_status_official, cov_boundA, failcode = 1, cencode = 0)

# Bound B: Treat sole-unindexed child K132908 as Clean_Predicate (n = 875 known)
surv_b <- surv
surv_b$pred_init_b <- as.numeric(surv_b$sens_status_unk_as_clean == "Prior_Recalled_Predicate")
surv_b$pred_unk_b  <- as.numeric(surv_b$sens_status_unk_as_clean == "Unknown_or_No_Predicate")
cov_boundB <- as.matrix(surv_b[, c("pred_init_b", "pred_unk_b", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_all")])
fg_boundB_off_sw <- crr(surv_b$time_yr, surv_b$cr_status_official, cov_boundB, failcode = 1, cencode = 0)

# Bound C: Adversarial worst case (treat K132908 as Exposed)
surv_c <- surv
surv_c$pred_init_c <- as.numeric(surv_c$sens_status_unk_as_exposed == "Prior_Recalled_Predicate")
surv_c$pred_unk_c  <- as.numeric(surv_c$sens_status_unk_as_exposed == "Unknown_or_No_Predicate")
cov_boundC <- as.matrix(surv_c[, c("pred_init_c", "pred_unk_c", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_all")])
fg_boundC_off_sw <- crr(surv_c$time_yr, surv_c$cr_status_official, cov_boundC, failcode = 1, cencode = 0)

# Dose-Response (0 vs 1 vs >=2 prior-recalled predicates, known-predicate cohort n=874)
cov_dose_init <- as.matrix(surv_known[, c("pred_cnt_1", "pred_cnt_2p", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026", "n_predicates_exact")])
fg_dose_off_sw <- crr(surv_known$time_yr, surv_known$cr_status_official, cov_dose_init, failcode = 1, cencode = 0)
cox_dose_off_sw <- coxph(Surv(time_yr, ev_sw_off) ~ pred_cnt_1 + pred_cnt_2p + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv_known)
cox_dose_any <- coxph(Surv(time_yr, event_any) ~ pred_cnt_1 + pred_cnt_2p + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv_known)

# Modern 2015-2026 Co-Primary Cohort (N=502; Known-Predicate exact-date n=461)
surv15_kn_nb <- surv15_known[surv15_known$modality != "Brachytherapy_Hardware", ]
cov15_kn_nb_init <- as.matrix(surv15_kn_nb[, c("pred_init", "mod_TPS", "mod_Particle", "n_predicates_exact")])
cov15_kn_nb_vis  <- as.matrix(surv15_kn_nb[, c("pred_vis", "pred_init_not_vis", "mod_TPS", "mod_Particle", "n_predicates_exact")])
fg15_off_sw_nb_init <- crr(surv15_kn_nb$time_yr, surv15_kn_nb$cr_status_official, cov15_kn_nb_init, failcode = 1, cencode = 0)
fg15_off_sw_nb_vis  <- crr(surv15_kn_nb$time_yr, surv15_kn_nb$cr_status_official, cov15_kn_nb_vis,  failcode = 1, cencode = 0)
fg15_aug_sw_nb_init <- crr(surv15_kn_nb$time_yr, surv15_kn_nb$cr_status_augmented, cov15_kn_nb_init, failcode = 1, cencode = 0)

cov15_full_hw <- as.matrix(surv15[, c("pred_init", "pred_unk", "mod_LINAC", "mod_TPS", "mod_Particle", "n_predicates_exact")])
fg15_off_hw_full <- crr(surv15$time_yr, surv15$cr_status_official, cov15_full_hw, failcode = 2, cencode = 0)

# ==============================================================================
# 3. CAUSE-SPECIFIC COX (LINEAGE-CLUSTERED PRIMARY + MANUFACTURER STRATIFIED)
# ==============================================================================
# Primary cause-specific Cox: adjusted for modality + era + n_predicates_exact, clustered by lineage_id
cox_off_sw_init_lin <- coxph(Surv(time_yr, ev_sw_off) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv)
cox_off_hw_init_lin <- coxph(Surv(time_yr, ev_hw_off) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv)
cox_off_sw_vis3_lin <- coxph(Surv(time_yr, ev_sw_off) ~ pred_vis + pred_init_not_vis + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv)
cox_off_sw_vis_bin_lin <- coxph(Surv(time_yr, ev_sw_off) ~ pred_vis + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv)
cox_off_sw_sp_lin   <- coxph(Surv(time_yr, ev_sw_off) ~ pred_sp_before + pred_sp_ge_t0 + pred_sp_unver + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv)
cox_aug_sw_init_lin <- coxph(Surv(time_yr, ev_sw_aug) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv)

cox_any_init_lin    <- coxph(Surv(time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv)
cox_any_vis3_lin    <- coxph(Surv(time_yr, event_any) ~ pred_vis + pred_init_not_vis + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv)
cox_any_init_vendor_cl <- coxph(Surv(time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(manufacturer), data = surv)

# Modality-stratified & Manufacturer-stratified sensitivity / confounding models
cox_off_sw_mod_strata     <- coxph(Surv(time_yr, ev_sw_off) ~ pred_init + pred_unk + era_2015_2026 + n_predicates_exact + strata(modality) + cluster(lineage_id), data = surv)
cox_off_sw_vis_mod_strata <- coxph(Surv(time_yr, ev_sw_off) ~ pred_vis + pred_init_not_vis + pred_unk + era_2015_2026 + n_predicates_exact + strata(modality) + cluster(lineage_id), data = surv)
cox_off_sw_mfr_mod_strata <- coxph(Surv(time_yr, ev_sw_off) ~ pred_init + pred_unk + era_2015_2026 + n_predicates_exact + strata(manufacturer, modality), data = surv)
cox_off_sw_vis_mfr_mod    <- coxph(Surv(time_yr, ev_sw_off) ~ pred_vis + pred_init_not_vis + pred_unk + era_2015_2026 + n_predicates_exact + strata(manufacturer, modality), data = surv)
cox_aug_sw_mfr_mod_strata <- coxph(Surv(time_yr, ev_sw_aug) ~ pred_init + pred_unk + era_2015_2026 + n_predicates_exact + strata(manufacturer, modality), data = surv)

cox_any_mfr_strata        <- coxph(Surv(time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + strata(manufacturer), data = surv)
cox_any_mfr_nsyr          <- coxph(Surv(time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + n_predicates_exact + ns(decision_year, df = 3) + strata(manufacturer), data = surv)
cox_any_mfr_frailty       <- coxph(Surv(time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + frailty(manufacturer), data = surv)

# Modern 2015-2026 Cox & Firth
cox15_any_lin       <- coxph(Surv(time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + n_predicates_exact + cluster(lineage_id), data = surv15)
cox15_any_mfr       <- coxph(Surv(time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + n_predicates_exact + strata(manufacturer), data = surv15)
cox15_off_sw_mod    <- coxph(Surv(time_yr, ev_sw_off) ~ pred_init + n_predicates_exact + strata(modality) + cluster(lineage_id), data = surv15_known)
cox15_off_sw_vis_mod<- coxph(Surv(time_yr, ev_sw_off) ~ pred_vis + pred_init_not_vis + n_predicates_exact + strata(modality) + cluster(lineage_id), data = surv15_known)
cox15_aug_sw_mod    <- coxph(Surv(time_yr, ev_sw_aug) ~ pred_init + n_predicates_exact + strata(modality) + cluster(lineage_id), data = surv15_known)

firth15_off_sw <- tryCatch(
  coxphf(Surv(time_yr, ev_sw_off) ~ pred_init + mod_TPS + mod_Particle + n_predicates_exact, data = surv15_kn_nb, pl = FALSE, maxit = 40, maxstep = 0.5),
  error = function(e) e
)
firth15_aug_sw <- tryCatch(
  coxphf(Surv(time_yr, ev_sw_aug) ~ pred_init + mod_TPS + mod_Particle + n_predicates_exact, data = surv15_kn_nb, pl = FALSE, maxit = 40, maxstep = 0.5),
  error = function(e) e
)

# Modern AI/ML summary flag model (text-extractable n=482)
surv15_txt <- surv15[surv15$text_extractable == 1, ]
cox15_ai <- coxph(Surv(time_yr, event_any) ~ pred_init + mentions_ai_ml + mentions_software + mod_LINAC + mod_TPS + mod_Particle + n_predicates_exact + cluster(lineage_id), data = surv15_txt)

# Schoenfeld PH test & Piecewise Early (0-3 yr) vs Late (>3 yr)
cox_any_uncl <- coxph(Surv(time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact, data = surv)
ph_any <- cox.zph(cox_any_uncl)
cox_sw_uncl  <- coxph(Surv(time_yr, ev_sw_off) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact, data = surv)
ph_sw <- cox.zph(cox_sw_uncl)

surv_split_any <- survSplit(Surv(time_yr, event_any) ~ ., data = surv, cut = c(3.0), episode = "period")
cox_early_any <- coxph(Surv(tstart, time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv_split_any[surv_split_any$period == 1, ])
cox_late_any  <- coxph(Surv(tstart, time_yr, event_any) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv_split_any[surv_split_any$period == 2, ])

surv_split_sw <- survSplit(Surv(time_yr, ev_sw_off) ~ ., data = surv, cut = c(3.0), episode = "period")
cox_early_sw <- coxph(Surv(tstart, time_yr, ev_sw_off) ~ pred_init + pred_unk + era_2015_2026 + n_predicates_exact + strata(modality) + cluster(lineage_id), data = surv_split_sw[surv_split_sw$period == 1, ])
cox_late_sw  <- coxph(Surv(tstart, time_yr, ev_sw_off) ~ pred_init + pred_unk + era_2015_2026 + n_predicates_exact + strata(modality) + cluster(lineage_id), data = surv_split_sw[surv_split_sw$period == 2, ])

# 2-hop ancestry & Post-2019 sensitivity
cox_2hop_any <- coxph(Surv(time_yr, event_any) ~ prior_rec_2hop_init + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv_known)
cox_2hop_sw  <- coxph(Surv(time_yr, ev_sw_off) ~ prior_rec_2hop_init + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = surv_known)
surv19 <- surv[surv$decision_year >= 2019 & surv$n_predicates_exact > 0, ]
cox19_any <- coxph(Surv(time_yr, event_any) ~ pred_init + mod_LINAC + mod_TPS + mod_Particle + n_predicates_exact + cluster(lineage_id), data = surv19)

# ==============================================================================
# 4. TIME-VARYING POST-CLEARANCE PREDICATE RECALL (Surv(tstart, tstop, event))
# ==============================================================================
tvc_init_kn <- tvc_init[tvc_init$n_predicates_exact > 0, ]
tvc_vis_kn  <- tvc_vis[tvc_vis$n_predicates_exact > 0, ]

cox_tvc_init_any <- coxph(Surv(tstart, tstop, event_any) ~ prior_recalled_pred + post_pred_recalled_tvc + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = tvc_init_kn)
cox_tvc_init_sw  <- coxph(Surv(tstart, tstop, event_sw_off) ~ prior_recalled_pred + post_pred_recalled_tvc + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = tvc_init_kn)
cox_tvc_init_hw  <- coxph(Surv(tstart, tstop, event_hw_off) ~ prior_recalled_pred + post_pred_recalled_tvc + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = tvc_init_kn)
cox_tvc_vis_any  <- coxph(Surv(tstart, tstop, event_any) ~ prior_recalled_pred + post_pred_recalled_tvc + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = tvc_vis_kn)
cox_tvc_vis_sw   <- coxph(Surv(tstart, tstop, event_sw_off) ~ prior_recalled_pred + post_pred_recalled_tvc + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = tvc_vis_kn)

# ==============================================================================
# 5. ANDERSEN-GILL RECURRENT RECALLS (SUPPLEMENTARY)
# ==============================================================================
ag_any_lin  <- coxph(Surv(tstart, tstop, event) ~ pred_init + pred_unk + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + n_predicates_exact + cluster(lineage_id), data = ag)
ag_sw_off_mod <- coxph(Surv(tstart, tstop, event_sw_off) ~ pred_init + pred_unk + era_2015_2026 + n_predicates_exact + strata(modality) + cluster(lineage_id), data = ag)
ag_sw_aug_mod <- coxph(Surv(tstart, tstop, event_sw_aug) ~ pred_init + pred_unk + era_2015_2026 + n_predicates_exact + strata(modality) + cluster(lineage_id), data = ag)

# ==============================================================================
# 6. MODALITY-STANDARDIZED 5-YEAR RISK DIFFERENCE (ANY & OFFICIAL SOFTWARE)
# ==============================================================================
grab_cif <- function(ci, nm, tstar = 5) {
  obj <- ci[[nm]]
  if (is.null(obj)) return(0)
  idx <- which(obj$time <= tstar)
  if (!length(idx)) return(0)
  obj$est[max(idx)]
}

std_rd_pp <- function(d, ev_col, grp_col, fail_str = "1", tstar = 5) {
  num <- 0; den <- 0
  for (m in unique(d$modality)) {
    sub <- d[d$modality == m & d$n_predicates_exact > 0, ]
    if (nrow(sub) < 8 || length(unique(sub[[grp_col]])) < 2) next
    if (sum(sub[[ev_col]] > 0) == 0) next
    ci <- tryCatch(cuminc(sub$time_yr, sub[[ev_col]], group = sub[[grp_col]]), error = function(e) NULL)
    if (is.null(ci)) next
    p1 <- grab_cif(ci, paste("1", fail_str), tstar)
    p0 <- grab_cif(ci, paste("0", fail_str), tstar)
    w <- nrow(sub)
    num <- num + w * (p1 - p0)
    den <- den + w
  }
  if (den == 0) return(NA_real_)
  100 * num / den
}

set.seed(20261226)
lineages <- unique(surv$lineage_id)
by_lin <- split(seq_len(nrow(surv)), surv$lineage_id)

boot_std_rd <- function(ev_col, grp_col, fail_str = "1", tstar = 5, B = 500) {
  pt <- std_rd_pp(surv, ev_col, grp_col, fail_str, tstar)
  dev_b <- replicate(B, std_rd_pp(surv[sample.int(nrow(surv), replace = TRUE), ], ev_col, grp_col, fail_str, tstar))
  dev_b <- dev_b[is.finite(dev_b)]
  lin_b <- replicate(B, {
    picked <- sample(lineages, length(lineages), replace = TRUE)
    std_rd_pp(surv[unlist(by_lin[picked], use.names = FALSE), ], ev_col, grp_col, fail_str, tstar)
  })
  lin_b <- lin_b[is.finite(lin_b)]
  list(
    estimate_pp = pt,
    device_ci95_low = unname(as.numeric(quantile(dev_b, 0.025))),
    device_ci95_high = unname(as.numeric(quantile(dev_b, 0.975))),
    lineage_ci95_low = unname(as.numeric(quantile(lin_b, 0.025))),
    lineage_ci95_high = unname(as.numeric(quantile(lin_b, 0.975))),
    n_boot = length(lin_b)
  )
}

std_rd_any_5yr_init <- boot_std_rd("event_any", "prior_rec_init", "1", 5, 500)
std_rd_sw_10yr_init <- boot_std_rd("cr_status_official", "prior_rec_init", "1", 10, 500)
std_rd_sw_5yr_init  <- boot_std_rd("cr_status_official", "prior_rec_init", "1", 5, 500)
std_rd_sw_10yr_vis  <- boot_std_rd("cr_status_official", "prior_rec_vis", "1", 10, 500)

# ==============================================================================
# 6B. INDEPENDENT R 4.5.3 VERIFICATION OF MAUDE LOGISTIC REGRESSION & CROSS-BORDER WILCOXON
# ==============================================================================
extract_glm <- function(fit, cluster_vec = NULL) {
  co <- coef(fit)
  v_mb <- vcov(fit)
  se_mb <- sqrt(diag(v_mb))
  v_cl <- if (!is.null(cluster_vec)) vcovCL(fit, cluster = cluster_vec) else v_mb
  se_cl <- sqrt(diag(v_cl))
  out <- list()
  for (nm in names(co)) {
    b <- unname(co[nm])
    se <- unname(se_mb[nm])
    sec <- unname(se_cl[nm])
    z <- b / se
    zc <- b / sec
    out[[nm]] <- list(
      coef = b, se = se, aOR = exp(b),
      ci95_low = exp(b - 1.96 * se), ci95_high = exp(b + 1.96 * se),
      p_value = 2 * pnorm(-abs(z)),
      cluster_se = sec,
      cluster_ci95_low = exp(b - 1.96 * sec), cluster_ci95_high = exp(b + 1.96 * sec),
      cluster_p_value = 2 * pnorm(-abs(zc))
    )
  }
  out
}

maude_df <- read.csv(file.path(res_dir, "maude_classified.csv"), stringsAsFactors = FALSE)
maude_df$mod_TPS      <- as.numeric(maude_df$modality == "TPS_and_AI_Software")
maude_df$mod_Particle <- as.numeric(maude_df$modality == "Particle_and_SRS")
maude_df$mod_Brachy   <- as.numeric(maude_df$modality == "Brachytherapy_Hardware")

m_pure <- maude_df[maude_df$is_legacy_y90_kxk == 0, ]
m_jaq  <- m_pure[m_pure$product_code %in% c("JAQ", "IYE"), ]
m_jaq$is_JAQ <- as.numeric(m_jaq$product_code == "JAQ")
m_jaq15 <- m_jaq[m_jaq$era_2015_2026 == 1, ]
m_pure15 <- m_pure[m_pure$era_2015_2026 == 1, ]

glm_pure_all <- glm(severe_harm ~ mod_TPS + mod_Particle + mod_Brachy + era_2015_2026 + is_mfr_source, data = m_pure, family = binomial())
glm_off_all  <- glm(severe_harm ~ mod_TPS + mod_Particle + mod_Brachy + era_2015_2026 + is_mfr_source, data = maude_df, family = binomial())
glm_pure_15  <- glm(severe_harm ~ mod_TPS + mod_Particle + mod_Brachy + is_mfr_source, data = m_pure15, family = binomial())
glm_jaq_all  <- glm(severe_harm ~ is_JAQ + era_2015_2026 + is_mfr_source, data = m_jaq, family = binomial())
glm_jaq_15   <- glm(severe_harm ~ is_JAQ + is_mfr_source, data = m_jaq15, family = binomial())

maude_r_verify <- list(
  n_official_classified = nrow(maude_df),
  n_pure_classified = nrow(m_pure),
  pure_all = extract_glm(glm_pure_all, m_pure$manufacturer),
  official_all = extract_glm(glm_off_all, maude_df$manufacturer),
  pure_modern_2015_2026 = extract_glm(glm_pure_15, m_pure15$manufacturer),
  jaq_vs_iye_all = extract_glm(glm_jaq_all, m_jaq$manufacturer),
  jaq_vs_iye_modern = extract_glm(glm_jaq_15, m_jaq15$manufacturer)
)

# Cross-border Wilcoxon verification from tri_national_matched_pairs.csv (if present)
xb_r_verify <- list()
xb_csv <- file.path(res_dir, "tri_national_matched_pairs.csv")
if (file.exists(xb_csv)) {
  xb <- read.csv(xb_csv, stringsAsFactors = FALSE)
  for (pt in unique(xb$pair_type)) {
    sub <- xb[xb$pair_type == pt, ]
    d <- sub$delta_fda_res_minus_a_days
    wt <- wilcox.test(d[d != 0], exact = FALSE, correct = FALSE)
    xb_r_verify[[pt]] <- list(
      n = nrow(sub),
      median = median(d),
      iqr = unname(as.numeric(quantile(d, c(0.25, 0.75)))),
      abs_median = median(abs(d)),
      wilcoxon_p_asymp = unname(wt$p.value)
    )
  }
}

# ==============================================================================
# 7. EXPORT COMPLETE FULL-PRECISION JSON (digits = NA!)
# ==============================================================================
results <- list(
  r_version = R.version.string,
  packages = list(
    survival = as.character(packageVersion("survival")),
    cmprsk = as.character(packageVersion("cmprsk")),
    coxphf = as.character(packageVersion("coxphf")),
    sandwich = as.character(packageVersion("sandwich")),
    jsonlite = as.character(packageVersion("jsonlite"))
  ),
  cohort_counts = list(
    ge2003_total = nrow(surv),
    ge2003_exact_known_pred_n = nrow(surv_known),
    ge2003_events_any = sum(surv$event_any),
    ge2003_events_sw_off = sum(surv$cr_status_official == 1),
    ge2003_events_hw_off = sum(surv$cr_status_official == 2),
    ge2003_events_ui_off = sum(surv$cr_status_official == 3),
    ge2003_events_sw_aug = sum(surv$cr_status_augmented == 1),
    ge2003_events_hw_aug = sum(surv$cr_status_augmented == 2),
    ge2003_median_followup_yr = median(surv$followup_yr),
    ge2003_iqr_followup_yr = unname(as.numeric(quantile(surv$followup_yr, c(0.25, 0.75)))),
    ge2003_total_device_years = sum(surv$followup_yr),
    modern_2015_2026_total = nrow(surv15),
    modern_2015_2026_exact_known_pred_n = nrow(surv15_known),
    modern_2015_2026_events_any = sum(surv15$event_any),
    modern_2015_2026_events_sw_off = sum(surv15$cr_status_official == 1),
    modern_2015_2026_events_sw_aug = sum(surv15$cr_status_augmented == 1),
    modern_2015_2026_known_no_brachy_n = nrow(surv15_kn_nb),
    modern_2015_2026_known_no_brachy_sw_off = sum(surv15_kn_nb$cr_status_official == 1),
    modern_2015_2026_known_no_brachy_sw_aug = sum(surv15_kn_nb$cr_status_augmented == 1),
    ag_total_recurrent_events = sum(ag$event),
    ag_total_sw_off_recurrent = sum(ag$event_sw_off),
    ag_total_sw_aug_recurrent = sum(ag$event_sw_aug),
    ag_distinct_fda_events = length(unique(ag$res_event_number[ag$event == 1 & ag$res_event_number != ""])),
    clock1_init_n = sum(surv$prior_rec_init),
    clock2a_vis_n = sum(surv$prior_rec_vis),
    clock2a_shifted_n = sum(surv$prior_init_not_yet_vis),
    clock2b_strict_posted_before_t0_n = sum(surv$pred_sp_before),
    clock2b_strict_posted_ge_t0_n = sum(surv$pred_sp_ge_t0),
    clock2b_strict_unverified_field_n = sum(surv$pred_sp_unver),
    n_lineages = length(unique(surv$lineage_id))
  ),
  cif_landmarks = list(
    official_sw_clock1_init = list(
      clean = get_cif_at(ci_init_off, "0 1"),
      prior = get_cif_at(ci_init_off, "1 1"),
      gray_p = unname(ci_init_off$Tests["1", "pv"])
    ),
    official_hw_clock1_init = list(
      clean = get_cif_at(ci_init_off, "0 2"),
      prior = get_cif_at(ci_init_off, "1 2"),
      gray_p = unname(ci_init_off$Tests["2", "pv"])
    ),
    official_ui_clock1_init = list(
      clean = get_cif_at(ci_init_off, "0 3"),
      prior = get_cif_at(ci_init_off, "1 3"),
      gray_p = unname(ci_init_off$Tests["3", "pv"])
    ),
    official_sw_clock2a_vis = list(
      clean = get_cif_at(ci_vis_off, "0 1"),
      prior = get_cif_at(ci_vis_off, "1 1"),
      gray_p = unname(ci_vis_off$Tests["1", "pv"])
    ),
    official_sw_clock2a_3grp = list(
      clean = get_cif_at(ci_vis3_off, "Clean_Predicate 1"),
      visible_before_t0 = get_cif_at(ci_vis3_off, "Prior_FDA_Visible_Before_t0 1"),
      init_not_yet_visible = get_cif_at(ci_vis3_off, "Prior_Initiated_NotYetVisible_At_t0 1"),
      gray_p = unname(ci_vis3_off$Tests["1", "pv"])
    ),
    official_sw_clock2b_strict_post = list(
      clean = get_cif_at(ci_sp_off, "Clean_Predicate 1"),
      posted_before_t0 = get_cif_at(ci_sp_off, "Prior_Posted_Before_t0 1"),
      posted_ge_t0 = get_cif_at(ci_sp_off, "Prior_Initiated_PostedOnOrAfter_t0 1"),
      unverified_field = get_cif_at(ci_sp_off, "Prior_Initiated_UnverifiedPostingField 1"),
      gray_p = unname(ci_sp_off$Tests["1", "pv"])
    ),
    any_clock1_init = list(
      clean = get_cif_at(ci_init_any, "0 1"),
      prior = get_cif_at(ci_init_any, "1 1"),
      gray_p = unname(ci_init_any$Tests[1, "pv"])
    ),
    any_clock2a_vis = list(
      clean = get_cif_at(ci_vis_any, "0 1"),
      prior = get_cif_at(ci_vis_any, "1 1"),
      gray_p = unname(ci_vis_any$Tests[1, "pv"])
    ),
    augmented_sw_clock1_init = list(
      clean = get_cif_at(ci_init_aug, "0 1"),
      prior = get_cif_at(ci_init_aug, "1 1"),
      gray_p = unname(ci_init_aug$Tests["1", "pv"])
    ),
    modality_official_sw = list(
      External_Beam_LINAC = get_cif_at(ci_mod_off, "External_Beam_LINAC 1"),
      TPS_and_AI_Software = get_cif_at(ci_mod_off, "TPS_and_AI_Software 1"),
      Particle_and_SRS = get_cif_at(ci_mod_off, "Particle_and_SRS 1"),
      Brachytherapy_Hardware = get_cif_at(ci_mod_off, "Brachytherapy_Hardware 1"),
      gray_p = unname(ci_mod_off$Tests["1", "pv"])
    ),
    modality_official_hw = list(
      External_Beam_LINAC = get_cif_at(ci_mod_off, "External_Beam_LINAC 2"),
      TPS_and_AI_Software = get_cif_at(ci_mod_off, "TPS_and_AI_Software 2"),
      Particle_and_SRS = get_cif_at(ci_mod_off, "Particle_and_SRS 2"),
      Brachytherapy_Hardware = get_cif_at(ci_mod_off, "Brachytherapy_Hardware 2"),
      gray_p = unname(ci_mod_off$Tests["2", "pv"])
    ),
    modern_any_init = list(
      clean = get_cif_at(ci15_init_any, "0 1", c(3, 5, 8)),
      prior = get_cif_at(ci15_init_any, "1 1", c(3, 5, 8)),
      gray_p = unname(ci15_init_any$Tests[1, "pv"])
    ),
    modern_official_sw_init = list(
      clean = get_cif_at(ci15_init_off, "0 1", c(3, 5, 8)),
      prior = get_cif_at(ci15_init_off, "1 1", c(3, 5, 8)),
      gray_p = unname(ci15_init_off$Tests["1", "pv"])
    )
  ),
  aj_survfit_crosscheck = aj_survfit_check,
  risk_tables = list(
    known_init = risk_table_at(surv_known, "prior_rec_init"),
    known_vis  = risk_table_at(surv_known, "prior_rec_vis"),
    modality   = risk_table_at(surv, "modality")
  ),
  fine_gray_models = list(
    crr_off_sw_init_npred = extract_crr(fg_off_sw_init_npred),
    crr_off_hw_init_npred = extract_crr(fg_off_hw_init_npred),
    crr_off_sw_init_pars  = extract_crr(fg_off_sw_init_pars),
    crr_off_hw_init_pars  = extract_crr(fg_off_hw_init_pars),
    crr_off_sw_vis3_npred = extract_crr(fg_off_sw_vis3_npred),
    crr_off_sw_vis_bin    = extract_crr(fg_off_sw_vis_bin),
    crr_off_hw_vis_bin    = extract_crr(fg_off_hw_vis_bin),
    crr_off_sw_sp_npred   = extract_crr(fg_off_sw_sp_npred),
    survival_fg_off_sw_init_lin = extract_cox(fg_surv_sw_init_npred),
    survival_fg_off_sw_vis3_lin = extract_cox(fg_surv_sw_vis3_npred),
    survival_fg_off_sw_vis_bin_lin = extract_cox(fg_surv_sw_vis_bin),
    survival_fg_off_sw_sp_lin   = extract_cox(fg_surv_sw_sp_npred),
    crr_aug_sw_init_npred = extract_crr(fg_aug_sw_init_npred),
    crr_aug_hw_init_npred = extract_crr(fg_aug_hw_init_npred),
    crr_aug_sw_init_pars  = extract_crr(fg_aug_sw_init_pars),
    crr_aug_sw_vis3_npred = extract_crr(fg_aug_sw_vis3_npred),
    crr_kn_off_sw_init    = extract_crr(fg_kn_off_sw_init),
    crr_kn_off_sw_vis     = extract_crr(fg_kn_off_sw_vis),
    crr_kn_aug_sw_init    = extract_crr(fg_kn_aug_sw_init),
    crr_boundA_excl_unk_off_sw = extract_crr(fg_boundA_off_sw),
    crr_boundB_unk_clean_off_sw = extract_crr(fg_boundB_off_sw),
    crr_boundC_unk_exposed_off_sw = extract_crr(fg_boundC_off_sw),
    crr_dose_off_sw       = extract_crr(fg_dose_off_sw),
    crr_modern_off_sw_nb_init = extract_crr(fg15_off_sw_nb_init),
    crr_modern_off_sw_nb_vis  = extract_crr(fg15_off_sw_nb_vis),
    crr_modern_aug_sw_nb_init = extract_crr(fg15_aug_sw_nb_init),
    crr_modern_off_hw_full    = extract_crr(fg15_off_hw_full)
  ),
  cox_models = list(
    cox_off_sw_init_lin   = extract_cox(cox_off_sw_init_lin),
    cox_off_hw_init_lin   = extract_cox(cox_off_hw_init_lin),
    cox_off_sw_vis3_lin   = extract_cox(cox_off_sw_vis3_lin),
    cox_off_sw_vis_bin_lin= extract_cox(cox_off_sw_vis_bin_lin),
    cox_off_sw_sp_lin     = extract_cox(cox_off_sw_sp_lin),
    cox_aug_sw_init_lin   = extract_cox(cox_aug_sw_init_lin),
    cox_any_init_lin      = extract_cox(cox_any_init_lin),
    cox_any_vis3_lin      = extract_cox(cox_any_vis3_lin),
    cox_any_init_vendor_cl= extract_cox(cox_any_init_vendor_cl),
    cox_off_sw_mod_strata = extract_cox(cox_off_sw_mod_strata),
    cox_off_sw_vis_mod_strata = extract_cox(cox_off_sw_vis_mod_strata),
    cox_off_sw_mfr_mod_strata = extract_cox(cox_off_sw_mfr_mod_strata),
    cox_off_sw_vis_mfr_mod    = extract_cox(cox_off_sw_vis_mfr_mod),
    cox_aug_sw_mfr_mod_strata = extract_cox(cox_aug_sw_mfr_mod_strata),
    cox_any_mfr_strata    = extract_cox(cox_any_mfr_strata),
    cox_any_mfr_nsyr      = extract_cox(cox_any_mfr_nsyr),
    cox_any_mfr_frailty   = extract_cox(cox_any_mfr_frailty),
    cox15_any_lin         = extract_cox(cox15_any_lin),
    cox15_any_mfr         = extract_cox(cox15_any_mfr),
    cox15_off_sw_mod      = extract_cox(cox15_off_sw_mod),
    cox15_off_sw_vis_mod  = extract_cox(cox15_off_sw_vis_mod),
    cox15_aug_sw_mod      = extract_cox(cox15_aug_sw_mod),
    firth15_off_sw        = extract_firth(firth15_off_sw),
    firth15_aug_sw        = extract_firth(firth15_aug_sw),
    cox15_ai_flags        = extract_cox(cox15_ai),
    cox_dose_off_sw       = extract_cox(cox_dose_off_sw),
    cox_dose_any          = extract_cox(cox_dose_any),
    cox_early_0_3_any     = extract_cox(cox_early_any),
    cox_late_gt3_any      = extract_cox(cox_late_any),
    cox_early_0_3_sw      = extract_cox(cox_early_sw),
    cox_late_gt3_sw       = extract_cox(cox_late_sw),
    cox_2hop_any          = extract_cox(cox_2hop_any),
    cox_2hop_sw           = extract_cox(cox_2hop_sw),
    cox19_any             = extract_cox(cox19_any),
    cox_tvc_init_any      = extract_cox(cox_tvc_init_any),
    cox_tvc_init_sw       = extract_cox(cox_tvc_init_sw),
    cox_tvc_init_hw       = extract_cox(cox_tvc_init_hw),
    cox_tvc_vis_any       = extract_cox(cox_tvc_vis_any),
    cox_tvc_vis_sw        = extract_cox(cox_tvc_vis_sw),
    ag_any_lin            = extract_cox(ag_any_lin),
    ag_sw_off_mod         = extract_cox(ag_sw_off_mod),
    ag_sw_aug_mod         = extract_cox(ag_sw_aug_mod),
    ph_diagnostics = list(
      any_global_p = unname(ph_any$table["GLOBAL", "p"]),
      any_pred_init_p = unname(ph_any$table["pred_init", "p"]),
      sw_global_p = unname(ph_sw$table["GLOBAL", "p"]),
      sw_pred_init_p = unname(ph_sw$table["pred_init", "p"])
    )
  ),
  standardized_risk_differences = list(
    any_5yr_init = std_rd_any_5yr_init,
    official_sw_10yr_init = std_rd_sw_10yr_init,
    official_sw_5yr_init  = std_rd_sw_5yr_init,
    official_sw_10yr_vis  = std_rd_sw_10yr_vis
  ),
  maude_r_verify = maude_r_verify,
  cross_border_r_verify = xb_r_verify,
  cif_plot_curves = list(
    init_off = export_cif_curves(ci_init_off),
    vis_off  = export_cif_curves(ci_vis_off),
    vis3_off = export_cif_curves(ci_vis3_off),
    sp_off   = export_cif_curves(ci_sp_off),
    mod_off  = export_cif_curves(ci_mod_off),
    mod_aug  = export_cif_curves(ci_mod_aug),
    modern_any_init = export_cif_curves(ci15_init_any),
    modern_off_init = export_cif_curves(ci15_init_off)
  )
)

write_json(results, file.path(res_dir, "stage1c_r_results.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
cat("=== R 4.5.3 SURVIVAL & COMPETING-RISKS ANALYSIS COMPLETE (digits = NA) ===\n")
cat(sprintf("Official SW 10-yr CIF (Clock1 init): Prior=%.3f%% vs Clean=%.3f%% (Gray p=%.3e)\n",
    results$cif_landmarks$official_sw_clock1_init$prior$yr_10$est_pct,
    results$cif_landmarks$official_sw_clock1_init$clean$yr_10$est_pct,
    results$cif_landmarks$official_sw_clock1_init$gray_p))
cat(sprintf("Official SW 10-yr CIF (Clock2A FDA vis): Prior=%.3f%% vs Clean=%.3f%% (Gray p=%.3e)\n",
    results$cif_landmarks$official_sw_clock2a_vis$prior$yr_10$est_pct,
    results$cif_landmarks$official_sw_clock2a_vis$clean$yr_10$est_pct,
    results$cif_landmarks$official_sw_clock2a_vis$gray_p))
cat(sprintf("Fine-Gray crr Official SW (Clock1 init, +n_pred): sHR=%.4f (%.4f-%.4f) p=%.3e\n",
    results$fine_gray_models$crr_off_sw_init_npred$pred_init$sHR,
    results$fine_gray_models$crr_off_sw_init_npred$pred_init$ci95_low,
    results$fine_gray_models$crr_off_sw_init_npred$pred_init$ci95_high,
    results$fine_gray_models$crr_off_sw_init_npred$pred_init$p_value))
cat(sprintf("Fine-Gray survival::finegray Official SW (Clock1 init, lineage-clustered): sHR=%.4f (%.4f-%.4f) p=%.3e\n",
    results$fine_gray_models$survival_fg_off_sw_init_lin$pred_init$HR,
    results$fine_gray_models$survival_fg_off_sw_init_lin$pred_init$ci95_low,
    results$fine_gray_models$survival_fg_off_sw_init_lin$pred_init$ci95_high,
    results$fine_gray_models$survival_fg_off_sw_init_lin$pred_init$p_value))
cat(sprintf("Fine-Gray crr Official SW (Clock2A FDA vis, +n_pred): sHR=%.4f (%.4f-%.4f) p=%.3e\n",
    results$fine_gray_models$crr_off_sw_vis3_npred$pred_vis$sHR,
    results$fine_gray_models$crr_off_sw_vis3_npred$pred_vis$ci95_low,
    results$fine_gray_models$crr_off_sw_vis3_npred$pred_vis$ci95_high,
    results$fine_gray_models$crr_off_sw_vis3_npred$pred_vis$p_value))
cat(sprintf("Fine-Gray crr Official SW (Clock2B strict posted<t0): sHR=%.4f (%.4f-%.4f) p=%.3e | unverified=%.4f\n",
    results$fine_gray_models$crr_off_sw_sp_npred$pred_sp_before$sHR,
    results$fine_gray_models$crr_off_sw_sp_npred$pred_sp_before$ci95_low,
    results$fine_gray_models$crr_off_sw_sp_npred$pred_sp_before$ci95_high,
    results$fine_gray_models$crr_off_sw_sp_npred$pred_sp_before$p_value,
    results$fine_gray_models$crr_off_sw_sp_npred$pred_sp_unver$sHR))
cat(sprintf("Cause-Specific Cox Official SW (Clock1 init, lineage-clustered): csHR=%.4f (%.4f-%.4f) p=%.3e\n",
    results$cox_models$cox_off_sw_init_lin$pred_init$HR,
    results$cox_models$cox_off_sw_init_lin$pred_init$ci95_low,
    results$cox_models$cox_off_sw_init_lin$pred_init$ci95_high,
    results$cox_models$cox_off_sw_init_lin$pred_init$p_value))
cat(sprintf("Cause-Specific Cox Official SW (Clock2A FDA vis, lineage-clustered): csHR=%.4f (%.4f-%.4f) p=%.3e\n",
    results$cox_models$cox_off_sw_vis3_lin$pred_vis$HR,
    results$cox_models$cox_off_sw_vis3_lin$pred_vis$ci95_low,
    results$cox_models$cox_off_sw_vis3_lin$pred_vis$ci95_high,
    results$cox_models$cox_off_sw_vis3_lin$pred_vis$p_value))
cat(sprintf("Within-Manufacturer Stratified Cox (All-cause full): aHR=%.4f (%.4f-%.4f) | Modern 2015-26: aHR=%.4f (%.4f-%.4f)\n",
    results$cox_models$cox_any_mfr_strata$pred_init$HR,
    results$cox_models$cox_any_mfr_strata$pred_init$ci95_low,
    results$cox_models$cox_any_mfr_strata$pred_init$ci95_high,
    results$cox_models$cox15_any_mfr$pred_init$HR,
    results$cox_models$cox15_any_mfr$pred_init$ci95_low,
    results$cox_models$cox15_any_mfr$pred_init$ci95_high))
cat(sprintf("Manufacturer x Modality Stratified Official SW Cox: aHR=%.4f (%.4f-%.4f) p=%.3e\n",
    results$cox_models$cox_off_sw_mfr_mod_strata$pred_init$HR,
    results$cox_models$cox_off_sw_mfr_mod_strata$pred_init$ci95_low,
    results$cox_models$cox_off_sw_mfr_mod_strata$pred_init$ci95_high,
    results$cox_models$cox_off_sw_mfr_mod_strata$pred_init$p_value))
cat(sprintf("TVC Post-Clearance Predicate Recall (Init Any): aHR=%.4f (%.4f-%.4f) | (Init SW): %.4f (%.4f-%.4f)\n",
    results$cox_models$cox_tvc_init_any$post_pred_recalled_tvc$HR,
    results$cox_models$cox_tvc_init_any$post_pred_recalled_tvc$ci95_low,
    results$cox_models$cox_tvc_init_any$post_pred_recalled_tvc$ci95_high,
    results$cox_models$cox_tvc_init_sw$post_pred_recalled_tvc$HR,
    results$cox_models$cox_tvc_init_sw$post_pred_recalled_tvc$ci95_low,
    results$cox_models$cox_tvc_init_sw$post_pred_recalled_tvc$ci95_high))
cat(sprintf("Missing-Date Sensitivity Bounds (Official SW sHR): Primary=%.4f | BoundA(Excl2)=%.4f | BoundB(Clean)=%.4f | BoundC(Exposed)=%.4f\n",
    results$fine_gray_models$crr_off_sw_init_npred$pred_init$sHR,
    results$fine_gray_models$crr_boundA_excl_unk_off_sw$pred_init$sHR,
    results$fine_gray_models$crr_boundB_unk_clean_off_sw$pred_init_b$sHR,
    results$fine_gray_models$crr_boundC_unk_exposed_off_sw$pred_init_c$sHR))
