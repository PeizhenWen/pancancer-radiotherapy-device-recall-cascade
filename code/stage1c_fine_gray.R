#!/usr/bin/env Rscript
# Stage 1C (Part 2: Exact R cmprsk Fine-Gray Competing Risks, Gray's CIF,
# Cause-Specific Cox, Time-Varying Post-Clearance Predicate Recall Cox,
# Andersen-Gill Recurrent-Event Cox, and Vendor-Clustered / Frailty Sensitivity Models)
# Study — 100% Real Data, Zero Fabrication.

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(jsonlite)
  library(splines)
  library(coxphf)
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

surv <- read.csv(file.path(res_dir, "survival_cohort_ge2003.csv"), stringsAsFactors = FALSE)
ag   <- read.csv(file.path(res_dir, "survival_recurrent_ag.csv"), stringsAsFactors = FALSE)
tvc  <- read.csv(file.path(res_dir, "survival_tvc_cox.csv"), stringsAsFactors = FALSE)

# Helper: VanderWeele E-value for HR/sHR (both rare-outcome and common-outcome [>15% incidence] square-root/0.5^sqrt transform)
e_value_hr <- function(hr, ci_lo, ci_hi) {
  if (is.na(hr) || is.na(ci_lo) || is.na(ci_hi) || hr <= 0) return(list(point = NA, ci = NA, common_point = NA, common_ci = NA))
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
  list(point = round(ev_pt, 2), ci = round(ev_ci, 2), common_point = round(ev_cpt, 2), common_ci = round(ev_cci, 2))
}

extract_crr <- function(fit) {
  s <- summary(fit)
  coef_mat <- s$coef
  conv_flag <- isTRUE(fit$converged)
  out <- list(model_converged = conv_flag)
  for (rn in rownames(coef_mat)) {
    b  <- coef_mat[rn, "coef"]
    se <- coef_mat[rn, "se(coef)"]
    hr <- exp(b)
    lo <- exp(b - 1.96 * se)
    hi <- exp(b + 1.96 * se)
    z <- b / se
    pv <- if (is.finite(z)) 2 * pnorm(-abs(z)) else NA_real_
    ev <- e_value_hr(hr, lo, hi)
    separated <- (!conv_flag) || !is.finite(hr) || !is.finite(se) || se > 5 || hr > 50 || hr < 0.02
    out[[rn]] <- list(
      sHR = if (is.finite(hr)) round(hr, 2) else NA_real_,
      ci95_low = if (is.finite(lo)) round(lo, 2) else NA_real_,
      ci95_high = if (is.finite(hi)) round(hi, 2) else NA_real_,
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
    hr <- ci[rn, "exp(coef)"]
    lo <- ci[rn, "lower .95"]
    hi <- ci[rn, "upper .95"]
    b <- if ("coef" %in% colnames(cm)) cm[rn, "coef"] else log(hr)
    se_name <- if ("robust se" %in% colnames(cm)) "robust se" else if ("se(coef)" %in% colnames(cm)) "se(coef)" else NA_character_
    se <- if (!is.na(se_name)) cm[rn, se_name] else NA_real_
    z <- if (is.finite(se) && se > 0) b / se else NA_real_
    pv <- if (is.finite(z)) 2 * pnorm(-abs(z)) else {
      raw <- if ("Pr(>|z|)" %in% colnames(cm)) cm[rn, "Pr(>|z|)"] else cm[rn, ncol(cm)]
      if (is.finite(raw) && raw > 0) raw else NA_real_
    }
    ev <- e_value_hr(hr, lo, hi)
    separated <- !is.finite(hr) || hr > 50 || hr < 0.02 || (is.finite(se) && se > 5)
    out[[rn]] <- list(
      HR = if (is.finite(hr)) round(hr, 2) else NA_real_,
      ci95_low = if (is.finite(lo)) round(lo, 2) else NA_real_,
      ci95_high = if (is.finite(hi)) round(hi, 2) else NA_real_,
      p_value = pv,
      e_value_point = ev$point, e_value_ci = ev$ci,
      e_value_common_point = ev$common_point, e_value_common_ci = ev$common_ci,
      separated = separated
    )
  }
  out
}

# Prepare clean reference factors: Reference = Brachytherapy_Hardware, Clean_Predicate
prep_df <- function(d) {
  d$mod_LINAC    <- as.numeric(d$modality == "External_Beam_LINAC")
  d$mod_TPS      <- as.numeric(d$modality == "TPS_and_AI_Software")
  d$mod_Particle <- as.numeric(d$modality == "Particle_and_SRS")
  d$pred_prior   <- as.numeric(d$pred_status_3cat == "Prior_Recalled_Predicate")
  d$pred_unknown <- as.numeric(d$pred_status_3cat == "Unknown_or_No_Predicate")
  d$pred_cnt_1   <- as.numeric(d$prior_recalled_pred_count == 1)
  d$pred_cnt_2p  <- as.numeric(d$prior_recalled_pred_count >= 2)
  d
}

surv <- prep_df(surv)
ag   <- prep_df(ag)
tvc$mod_LINAC    <- as.numeric(tvc$modality == "External_Beam_LINAC")
tvc$mod_TPS      <- as.numeric(tvc$modality == "TPS_and_AI_Software")
tvc$mod_Particle <- as.numeric(tvc$modality == "Particle_and_SRS")

# ==============================================================================
# 1. GRAY'S CUMULATIVE INCIDENCE FUNCTIONS (CIF) AT 3, 5, 10 YEARS
# ==============================================================================
get_cif_at <- function(ci_obj, group_key, times = c(3, 5, 10)) {
  res <- list()
  for (t_val in times) {
    # Find largest time <= t_val
    obj <- ci_obj[[group_key]]
    if (is.null(obj)) {
      res[[paste0("yr_", t_val)]] <- list(est_pct = NA, ci95_low = NA, ci95_high = NA)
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
      est_pct = round(100 * est, 1),
      ci95_low = round(100 * max(0, est - 1.96 * se), 1),
      ci95_high = round(100 * min(1, est + 1.96 * se), 1)
    )
  }
  res
}

# Export full CIF curves (JSON) for publication Figure 2!
export_cif_curves <- function(ci_obj) {
  out <- list()
  for (nm in names(ci_obj)) {
    if (nm == "Tests") next
    obj <- ci_obj[[nm]]
    out[[nm]] <- list(
      time = round(obj$time, 4),
      est  = round(100 * obj$est, 2),
      se   = round(100 * sqrt(pmax(0, obj$var)), 2)
    )
  }
  out
}

# 1A. CIF by Prior-Recalled Predicate (Known-Predicate Cohort N=875, Augmented 2-cause: 1=SW, 2=HW)
surv_known <- surv[surv$n_predicates > 0, ]
ci_pred_aug <- cuminc(surv_known$time_yr, surv_known$cr_status_augmented, group = surv_known$prior_recalled_pred)
ci_pred_any <- cuminc(surv_known$time_yr, surv_known$event_any, group = surv_known$prior_recalled_pred)
ci_mod_aug  <- cuminc(surv$time_yr, surv$cr_status_augmented, group = surv$modality)
ci_mod_any  <- cuminc(surv$time_yr, surv$event_any, group = surv$modality)

# Modern 2015-2026 Co-Primary Cohort (N=502; Known-Predicate N=461)
surv15 <- surv[surv$era_2015_2026 == 1, ]
surv15_known <- surv15[surv15$n_predicates > 0, ]
ci15_pred_any <- cuminc(surv15_known$time_yr, surv15_known$event_any, group = surv15_known$prior_recalled_pred)
ci15_pred_aug <- cuminc(surv15_known$time_yr, surv15_known$cr_status_augmented, group = surv15_known$prior_recalled_pred)

# ==============================================================================
# 2. MULTIVARIABLE FINE-GRAY COMPETING-RISKS MODELS (cmprsk::crr)
# ==============================================================================
# Model 2A: Full >=2003 Cohort (N=1,077), Augmented 2-cause (1=Software, 2=Hardware/Non-Software)
cov_full <- as.matrix(surv[, c("pred_prior", "pred_unknown", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026")])
fg_full_sw_aug <- crr(surv$time_yr, surv$cr_status_augmented, cov_full, failcode = 1, cencode = 0)
fg_full_hw_aug <- crr(surv$time_yr, surv$cr_status_augmented, cov_full, failcode = 2, cencode = 0)

# Model 2B: Full >=2003 Cohort (N=1,077), Official FDA 3-cause (1=Software, 2=Hardware/Non-SW, 3=Under Investigation)
fg_full_sw_off <- crr(surv$time_yr, surv$cr_status_official, cov_full, failcode = 1, cencode = 0)
fg_full_hw_off <- crr(surv$time_yr, surv$cr_status_official, cov_full, failcode = 2, cencode = 0)

# Model 2C: Complete-Case Known-Predicate Cohort (N=875), Augmented & Official
cov_kn <- as.matrix(surv_known[, c("pred_prior", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026")])
fg_kn_sw_aug <- crr(surv_known$time_yr, surv_known$cr_status_augmented, cov_kn, failcode = 1, cencode = 0)
fg_kn_hw_aug <- crr(surv_known$time_yr, surv_known$cr_status_augmented, cov_kn, failcode = 2, cencode = 0)
fg_kn_sw_off <- crr(surv_known$time_yr, surv_known$cr_status_official, cov_kn, failcode = 1, cencode = 0)

# Model 2D: Dose-Response Count of Prior-Recalled Predicates (0 vs 1 vs >=2) in Known-Predicate Cohort (N=875)
cov_dose <- as.matrix(surv_known[, c("pred_cnt_1", "pred_cnt_2p", "mod_LINAC", "mod_TPS", "mod_Particle", "era_2015_2026")])
fg_dose_sw <- crr(surv_known$time_yr, surv_known$cr_status_augmented, cov_dose, failcode = 1, cencode = 0)
fg_dose_hw <- crr(surv_known$time_yr, surv_known$cr_status_augmented, cov_dose, failcode = 2, cencode = 0)
cox_dose_any <- coxph(Surv(time_yr, event_any) ~ pred_cnt_1 + pred_cnt_2p + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026, data = surv_known)

# Model 2E: Modern 2015-2026 Co-Primary Cohort (N=502 full & N=461 known-predicate)
# Because Brachytherapy has 0 modern software events (separation in full Fine-Gray), fit a
# converged known-predicate software Fine-Gray excluding Brachytherapy (n=396, 46 SW events).
cov15_full <- as.matrix(surv15[, c("pred_prior", "pred_unknown", "mod_LINAC", "mod_TPS", "mod_Particle")])
fg15_full_sw <- crr(surv15$time_yr, surv15$cr_status_augmented, cov15_full, failcode = 1, cencode = 0)
fg15_full_hw <- crr(surv15$time_yr, surv15$cr_status_augmented, cov15_full, failcode = 2, cencode = 0)

cov15_kn <- as.matrix(surv15_known[, c("pred_prior", "mod_LINAC", "mod_TPS", "mod_Particle")])
fg15_kn_sw <- crr(surv15_known$time_yr, surv15_known$cr_status_augmented, cov15_kn, failcode = 1, cencode = 0)
fg15_kn_hw <- crr(surv15_known$time_yr, surv15_known$cr_status_augmented, cov15_kn, failcode = 2, cencode = 0)

surv15_kn_nb <- surv15_known[surv15_known$modality != "Brachytherapy_Hardware", ]
cov15_kn_nb <- as.matrix(surv15_kn_nb[, c("pred_prior", "mod_TPS", "mod_Particle")])
fg15_kn_sw_nb <- crr(surv15_kn_nb$time_yr, surv15_kn_nb$cr_status_augmented, cov15_kn_nb, failcode = 1, cencode = 0)

# Model 2F: AI/ML & Software PDF Flag Effect in Modern 2015-2026 Text-Extractable Cohort (N=482)
surv15_txt <- surv15[surv15$text_extractable == 1, ]
cox15_ai <- coxph(Surv(time_yr, event_any) ~ pred_prior + mentions_ai_ml + mentions_software + mod_LINAC + mod_TPS + mod_Particle, data = surv15_txt)

# ==============================================================================
# 3. CAUSE-SPECIFIC COX (ALL-CAUSE, SOFTWARE, HARDWARE) + PROPORTIONAL HAZARDS CHECK
# ==============================================================================
cox_full_any <- coxph(Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026, data = surv)
cox_full_any_cl <- coxph(Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + cluster(manufacturer), data = surv)
cox_full_frailty <- coxph(Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + frailty(manufacturer), data = surv)
cox_full_sw <- coxph(Surv(time_yr, cr_status_augmented == 1) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026, data = surv)
cox_full_hw <- coxph(Surv(time_yr, cr_status_augmented == 2) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026, data = surv)
cox15_any <- coxph(Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle, data = surv15)
cox15_any_cl <- coxph(Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + cluster(manufacturer), data = surv15)

# Proportional hazards test (Schoenfeld) + Piecewise Early (0-3 yr) vs Late (>3 yr) Cox to address non-PH front-loading
ph_test_any <- cox.zph(cox_full_any)
ph_p_global <- signif(ph_test_any$table["GLOBAL", "p"], 4)
ph_p_pred   <- signif(ph_test_any$table["pred_prior", "p"], 4)

surv_split <- survSplit(Surv(time_yr, event_any) ~ ., data = surv, cut = c(3.0), episode = "period")
cox_early_0_3 <- coxph(Surv(tstart, time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026, data = surv_split[surv_split$period == 1, ])
cox_late_gt3  <- coxph(Surv(tstart, time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026, data = surv_split[surv_split$period == 2, ])

# ==============================================================================
# 4. TIME-VARYING POST-CLEARANCE PREDICATE RECALL COX (Austin Stat Med 2020)
# ==============================================================================
tvc_known <- tvc[tvc$n_predicates > 0, ]
cox_tvc_any <- coxph(Surv(tstart, tstop, event_any) ~ prior_recalled_pred + post_pred_recalled_tvc + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + cluster(k_number), data = tvc_known)
cox_tvc_sw  <- coxph(Surv(tstart, tstop, event_sw_aug) ~ prior_recalled_pred + post_pred_recalled_tvc + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + cluster(k_number), data = tvc_known)
cox_tvc_hw  <- coxph(Surv(tstart, tstop, event_hw_aug) ~ prior_recalled_pred + post_pred_recalled_tvc + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + cluster(k_number), data = tvc_known)

# ==============================================================================
# 5. ANDERSEN-GILL RECURRENT-EVENT COX MODELS (DEVICE & VENDOR CLUSTERED)
# ==============================================================================
ag_full_any <- coxph(Surv(tstart, tstop, event) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + cluster(k_number), data = ag)
ag_full_mfr <- coxph(Surv(tstart, tstop, event) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + cluster(manufacturer), data = ag)
ag_full_sw  <- coxph(Surv(tstart, tstop, event_sw_aug) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + cluster(k_number), data = ag)
ag_full_sw_mod_strata <- coxph(Surv(tstart, tstop, event_sw_aug) ~ pred_prior + pred_unknown + era_2015_2026 + strata(modality) + cluster(k_number), data = ag)
ag15        <- ag[ag$era_2015_2026 == 1, ]
ag15_any    <- coxph(Surv(tstart, tstop, event) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + cluster(k_number), data = ag15)

# Sensitivity: Post-2019 (ASR-free modern era, 2019-2026, known predicates)
surv19 <- surv[surv$decision_year >= 2019 & surv$n_predicates > 0, ]
cox19_any <- coxph(Surv(time_yr, event_any) ~ pred_prior + mod_LINAC + mod_TPS + mod_Particle, data = surv19)

# Sensitivity: 2-hop Ancestral Prior Recall
cox_2hop <- coxph(Surv(time_yr, event_any) ~ prior_recalled_2hop + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026, data = surv_known)

# Within-manufacturer contrasts. Clustering alone does not change the point estimate.
cox_full_mfr_strata <- coxph(
  Surv(time_yr, event_any) ~ pred_prior + pred_unknown + era_2015_2026 + strata(manufacturer),
  data = surv
)
cox_full_mfr_mod_strata <- coxph(
  Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + strata(manufacturer),
  data = surv
)
cox_full_mfr_mod_npred_nsyr <- coxph(
  Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + n_predicates + ns(decision_year, df = 3) + strata(manufacturer),
  data = surv
)
cox_full_npred_adj <- coxph(
  Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + n_predicates + era_2015_2026,
  data = surv
)
cox15_mfr_strata <- coxph(
  Surv(time_yr, event_any) ~ pred_prior + pred_unknown + strata(manufacturer),
  data = surv15
)
cox15_mfr_mod_strata <- coxph(
  Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + strata(manufacturer),
  data = surv15
)
surv_named <- surv[surv$manufacturer != "Other_Vendor", ]
cox_named_mfr_strata <- coxph(
  Surv(time_yr, event_any) ~ pred_prior + pred_unknown + era_2015_2026 + strata(manufacturer),
  data = surv_named
)

# Cause-specific software hazard stratified by modality (and jointly by manufacturer + modality),
# so a modality with zero software events cannot separate the predicate coefficient.
surv$ev_sw <- as.integer(surv$cr_status_augmented == 1)
surv15$ev_sw <- as.integer(surv15$cr_status_augmented == 1)
surv15_known$ev_sw <- as.integer(surv15_known$cr_status_augmented == 1)
cox_sw_mod_strata <- coxph(
  Surv(time_yr, ev_sw) ~ pred_prior + pred_unknown + era_2015_2026 + strata(modality),
  data = surv
)
cox_sw_mfr_mod_strata <- coxph(
  Surv(time_yr, ev_sw) ~ pred_prior + pred_unknown + era_2015_2026 + strata(manufacturer, modality),
  data = surv
)
cox15_sw_mod_strata <- coxph(
  Surv(time_yr, ev_sw) ~ pred_prior + strata(modality),
  data = surv15_known
)

# Flexible clearance-year adjustment (natural spline, 3 df)
cox_year_spline <- coxph(
  Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + ns(decision_year, df = 3),
  data = surv
)

# Lineage-clustered variance, when the cohort carries a predicate-graph lineage id
cox_lineage <- NULL
if ("lineage_id" %in% names(surv)) {
  cox_lineage <- coxph(
    Surv(time_yr, event_any) ~ pred_prior + pred_unknown + mod_LINAC + mod_TPS + mod_Particle + era_2015_2026 + cluster(lineage_id),
    data = surv
  )
}

# Firth penalized cause-specific Cox for modern software recalls, excluding the
# brachytherapy stratum that has zero software events.
sw15 <- surv15_known[surv15_known$modality != "Brachytherapy_Hardware", ]
sw15$mod_TPS <- as.numeric(sw15$modality == "TPS_and_AI_Software")
sw15$mod_Particle <- as.numeric(sw15$modality == "Particle_and_SRS")
firth_modern_sw <- tryCatch(
  coxphf(Surv(time_yr, ev_sw) ~ pred_prior + mod_TPS + mod_Particle, data = sw15, pl = FALSE, maxit = 40, maxstep = 0.5),
  error = function(e) e
)

extract_firth <- function(fit) {
  if (inherits(fit, "error") || is.null(fit$coefficients)) {
    return(list(error = if (inherits(fit, "error")) conditionMessage(fit) else "fit failed"))
  }
  out <- list()
  nms <- names(fit$coefficients)
  for (i in seq_along(nms)) {
    hr <- unname(exp(fit$coefficients[i]))
    # coxphf profile limits are already on the hazard-ratio scale
    lo <- unname(fit$ci.lower[i])
    hi <- unname(fit$ci.upper[i])
    if (is.finite(lo) && is.finite(hi) && lo > hi) {
      tmp <- lo; lo <- hi; hi <- tmp
    }
    pv <- fit$prob[i]
    ev <- e_value_hr(hr, lo, hi)
    out[[nms[i]]] <- list(
      HR = round(hr, 2), ci95_low = round(lo, 2), ci95_high = round(hi, 2),
      p_value = if (is.finite(pv) && pv > 0) pv else NA_real_,
      e_value_point = ev$point, e_value_ci = ev$ci,
      e_value_common_point = ev$common_point, e_value_common_ci = ev$common_ci,
      separated = !is.finite(hr) || !is.finite(lo) || !is.finite(hi) || lo > hr || hi < hr,
      penalized = TRUE
    )
  }
  out
}

# Modality-standardized 5-year cumulative incidence difference (prior minus clean),
# with a device-level bootstrap confidence interval.
grab_cif5 <- function(ci, nm, tstar = 5) {
  obj <- ci[[nm]]
  if (is.null(obj)) return(0)
  idx <- which(obj$time <= tstar)
  if (!length(idx)) return(0)
  obj$est[max(idx)]
}
std_rd_pp <- function(d) {
  num <- 0
  den <- 0
  for (m in unique(d$modality)) {
    sub <- d[d$modality == m & d$n_predicates > 0, ]
    if (nrow(sub) < 8 || length(unique(sub$prior_recalled_pred)) < 2) next
    if (sum(sub$event_any) == 0) next
    ci <- tryCatch(cuminc(sub$time_yr, sub$event_any, group = sub$prior_recalled_pred), error = function(e) NULL)
    if (is.null(ci)) next
    p1 <- grab_cif5(ci, "1 1")
    p0 <- grab_cif5(ci, "0 1")
    w <- nrow(sub)
    num <- num + w * (p1 - p0)
    den <- den + w
  }
  if (den == 0) return(NA_real_)
  100 * num / den
}
set.seed(20261214)
rd_point <- std_rd_pp(surv)
rd_boot <- replicate(250, std_rd_pp(surv[sample.int(nrow(surv), replace = TRUE), ]))
rd_boot <- rd_boot[is.finite(rd_boot)]
lineages <- unique(surv$lineage_id)
by_lin <- split(seq_len(nrow(surv)), surv$lineage_id)
rd_lin_boot <- replicate(500, {
  picked <- sample(lineages, length(lineages), replace = TRUE)
  std_rd_pp(surv[unlist(by_lin[picked], use.names = FALSE), ])
})
rd_lin_boot <- rd_lin_boot[is.finite(rd_lin_boot)]
std_cif <- list(
  estimand = "Modality-standardized 5-year any-recall cumulative incidence difference, prior-recalled predicate minus clean predicate, percentage points",
  estimate_pp = round(rd_point, 2),
  ci95_low = round(as.numeric(quantile(rd_boot, 0.025)), 2),
  ci95_high = round(as.numeric(quantile(rd_boot, 0.975)), 2),
  n_bootstrap = length(rd_boot),
  lineage_bootstrap_ci95_low = round(as.numeric(quantile(rd_lin_boot, 0.025)), 2),
  lineage_bootstrap_ci95_high = round(as.numeric(quantile(rd_lin_boot, 0.975)), 2),
  lineage_bootstrap_n = length(rd_lin_boot)
)

# Collect clean structured JSON output
results <- list(
  cohort_counts = list(
    ge2003_total = nrow(surv),
    ge2003_events_any = sum(surv$event_any),
    ge2003_events_sw_aug = sum(surv$cr_status_augmented == 1),
    ge2003_events_hw_aug = sum(surv$cr_status_augmented == 2),
    ge2003_events_sw_off = sum(surv$cr_status_official == 1),
    ge2003_events_hw_off = sum(surv$cr_status_official == 2),
    ge2003_events_under_inv = sum(surv$cr_status_official == 3),
    ge2003_known_pred_n = nrow(surv_known),
    ge2003_known_pred_events = sum(surv_known$event_any),
    ge2003_median_followup_yr = round(median(surv$followup_yr), 2),
    ge2003_iqr_followup_yr = round(as.numeric(quantile(surv$followup_yr, c(0.25, 0.75))), 2),
    ge2003_total_device_years = round(sum(surv$followup_yr), 1),
    modern_2015_2026_total = nrow(surv15),
    modern_2015_2026_events_any = sum(surv15$event_any),
    modern_2015_2026_known_pred_n = nrow(surv15_known),
    modern_2015_2026_known_pred_events = sum(surv15_known$event_any),
    ag_total_recurrent_events = sum(ag$event),
    ag_total_sw_recurrent_events = sum(ag$event_sw_aug),
    ag_distinct_fda_event_numbers = if ("res_event_number" %in% names(ag)) length(unique(ag$res_event_number[ag$event == 1 & ag$res_event_number != ""])) else NA,
    named_manufacturer_n = sum(surv$manufacturer != "Other_Vendor"),
    other_vendor_n = sum(surv$manufacturer == "Other_Vendor"),
    brachy_modern_software_events = sum(surv15$modality == "Brachytherapy_Hardware" & surv15$cr_status_augmented == 1)
  ),
  cif_landmarks = list(
    known_pred_any_recall = list(
      clean_predicate = get_cif_at(ci_pred_any, "0 1"),
      prior_recalled_predicate = get_cif_at(ci_pred_any, "1 1"),
      gray_p = signif(ci_pred_any$Tests[1, "pv"], 4)
    ),
    known_pred_software_recall = list(
      clean_predicate = get_cif_at(ci_pred_aug, "0 1"),
      prior_recalled_predicate = get_cif_at(ci_pred_aug, "1 1"),
      gray_p = signif(ci_pred_aug$Tests["1", "pv"], 4)
    ),
    known_pred_hardware_recall = list(
      clean_predicate = get_cif_at(ci_pred_aug, "0 2"),
      prior_recalled_predicate = get_cif_at(ci_pred_aug, "1 2"),
      gray_p = signif(ci_pred_aug$Tests["2", "pv"], 4)
    ),
    modality_software_recall = list(
      External_Beam_LINAC = get_cif_at(ci_mod_aug, "External_Beam_LINAC 1"),
      TPS_and_AI_Software = get_cif_at(ci_mod_aug, "TPS_and_AI_Software 1"),
      Particle_and_SRS = get_cif_at(ci_mod_aug, "Particle_and_SRS 1"),
      Brachytherapy_Hardware = get_cif_at(ci_mod_aug, "Brachytherapy_Hardware 1"),
      gray_p = signif(ci_mod_aug$Tests["1", "pv"], 4)
    ),
    modality_hardware_recall = list(
      External_Beam_LINAC = get_cif_at(ci_mod_aug, "External_Beam_LINAC 2"),
      TPS_and_AI_Software = get_cif_at(ci_mod_aug, "TPS_and_AI_Software 2"),
      Particle_and_SRS = get_cif_at(ci_mod_aug, "Particle_and_SRS 2"),
      Brachytherapy_Hardware = get_cif_at(ci_mod_aug, "Brachytherapy_Hardware 2"),
      gray_p = signif(ci_mod_aug$Tests["2", "pv"], 4)
    ),
    modality_any_recall = list(
      External_Beam_LINAC = get_cif_at(ci_mod_any, "External_Beam_LINAC 1"),
      TPS_and_AI_Software = get_cif_at(ci_mod_any, "TPS_and_AI_Software 1"),
      Particle_and_SRS = get_cif_at(ci_mod_any, "Particle_and_SRS 1"),
      Brachytherapy_Hardware = get_cif_at(ci_mod_any, "Brachytherapy_Hardware 1"),
      gray_p = signif(ci_mod_any$Tests[1, "pv"], 4)
    ),
    modern_2015_2026_pred_any = list(
      clean_predicate = get_cif_at(ci15_pred_any, "0 1", times = c(3, 5, 8)),
      prior_recalled_predicate = get_cif_at(ci15_pred_any, "1 1", times = c(3, 5, 8)),
      gray_p = signif(ci15_pred_any$Tests[1, "pv"], 4)
    )
  ),
  fine_gray_models = list(
    full_ge2003_sw_augmented = extract_crr(fg_full_sw_aug),
    full_ge2003_hw_augmented = extract_crr(fg_full_hw_aug),
    full_ge2003_sw_official  = extract_crr(fg_full_sw_off),
    full_ge2003_hw_official  = extract_crr(fg_full_hw_off),
    known_pred_sw_augmented  = extract_crr(fg_kn_sw_aug),
    known_pred_hw_augmented  = extract_crr(fg_kn_hw_aug),
    known_pred_sw_official   = extract_crr(fg_kn_sw_off),
    dose_response_sw         = extract_crr(fg_dose_sw),
    dose_response_hw         = extract_crr(fg_dose_hw),
    modern_2015_2026_full_sw = extract_crr(fg15_full_sw),
    modern_2015_2026_full_hw = extract_crr(fg15_full_hw),
    modern_2015_2026_kn_sw   = extract_crr(fg15_kn_sw),
    modern_2015_2026_kn_hw   = extract_crr(fg15_kn_hw),
    modern_2015_2026_kn_sw_no_brachy = extract_crr(fg15_kn_sw_nb)
  ),
  cox_and_ag_models = list(
    cox_full_any = extract_cox(cox_full_any),
    cox_full_any_vendor_clustered = extract_cox(cox_full_any_cl),
    cox_full_any_frailty = extract_cox(cox_full_frailty),
    cox_full_sw_cause_specific = extract_cox(cox_full_sw),
    cox_full_hw_cause_specific = extract_cox(cox_full_hw),
    cox_dose_response_any = extract_cox(cox_dose_any),
    cox_modern_2015_2026_any = extract_cox(cox15_any),
    cox_modern_2015_2026_vendor_clustered = extract_cox(cox15_any_cl),
    cox_modern_2015_2026_ai_flags = extract_cox(cox15_ai),
    cox_tvc_post_clearance_any = extract_cox(cox_tvc_any),
    cox_tvc_post_clearance_sw  = extract_cox(cox_tvc_sw),
    cox_tvc_post_clearance_hw  = extract_cox(cox_tvc_hw),
    ag_recurrent_full_device_clustered = extract_cox(ag_full_any),
    ag_recurrent_full_vendor_clustered = extract_cox(ag_full_mfr),
    ag_recurrent_full_sw = extract_cox(ag_full_sw),
    ag_recurrent_full_sw_modality_stratified = extract_cox(ag_full_sw_mod_strata),
    ag_recurrent_modern_2015_2026 = extract_cox(ag15_any),
    cox_post2019_asr_free = extract_cox(cox19_any),
    cox_2hop_ancestry = extract_cox(cox_2hop),
    cox_piecewise_0_to_3yr = extract_cox(cox_early_0_3),
    cox_piecewise_gt_3yr   = extract_cox(cox_late_gt3),
    cox_full_manufacturer_stratified = extract_cox(cox_full_mfr_strata),
    cox_full_manufacturer_modality_stratified = extract_cox(cox_full_mfr_mod_strata),
    cox_full_mfr_mod_npred_nsyr = extract_cox(cox_full_mfr_mod_npred_nsyr),
    cox_full_npred_adjusted = extract_cox(cox_full_npred_adj),
    cox_modern_manufacturer_stratified = extract_cox(cox15_mfr_strata),
    cox_modern_manufacturer_modality_stratified = extract_cox(cox15_mfr_mod_strata),
    cox_named_manufacturer_stratified = extract_cox(cox_named_mfr_strata),
    cox_software_modality_stratified = extract_cox(cox_sw_mod_strata),
    cox_software_manufacturer_modality_stratified = extract_cox(cox_sw_mfr_mod_strata),
    cox_modern_software_modality_stratified = extract_cox(cox15_sw_mod_strata),
    cox_clearance_year_spline = extract_cox(cox_year_spline),
    cox_lineage_clustered = if (is.null(cox_lineage)) NULL else extract_cox(cox_lineage),
    firth_modern_software_excluding_brachy = extract_firth(firth_modern_sw),
    ph_diagnostics = list(global_p = ph_p_global, pred_prior_p = ph_p_pred)
  ),
  standardized_risk_difference = std_cif,
  cif_plot_curves = list(
    pred_aug = export_cif_curves(ci_pred_aug),
    pred_any = export_cif_curves(ci_pred_any),
    mod_aug  = export_cif_curves(ci_mod_aug),
    mod_any  = export_cif_curves(ci_mod_any),
    modern15_pred_any = export_cif_curves(ci15_pred_any)
  )
)

write_json(results, file.path(res_dir, "stage1c_survival_r_results.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")

# Save R session info to _WORK/06_verification/r_session_info.txt
ver_dir <- file.path(art_dir, "_WORK", "06_verification")
dir.create(ver_dir, showWarnings = FALSE, recursive = TRUE)
capture.output(sessionInfo(), file = file.path(ver_dir, "r_session_info.txt"))

cat("=== R SURVIVAL & FINE-GRAY SUMMARY ===\n")
cat("Full >=2003 N=", nrow(surv), "Events=", sum(surv$event_any), "SW_aug=", sum(surv$cr_status_augmented==1), "HW_aug=", sum(surv$cr_status_augmented==2), "\n")
cat("FG Full SW (pred_prior):", results$fine_gray_models$full_ge2003_sw_augmented$pred_prior$sHR,
    "CI:", results$fine_gray_models$full_ge2003_sw_augmented$pred_prior$ci95_low, "-", results$fine_gray_models$full_ge2003_sw_augmented$pred_prior$ci95_high,
    "p=", results$fine_gray_models$full_ge2003_sw_augmented$pred_prior$p_value, "\n")
cat("FG Full HW (pred_prior):", results$fine_gray_models$full_ge2003_hw_augmented$pred_prior$sHR,
    "CI:", results$fine_gray_models$full_ge2003_hw_augmented$pred_prior$ci95_low, "-", results$fine_gray_models$full_ge2003_hw_augmented$pred_prior$ci95_high,
    "p=", results$fine_gray_models$full_ge2003_hw_augmented$pred_prior$p_value, "\n")
cat("Cox Full Any (pred_prior):", results$cox_and_ag_models$cox_full_any$pred_prior$HR,
    "CI:", results$cox_and_ag_models$cox_full_any$pred_prior$ci95_low, "-", results$cox_and_ag_models$cox_full_any$pred_prior$ci95_high,
    "p=", results$cox_and_ag_models$cox_full_any$pred_prior$p_value, "\n")
cat("AG Recurrent (pred_prior):", results$cox_and_ag_models$ag_recurrent_full_device_clustered$pred_prior$HR,
    "CI:", results$cox_and_ag_models$ag_recurrent_full_device_clustered$pred_prior$ci95_low, "-", results$cox_and_ag_models$ag_recurrent_full_device_clustered$pred_prior$ci95_high,
    "p=", results$cox_and_ag_models$ag_recurrent_full_device_clustered$pred_prior$p_value, "\n")
cat("TVC Post-Clearance Pred Recall (Any):", results$cox_and_ag_models$cox_tvc_post_clearance_any$post_pred_recalled_tvc$HR,
    "CI:", results$cox_and_ag_models$cox_tvc_post_clearance_any$post_pred_recalled_tvc$ci95_low, "-", results$cox_and_ag_models$cox_tvc_post_clearance_any$post_pred_recalled_tvc$ci95_high,
    "p=", results$cox_and_ag_models$cox_tvc_post_clearance_any$post_pred_recalled_tvc$p_value, "\n")
cat("Modern 2015-2026 Cox Any (pred_prior):", results$cox_and_ag_models$cox_modern_2015_2026_any$pred_prior$HR,
    "CI:", results$cox_and_ag_models$cox_modern_2015_2026_any$pred_prior$ci95_low, "-", results$cox_and_ag_models$cox_modern_2015_2026_any$pred_prior$ci95_high,
    "p=", results$cox_and_ag_models$cox_modern_2015_2026_any$pred_prior$p_value, "\n")
cat("Dose-Response Cox Any: 1 pred HR=", results$cox_and_ag_models$cox_dose_response_any$pred_cnt_1$HR,
    " | >=2 preds HR=", results$cox_and_ag_models$cox_dose_response_any$pred_cnt_2p$HR, "\n")
