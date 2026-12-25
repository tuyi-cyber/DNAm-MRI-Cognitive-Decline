# Historical sensitivity script. Run only with its own versioned inputs.
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(ggplot2)
  library(readxl)
})

set.seed(20260605)

project_dir <- normalizePath(".")
stopifnot(nzchar(project_dir))
core_dir <- normalizePath("00_inputs")
stopifnot(nzchar(core_dir))
out_dir <- file.path(project_dir, "02_model_outputs", "dnam_technical_age_residual_sensitivity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

input_cog <- file.path(project_dir, "02_model_outputs", "input_data", "adni_total_rebuilt_post_imaging_cognition_outcome_long.csv")
input_dx <- file.path(project_dir, "02_model_outputs", "input_data", "adni_total_rebuilt_subject_anchor_dxsum_diagnosis_fixed.csv")
input_anchor <- file.path(core_dir, "imaging_BAG_source_vs_anchor_merge.csv")
covar_path <- file.path(project_dir, "02_model_outputs", "input_data", "rerun_subject_covariates_dxsum_three_imaging_diagnosis_fixed.csv")
table2_path <- file.path(project_dir, "02_model_outputs", "final_rebuilt_focused_BAG_FWF_PSMD_DNAm", "primary_LMM_CDRSB_ADNIMEM_MMSE.csv")
final_out <- file.path(project_dir, "02_model_outputs", "final_rebuilt_focused_BAG_FWF_PSMD_DNAm")

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
present <- function(d, cols) {
  miss <- setdiff(cols,names(d))
  if(length(miss)) stop("Missing required field(s): ",paste(miss,collapse=", "))
  cols
}
rbind_fill <- function(items) {
  items <- Filter(Negate(is.null), items)
  if (length(items) == 0) return(data.frame())
  all_cols <- unique(unlist(lapply(items, names), use.names = FALSE))
  filled <- lapply(items, function(x) {
    for (col in setdiff(all_cols, names(x))) x[[col]] <- NA
    x[, all_cols, drop = FALSE]
  })
  do.call(rbind, filled)
}
fmt <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))

failures <- list()
log_failure <- function(context, outcome, marker, model_name, reason, nsub = NA, nobs = NA) {
  failures[[length(failures) + 1]] <<- data.frame(
    context = context, outcome = outcome, marker = marker, model_name = model_name,
    reason = reason, n_participants = nsub, n_observations = nobs, stringsAsFactors = FALSE
  )
}

clock_vars <- c("horvath2013", "hannum", "dnamphenoage", "grimage", "grimage2", "dunedinpace", "skinandblood", "pcbrainage")
clock_labels <- c(
  horvath2013 = "Horvath2013", hannum = "Hannum", dnamphenoage = "DNAm PhenoAge",
  grimage = "GrimAge", grimage2 = "GrimAge2", dunedinpace = "DunedinPACE",
  skinandblood = "Skin and Blood", pcbrainage = "PCBrainAge"
)
mri_specs <- data.frame(
  marker_var = c("first_bag", "first_fwf_single_shell_b1000", "first_psmd"),
  marker = c("BAG", "FWF single-shell", "PSMD"),
  domain = "MRI marker",
  stringsAsFactors = FALSE
)
clock_specs <- data.frame(marker_var = clock_vars, marker = unname(clock_labels[clock_vars]), domain = "DNAm clock", stringsAsFactors = FALSE)
outcome_specs <- data.frame(
  outcome = c("cdr_cdrsb", "cog_ADNI_MEM", "mmse_mmscore", "cog_ADNI_EF", "adas_total13", "neurobat_ravlt_immediate_sum_1_5"),
  label = c("CDR-SB", "ADNI-MEM", "MMSE", "ADNI-EF", "ADAS-Cog13", "RAVLT immediate recall"),
  baseline = c("baseline_cdr_cdrsb", "baseline_cog_ADNI_MEM", "baseline_mmse_mmscore", "baseline_cog_ADNI_EF", "baseline_adas_total13", "baseline_neurobat_ravlt_immediate_sum_1_5"),
  higher_worse = c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)

cog <- read.csv(input_cog, stringsAsFactors = FALSE, check.names = FALSE)
dx <- read.csv(input_dx, stringsAsFactors = FALSE, check.names = FALSE)
anchor <- read.csv(input_anchor, stringsAsFactors = FALSE, check.names = FALSE)
covars <- read.csv(covar_path, stringsAsFactors = FALSE, check.names = FALSE)
table2 <- read.csv(table2_path, stringsAsFactors = FALSE, check.names = FALSE)

cog$RID <- as.integer(cog$RID)
cog$cog_date <- as.Date(cog$cog_date)
cog$time_from_first_dti_years <- safe_num(cog$time_from_first_dti_years)
cog$value <- safe_num(cog$value)
anchor$RID <- as.integer(anchor$RID)
covars$RID <- as.integer(covars$RID)
stopifnot(!anyNA(covars$RID),!anyDuplicated(covars$RID))

# Add DNAm technical variables from final anchor. Do not infer unavailable cell composition.
tech_cols <- intersect(names(anchor), c("RID", "dnam_barcode", "barcodes", "PlateNumber", "Array", "Slide", "Phase"))
tech_anchor <- anchor[, tech_cols, drop = FALSE]
for (nm in setdiff(names(tech_anchor), "RID")) {
  if (!nm %in% names(covars)) covars <- merge(covars, tech_anchor[, c("RID", nm)], by = "RID", all.x = TRUE)
}

stopifnot("baseline_diagnosis_dxsum" %in% names(covars))

for (i in seq_len(nrow(outcome_specs))) {
  y <- outcome_specs$outcome[i]
  bname <- outcome_specs$baseline[i]
  if (!bname %in% names(covars)) {
    b <- cog[cog$outcome == y, ]
    b <- b[order(b$RID, b$time_from_first_dti_years), ]
    b <- b[!duplicated(b$RID), c("RID", "value")]
    names(b)[2] <- bname
    covars <- merge(covars, b, by = "RID", all.x = TRUE)
  }
}

num_vars <- intersect(c(
  clock_vars, mri_specs$marker_var, "dnam_age_at_blood", "first_dti_age", "female",
  "first_dti_time_from_dnam_years", "educ", "apoe4", "apoe4_carrier",
  outcome_specs$baseline, "amy_pet_centiloids", "csf_ab42_ab40_bl", "csf_ptau_bl"
), names(covars))
for (v in num_vars) covars[[v]] <- safe_num(covars[[v]])
if ("baseline_diagnosis_dxsum" %in% names(covars)) {
  covars$baseline_diagnosis_dxsum[is.na(covars$baseline_diagnosis_dxsum) | covars$baseline_diagnosis_dxsum == ""] <- "Missing/unknown"
  covars$baseline_diagnosis_dxsum <- factor(covars$baseline_diagnosis_dxsum)
  if ("CN" %in% levels(covars$baseline_diagnosis_dxsum)) covars$baseline_diagnosis_dxsum <- relevel(covars$baseline_diagnosis_dxsum, "CN")
}
if ("PlateNumber" %in% names(covars)) covars$PlateNumber <- factor(covars$PlateNumber)
if ("Array" %in% names(covars)) covars$Array <- factor(covars$Array)
if ("Slide" %in% names(covars)) covars$Slide <- factor(covars$Slide)
if ("Phase" %in% names(covars)) covars$Phase <- factor(covars$Phase)
covars$amyloid_pet_positive <- if ("amy_pet_centiloids" %in% names(covars)) as.integer(covars$amy_pet_centiloids >= 24) else NA_integer_

make_ydata <- function(outcome) {
  d <- cog[cog$outcome == outcome, c("RID", "cog_date", "time_from_first_dti_years", "value")]
  d <- merge(d, covars, by = "RID", all.x = TRUE)
  d[[outcome]] <- d$value
  d
}

std_var <- function(d, var) {
  x <- safe_num(d[[var]])
  s <- sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) s <- 1
  d[[paste0(var, "_z")]] <- (x - m) / s
  d
}

core_covars <- function(outcome, d = covars) {
  b <- outcome_specs$baseline[outcome_specs$outcome == outcome]
  present(d, c("first_dti_age", "female", "educ", "apoe4_carrier", "baseline_diagnosis_dxsum", "first_dti_time_from_dnam_years", b))
}

fit_lmm <- function(d, outcome, marker_var, marker, domain, covars_list, context = "LMM", model_name = "Model", force_ri = FALSE) {
  covars_list <- present(d, covars_list)
  # Drop factor covariates with <2 observed levels.
  keep_cov <- c()
  for (cv in covars_list) {
    x <- d[[cv]]
    if (is.factor(x) || is.character(x)) {
      if (length(unique(x[!is.na(x)])) >= 2) keep_cov <- c(keep_cov, cv)
    } else {
      keep_cov <- c(keep_cov, cv)
    }
  }
  if(!identical(keep_cov,covars_list)) stop("Constant factor in the requested model")
  d <- std_var(d, marker_var)
  z <- paste0(marker_var, "_z")
  cols <- unique(c("RID", "time_from_first_dti_years", outcome, z, covars_list))
  d <- d[, present(d, cols), drop = FALSE]
  d <- d[complete.cases(d), ]
  nsub <- length(unique(d$RID))
  nobs <- nrow(d)
  if (nsub < 20 || nobs < 40) {
    log_failure(context, outcome, marker, model_name, "insufficient data", nsub, nobs)
    return(data.frame(outcome = outcome, marker = marker, marker_var = marker_var, domain = domain,
                      beta = NA, SE = NA, CI_lower = NA, CI_upper = NA, p_value = NA,
                      n_participants = nsub, n_observations = nobs,
                      random_effects = "skipped", convergence_status = "insufficient data",
                      warning_flag = "", stringsAsFactors = FALSE))
  }
  rhs_cov <- if (length(covars_list) > 0) paste("+", paste(covars_list, collapse = " + ")) else ""
  rs <- as.formula(paste(outcome, "~ time_from_first_dti_years *", z, rhs_cov, "+ (time_from_first_dti_years | RID)"))
  ri <- as.formula(paste(outcome, "~ time_from_first_dti_years *", z, rhs_cov, "+ (1 | RID)"))
  warn <- character()
  fit <- NULL
  re <- "random intercept plus slope"
  conv <- "fit returned or pending; inspect diagnostics"
  if (!force_ri) {
    fit <- tryCatch(withCallingHandlers(lmer(rs, data = d, REML = FALSE, control = lmerControl(check.conv.singular = "ignore")),
                                        warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
                    error = function(e) { warn <<- c(warn, conditionMessage(e)); NULL })
  }
  if (force_ri || is.null(fit) || isSingular(fit, tol = 1e-4)) {
    if (!is.null(fit) && isSingular(fit, tol = 1e-4)) conv <- "singular; random-intercept model used"
    if (is.null(fit) && length(warn) > 0) conv <- "random-intercept fallback after failure"
    fit <- tryCatch(withCallingHandlers(lmer(ri, data = d, REML = FALSE),
                                        warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
                    error = function(e) { warn <<- c(warn, conditionMessage(e)); NULL })
    re <- "random intercept"
  }
  z <- paste0(marker_var, "_z")
  term <- paste0("time_from_first_dti_years:", z)
  if (!is.null(fit) && !term %in% rownames(summary(fit)$coefficients)) {
    alt <- paste0(z, ":time_from_first_dti_years")
    if (alt %in% rownames(summary(fit)$coefficients)) term <- alt
  }
  if (is.null(fit) || !term %in% rownames(summary(fit)$coefficients)) {
    log_failure(context, outcome, marker, model_name, paste("term unavailable", paste(warn, collapse = " | ")), nsub, nobs)
    return(data.frame(outcome = outcome, marker = marker, marker_var = marker_var, domain = domain,
                      beta = NA, SE = NA, CI_lower = NA, CI_upper = NA, p_value = NA,
                      n_participants = nsub, n_observations = nobs,
                      random_effects = "failed", convergence_status = "failed",
                      warning_flag = paste(unique(warn), collapse = " | "), stringsAsFactors = FALSE))
  }
  sm <- summary(fit)$coefficients
  beta <- sm[term, "Estimate"]
  se <- sm[term, "Std. Error"]
  pcol <- if ("Pr(>|t|)" %in% colnames(sm)) "Pr(>|t|)" else stop("Missing Satterthwaite P")
  data.frame(outcome = outcome, marker = marker, marker_var = marker_var, domain = domain,
             beta = beta, SE = se, CI_lower = beta - 1.96 * se, CI_upper = beta + 1.96 * se,
             p_value = sm[term, pcol], n_participants = nsub, n_observations = nobs,
             random_effects = re, convergence_status = conv, warning_flag = paste(unique(warn), collapse = " | "),
             stringsAsFactors = FALSE)
}

model_frame_stats <- function(outcome, marker_var, marker, covars_list) {
  d <- make_ydata(outcome)
  d <- std_var(d, marker_var)
  z <- paste0(marker_var, "_z")
  cols <- unique(c("RID", "time_from_first_dti_years", outcome, z, covars_list))
  d <- d[, present(d, cols), drop = FALSE]
  d <- d[complete.cases(d), ]
  vals <- aggregate(time_from_first_dti_years ~ RID, d, function(x) length(x))
  names(vals)[2] <- "n_obs"
  vals$n_followup_visits <- aggregate(time_from_first_dti_years ~ RID, d, function(x) sum(x > 0))$time_from_first_dti_years
  vals$max_followup_years <- aggregate(time_from_first_dti_years ~ RID, d, function(x) max(x, na.rm = TRUE))$time_from_first_dti_years
  data.frame(
    outcome = outcome, marker = marker, marker_var = marker_var,
    n_participants = length(unique(d$RID)), n_observations = nrow(d),
    total_followup_visits = sum(vals$n_followup_visits, na.rm = TRUE),
    median_followup_visits_per_participant = median(vals$n_followup_visits, na.rm = TRUE),
    median_followup_time_years = median(vals$max_followup_years, na.rm = TRUE),
    max_followup_time_years = max(vals$max_followup_years, na.rm = TRUE),
    marker_specific_complete_case_N = length(unique(d$RID)),
    stringsAsFactors = FALSE
  )
}

# Sample derivation and coverage.
sample_rows <- list()
marker_specs_table2 <- rbind(clock_specs, mri_specs)
for (y in c("cdr_cdrsb", "cog_ADNI_MEM")) {
  for (j in seq_len(nrow(marker_specs_table2))) {
    sample_rows[[length(sample_rows) + 1]] <- model_frame_stats(y, marker_specs_table2$marker_var[j], marker_specs_table2$marker[j], core_covars(y))
  }
}
sample_audit <- rbind_fill(sample_rows)
common_rows <- list()
for (y in c("cdr_cdrsb", "cog_ADNI_MEM")) {
  d <- make_ydata(y)
  cov_list <- core_covars(y)
  cols <- unique(c("RID", "time_from_first_dti_years", y, mri_specs$marker_var, cov_list))
  dc <- d[, present(d, cols), drop = FALSE]
  dc <- dc[complete.cases(dc), ]
  common_n <- length(unique(dc$RID))
  common_obs <- nrow(dc)
  sample_audit$common_focused_MRI_N[sample_audit$outcome == y] <- common_n
  sample_audit$common_focused_MRI_observations[sample_audit$outcome == y] <- common_obs
}
write.csv(sample_audit, file.path(out_dir, "sample_derivation_audit.csv"), row.names = FALSE)

flow <- data.frame(
  step = c(
    "Initial participants with available blood DNAm clocks in anchor table",
    "Post-DNAm DTI/T1 imaging anchor available",
    "Post-imaging CDR-SB observations available",
    "Core covariates available for CDR-SB model, before marker-specific filtering",
    "BAG marker-specific CDR-SB complete-case sample",
    "FWF single-shell marker-specific CDR-SB complete-case sample",
    "PSMD marker-specific CDR-SB complete-case sample",
    "Common focused-MRI CDR-SB sample"
  ),
  n_participants = NA_integer_,
  notes = c(
    "RID-level DNAm-imaging anchor",
    "At least one post-DNAm DTI or T1/BAG image identifier/date available",
    "At least one CDR-SB row after imaging baseline",
    "Complete core covariates and CDR-SB rows; marker not required",
    "Table 2 marker-specific complete-case model",
    "Table 2 marker-specific complete-case model",
    "Table 2 marker-specific complete-case model",
    "Complete BAG, FWF single-shell, PSMD, core covariates, and CDR-SB rows"
  ),
  stringsAsFactors = FALSE
)
flow$n_participants[1] <- nrow(anchor)
flow$n_participants[2] <- length(unique(anchor$RID[(!is.na(anchor$first_dti_image_id) & anchor$first_dti_image_id != "") | (!is.na(anchor$first_bag_image_id) & anchor$first_bag_image_id != "")]))
flow$n_participants[3] <- length(unique(cog$RID[cog$outcome == "cdr_cdrsb" & !is.na(cog$value)]))
d_cdr <- make_ydata("cdr_cdrsb")
core_cdr <- core_covars("cdr_cdrsb")
d_core <- d_cdr[, present(d_cdr, c("RID", "cdr_cdrsb", "time_from_first_dti_years", core_cdr)), drop = FALSE]
flow$n_participants[4] <- length(unique(d_core$RID[complete.cases(d_core)]))
flow$n_participants[5] <- sample_audit$n_participants[sample_audit$outcome == "cdr_cdrsb" & sample_audit$marker == "BAG"]
flow$n_participants[6] <- sample_audit$n_participants[sample_audit$outcome == "cdr_cdrsb" & sample_audit$marker == "FWF single-shell"]
flow$n_participants[7] <- sample_audit$n_participants[sample_audit$outcome == "cdr_cdrsb" & sample_audit$marker == "PSMD"]
flow$n_participants[8] <- unique(sample_audit$common_focused_MRI_N[sample_audit$outcome == "cdr_cdrsb"])[1]
write.csv(flow, file.path(out_dir, "legacy_coverage.csv"), row.names = FALSE)

# Technical covariate availability and models.
tech_candidates <- data.frame(
  source_file = input_anchor,
  variable_name = c("dnam_barcode", "barcodes", "PlateNumber", "Array", "Slide"),
  variable_role = c("sample/barcode identifier", "sample/barcode identifier", "methylation plate/batch proxy", "array/Sentrix position", "slide/Sentrix ID"),
  merge_key = "RID",
  nonmissing_anchor_N = NA_integer_,
  unique_values = NA_integer_,
  missing_rate_anchor = NA_real_,
  suitable_for_LMM_adjustment = c(FALSE, FALSE, TRUE, TRUE, FALSE),
  reason = c(
    "Identifier, not a covariate",
    "Identifier, not a covariate",
    "Complete and interpretable technical batch proxy",
    "Complete and interpretable array position covariate",
    "Too many sparse levels for stable adjustment"
  ),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(tech_candidates))) {
  v <- tech_candidates$variable_name[i]
  if (v %in% names(anchor)) {
    tech_candidates$nonmissing_anchor_N[i] <- sum(!is.na(anchor[[v]]) & anchor[[v]] != "")
    tech_candidates$unique_values[i] <- length(unique(anchor[[v]][!is.na(anchor[[v]]) & anchor[[v]] != ""]))
    tech_candidates$missing_rate_anchor[i] <- 1 - tech_candidates$nonmissing_anchor_N[i] / nrow(anchor)
  }
}
cell_row <- data.frame(
  source_file = "current final derived-clock/anchor files",
  variable_name = "methylation-estimated blood-cell composition",
  variable_role = "cell composition covariates",
  merge_key = "not available",
  nonmissing_anchor_N = 0,
  unique_values = 0,
  missing_rate_anchor = 1,
  suitable_for_LMM_adjustment = FALSE,
  reason = "No CD4T/CD8T/B cell/NK/monocyte/granulocyte composition estimates found in final derived-clock analytic files",
  stringsAsFactors = FALSE
)
tech_audit <- rbind(tech_candidates, cell_row)
write.csv(tech_audit, file.path(out_dir, "DNAm_technical_covariate_availability_audit.csv"), row.names = FALSE)

run_dnam_tech <- function(age_resid = FALSE) {
  rows <- list()
  for (y in c("cdr_cdrsb", "cog_ADNI_MEM")) {
    yd0 <- make_ydata(y)
    for (cv in clock_vars) {
      marker_var <- cv
      marker <- clock_labels[cv]
      yd <- yd0
      if (age_resid && cv != "dunedinpace") {
        resid_var <- paste0(cv, "_age_resid")
        # Residualize at RID level using covars, then merge back.
        tmp <- covars[, present(covars, c("RID", cv, "dnam_age_at_blood")), drop = FALSE]
        tmp <- tmp[complete.cases(tmp), ]
        tmp[[resid_var]] <- NA_real_
        fitr <- lm(as.formula(paste(cv, "~ dnam_age_at_blood")), data = tmp)
        tmp[[resid_var]] <- residuals(fitr)
        yd <- merge(yd, tmp[, c("RID", resid_var)], by = "RID", all.x = TRUE)
        marker_var <- resid_var
      } else if (age_resid && cv == "dunedinpace") {
        # DunedinPACE remains a raw pace measure.
        marker_var <- cv
      }
      base_cov <- core_covars(y, yd)
      model_defs <- list(
        "Model A: original main model" = base_cov,
        "Model B: main model + PlateNumber + Array" = unique(c(base_cov, "PlateNumber", "Array")),
        "Model C: main model + cell composition" = NULL,
        "Model D: main model + PlateNumber + Array + cell composition" = NULL
      )
      for (mn in names(model_defs)) {
        if (is.null(model_defs[[mn]])) {
          log_failure(ifelse(age_resid, "DNAm age-residual technical adjustment", "DNAm technical adjustment"), y, marker, mn, "cell composition unavailable", NA, NA)
          rows[[length(rows) + 1]] <- data.frame(outcome = y, marker = marker, marker_var = marker_var,
                                                 model_name = mn, adjustment = "not run: cell composition unavailable",
                                                 beta = NA, SE = NA, CI_lower = NA, CI_upper = NA, p_value = NA,
                                                 n_participants = NA, n_observations = NA, random_effects = "not run",
                                                 convergence_status = "cell composition unavailable", warning_flag = "",
                                                 stringsAsFactors = FALSE)
        } else {
          r <- fit_lmm(yd, y, marker_var, marker, "DNAm clock", model_defs[[mn]],
                       context = ifelse(age_resid, "DNAm age-residual technical adjustment", "DNAm technical adjustment"),
                       model_name = mn)
          r$model_name <- mn
          r$adjustment <- ifelse(mn == "Model A: original main model", "original main model", "PlateNumber + Array")
          rows[[length(rows) + 1]] <- r
        }
      }
    }
  }
  res <- rbind_fill(rows)
  res$q_value <- NA_real_
  for (key in unique(paste(res$outcome, res$model_name, sep = "||"))) {
    idx <- paste(res$outcome, res$model_name, sep = "||") == key
    res$q_value[idx] <- p.adjust(res$p_value[idx], "BH")
  }
  res
}
tech_lmm <- run_dnam_tech(FALSE)
write.csv(tech_lmm, file.path(out_dir, "DNAm_technical_adjusted_LMM_results.csv"), row.names = FALSE)
tech_lmm_resid <- run_dnam_tech(TRUE)
write.csv(tech_lmm_resid, file.path(out_dir, "DNAm_technical_adjusted_age_residual_LMM_results.csv"), row.names = FALSE)

# Clinical interpretability effect sizes and trajectory plot data.
t2_mri <- table2[table2$domain == "MRI marker" & table2$outcome %in% c("cdr_cdrsb", "cog_ADNI_MEM"), ]
effect_rows <- list()
for (i in seq_len(nrow(t2_mri))) {
  y <- t2_mri$outcome[i]
  marker <- t2_mri$marker[i]
  marker_var <- mri_specs$marker_var[mri_specs$marker == marker]
  max_follow <- sample_audit$max_followup_time_years[sample_audit$outcome == y & sample_audit$marker == marker]
  for (yr in c(1, 2, 3, 5)) {
    include <- yr <= max_follow
    effect_rows[[length(effect_rows) + 1]] <- data.frame(
      outcome = y, marker = marker, years = yr, included_followup_sufficient = include,
      beta_per_year_per_1SD = t2_mri$beta[i],
      cumulative_difference_per_1SD = t2_mri$beta[i] * yr,
      CI_lower_cumulative = t2_mri$CI_lower[i] * yr,
      CI_upper_cumulative = t2_mri$CI_upper[i] * yr,
      p_value = t2_mri$p_value[i],
      q_value = t2_mri$q_value[i],
      n_participants = t2_mri$n_participants[i],
      n_observations = t2_mri$n_observations[i],
      interpretation = ifelse(y == "cdr_cdrsb",
                              "Positive values indicate additional CDR-SB worsening per 1-SD higher marker.",
                              "Negative values indicate additional ADNI-MEM decline per 1-SD higher marker."),
      stringsAsFactors = FALSE
    )
  }
}
effects <- rbind_fill(effect_rows)
write.csv(effects, file.path(out_dir, "clinical_interpretability_effect_sizes.csv"), row.names = FALSE)

make_traj_plot <- function(outcome, filename_base) {
  df <- t2_mri[t2_mri$outcome == outcome, ]
  max_t <- min(5, max(sample_audit$max_followup_time_years[sample_audit$outcome == outcome & sample_audit$marker %in% df$marker], na.rm = TRUE))
  grid <- expand.grid(marker = df$marker, marker_z = c(-1, 0, 1), time_years = seq(0, max_t, length.out = 100), stringsAsFactors = FALSE)
  grid$beta <- df$beta[match(grid$marker, df$marker)]
  grid$predicted_marker_related_difference <- grid$beta * grid$marker_z * grid$time_years
  grid$Marker_level <- factor(grid$marker_z, levels = c(-1, 0, 1), labels = c("-1 SD", "Mean", "+1 SD"))
  ylab <- ifelse(outcome == "cdr_cdrsb", "Model-implied CDR-SB difference", "Model-implied ADNI-MEM difference")
  p <- ggplot(grid, aes(time_years, predicted_marker_related_difference, color = Marker_level, linetype = Marker_level)) +
    geom_hline(yintercept = 0, color = "grey70", linewidth = 0.4) +
    geom_line(linewidth = 1) +
    facet_wrap(~ marker, nrow = 1) +
    theme_minimal(base_size = 12) +
    scale_color_manual(values = c("#6B8EAD", "#777777", "#C4513B")) +
    labs(x = "Years from imaging baseline", y = ylab, color = "Marker level", linetype = "Marker level")
  ggsave(file.path(out_dir, paste0(filename_base, ".pdf")), p, width = 9, height = 3.8)
  ggsave(file.path(out_dir, paste0(filename_base, ".png")), p, width = 9, height = 3.8, dpi = 600)
  write.csv(grid, file.path(out_dir, paste0(filename_base, "_plot_data.csv")), row.names = FALSE)
}
make_traj_plot("cdr_cdrsb", "predicted_trajectory_CDRSB_BAG_FWF_PSMD")
make_traj_plot("cog_ADNI_MEM", "predicted_trajectory_ADNIMEM_BAG_FWF_PSMD")

# Diagnosis restrictions and interactions.
diagnosis_rows <- list()
for (y in c("cdr_cdrsb", "cog_ADNI_MEM")) {
  yd <- make_ydata(y)
  for (j in seq_len(nrow(mri_specs))) {
    marker_var <- mri_specs$marker_var[j]
    marker <- mri_specs$marker[j]
    restrictions <- list(
      "All participants" = rep(TRUE, nrow(yd)),
      "CN/MCI-only" = yd$baseline_diagnosis_dxsum %in% c("CN", "MCI"),
      "MCI-only" = yd$baseline_diagnosis_dxsum %in% c("MCI"),
      "CN-only" = yd$baseline_diagnosis_dxsum %in% c("CN"),
      "Amyloid-positive CN/MCI-only" = yd$baseline_diagnosis_dxsum %in% c("CN", "MCI") & yd$amyloid_pet_positive == 1
    )
    for (rn in names(restrictions)) {
      ds <- yd[restrictions[[rn]], ]
      cov_list <- core_covars(y, ds)
      if (rn %in% c("MCI-only", "CN-only")) cov_list <- setdiff(cov_list, "baseline_diagnosis_dxsum")
      r <- fit_lmm(ds, y, marker_var, marker, "MRI marker", cov_list, context = "Diagnosis restriction", model_name = rn)
      r$restriction <- rn
      diagnosis_rows[[length(diagnosis_rows) + 1]] <- r
    }
  }
}
diagnosis_res <- rbind_fill(diagnosis_rows)
diagnosis_res$q_value <- NA_real_
for (key in unique(paste(diagnosis_res$outcome, diagnosis_res$restriction, sep = "||"))) {
  idx <- paste(diagnosis_res$outcome, diagnosis_res$restriction, sep = "||") == key
  diagnosis_res$q_value[idx] <- p.adjust(diagnosis_res$p_value[idx], "BH")
}
all_beta <- diagnosis_res[diagnosis_res$restriction == "All participants", c("outcome", "marker", "beta")]
names(all_beta)[3] <- "all_participant_beta"
diagnosis_res <- merge(diagnosis_res, all_beta, by = c("outcome", "marker"), all.x = TRUE)
diagnosis_res$direction_consistent_with_all_participants <- sign(diagnosis_res$beta) == sign(diagnosis_res$all_participant_beta)
write.csv(diagnosis_res, file.path(out_dir, "diagnosis_restricted_LMM_results.csv"), row.names = FALSE)

interaction_rows <- list()
for (y in c("cdr_cdrsb", "cog_ADNI_MEM")) {
  yd <- make_ydata(y)
  for (j in seq_len(nrow(mri_specs))) {
    marker_var <- mri_specs$marker_var[j]
    marker <- mri_specs$marker[j]
    for (ivar in c("baseline_diagnosis_dxsum", "amyloid_pet_positive")) {
      d <- std_var(yd, marker_var)
      z <- paste0(marker_var, "_z")
      cov_list <- setdiff(core_covars(y, d), ivar)
      cols <- present(d, c("RID", "time_from_first_dti_years", y, z, ivar, cov_list))
      d <- d[, cols, drop = FALSE]
      d <- d[complete.cases(d), ]
      if (!ivar %in% names(d) || length(unique(d[[ivar]])) < 2 || length(unique(d$RID)) < 40) {
        log_failure("Diagnosis interaction", y, marker, paste("interaction with", ivar), "insufficient variation/data", length(unique(d$RID)), nrow(d))
        interaction_rows[[length(interaction_rows) + 1]] <- data.frame(outcome = y, marker = marker, interaction_variable = ivar, n_participants = length(unique(d$RID)), n_observations = nrow(d), p_interaction = NA, convergence_status = "insufficient data", stringsAsFactors = FALSE)
        next
      }
      rhs <- paste("time_from_first_dti_years *", z, "*", ivar)
      if (length(cov_list) > 0) rhs <- paste(rhs, "+", paste(present(d, cov_list), collapse = " + "))
      form <- as.formula(paste(y, "~", rhs, "+ (1 | RID)"))
      warn <- character()
      fit <- tryCatch(withCallingHandlers(lmer(form, data = d, REML = FALSE),
                                          warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
                      error = function(e) { warn <<- c(warn, conditionMessage(e)); NULL })
      p_int <- NA_real_
      status <- "failed"
      if (!is.null(fit)) {
        sm <- summary(fit)$coefficients
        terms <- rownames(sm)
        # Identify exactly the three-way design term, including both diagnosis columns.
        nm <- names(lme4::fixef(fit))
        X <- lme4::getME(fit,"X")
        labels <- attr(terms(lme4::nobars(formula(fit))),"term.labels")
        target <- c("time_from_first_dti_years",z,ivar)
        pos <- which(vapply(strsplit(labels,":",fixed=TRUE),setequal,logical(1),y=target))
        stopifnot(length(pos)==1L,is.null(attr(X,"col.dropped")))
        ix <- match(colnames(X)[attr(X,"assign")==pos],nm)
        k <- if (ivar=="baseline_diagnosis_dxsum") 2L else 1L
        stopifnot(length(ix)==k,!anyNA(ix),!anyDuplicated(ix))
        L <- diag(length(nm))[ix,,drop=FALSE]
        joint <- lmerTest::contestMD(lmerTest::as_lmerModLmerTest(fit),L,ddf="Satterthwaite")
        stopifnot(joint$NumDF==k)
        p_int <- joint[["Pr(>F)"]]
        message(paste(y,marker,ivar,"F",joint$"F value","df",k,joint$DenDF,"P",p_int))
        status <- "completed"
      } else {
        log_failure("Diagnosis interaction", y, marker, paste("interaction with", ivar), paste(warn, collapse = " | "), length(unique(d$RID)), nrow(d))
      }
      interaction_rows[[length(interaction_rows) + 1]] <- data.frame(outcome = y, marker = marker, interaction_variable = ivar, n_participants = length(unique(d$RID)), n_observations = nrow(d), p_interaction = p_int, convergence_status = status, warning_flag = paste(unique(warn), collapse = " | "), stringsAsFactors = FALSE)
    }
  }
}
interaction_res <- rbind_fill(interaction_rows)
interaction_res$q_value <- ave(interaction_res$p_interaction, interaction_res$outcome, interaction_res$interaction_variable, FUN = function(x) {stopifnot(length(x)==3L); p.adjust(x, "BH",n=3L)})
write.csv(interaction_res, file.path(out_dir, "diagnosis_interaction_LMM_results.csv"), row.names = FALSE)

make_forest <- function(outcome, file_base) {
  df <- diagnosis_res[diagnosis_res$outcome == outcome & diagnosis_res$restriction %in% c("All participants", "CN/MCI-only", "MCI-only", "CN-only", "Amyloid-positive CN/MCI-only"), ]
  df$restriction <- factor(df$restriction, levels = rev(c("All participants", "CN/MCI-only", "MCI-only", "CN-only", "Amyloid-positive CN/MCI-only")))
  p <- ggplot(df, aes(beta, restriction)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
    geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.18, color = "grey35") +
    geom_point(aes(shape = direction_consistent_with_all_participants), size = 2.3, color = "#2C5E7A") +
    facet_wrap(~ marker, ncol = 3, scales = "free_x") +
    theme_minimal(base_size = 11) +
    labs(x = "Time-by-marker beta", y = NULL, shape = "Direction consistent")
  ggsave(file.path(out_dir, paste0(file_base, ".pdf")), p, width = 9.5, height = 4.8)
  ggsave(file.path(out_dir, paste0(file_base, ".png")), p, width = 9.5, height = 4.8, dpi = 600)
}
make_forest("cdr_cdrsb", "forest_diagnosis_restricted_CDRSB")
make_forest("cog_ADNI_MEM", "forest_diagnosis_restricted_ADNIMEM")

write.csv(rbind_fill(failures), file.path(out_dir, "model_failure_log_issue_3_5_6_7.csv"), row.names = FALSE)
cat("Completed coverage, technical, cumulative effect and diagnosis analyses in", out_dir, "\n")
