# Historical sensitivity script. Run only with its own versioned inputs.
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
})

set.seed(20260709)

root <- normalizePath(".")
out_dir <- file.path(root, "02_model_outputs", "joint_mri_pairwise_three_marker")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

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
std <- function(x) {
  x <- safe_num(x)
  s <- sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - m) / s
}
find_coef <- function(sm, z) {
  opts <- c(paste0("time_from_first_dti_years:", z), paste0(z, ":time_from_first_dti_years"))
  hit <- opts[opts %in% rownames(sm)]
  if (length(hit) == 0) return(c(beta = NA, SE = NA, p_value = NA))
  term <- hit[1]
  pcol <- if ("Pr(>|t|)" %in% colnames(sm)) "Pr(>|t|)" else stop("Missing Satterthwaite P")
  c(beta = sm[term, "Estimate"], SE = sm[term, "Std. Error"], p_value = sm[term, pcol])
}

cog <- read.csv(file.path(root, "02_model_outputs", "input_data", "adni_total_rebuilt_post_imaging_cognition_outcome_long.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
covars <- read.csv(file.path(root, "02_model_outputs", "input_data", "rerun_subject_covariates_dxsum_three_imaging_diagnosis_fixed.csv"),
                   stringsAsFactors = FALSE, check.names = FALSE)
cog$RID <- as.integer(cog$RID)
covars$RID <- as.integer(covars$RID)
stopifnot(!anyNA(covars$RID),!anyDuplicated(covars$RID))
cog$time_from_first_dti_years <- safe_num(cog$time_from_first_dti_years)
cog$value <- safe_num(cog$value)

covars$baseline_diagnosis_dxsum[is.na(covars$baseline_diagnosis_dxsum) | covars$baseline_diagnosis_dxsum == ""] <- "Missing/unknown"
covars$baseline_diagnosis_dxsum <- factor(covars$baseline_diagnosis_dxsum)
if ("CN" %in% levels(covars$baseline_diagnosis_dxsum)) covars$baseline_diagnosis_dxsum <- relevel(covars$baseline_diagnosis_dxsum, "CN")

for (v in present(covars, c("first_dti_age", "female", "educ", "apoe4_carrier", "first_dti_time_from_dnam_years",
                            "baseline_cdr_cdrsb", "baseline_cog_ADNI_MEM", "first_bag",
                            "first_fwf_single_shell_b1000", "first_psmd"))) {
  covars[[v]] <- safe_num(covars[[v]])
}

markers <- data.frame(
  marker_var = c("first_bag", "first_fwf_single_shell_b1000", "first_psmd"),
  marker = c("BAG", "FWF single-shell", "PSMD"),
  stringsAsFactors = FALSE
)
model_sets <- list(
  "BAG+FWF" = c("first_bag", "first_fwf_single_shell_b1000"),
  "BAG+PSMD" = c("first_bag", "first_psmd"),
  "FWF+PSMD" = c("first_fwf_single_shell_b1000", "first_psmd"),
  "BAG+FWF+PSMD" = c("first_bag", "first_fwf_single_shell_b1000", "first_psmd")
)
outcomes <- data.frame(
  outcome = c("cdr_cdrsb", "cog_ADNI_MEM"),
  baseline = c("baseline_cdr_cdrsb", "baseline_cog_ADNI_MEM"),
  stringsAsFactors = FALSE
)

make_ydata <- function(outcome) {
  d <- cog[cog$outcome == outcome, c("RID", "time_from_first_dti_years", "value")]
  names(d)[names(d) == "value"] <- outcome
  merge(d, covars, by = "RID", all.x = TRUE)
}

core_covars <- function(outcome) {
  b <- outcomes$baseline[outcomes$outcome == outcome][1]
  present(covars, c("first_dti_age", "female", "educ", "apoe4_carrier",
                    "baseline_diagnosis_dxsum", "first_dti_time_from_dnam_years", b))
}

fit_joint <- function(outcome, model_name, marker_vars) {
  d <- make_ydata(outcome)
  covs <- core_covars(outcome)
  cols <- unique(c("RID", "time_from_first_dti_years", outcome, marker_vars, covs))
  d <- d[, present(d, cols), drop = FALSE]
  d <- d[complete.cases(d), , drop = FALSE]
  nsub <- length(unique(d$RID)); nobs <- nrow(d)
  if (nsub < 40 || nobs < 100) {
    return(data.frame(outcome = outcome, joint_model = model_name,
                      marker_var = marker_vars, marker = markers$marker[match(marker_vars, markers$marker_var)],
                      beta = NA, SE = NA, CI_lower = NA, CI_upper = NA, p_value = NA,
                      n_participants = nsub, n_observations = nobs, random_effects = "skipped",
                      convergence_status = "insufficient data"))
  }
  for (v in marker_vars) d[[paste0(v, "_z")]] <- std(d[[v]])
  rhs_markers <- paste(paste0("time_from_first_dti_years * ", marker_vars, "_z"), collapse = " + ")
  rhs_cov <- if (length(covs) > 0) paste("+", paste(covs, collapse = " + ")) else ""
  rs <- as.formula(paste(outcome, "~", rhs_markers, rhs_cov, "+ (time_from_first_dti_years | RID)"))
  ri <- as.formula(paste(outcome, "~", rhs_markers, rhs_cov, "+ (1 | RID)"))
  warn <- character()
  fit <- tryCatch(withCallingHandlers(lmer(rs, data = d, REML = FALSE, control = lmerControl(check.conv.singular = "ignore")),
                                      warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
                  error = function(e) NULL)
  re <- "random intercept plus slope"; conv <- "fit returned or pending; inspect diagnostics"
  if (is.null(fit) || isSingular(fit, tol = 1e-4)) {
    if (!is.null(fit) && isSingular(fit, tol = 1e-4)) conv <- "singular; random-intercept model used"
    fit <- tryCatch(withCallingHandlers(lmer(ri, data = d, REML = FALSE),
                                        warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
                    error = function(e) NULL)
    re <- "random intercept"
  }
  if (is.null(fit)) {
    return(data.frame(outcome = outcome, joint_model = model_name,
                      marker_var = marker_vars, marker = markers$marker[match(marker_vars, markers$marker_var)],
                      beta = NA, SE = NA, CI_lower = NA, CI_upper = NA, p_value = NA,
                      n_participants = nsub, n_observations = nobs, random_effects = re,
                      convergence_status = "failed", warning_flag = paste(unique(warn), collapse = " | ")))
  }
  stopifnot(is.null(attr(lme4::getME(fit,"X"),"col.dropped")))
  sm <- coef(summary(fit))
  rows <- lapply(marker_vars, function(v) {
    z <- paste0(v, "_z")
    co <- find_coef(sm, z)
    data.frame(outcome = outcome, joint_model = model_name, marker_var = v,
               marker = markers$marker[match(v, markers$marker_var)],
               beta = as.numeric(co["beta"]), SE = as.numeric(co["SE"]),
               CI_lower = as.numeric(co["beta"]) - 1.96 * as.numeric(co["SE"]),
               CI_upper = as.numeric(co["beta"]) + 1.96 * as.numeric(co["SE"]),
               p_value = as.numeric(co["p_value"]), n_participants = nsub, n_observations = nobs,
               AIC = AIC(fit), BIC = BIC(fit), random_effects = re, convergence_status = conv,
               warning_flag = paste(unique(warn), collapse = " | "))
  })
  do.call(rbind, rows)
}

joint <- rbind_fill(lapply(outcomes$outcome, function(y) {
  rbind_fill(lapply(names(model_sets), function(nm) fit_joint(y, nm, model_sets[[nm]])))
}))
joint$q_value <- NA_real_
for (key in unique(paste(joint$outcome, joint$joint_model, sep = "||"))) {
  idx <- paste(joint$outcome, joint$joint_model, sep = "||") == key
  joint$q_value[idx] <- p.adjust(joint$p_value[idx], method = "BH")
}
write.csv(joint, file.path(out_dir, "joint_MRI_pairwise_three_marker_LMM_results.csv"), row.names = FALSE)

vif_rows <- list()
for (y in outcomes$outcome) {
  yd <- make_ydata(y)
  covs <- core_covars(y)
  for (nm in names(model_sets)) {
    marker_vars <- model_sets[[nm]]
    d <- yd[, present(yd, unique(c("RID", marker_vars, covs))), drop = FALSE]
    d <- d[!duplicated(d$RID), , drop = FALSE]
    d <- d[complete.cases(d), , drop = FALSE]
    for (v in marker_vars) d[[paste0(v, "_z")]] <- std(d[[v]])
    for (v in marker_vars) {
      target <- paste0(v, "_z")
      others <- setdiff(paste0(marker_vars, "_z"), target)
      rhs <- paste(c(others, covs), collapse = " + ")
      fit <- tryCatch(lm(as.formula(paste(target, "~", rhs)), data = d), error = function(e) NULL)
      r2 <- if (is.null(fit)) NA_real_ else summary(fit)$r.squared
      vif <- ifelse(is.finite(r2) && r2 < 1, 1 / (1 - r2), NA_real_)
      vif_rows[[length(vif_rows) + 1]] <- data.frame(outcome = y, joint_model = nm,
        marker_var = v, marker = markers$marker[match(v, markers$marker_var)],
        n = nrow(d), R2_from_other_predictors = r2, VIF = vif)
    }
  }
}
write.csv(rbind_fill(vif_rows), file.path(out_dir, "joint_MRI_pairwise_three_marker_VIF.csv"), row.names = FALSE)

message("Done pairwise/three-marker joint MRI outputs: ", out_dir)
