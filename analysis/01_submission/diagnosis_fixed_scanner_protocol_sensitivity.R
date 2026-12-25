# Historical sensitivity script. Run only with its own versioned inputs.
#!/usr/bin/env Rscript

options(warn = 1)
set.seed(20260605)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(janitor)
  library(lubridate)
  library(stringr)
  library(lme4)
  library(lmerTest)
  library(tibble)
  library(tidyr)
  library(purrr)
})

out_dir <- file.path(normalizePath("."), "02_model_outputs", "scanner_protocol_sensitivity")
scanner_dir <- normalizePath("00_inputs")
scanner_cov_path <- file.path(scanner_dir, "scanner_protocol_covariates_for_analysis.csv")

project_dir <- normalizePath(".")
final_out_dir <- file.path(project_dir, "02_model_outputs", "final_rebuilt_focused_BAG_FWF_PSMD_DNAm")
table2_path <- file.path(final_out_dir, "primary_LMM_CDRSB_ADNIMEM_MMSE.csv")
mri_lmm_path <- file.path(final_out_dir, "MRI_marker_LMM_results.csv")
input_cog <- file.path(project_dir, "02_model_outputs", "input_data", "adni_total_rebuilt_post_imaging_cognition_outcome_long.csv")
input_dx <- file.path(project_dir, "02_model_outputs", "input_data", "adni_total_rebuilt_subject_anchor_dxsum_diagnosis_fixed.csv")
input_anchor <- file.path(project_dir, "02_model_outputs", "input_data", "adni_total_rebuilt_subject_anchor_dxsum_diagnosis_fixed.csv")
previous_rerun <- file.path(project_dir, "02_model_outputs", "input_data")
covar_path <- file.path(previous_rerun, "rerun_subject_covariates_dxsum_three_imaging_diagnosis_fixed.csv")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
safe_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  y <- suppressWarnings(as.Date(x))
  if (all(is.na(y))) y <- suppressWarnings(lubridate::ymd(x))
  y
}
present <- function(d, cols) {
  miss <- setdiff(cols,names(d))
  if(length(miss)) stop("Missing required field(s): ",paste(miss,collapse=", "))
  cols
}
write_csv_safe <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, path, row.names = FALSE, na = "")
}
clean_id <- function(x) {
  y <- as.character(x)
  y <- str_trim(y)
  y[y == "" | y == "NA"] <- NA_character_
  y
}
coalesce_cols_chr <- function(d, cols, default = NA_character_) {
  cols <- cols[cols %in% names(d)]
  if (length(cols) == 0) return(rep(default, nrow(d)))
  out <- as.character(d[[cols[1]]])
  if (length(cols) > 1) for (c in cols[-1]) out <- dplyr::coalesce(out, as.character(d[[c]]))
  out
}
coalesce_cols <- function(d, cols, default = NA) {
  cols <- cols[cols %in% names(d)]
  if (length(cols) == 0) return(rep(default, nrow(d)))
  out <- d[[cols[1]]]
  if (length(cols) > 1) for (c in cols[-1]) out <- dplyr::coalesce(out, d[[c]])
  out
}
is_bad_qc_text <- function(x) {
  s <- tolower(as.character(x))
  grepl("fail|poor|rescan|required|medical exclusion|medexcl|exclude|not pass", s)
}
is_pass_qc_text <- function(x) {
  s <- tolower(as.character(x))
  grepl("^1$|pass|passed|selected|true|ok|good", s) & !is_bad_qc_text(s)
}
flag_from_cols <- function(d, cols, positive_regex) {
  cols <- cols[cols %in% names(d)]
  if (length(cols) == 0) return(rep(NA_real_, nrow(d)))
  apply(d[, cols, drop = FALSE], 1, function(row) {
    vals <- row[!is.na(row) & as.character(row) != ""]
    if (length(vals) == 0) return(NA_real_)
    s <- tolower(paste(vals, collapse = " | "))
    nums <- suppressWarnings(as.numeric(vals))
    if (any(!is.na(nums) & nums == 1)) return(1)
    if (grepl(positive_regex, s)) return(1)
    if (any(!is.na(nums) & nums == 0)) return(0)
    if (grepl("no|none|false|pass|ok", s)) return(0)
    NA_real_
  })
}
std_var <- function(d, var) {
  x <- safe_num(d[[var]])
  s <- sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) s <- 1
  d[[paste0(var, "_z")]] <- (x - m) / s
  d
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

clock_vars <- c("horvath2013", "hannum", "dnamphenoage", "grimage", "grimage2", "dunedinpace", "skinandblood", "pcbrainage")
mri_specs <- data.frame(
  marker_var = c("first_bag", "first_fwf_single_shell_b1000", "first_psmd", "first_alps", "first_g_alps", "first_pved_total"),
  marker = c("BAG", "FWF single-shell", "PSMD", "ALPS", "G-ALPS", "PVeD"),
  marker_type = c("T1", "DTI", "DTI", "DTI", "DTI", "DTI"),
  stringsAsFactors = FALSE
)
main_mri_specs <- mri_specs[mri_specs$marker %in% c("BAG", "FWF single-shell", "PSMD"), ]
outcome_specs <- data.frame(
  outcome = c("cdr_cdrsb", "cog_ADNI_MEM", "mmse_mmscore", "cog_ADNI_EF", "adas_total13", "neurobat_ravlt_immediate_sum_1_5"),
  label = c("CDR-SB", "ADNI-MEM", "MMSE", "ADNI-EF", "ADAS-Cog13", "RAVLT immediate recall"),
  baseline = c("baseline_cdr_cdrsb", "baseline_cog_ADNI_MEM", "baseline_mmse_mmscore", "baseline_cog_ADNI_EF", "baseline_adas_total13", "baseline_neurobat_ravlt_immediate_sum_1_5"),
  higher_worse = c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)

message("Load final manuscript analysis inputs")
cog <- read.csv(input_cog, stringsAsFactors = FALSE, check.names = FALSE)
dx <- read.csv(input_dx, stringsAsFactors = FALSE, check.names = FALSE)
anchor <- read.csv(input_anchor, stringsAsFactors = FALSE, check.names = FALSE)
covars <- read.csv(covar_path, stringsAsFactors = FALSE, check.names = FALSE)
table2 <- read.csv(table2_path, stringsAsFactors = FALSE, check.names = FALSE)
mri_lmm <- read.csv(mri_lmm_path, stringsAsFactors = FALSE, check.names = FALSE)

cog$RID <- as.integer(cog$RID)
cog$cog_date <- as.Date(cog$cog_date)
cog$time_from_first_dti_years <- safe_num(cog$time_from_first_dti_years)
cog$value <- safe_num(cog$value)
dx$RID <- as.integer(dx$RID)
anchor$RID <- as.integer(anchor$RID)
covars$RID <- as.integer(covars$RID)
stopifnot(!anyNA(covars$RID),!anyDuplicated(covars$RID))

stopifnot("baseline_diagnosis_dxsum" %in% names(covars))

# Baseline cognitive scores, exactly as in final manuscript analysis.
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

for (v in intersect(c(mri_specs$marker_var, clock_vars, "dnam_age_at_blood", "first_dti_age", "female", "first_dti_time_from_dnam_years",
                      "educ", "apoe4", "apoe4_carrier", outcome_specs$baseline), names(covars))) {
  covars[[v]] <- safe_num(covars[[v]])
}
covars$baseline_diagnosis_dxsum <- factor(covars$baseline_diagnosis_dxsum)
if ("CN" %in% levels(covars$baseline_diagnosis_dxsum)) covars$baseline_diagnosis_dxsum <- relevel(covars$baseline_diagnosis_dxsum, "CN")

make_ydata <- function(outcome) {
  d <- cog[cog$outcome == outcome, c("RID", "cog_date", "cog_viscode", "cog_viscode2", "time_from_first_dti_years", "value",
                                     "first_dti_image_id", "first_bag_image_id", "first_post_dnam_dti_date")]
  d <- merge(d, covars, by = "RID", all.x = TRUE)
  d[[outcome]] <- d$value
  d
}
core_covars <- function(outcome) {
  b <- outcome_specs$baseline[outcome_specs$outcome == outcome]
  present(covars, c("first_dti_age", "female", "educ", "apoe4_carrier", "baseline_diagnosis_dxsum", "first_dti_time_from_dnam_years", b))
}
get_model_data <- function(d, outcome, marker_var, covars_list) {
  d <- std_var(d, marker_var)
  z <- paste0(marker_var, "_z")
  cols <- unique(c("RID", "time_from_first_dti_years", outcome, z, covars_list))
  dd <- d[, present(d, cols), drop = FALSE]
  dd[complete.cases(dd), ]
}
fit_lmm_final_style <- function(d, outcome, marker_var, marker, marker_type, covars_list, model_name, adjustment_set,
                                force_re = c("auto", "random_slope", "random_intercept"), restricted_protocol_group = NA_character_) {
  force_re <- match.arg(force_re)
  covars_list <- present(d, covars_list)
  dd <- get_model_data(d, outcome, marker_var, covars_list)
  nsub <- length(unique(dd$RID))
  nobs <- nrow(dd)
  direction_expected <- ifelse(outcome_specs$higher_worse[outcome_specs$outcome == outcome][1], "positive=worse", "negative=worse")
  if (nsub < 30 || nobs < 80) {
    return(data.frame(outcome = outcome, marker = marker, marker_var = marker_var, marker_type = marker_type, model_name = model_name,
                      adjustment_set = adjustment_set, beta_time_marker = NA, SE = NA, ci_low = NA, ci_high = NA, p_value = NA,
                      N_participants = nsub, N_observations = nobs, random_effect_structure = "skipped",
                      convergence_status = "insufficient data", singular_fit = NA, direction_expected = direction_expected,
                      restricted_protocol_group = restricted_protocol_group, warning_flag = NA_character_))
  }
  z <- paste0(marker_var, "_z")
  rhs_cov <- if (length(covars_list) > 0) paste("+", paste(covars_list, collapse = " + ")) else ""
  rs <- as.formula(paste(outcome, "~ time_from_first_dti_years *", z, rhs_cov, "+ (time_from_first_dti_years | RID)"))
  ri <- as.formula(paste(outcome, "~ time_from_first_dti_years *", z, rhs_cov, "+ (1 | RID)"))
  warn <- character()
  fit <- NULL
  re <- NA_character_
  conv <- NA_character_
  singular <- NA
  if (force_re %in% c("auto", "random_slope")) {
    fit <- tryCatch(withCallingHandlers(
      lmerTest::lmer(rs, data = dd, REML = FALSE, control = lme4::lmerControl(check.conv.singular = "ignore")),
      warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e) NULL)
    re <- "random intercept plus slope"
    conv <- "fit returned or pending; inspect diagnostics"
    singular <- ifelse(is.null(fit), NA, lme4::isSingular(fit, tol = 1e-4))
  }
  if (force_re == "random_intercept" || is.null(fit) || (force_re == "auto" && isTRUE(singular))) {
    if (force_re == "auto" && !is.null(fit) && isTRUE(singular)) conv <- "singular; random-intercept model used"
    if (force_re == "auto" && is.null(fit)) conv <- "random slope failed; random-intercept model used"
    fit <- tryCatch(withCallingHandlers(
      lmerTest::lmer(ri, data = dd, REML = FALSE),
      warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = function(e) NULL)
    re <- "random intercept"
    if (force_re == "random_intercept") conv <- ifelse(is.null(fit), "failed", "forced random intercept")
    singular <- ifelse(is.null(fit), NA, lme4::isSingular(fit, tol = 1e-4))
  }
  term <- paste0("time_from_first_dti_years:", z)
  if (!is.null(fit) && !term %in% rownames(summary(fit)$coefficients)) {
    alt <- paste0(z, ":time_from_first_dti_years")
    if (alt %in% rownames(summary(fit)$coefficients)) term <- alt
  }
  if (is.null(fit) || !term %in% rownames(summary(fit)$coefficients)) {
    return(data.frame(outcome = outcome, marker = marker, marker_var = marker_var, marker_type = marker_type, model_name = model_name,
                      adjustment_set = adjustment_set, beta_time_marker = NA, SE = NA, ci_low = NA, ci_high = NA, p_value = NA,
                      N_participants = nsub, N_observations = nobs, random_effect_structure = "failed",
                      convergence_status = "failed", singular_fit = singular, direction_expected = direction_expected,
                      restricted_protocol_group = restricted_protocol_group, warning_flag = paste(unique(warn), collapse = " | ")))
  }
  sm <- summary(fit)$coefficients
  beta <- sm[term, "Estimate"]
  se <- sm[term, "Std. Error"]
  pcol <- if ("Pr(>|t|)" %in% colnames(sm)) "Pr(>|t|)" else stop("Missing Satterthwaite P")
  data.frame(outcome = outcome, marker = marker, marker_var = marker_var, marker_type = marker_type, model_name = model_name,
             adjustment_set = adjustment_set, beta_time_marker = beta, SE = se, ci_low = beta - 1.96 * se,
             ci_high = beta + 1.96 * se, p_value = sm[term, pcol], N_participants = nsub, N_observations = nobs,
             random_effect_structure = re, convergence_status = conv, singular_fit = singular,
             direction_expected = direction_expected, restricted_protocol_group = restricted_protocol_group,
             warning_flag = paste(unique(warn), collapse = " | "))
}

message("Load and derive scanner covariates")
scanner <- readr::read_csv(scanner_cov_path, show_col_types = FALSE) %>% janitor::clean_names()
scanner <- scanner %>%
  mutate(
    image_data_id = clean_id(coalesce_cols_chr(., c("image_data_id", "image_id", "imageuid", "loni_image_id"))),
    image_num = clean_id(coalesce_cols_chr(., c("image_num", "image_number", "imageuid"))),
    rid = safe_num(coalesce_cols(., c("rid", "rid_420", "rid_roster"))),
    ptid = clean_id(coalesce_cols_chr(., c("ptid", "subject_id"))),
    acq_date = safe_date(coalesce_cols(., c("acq_date", "acqdate", "examdate", "scan_date"))),
    viscode = clean_id(coalesce_cols_chr(., c("viscode_420", "viscode", "viscode2"))),
    sequence_type = toupper(clean_id(coalesce_cols_chr(., c("sequence_type", "series_type"))))
  )
derive_scanner <- function(d) {
  desc <- tolower(as.character(coalesce_cols_chr(d, c("description_420", "series_description", "description", "series_desc"), "")))
  d <- d %>%
    mutate(
      adni_phase = clean_id(coalesce_cols_chr(., c("adni_phase", "colprot_420", "colprot_roster", "mri3_phase", "colprot"))),
      site_id_raw = clean_id(coalesce_cols_chr(., c("siteid_roster", "siteid", "mri3_siteid"))),
      site_id_proxy_flag = is.na(site_id_raw),
      site_id = ifelse(!is.na(site_id_raw), site_id_raw, stringr::str_extract(ptid, "^[0-9]{3}")),
      dti_protocol_group = clean_id(coalesce_cols_chr(., c("dti_protocol_group"))),
      t1_protocol_group = clean_id(coalesce_cols_chr(., c("t1_protocol_group"))),
      field_strength = clean_id(coalesce_cols_chr(., c("mri3_field_strength", "field_strength", "fldstreng", "fldstrngth", "mrinclusio_fldstreng_values"))),
      motion_flag = flag_from_cols(., c("mri3_motion", "motion", "motiondet"), "motion"),
      malfunction_flag = flag_from_cols(., c("mri3_malfunc", "malfunc", "malfuncdet"), "malfunc|malfunction")
    )
  miss_dti <- is.na(d$dti_protocol_group)
  d$dti_protocol_group[miss_dti] <- dplyr::case_when(
    grepl("mb.*ap|mb.*pa|multiband.*ap|multiband.*pa|ap \\(|pa \\(", desc[miss_dti]) ~ "multiband DTI AP/PA",
    grepl("mb|multiband", desc[miss_dti]) ~ "multiband DTI",
    grepl("axial dti|dti", desc[miss_dti]) ~ "conventional Axial DTI",
    grepl("enhanced|other", desc[miss_dti]) ~ "other/enhanced DTI",
    TRUE ~ "unknown"
  )
  miss_t1 <- is.na(d$t1_protocol_group)
  d$t1_protocol_group[miss_t1] <- dplyr::case_when(
    grepl("accelerated.*mprage", desc[miss_t1]) ~ "accelerated MPRAGE",
    grepl("msv21", desc[miss_t1]) ~ "MSV21",
    grepl("ir.fspgr|ir.spgr|fspgr|spgr", desc[miss_t1]) ~ "IR-FSPGR/IR-SPGR",
    grepl("mprage", desc[miss_t1]) ~ "MPRAGE",
    grepl("t1|sagittal", desc[miss_t1]) ~ "other T1",
    TRUE ~ "unknown"
  )
  qc_cols <- present(d, c("mri3_has_qc_error", "study_overallpass", "study_protocol_status",
                          "series_quality", "protocol_status", "mrinclusio_pass_min",
                          "mrinclusio_pass_max", "mrinclusio_rescan_any",
                          "mrinclusio_medexcl_any", "study_rescan_requested", "pass", "rescan", "medexcl"))
  if (length(qc_cols) == 0) {
    d$qc_error_flag <- NA_real_
  } else {
    d$qc_error_flag <- apply(d[, qc_cols, drop = FALSE], 1, function(row) {
      vals <- row[!is.na(row) & as.character(row) != ""]
      if (length(vals) == 0) return(NA_real_)
      nums <- suppressWarnings(as.numeric(vals))
      if (any(!is.na(nums) & nums < 0)) return(1)
      if (any(is_bad_qc_text(vals))) return(1)
      if (any(!is.na(nums) & nums == 1) || any(is_pass_qc_text(vals))) return(0)
      NA_real_
    })
  }
  d
}
scanner <- derive_scanner(scanner)
scanner_pick <- scanner %>%
  arrange(desc(!is.na(image_data_id)), desc(ifelse("mri3meta_matched" %in% names(.), mri3meta_matched, 0)), desc(ifelse("mayo_qc_matched" %in% names(.), mayo_qc_matched, 0))) %>%
  distinct(image_data_id, .keep_all = TRUE)
scanner_small <- scanner_pick %>%
  select(any_of(c("image_data_id", "rid", "ptid", "acq_date", "viscode", "sequence_type",
                  "adni_phase", "site_id", "site_id_proxy_flag", "dti_protocol_group",
                  "t1_protocol_group", "field_strength", "motion_flag", "malfunction_flag", "qc_error_flag")))

add_scanner_covars <- function(d, marker_type) {
  if (marker_type == "T1") {
    out <- d %>%
      left_join(scanner_small %>% rename_with(~paste0("scan_", .x), -image_data_id),
                by = c("first_bag_image_id" = "image_data_id"))
  } else {
    out <- d %>%
      left_join(scanner_small %>% rename_with(~paste0("scan_", .x), -image_data_id),
                by = c("first_dti_image_id" = "image_data_id"))
  }
  out$adni_phase <- factor(out$scan_adni_phase)
  out$site_id <- clean_id(out$scan_site_id)
  out$protocol_group <- if (marker_type == "T1") factor(out$scan_t1_protocol_group) else factor(out$scan_dti_protocol_group)
  out$field_strength <- factor(out$scan_field_strength)
  out$motion_flag <- factor(out$scan_motion_flag)
  out$malfunction_flag <- factor(out$scan_malfunction_flag)
  out$qc_error_flag <- factor(out$scan_qc_error_flag)
  site_counts <- out %>% distinct(RID, site_id) %>% filter(!is.na(site_id), site_id != "") %>% count(site_id, name = "site_n")
  small_sites <- site_counts$site_id[site_counts$site_n < 5]
  out$site_id_collapsed <- factor(ifelse(is.na(out$site_id) | out$site_id == "", "Unknown", ifelse(out$site_id %in% small_sites, "Other", out$site_id)))
  out$matched_scanner <- !is.na(out$scan_rid)
  out
}
drop_bad_covars <- function(d, covars) {
  covars <- present(d, covars)
  keep <- character()
  for (c in covars) {
    x <- d[[c]]
    if (all(is.na(x))) next
    if (is.factor(x) || is.character(x)) {
      if (length(unique(x[!is.na(x)])) < 2) next
    } else {
      s <- sd(safe_num(x), na.rm = TRUE)
      if (!is.finite(s) || s == 0) next
    }
    keep <- c(keep, c)
  }
  keep
}
scanner_covars_for_model <- function(marker_type, block) {
  if (block == "Model 1") return(character())
  if (block == "Model 2") return(c("adni_phase"))
  if (block == "Model 3") return(c("adni_phase", "protocol_group"))
  if (block == "Model 4") return(c("adni_phase", "protocol_group", "site_id_collapsed"))
  if (block == "Model 5") return(c("adni_phase", "protocol_group", "motion_flag", "malfunction_flag", "qc_error_flag"))
  character()
}
model_labels <- data.frame(
  model_name = paste0("Model ", 1:5),
  adjustment_set = c("Original covariate model", "Model 1 + ADNI phase",
                     "Model 1 + ADNI phase + protocol group",
                     "Model 1 + ADNI phase + protocol group + collapsed site",
                     "Model 1 + ADNI phase + protocol group + QC flags"),
  stringsAsFactors = FALSE
)
dominant_protocol <- function(d, marker_type) {
  pref <- ifelse(marker_type == "T1", "accelerated MPRAGE", "conventional Axial DTI")
  tab <- d %>% filter(!is.na(protocol_group), protocol_group != "") %>% distinct(RID, protocol_group) %>% count(protocol_group, name = "n") %>% arrange(desc(n))
  if (nrow(tab) == 0) return(NA_character_)
  if (pref %in% tab$protocol_group && tab$n[tab$protocol_group == pref][1] >= 30) return(pref)
  as.character(tab$protocol_group[1])
}


message("Run corrected scanner sensitivity models")
corrected_rows <- list()
failure_rows <- list()
fit_corrected <- function(yd, y, ms, model_name, adj_set, extra_covars = character(), restrict_protocol = FALSE) {
  d <- add_scanner_covars(yd, ms$marker_type)
  restricted_group <- NA_character_
  if (restrict_protocol) {
    dom <- dominant_protocol(d, ms$marker_type)
    d <- d %>% filter(protocol_group == dom)
    restricted_group <- dom
  }
  covs <- c(core_covars(y), extra_covars)
  if (!identical(covs,drop_bad_covars(d,covs))) stop("Degenerate scanner covariate in requested model")
  r <- fit_lmm_final_style(d, y, ms$marker_var, ms$marker, ms$marker_type, covs, model_name, adj_set, "auto", restricted_group)
  if (is.na(r$beta_time_marker[1])) {
    failure_rows[[length(failure_rows) + 1]] <<- data.frame(outcome = y, marker = ms$marker, model_name = model_name,
                                                             reason = r$convergence_status[1],
                                                             n_participants = r$N_participants[1], n_observations = r$N_observations[1])
  }
  r
}
for (i in seq_len(nrow(main_mri_specs))) {
  ms <- main_mri_specs[i, ]
  if (!ms$marker_var %in% names(covars)) next
  for (y in outcome_specs$outcome[outcome_specs$outcome %in% unique(cog$outcome)]) {
    yd <- make_ydata(y)
    for (j in seq_len(nrow(model_labels))) {
      mn <- model_labels$model_name[j]
      extra <- scanner_covars_for_model(ms$marker_type, mn)
      corrected_rows[[length(corrected_rows) + 1]] <- fit_corrected(yd, y, ms, mn, model_labels$adjustment_set[j], extra)
    }
  }
}
corrected <- rbind_fill(corrected_rows)
corrected$q_value <- NA_real_
for (key in unique(paste(corrected$outcome, corrected$model_name, corrected$marker_type, sep = "||"))) {
  idx <- paste(corrected$outcome, corrected$model_name, corrected$marker_type, sep = "||") == key
  corrected$q_value[idx] <- p.adjust(corrected$p_value[idx], method = "BH")
}
corrected <- corrected %>%
  group_by(outcome, marker) %>%
  mutate(model1_beta = beta_time_marker[model_name == "Model 1"][1],
         direction_consistent_with_main_model = ifelse(is.na(beta_time_marker) | is.na(model1_beta), NA, sign(beta_time_marker) == sign(model1_beta)),
         percent_attenuation_from_Model1 = ifelse(model_name == "Model 1" | is.na(model1_beta) | model1_beta == 0 | is.na(beta_time_marker), NA,
                                                  100 * (1 - beta_time_marker / model1_beta))) %>%
  ungroup()
write_csv_safe(corrected, file.path(out_dir, "scanner_adjusted_lmm_results_corrected.csv"))

restricted_rows <- list()
for (i in seq_len(nrow(main_mri_specs))) {
  ms <- main_mri_specs[i, ]
  if (!ms$marker_var %in% names(covars)) next
  for (y in outcome_specs$outcome[outcome_specs$outcome %in% unique(cog$outcome)]) {
    yd <- make_ydata(y)
    restricted_rows[[length(restricted_rows) + 1]] <- fit_corrected(yd, y, ms, "Model 6", "Restricted to dominant protocol", character(), TRUE)
  }
}
restricted <- rbind_fill(restricted_rows) %>%
  mutate(main_beta = corrected$beta_time_marker[match(paste(outcome, marker, "Model 1"), paste(corrected$outcome, corrected$marker, corrected$model_name))],
         direction_consistent_with_main_model = ifelse(is.na(beta_time_marker) | is.na(main_beta), NA, sign(beta_time_marker) == sign(main_beta)))
write_csv_safe(restricted, file.path(out_dir, "restricted_protocol_lmm_results_corrected.csv"))

failures <- rbind_fill(failure_rows)
if (nrow(failures) == 0) failures <- data.frame(outcome = character(), marker = character(), model_name = character(), reason = character(), n_participants = integer(), n_observations = integer())
write_csv_safe(failures, file.path(out_dir, "model_failure_log_corrected.csv"))

message("Verify corrected Model 1 against Table 2")
verify_rows <- list()
for (i in seq_len(nrow(main_mri_specs))) {
  ms <- main_mri_specs[i, ]
  for (y in c("cdr_cdrsb", "cog_ADNI_MEM")) {
    tab <- table2 %>% filter(outcome == y, marker == ms$marker) %>% slice(1)
    cor <- corrected %>% filter(outcome == y, marker == ms$marker, model_name == "Model 1") %>% slice(1)
    verify_rows[[length(verify_rows) + 1]] <- data.frame(
      outcome = y, marker = ms$marker,
      table2_beta = tab$beta, corrected_beta = cor$beta_time_marker,
      beta_diff = cor$beta_time_marker - tab$beta,
      table2_n = tab$n_participants, corrected_n = cor$N_participants,
      table2_obs = tab$n_observations, corrected_obs = cor$N_observations,
      table2_p = tab$p_value, corrected_p = cor$p_value,
      aligned = isTRUE(abs(cor$beta_time_marker - tab$beta) < 1e-8) &&
        isTRUE(cor$N_participants == tab$n_participants) &&
        isTRUE(cor$N_observations == tab$n_observations)
    )
  }
}
verify <- bind_rows(verify_rows)
write_csv_safe(verify, file.path(out_dir, "scanner_model1_corrected_alignment_check.csv"))
message("Inspect Model 1 alignment, random effects, missing estimates and warnings before interpreting attenuation.")
