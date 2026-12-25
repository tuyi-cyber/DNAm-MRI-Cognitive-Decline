#!/usr/bin/env Rscript

# Analysis: incident dementia incremental prediction audit
# Archived prediction analysis
# Random seed: 42
# Models: nested Cox proportional-hazards models

suppressPackageStartupMessages({
  library(survival)

})

data_dir <- Sys.getenv("DEMENTIA_AUDIT_DATA_DIR")
out_dir <- Sys.getenv("DEMENTIA_AUDIT_OUT_DIR")
base_mode <- Sys.getenv("DEMENTIA_BASE_MODEL", unset = "reduced")
stopifnot(identical(base_mode,"reduced"),dir.exists(data_dir),dir.exists(out_dir),!length(list.files(out_dir,all.files=TRUE,no..=TRUE)))
if(!file.exists(Sys.getenv("FROZEN_OOF"))) stop("Supply the frozen reduced scores")
files <- file.path(data_dir,c("rerun_subject_covariates_dxsum_three_imaging.csv","adni_total_rebuilt_subject_anchor_dxsum_fixed5.csv"))
stopifnot(identical(unname(tools::md5sum(files)),c("f2dfb4e178c9c0d1a5ece7e19d285d9a","3651a039169e3c13395d2a66ff9dbd44")))

safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

covars <- read.csv(file.path(data_dir, "rerun_subject_covariates_dxsum_three_imaging.csv"),
                   check.names = FALSE)
dx <- read.csv(file.path(data_dir, "adni_total_rebuilt_subject_anchor_dxsum_fixed5.csv"),
               check.names = FALSE)
covars$RID <- as.integer(covars$RID)
dx$RID <- as.integer(dx$RID)

needed_from_dx <- c("RID", "dxsum_last_post_dti_date", "first_post_dnam_dti_date")
stopifnot(all(needed_from_dx %in% names(dx)))
stopifnot(!anyNA(dx$RID), !anyDuplicated(dx$RID), !anyNA(covars$RID), !anyDuplicated(covars$RID))
dxsmall <- dx[!duplicated(dx$RID), needed_from_dx]
d <- merge(covars, dxsmall, by = "RID", all.x = TRUE, suffixes = c("", "_dx"))

d$event <- as.integer(d$dxsum_incident_dementia_event)
d$at_risk <- d$dxsum_incident_dementia_at_risk == 1
d$event_date <- as.Date(d$dxsum_incident_dementia_event_date)
d$first_post_dnam_dti_date <- as.Date(d$first_post_dnam_dti_date)
d$censor_date <- as.Date(d$dxsum_last_post_dti_date)
end_date <- d$censor_date
event_idx <- d$event == 1 & !is.na(d$event_date)
end_date[event_idx] <- d$event_date[event_idx]
d$time_years <- as.numeric(end_date - d$first_post_dnam_dti_date) / 365.25
d$baseline_diagnosis_dxsum <- factor(d$baseline_diagnosis_dxsum)
if ("CN" %in% levels(d$baseline_diagnosis_dxsum)) {
  d$baseline_diagnosis_dxsum <- relevel(d$baseline_diagnosis_dxsum, "CN")
}

clinical_vars <- if (identical(base_mode, "reduced")) {
  c("first_dti_age", "female", "educ", "apoe4_carrier")
} else {
  c("first_dti_age", "female", "educ", "apoe4_carrier",
    "baseline_diagnosis_dxsum", "baseline_cdr_cdrsb")
}

models <- list(
  clinical = clinical_vars,
  clinical_AD_pathology = c(
    clinical_vars,
    "amy_pet_centiloids", "csf_ptau_bl", "csf_ab42_ab40_bl"),
  clinical_AD_pathology_MRI = c(
    clinical_vars,
    "amy_pet_centiloids", "csf_ptau_bl", "csf_ab42_ab40_bl",
    "first_bag", "first_fwf_single_shell_b1000", "first_psmd")
)

needed <- unique(c("RID", "time_years", "event", unlist(models, use.names = FALSE)))
stopifnot(all(needed %in% names(d)))
pd <- d[d$at_risk & is.finite(d$time_years) & d$time_years > 0 &
          complete.cases(d[, needed, drop = FALSE]), needed]
stopifnot(!anyDuplicated(pd$RID))

forms <- lapply(models, function(v) {
  as.formula(paste("Surv(time_years, event) ~", paste(v, collapse = " + ")))
})

harrell_c <- function(time, event, lp) {
  as.numeric(concordance(Surv(time, event) ~ lp, reverse = TRUE)$concordance)
}

fit_oof <- function(dat, folds, vars) {
  lp <- rep(NA_real_, nrow(dat))
  form <- as.formula(paste("Surv(time_years, event) ~", paste(vars, collapse = " + ")))
  for (f in sort(unique(folds))) {
    train <- dat[folds != f, , drop = FALSE]
    test <- dat[folds == f, , drop = FALSE]
    fit <- coxph(form, data = train, x = TRUE)
    stopifnot(all(is.finite(coef(fit))))
    lp[folds == f] <- predict(fit, newdata = test, type = "lp", reference = "sample")
  }
  lp
}

make_stratified_folds <- function(event, k = 5L) {
  fold <- integer(length(event))
  for (cls in sort(unique(event))) {
    idx <- sample(which(event == cls))
    fold[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  fold
}

apparent_fits <- lapply(forms, function(f) coxph(f, data = pd, x = TRUE))
apparent <- do.call(rbind, lapply(names(apparent_fits), function(m) {
  fit <- apparent_fits[[m]]
  p <- length(coef(fit))
  data.frame(
    model = m, n = nrow(pd), events = sum(pd$event), parameters = p,
    events_per_parameter = sum(pd$event) / p,
    apparent_C_index = harrell_c(pd$time_years, pd$event, predict(fit, type = "lp")),
    logLik = as.numeric(logLik(fit)), AIC = AIC(fit)
  )
}))

lrt_path <- anova(apparent_fits$clinical, apparent_fits$clinical_AD_pathology,
                  test = "LRT")
lrt_mri <- anova(apparent_fits$clinical_AD_pathology,
                 apparent_fits$clinical_AD_pathology_MRI, test = "LRT")
lrt <- data.frame(
  comparison = c("Add AD pathology", "Add MRI"),
  added_parameters = c(lrt_path$Df[2], lrt_mri$Df[2]),
  LR_chisq = c(lrt_path$Chisq[2], lrt_mri$Chisq[2]),
  p_value = c(lrt_path$`Pr(>|Chi|)`[2], lrt_mri$`Pr(>|Chi|)`[2])
)

set.seed(42)
repeats <- 200L
pred_store <- vector("list", repeats * length(models))
metric_store <- vector("list", repeats)
z <- 0L
for (r in seq_len(repeats)) {
  folds <- make_stratified_folds(pd$event, 5L)
  cvals <- numeric(length(models)); names(cvals) <- names(models)
  for (m in names(models)) {
    z <- z + 1L
    lp <- fit_oof(pd, folds, models[[m]])
    cvals[m] <- harrell_c(pd$time_years, pd$event, lp)
    pred_store[[z]] <- data.frame(RID = pd$RID, time_years = pd$time_years,
                                  event = pd$event, replicate = r,
                                  model = m, linear_predictor = lp)
  }
  metric_store[[r]] <- data.frame(
    replicate = r,
    clinical = cvals["clinical"],
    clinical_AD_pathology = cvals["clinical_AD_pathology"],
    clinical_AD_pathology_MRI = cvals["clinical_AD_pathology_MRI"],
    delta_pathology_vs_clinical = cvals["clinical_AD_pathology"] - cvals["clinical"],
    delta_full_vs_clinical = cvals["clinical_AD_pathology_MRI"] - cvals["clinical"],
    delta_MRI_vs_pathology = cvals["clinical_AD_pathology_MRI"] - cvals["clinical_AD_pathology"]
  )
}
cv <- do.call(rbind, metric_store)
pred <- do.call(rbind, pred_store)
mean_lp <- aggregate(linear_predictor ~ RID + time_years + event + model,
                     pred, mean)

cv_summary <- do.call(rbind, lapply(setdiff(names(cv), "replicate"), function(v) {
  x <- cv[[v]]
  data.frame(metric = v, mean = mean(x), SD = sd(x),
             percentile_2.5 = unname(quantile(x, 0.025)),
             percentile_97.5 = unname(quantile(x, 0.975)),
             proportion_above_zero = if (grepl("^delta_", v)) mean(x > 0) else NA_real_,
             proportion_below_zero = if (grepl("^delta_", v)) mean(x < 0) else NA_real_)
}))

# Attach descriptive diagnosis only after every model and OOF score is final.
if (identical(base_mode, "reduced")) {
  original <- pd
  frozen_scores <- mean_lp
  ix <- match(pd$RID, covars$RID)
  stopifnot(nrow(pd)==134L, !anyNA(ix), !anyDuplicated(ix),
            !("baseline_diagnosis_dxsum" %in% unlist(models)))
  pd$baseline_diagnosis_dxsum <- covars$baseline_diagnosis_dxsum[ix]
  stopifnot(!anyNA(pd$baseline_diagnosis_dxsum),
            sum(pd$baseline_diagnosis_dxsum=="CN")+sum(pd$baseline_diagnosis_dxsum=="MCI")==134L,
            identical(pd[,needed,drop=FALSE],original), identical(mean_lp,frozen_scores))
  ref <- Sys.getenv("FROZEN_OOF")
  if (nzchar(ref)) {
    ord <- function(x) x[order(x$RID,x$model),names(mean_lp)]
    stopifnot(!anyDuplicated(read.csv(ref)[c("RID","model")]))
    stopifnot(isTRUE(all.equal(ord(mean_lp),ord(read.csv(ref)),check.attributes=FALSE,tolerance=1e-10)))
  }
}
stopifnot(all(is.finite(mean_lp$linear_predictor)),nrow(pred)==repeats*nrow(pd)*length(models))
write.csv(mean_lp,file.path(out_dir,paste0(base_mode,"_mean_OOF_predictions.csv")),row.names=FALSE)
write.csv(cv_summary,file.path(out_dir,"cv_summary.csv"),row.names=FALSE)
write.csv(apparent,file.path(out_dir,"apparent.csv"),row.names=FALSE)
if(identical(commandArgs(TRUE),"--scores-only")) quit(save="no",status=0)
library(timeROC)
auc_times <- c(3, 5)
td_auc <- do.call(rbind, lapply(names(models), function(m) {
  s <- mean_lp[mean_lp$model == m, ]
  tr <- timeROC(T = s$time_years, delta = s$event, marker = s$linear_predictor,
                cause = 1, weighting = "marginal", times = auc_times, iid = TRUE)
  data.frame(model = m, horizon_years = auc_times,
             time_dependent_AUC = as.numeric(tr$AUC[match(auc_times, tr$times)]))
}))

ci3 <- do.call(rbind,lapply(names(models),function(m) {
  s <- mean_lp[mean_lp$model==m,]
  tr <- timeROC(T=s$time_years,delta=s$event,marker=s$linear_predictor,
                cause=1,weighting="marginal",times=3,iid=TRUE)
  a=tr
  ci=confint(a,level=.95)
 k=match(3,a$times);valid=which(!is.na(a$AUC));row=match(k,valid)
 stopifnot(inherits(a,"ipcwsurvivalROC"),sum(a$times==3)==1L,!is.na(row),
           length(a$AUC)==length(a$times),nrow(ci$CI_AUC)==length(valid))
 point=unname(a$AUC[k]);se=a$inference$vect_sd_1[k]
 raw=as.numeric(ci$CI_AUC[row,])
 # timeROC 0.4 pointwise bounds are percentages rounded to 2 decimals.
 stopifnot(length(raw)==2,all(abs(raw-round(100*(point+c(-1,1)*qnorm(.975)*se),2))<1e-8))
 b=raw/100
 stopifnot(all(is.finite(c(point,se,b))),0<=b[1],b[1]<=point,point<=b[2],b[2]<=1)
  bounds=b
  data.frame(model=m,AUC=tr$AUC[match(3,tr$times)],lower=unname(bounds[1]),upper=unname(bounds[2]))
}))
write.csv(ci3,file.path(out_dir,paste0(base_mode,"_timeROC_ci3.csv")),row.names=FALSE)
sample_check <- data.frame(
  base_model = base_mode,
  n = nrow(pd), events = sum(pd$event), censored = sum(pd$event == 0),
  median_followup_years = median(pd$time_years),
  followup_IQR_lower = unname(quantile(pd$time_years, 0.25)),
  followup_IQR_upper = unname(quantile(pd$time_years, 0.75)),
  CN = sum(pd$baseline_diagnosis_dxsum == "CN"),
  MCI = sum(pd$baseline_diagnosis_dxsum == "MCI")
)

file_prefix <- if (identical(base_mode, "reduced")) {
  "incident_dementia_reduced_clinical"
} else {
  "incident_dementia"
}
write.csv(sample_check, file.path(out_dir, paste0(file_prefix, "_sample.csv")), row.names = FALSE)
write.csv(apparent, file.path(out_dir, paste0(file_prefix, "_apparent_metrics.csv")), row.names = FALSE)
write.csv(lrt, file.path(out_dir, paste0(file_prefix, "_nested_LRT.csv")), row.names = FALSE)
write.csv(cv, file.path(out_dir, paste0(file_prefix, "_repeated_CV_all.csv")), row.names = FALSE)
write.csv(cv_summary, file.path(out_dir, paste0(file_prefix, "_repeated_CV_summary.csv")), row.names = FALSE)
write.csv(mean_lp, file.path(out_dir, paste0(file_prefix, "_mean_OOF_predictions.csv")), row.names = FALSE)
write.csv(td_auc, file.path(out_dir, paste0(file_prefix, "_time_dependent_AUC.csv")), row.names = FALSE)

print(sample_check, row.names = FALSE)
print(apparent, row.names = FALSE)
print(lrt, row.names = FALSE)
print(cv_summary, row.names = FALSE)
print(td_auc, row.names = FALSE)
