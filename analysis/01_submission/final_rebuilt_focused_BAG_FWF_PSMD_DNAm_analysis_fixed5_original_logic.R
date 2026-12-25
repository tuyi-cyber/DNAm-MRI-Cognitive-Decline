# Current outcomes only. Run from the repository root with two private paths.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L,args[3]%in%c("profile","lmer","clinical","stability"))
engine <- args[3]
source("analysis/01_submission/guard.R")
source("analysis/02_frames/scripts/profile_lmm.R")
options(contrasts=c("contr.treatment","contr.poly"), digits=17)
set.seed(20260605)
input <- check_inputs(file.path(args[1],"00_inputs"))
covars <- input$covars; dx <- input$anchor; cog <- input$cog
covars$baseline_diagnosis_dxsum <- relevel(factor(covars$baseline_diagnosis_dxsum),"CN")
out_dir <- args[2]
if(file.exists(out_dir)||!dir.create(out_dir,recursive=TRUE)) stop("A new output directory is required")
present <- required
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
marker_specs <- rbind(
  data.frame(marker_var = clock_vars, marker = unname(clock_labels[clock_vars]), domain = "DNAm clock", stringsAsFactors = FALSE),
  mri_specs
)
outcome_specs <- data.frame(
  outcome = c("cdr_cdrsb", "cog_ADNI_MEM", "mmse_mmscore", "cog_ADNI_EF", "adas_total13", "neurobat_ravlt_immediate_sum_1_5"),
  label = c("CDR-SB", "ADNI-MEM", "MMSE", "ADNI-EF", "ADAS-Cog13", "RAVLT immediate recall"),
  baseline = c("baseline_cdr_cdrsb", "baseline_cog_ADNI_MEM", "baseline_mmse_mmscore", "baseline_cog_ADNI_EF", "baseline_adas_total13", "baseline_neurobat_ravlt_immediate_sum_1_5"),
  higher_worse = c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE),
  tier = c("Primary", "Key secondary", "Historical", "Exploratory", "Historical", "Historical"),
  stringsAsFactors = FALSE
)

core_covars <- function(outcome) c(core,paste0("baseline_",outcome))
make_ydata <- function(outcome) {
  z <- cog[cog$outcome==outcome,c("RID","cog_date",tm,"value")]
  b <- paste0("baseline_",outcome)
  z <- z[order(z$RID,z[[tm]]),]
  first <- !duplicated(z$RID)
  if(!b %in% names(covars)) {
    if(outcome!="cog_ADNI_EF") stop("Missing baseline: ",b)
    covars[[b]] <- z$value[first][match(covars$RID,z$RID[first])]
  }
  d <- merge(z,covars,by="RID",all.x=TRUE)
  stopifnot(nrow(d)==nrow(z),all(abs(z$value[first]-covars[[b]][match(z$RID[first],covars$RID)])<1e-9))
  d[[outcome]] <- d$value
  d
}
std_var <- function(d,var) {
  required(d,var)
  d[[paste0(var,"_z")]] <- standard(d[[var]])
  d
}
fit_lmm <- function(d,outcome,marker_var,marker,domain,covars_list) {
  stopifnot(all(core_covars(outcome)%in%covars_list))
  z <- paste0(marker_var,"_z")
  d <- std_var(d,marker_var)
  d <- droplevels(na.omit(d[,required(d,c("RID",tm,outcome,z,covars_list)),drop=FALSE]))
  if(nlevels(d$baseline_diagnosis_dxsum)<2||levels(d$baseline_diagnosis_dxsum)[1]!="CN") stop("Invalid diagnostic reference")
  fixed <- reformulate(c(paste(tm,"*",z),covars_list),outcome)
  cols <- check_design(d,fixed)
  target <- paste(tm,z,sep=":")
  attempt <- function(slope) {
    msg <- err <- character()
    singular <- NA; code <- grad <- eigen_min <- NA_real_
    result <- tryCatch(withCallingHandlers({
      if(engine=="profile") {
        r <- profile_lmm(d,fixed,target,slope)$result
        singular <- r$singular; code <- r$opt_code; grad <- r$projected_gradient_max
        eigen_min <- r$min_hessian_eigen
        msg <- c(msg,r$warnings)
        r[c("beta","SE","CI_lower","CI_upper","df","p_value")]
      } else {
        form <- if(slope) update(fixed,. ~ . + (time_from_first_dti_years|RID)) else update(fixed,. ~ . + (1|RID))
        fit <- if(slope) lmerTest::lmer(form,d,REML=FALSE,control=lme4::lmerControl(check.conv.singular="ignore")) else lmerTest::lmer(form,d,REML=FALSE)
        singular <- lme4::isSingular(fit,tol=1e-4)
        oi <- fit@optinfo
        code <- oi$conv$opt; msg <- c(msg,oi$conv$lme4$messages)
        if(length(oi$derivs$gradient)) grad <- max(abs(oi$derivs$gradient))
        if(length(oi$derivs$Hessian)) eigen_min <- min(eigen(oi$derivs$Hessian,symmetric=TRUE)$values)
        X <- lme4::getME(fit,"X")
        sm <- coef(summary(fit))
        if(!identical(cols,colnames(X))||!is.null(attr(X,"col.dropped"))||!target%in%rownames(sm)||!"Pr(>|t|)"%in%colnames(sm))
          stop("Missing fitted column or Satterthwaite P")
        beta <- sm[target,"Estimate"]; se <- sm[target,"Std. Error"]
        data.frame(beta=beta,SE=se,CI_lower=beta-1.96*se,CI_upper=beta+1.96*se,df=sm[target,"df"],p_value=sm[target,"Pr(>|t|)"])
      }
    },warning=function(w){msg<<-c(msg,conditionMessage(w));invokeRestart("muffleWarning")}),
    error=function(e){err<<-conditionMessage(e);NULL})
    path <- file.path(out_dir,"attempts.csv")
    rec <- data.frame(outcome,marker_var,domain,engine,step=if(slope)"RS"else"RI",singular,code,grad,eigen_min,
      columns=paste(cols,collapse=" | "),warnings=paste(msg,collapse=" | "),error=paste(err,collapse=" | "))
    write.table(rec,path,sep=",",append=file.exists(path),col.names=!file.exists(path),row.names=FALSE)
    if(exists("fit",inherits=FALSE)&&is.null(result)) stop(err)
    list(object=result,singular=singular,code=code,warning=any(nzchar(msg)),slope=slope)
  }
  fit <- select_fit(attempt)
  if(is.null(fit$object)||any(!is.finite(unlist(fit$object)))) stop("Failed inference. Inspect attempts.csv")
  if(!is.finite(fit$object$p_value)||fit$object$p_value<0||fit$object$p_value>1||fit$object$SE<=0||fit$object$df<=0) stop("Invalid inference")
  data.frame(outcome,marker,marker_var,domain,fit$object,n_participants=length(unique(d$RID)),n_observations=nrow(d),
    random_effects=if(fit$slope)"random intercept plus slope"else"random intercept",
    convergence_status=if(isTRUE(fit$code==0)&&!fit$warning&&!fit$singular)"optimizer returned zero"else"inspect diagnostics")
}
if(engine%in%c("lmer","stability")) {
  if(!requireNamespace("lme4",quietly=TRUE)||!requireNamespace("lmerTest",quietly=TRUE)) stop("Install lme4 and lmerTest in the analysis environment")
}
if(engine=="clinical") {
  library(survival)
make_endpoint <- function(y, threshold, direction = "increase") {
  d <- cog[cog$outcome == y, c("RID", "time_from_first_dti_years", "value")]
  d <- d[order(d$RID, d$time_from_first_dti_years), ]
  rows <- lapply(split(d, d$RID), function(s) {
    base <- s$value[1]
    if (is.na(base)) return(NULL)
    delta <- s$value - base
    event_vec <- if (direction == "increase") delta >= threshold else delta <= -threshold
    event <- any(event_vec[-1], na.rm = TRUE)
    time <- if (event) s$time_from_first_dti_years[which(event_vec)[1]] else max(s$time_from_first_dti_years, na.rm = TRUE)
    data.frame(RID = s$RID[1], event = as.integer(event), time_years = time)
  })
  do.call(rbind, rows)
}
clin_specs <- list(
  list(name = "CDR-SB increase >= 1 point", y = "cdr_cdrsb", threshold = 1, direction = "increase"),
  list(name = "CDR-SB increase >= 1.5 points", y = "cdr_cdrsb", threshold = 1.5, direction = "increase"),
  list(name = "MMSE decrease >= 3 points", y = "mmse_mmscore", threshold = 3, direction = "decrease"),
  list(name = "ADNI-MEM decrease >= 0.5 units", y = "cog_ADNI_MEM", threshold = 0.5, direction = "decrease")
)
clin_rows <- list()
for (sp in clin_specs) {
  ep <- make_endpoint(sp$y, sp$threshold, sp$direction)
  ep <- merge(ep, covars, by = "RID", all.x = TRUE)
  cov_list <- unique(c("first_dti_age", "female", "educ", "apoe4_carrier", "baseline_diagnosis_dxsum", "first_dti_time_from_dnam_years", outcome_specs$baseline[outcome_specs$outcome == sp$y]))
  for (j in seq_len(nrow(mri_specs))) {
    marker_var <- mri_specs$marker_var[j]; marker <- mri_specs$marker[j]
    d <- std_var(ep, marker_var); z <- paste0(marker_var, "_z")
    d <- d[, present(d, c("event", "time_years", z, cov_list)), drop = FALSE]
    d <- d[complete.cases(d), ]
    if (nrow(d) < 40 || sum(d$event) < 5) stop("Insufficient threshold data")
    form <- as.formula(paste("event ~", paste(c(z, cov_list), collapse = " + ")))
    fit <- glm(form, data = d, family = binomial())
    stopifnot(fit$converged)
    sm <- summary(fit)$coefficients
    beta <- sm[z, "Estimate"]; se <- sm[z, "Std. Error"]
    clin_rows[[length(clin_rows) + 1]] <- data.frame(endpoint = sp$name, marker = marker, model = "logistic", n = nrow(d), events = sum(d$event), estimate = exp(beta), CI_lower = exp(beta - 1.96 * se), CI_upper = exp(beta + 1.96 * se), p_value = sm[z, "Pr(>|z|)"])
    cfit <- tryCatch(coxph(as.formula(paste("Surv(time_years, event) ~", paste(c(z, cov_list), collapse = " + "))), data = d), error = function(e) stop(conditionMessage(e)))
    if (!is.null(cfit)) {
      cs <- summary(cfit)
      clin_rows[[length(clin_rows) + 1]] <- data.frame(endpoint = sp$name, marker = marker, model = "Cox", n = nrow(d), events = sum(d$event), estimate = cs$conf.int[z, "exp(coef)"], CI_lower = cs$conf.int[z, "lower .95"], CI_upper = cs$conf.int[z, "upper .95"], p_value = cs$coefficients[z, "Pr(>|z|)"])
    }
  }
}
clin <- rbind_fill(clin_rows)
clin$q_value <- ave(clin$p_value, clin$endpoint, clin$model, FUN = function(x) p.adjust(x, "BH"))
write.csv(clin, file.path(out_dir, "clinically_meaningful_worsening_results.csv"), row.names = FALSE)

make_cox_endpoint <- function(type) {
  d <- covars
  if (type == "incident_dementia") {
    d$event <- d$dxsum_incident_dementia_event
    d$event_date <- as.Date(d$dxsum_incident_dementia_event_date)
    d$at_risk <- d$dxsum_incident_dementia_at_risk == 1
  } else if (type == "any_progression") {
    d$event <- d$dxsum_any_progression_event
    d$event_date <- as.Date(d$dxsum_any_progression_event_date)
    d$at_risk <- d$baseline_diagnosis_dxsum %in% c("CN", "MCI")
  } else if (type == "CN_to_MCI_or_dementia") {
    d$event <- as.integer(d$dxsum_any_progression_event == 1 & d$baseline_diagnosis_dxsum == "CN")
    d$event_date <- as.Date(d$dxsum_any_progression_event_date)
    d$at_risk <- d$baseline_diagnosis_dxsum == "CN"
  } else {
    d$event <- as.integer(d$dxsum_incident_dementia_event == 1 & d$baseline_diagnosis_dxsum == "MCI")
    d$event_date <- as.Date(d$dxsum_incident_dementia_event_date)
    d$at_risk <- d$baseline_diagnosis_dxsum == "MCI"
  }
  dxsmall <- dx[, present(dx, c("RID", "dxsum_last_post_dti_date", "first_post_dnam_dti_date")), drop = FALSE]
  d <- merge(d, dxsmall, by = "RID", all.x = TRUE, suffixes = c("", "_dx"))
  d$first_post_dnam_dti_date <- as.Date(d$first_post_dnam_dti_date)
  d$censor_date <- as.Date(d$dxsum_last_post_dti_date)
  if(any(d$at_risk & d$event==1 & is.na(d$event_date),na.rm=TRUE)) stop("Missing event date")
  end_date <- d$censor_date
  event_idx <- d$event == 1 & !is.na(d$event_date)
  end_date[event_idx] <- d$event_date[event_idx]
  d$time_years <- as.numeric(end_date - d$first_post_dnam_dti_date) / 365.25
  d[d$at_risk & is.finite(d$time_years) & d$time_years > 0, ]
}
cox_rows <- list()
cox_markers <- marker_specs
for (endpoint in c("incident_dementia", "any_progression", "CN_to_MCI_or_dementia", "MCI_to_dementia")) {
  ed <- make_cox_endpoint(endpoint)
  for (j in seq_len(nrow(cox_markers))) {
    marker_var <- cox_markers$marker_var[j]; marker <- cox_markers$marker[j]
    d <- std_var(ed, marker_var); z <- paste0(marker_var, "_z")
    cov_list <- present(d, c("first_dti_age", "female", "educ", "apoe4_carrier", "baseline_diagnosis_dxsum", "first_dti_time_from_dnam_years"))
    if (endpoint %in% c("CN_to_MCI_or_dementia", "MCI_to_dementia")) cov_list <- setdiff(cov_list, "baseline_diagnosis_dxsum")
    d <- d[, present(d, c("time_years", "event", z, cov_list)), drop = FALSE]
    d <- d[complete.cases(d), ]
    if (nrow(d) < 30 || sum(d$event) < 5) stop("Insufficient Cox data")
    fit <- tryCatch(coxph(as.formula(paste("Surv(time_years, event) ~", paste(c(z, cov_list), collapse = " + "))), data = d), error = function(e) stop(conditionMessage(e)))
    if (is.null(fit)) stop("No clinical fit")
    cs <- summary(fit)
    ph <- tryCatch(cox.zph(fit)$table[z, "p"], error = function(e) NA_real_)
    cox_rows[[length(cox_rows) + 1]] <- data.frame(endpoint = endpoint, marker = marker, domain = cox_markers$domain[j], n = nrow(d), events = sum(d$event), HR = cs$conf.int[z, "exp(coef)"], CI_lower = cs$conf.int[z, "lower .95"], CI_upper = cs$conf.int[z, "upper .95"], p_value = cs$coefficients[z, "Pr(>|z|)"], median_followup_years = median(d$time_years), schoenfeld_p = ph)
  }
}
coxout <- rbind_fill(cox_rows)
coxout$q_value <- ave(coxout$p_value, coxout$endpoint, coxout$domain, FUN = function(x) p.adjust(x, "BH"))
write.csv(coxout, file.path(out_dir, "Cox_diagnostic_conversion_results.csv"), row.names = FALSE)

} else if(engine=="stability"){
 library(lmerTest)
bootstrap_B <- 1000
boot_one <- function(y, marker_var, marker) {
  yd <- make_ydata(y)
  cov_list <- core_covars(y)
  orig <- fit_lmm(yd, y, marker_var, marker, "MRI marker", cov_list)
  d <- std_var(yd, marker_var); z <- paste0(marker_var, "_z")
  d <- d[, present(d, c("RID", "time_from_first_dti_years", y, z, cov_list)), drop = FALSE]
  d <- d[complete.cases(d), ]
  ids <- unique(d$RID)
  betas <- rep(NA_real_, bootstrap_B)
  for (b in seq_len(bootstrap_B)) {
    samp <- sample(ids, length(ids), replace = TRUE)
    pieces <- lapply(seq_along(samp), function(k) {
      tmp <- d[d$RID == samp[k], ]
      tmp$RID_boot <- paste0(k, "_", tmp$RID)
      tmp
    })
    bd <- do.call(rbind, pieces)
    rhs_cov <- if (length(cov_list) > 0) paste("+", paste(cov_list, collapse = " + ")) else ""
    form <- as.formula(paste(y, "~ time_from_first_dti_years *", z, rhs_cov, "+ (1 | RID_boot)"))
    fit <- tryCatch(lmer(form, data = bd, REML = FALSE), error = function(e) NULL)
    if (!is.null(fit)) {
      term <- paste0("time_from_first_dti_years:", z)
      sm <- summary(fit)$coefficients
      if (!term %in% rownames(sm)) {
        alt <- paste0(z, ":time_from_first_dti_years")
        if (alt %in% rownames(sm)) term <- alt
      }
      if (term %in% rownames(sm)) betas[b] <- sm[term, "Estimate"]
    }
  }
  expected <- if (outcome_specs$higher_worse[outcome_specs$outcome == y]) betas > 0 else betas < 0
  data.frame(
    marker = marker, outcome = y, original_beta = orig$beta[1],
    bootstrap_median_beta = median(betas, na.rm = TRUE),
    bootstrap_mean_beta = mean(betas, na.rm = TRUE),
    bootstrap_SE = sd(betas, na.rm = TRUE),
    bootstrap_CI_lower = quantile(betas, 0.025, na.rm = TRUE),
    bootstrap_CI_upper = quantile(betas, 0.975, na.rm = TRUE),
    proportion_expected_direction = mean(expected, na.rm = TRUE),
    successful_refits = sum(!is.na(betas)),
    failed_refits = sum(is.na(betas))
  )
}
boot_file <- file.path(out_dir, "bootstrap_stability_results.csv")
  boot_rows <- list()
  for (y in c("cdr_cdrsb", "cog_ADNI_MEM")) {
    for (j in seq_len(nrow(mri_specs))) {
      boot_rows[[length(boot_rows) + 1]] <- boot_one(y, mri_specs$marker_var[j], mri_specs$marker[j])
    }
  }
  boot <- rbind_fill(boot_rows)
  write.csv(boot, boot_file, row.names=FALSE)
} else {
lmm_rows <- list()
for (i in c(1,2,4)) {
  y <- outcome_specs$outcome[i]
  yd <- make_ydata(y)
  for (j in seq_len(nrow(marker_specs))) {
    lmm_rows[[length(lmm_rows) + 1]] <- fit_lmm(yd, y, marker_specs$marker_var[j], marker_specs$marker[j], marker_specs$domain[j], core_covars(y))
  }
}
x <- rbind_fill(lmm_rows)
x$q_value <- ave(x$p_value,x$outcome,x$domain,FUN=function(p)p.adjust(p,"BH"))
for(k in c("MRI marker","DNAm clock")) write.csv(x[x$domain==k,],file.path(out_dir,paste0(sub(" ","_",k),"_LMM_results.csv")),row.names=FALSE)
for(kind in c("combined_AD_pathology_structure","interval")) {
  rows <- list()
  for(y in outcome_specs$outcome[1:2]) for(i in seq_len(nrow(mri_specs))) {
    d <- make_ydata(y)
    for(limit in if(kind=="interval") c(1,2,3,Inf) else Inf) {
      sub <- d[d$first_dti_time_from_dnam_years<=limit,]
      spec <- c(core_covars(y),if(kind!="interval")pathology)
      r <- fit_lmm(sub,y,mri_specs$marker_var[i],mri_specs$marker[i],paste(kind,limit),spec)
      rows[[length(rows)+1]] <- r
    }
  }
  x <- rbind_fill(rows)
  x$q_value <- ave(x$p_value,x$outcome,x$domain,FUN=function(p)p.adjust(p,"BH"))
  write.csv(x,file.path(out_dir,paste0(kind,".csv")),row.names=FALSE)
}
}
writeLines(capture.output(sessionInfo()),file.path(out_dir,"session.txt"))
