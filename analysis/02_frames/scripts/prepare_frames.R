# Original-model input construction with local and frozen paths only.
phase <- normalizePath(commandArgs(TRUE)[1], mustWork=TRUE)
out <- file.path(phase, "results")
restricted <- file.path(out, "restricted")
raw <- file.path(restricted, "archived_inputs")
read_input <- function(role) read.csv(file.path(raw, paste0(role, ".csv")), check.names=FALSE,
                                      stringsAsFactors=FALSE, na.strings=c("", "NA", "NaN"), fileEncoding="UTF-8-BOM")
write_result <- function(x, name, limited=FALSE) {
  p <- file.path(if(limited) restricted else out, name)
  write.csv(x, p, row.names=FALSE, na="")
}
clock <- c("horvath2013","hannum","dnamphenoage","grimage","grimage2","dunedinpace","skinandblood","pcbrainage")
mri <- c("first_bag","first_fwf_single_shell_b1000","first_psmd")
markers <- c(clock, mri)
outcomes <- c("cdr_cdrsb","cog_ADNI_MEM","cog_ADNI_EF")
outcomes_label <- setNames(c("CDR-SB","ADNI-MEM","ADNI-EF"), outcomes)
timevar <- "time_from_first_dti_years"
core <- c("first_dti_age","female","educ","apoe4_carrier","baseline_diagnosis_dxsum","first_dti_time_from_dnam_years")
factors <- function(x) {
  y <- factor(x)
  if ("CN" %in% levels(y)) y <- relevel(y,"CN")
  y
}
make_frame <- function(cog, covars, y, retain_unknown=FALSE) {
  if(anyNA(covars$RID)||anyDuplicated(covars$RID)) stop("Invalid baseline key")
  base <- paste0("baseline_", y)
  cog$source_row <- seq_len(nrow(cog))
  d <- cog[cog$outcome==y,c("RID","source_row","cog_date","cog_viscode","cog_viscode2","source_sheet","value",timevar)]
  d <- d[order(d$RID,d[[timevar]],d$source_row),]
  if (!base %in% names(covars)) {
    first <- d[!duplicated(d$RID),c("RID","value")]
    names(first)[2] <- base
    covars[[base]] <- first[[base]][match(covars$RID,first$RID)]
  }
  if (retain_unknown) covars$baseline_diagnosis_dxsum[is.na(covars$baseline_diagnosis_dxsum)] <- "Missing/unknown"
  covars$baseline_diagnosis_dxsum <- factors(covars$baseline_diagnosis_dxsum)
  ans <- merge(d,covars,by="RID",all.x=TRUE)
  stopifnot(nrow(ans)==nrow(d),!anyNA(ans$value),all(ans[[timevar]]>=0))
  ans
}
calc_design <- function(d, vars, y, joint=FALSE, extra=character()) {
  required <- c("RID",timevar,"value",core,paste0("baseline_",y),extra,vars)
  stopifnot(all(required %in% names(d)))
  cc <- complete.cases(d[,required])
  pre <- if (joint) d[cc,,drop=FALSE] else d
  rows <- d[cc,,drop=FALSE]
  for (v in vars) {
    mu <- mean(pre[[v]],na.rm=TRUE)
    sig <- sd(pre[[v]],na.rm=TRUE)
    stopifnot(is.finite(sig),sig>0)
    rows[[paste0(v,"_z")]] <- (rows[[v]]-mu)/sig
  }
  rows
}
phase_for <- function(d, anchor, scanner) {
  anchor_id <- as.character(anchor$first_dti_image_id[match(d$RID,anchor$RID)])
  priority <- order(is.na(scanner$image_data_id), -as.integer(toupper(as.character(scanner$mri3meta_matched)) %in% c("TRUE","1")), -as.integer(toupper(as.character(scanner$mayo_qc_matched)) %in% c("TRUE","1")),
                    seq_len(nrow(scanner)), na.last=TRUE)
  s <- scanner[priority,]
  s <- s[!duplicated(s$image_data_id) & !is.na(s$image_data_id),]
  scan_phase <- s$adni_phase
  for (v in c("COLPROT_420","COLPROT_roster","MRI3_PHASE")) scan_phase[is.na(scan_phase)] <- s[[v]][is.na(scan_phase)]
  scan_phase <- scan_phase[match(anchor_id,as.character(s$image_data_id))]
  factor(scan_phase)
}
one <- function(d) d[!duplicated(d$RID),,drop=FALSE]
qd <- function(x) {
  x <- x[is.finite(x)]
  if(!length(x)) return(rep(NA_real_,7))
  c(mean(x),sd(x),quantile(x,c(0,.25,.5,.75,1)),use.names=FALSE)
}
if(file.exists(file.path(restricted,"model_frames.rds"))) stop("Use a fresh frame directory")
main_cog <- read_input("main_long")
main_cov <- read_input("main_cov")
anchor <- read_input("anchor")
old_cog <- read_input("old_long")
old_cov <- read_input("old_cov")
old_anchor <- read_input("old_anchor")
scanner <- read_input("scanner")
bio <- read_input("biomarkers")
stopifnot(!anyDuplicated(main_cov$RID),!anyDuplicated(anchor$RID),!anyDuplicated(old_cov$RID),!anyDuplicated(bio$RID))
base_fields <- c("dnam_barcode","first_dti_viscode","first_dti_group","first_dti_image_id","first_bag_image_id",
 "first_fwf_multi_shell","dxsum_nearest_days_from_first_dti","dxsum_last_post_dti_date","dxsum_n_post_dti_visits",
 "dxsum_any_progression_type")
b <- main_cov[!is.na(main_cov$first_post_dnam_dti_date)&!is.na(main_cov$first_bag),]
for (v in base_fields) b[[v]] <- anchor[[v]][match(b$RID,anchor$RID)]
for (v in c("first_wmh_log1p","plasma_nfl_bl","plasma_gfap","tau_pet_meta_temporal_suvr")) b[[v]] <- bio[[v]][match(b$RID,bio$RID)]
stopifnot(nrow(b)==232,all(!is.na(b$dnam_date)))
write_result(b, "baseline232.csv",TRUE)
core_complete <- complete.cases(b[,markers])
write_result(data.frame(RID=b$RID[core_complete]),"baseline_11_complete_RIDs.csv",TRUE)
write_result(b[,c("RID","first_post_dnam_dti_date","amy_pet_centiloids","csf_ab42_ab40_bl","csf_ptau_bl",
                  "plasma_ptau181_bl","plasma_ab42_ab40_bl","plasma_nfl_bl","plasma_gfap","tau_pet_meta_temporal_suvr",
                  "first_wmh_log1p","fs_hippocampal_total_icv_resid","fs_ad_signature_thinning_z")],
             "pathology_structure_coverage.csv",TRUE)
oof <- read_input("oof")
by_model <- split(oof,oof$model)
k <- lapply(by_model,function(a) a[order(a$RID),c("RID","time_years","event")])
stopifnot(length(k)==3,all(vapply(k,function(x) identical(unname(as.matrix(x)),unname(as.matrix(k[[1]]))),logical(1))))
pred <- k[[1]]
for (nm in names(by_model)) {
  a <- by_model[[nm]]; stopifnot(!anyDuplicated(a$RID))
  pred[[paste0("OOF_",nm)]] <- a$linear_predictor[match(pred$RID,a$RID)]
}
prediction_vars <- c("first_dti_age","female","educ","apoe4_carrier","baseline_diagnosis_dxsum","baseline_cdr_cdrsb",
                     "amy_pet_centiloids","csf_ab42_ab40_bl","csf_ptau_bl",mri,
                     "dxsum_incident_dementia_event_date","dxsum_last_post_dti_date","first_post_dnam_dti_date")
for (v in prediction_vars) pred[[v]] <- b[[v]][match(pred$RID,b$RID)]
pred$time_from_verified_anchor <- as.numeric(as.Date(ifelse(pred$event==1,pred$dxsum_incident_dementia_event_date,
                                                          pred$dxsum_last_post_dti_date)) - as.Date(pred$first_post_dnam_dti_date))/365.25
stopifnot(all(is.finite(pred$time_years)),all(abs(pred$time_from_verified_anchor-pred$time_years)<1e-8),all(pred$event%in%0:1))
write_result(pred,"dementia_prediction_restricted.csv",TRUE)
write_result(data.frame(n=nrow(pred),events=sum(pred$event==1),event_by_3=sum(pred$event==1&pred$time_years<=3),
             censored_by_3=sum(pred$event==0&pred$time_years<=3),time_after_3=sum(pred$time_years>3),
             matched_baseline=sum(pred$RID %in% b$RID),verified_time_rows=sum(abs(pred$time_from_verified_anchor-pred$time_years)<1e-8,na.rm=TRUE),
             core_predictors_complete=sum(complete.cases(pred[,c(prediction_vars[c(1:4,7:12)])]))),
             "prediction_summary.csv")
model_sets <- list(); diagnostics <- list(); scales <- list(); coverage <- list(); visit_summary<-list(); drift<-list()
keys <- c("RID","cog_date","cog_viscode","cog_viscode2","value")
original_membership <- list()
make_scale <- function(pre, actual, y, marker, model) {
 u <- one(actual)
 data.frame(y,marker,model,pre_n=sum(!is.na(pre[[marker]])),fit_rows=nrow(actual),fit_n=nrow(u),
            historical_mean=mean(pre[[marker]],na.rm=TRUE),historical_sd=sd(pre[[marker]],na.rm=TRUE),
            fit_unique_mean=mean(u[[marker]],na.rm=TRUE),fit_unique_sd=sd(u[[marker]],na.rm=TRUE),
            units=if (marker=="dunedinpace") "biological years/calendar year (score)" else if (marker=="first_fwf_single_shell_b1000") "fraction" else if (marker=="first_psmd") "mm^2/s" else "years (algorithm scale)")
}
cover <- function(d,layer,y) {
  rid <- one(d)
  dt <- rid$first_dti_time_from_dnam_years
  groups <- table(d$RID)
  years <- tapply(d[[timevar]],d$RID,max)
  span <- tapply(d[[timevar]],d$RID,function(t) diff(range(t)))
  rows <- data.frame(layer,y,n=nrow(rid),visits=nrow(d),n1=sum(groups==1),n2=sum(groups==2),n3plus=sum(groups>=3),
             n_le1=sum(dt<=1,na.rm=TRUE),n_le2=sum(dt<=2,na.rm=TRUE),n_le3=sum(dt<=3,na.rm=TRUE),
             median_blood_mri=median(dt,na.rm=TRUE),median_followup=median(years),max_followup=max(years),median_first_last=median(span),
             fu_q1=unname(quantile(years,.25)),fu_q3=unname(quantile(years,.75)))
  rows
}
for (y in outcomes) {
 d <- make_frame(main_cog,main_cov,y)
 h <- make_frame(old_cog,old_cov,y,retain_unknown=TRUE)
 d <- d[d$RID %in% b$RID,]; h <- h[h$RID %in% b$RID,]
 write_result(d,paste0("long_",y,".csv"),TRUE)
 by <- split(d,d$RID)
 rv <- do.call(rbind,lapply(by,function(r) {
   first <- r[1,]; v <- first[[paste0("baseline_",y)]]
   data.frame(RID=first$RID,n_visits=nrow(r),first_date=first$cog_date,last_date=tail(r$cog_date,1),
       mri_date=first$first_post_dnam_dti_date,first_lag_days=as.numeric(as.Date(first$cog_date)-as.Date(first$first_post_dnam_dti_date)),
       first_value=first$value,stored_baseline=v,stored_equals_first=abs(first$value-v)<1e-10,
       same_date_n=sum(r$cog_date==first$cog_date),single_visit=nrow(r)==1,
       end_years=max(r[[timevar]]),diagnosis=first$baseline_diagnosis_dxsum)
 }))
 write_result(rv,paste0("visit_audit_",y,".csv"),TRUE)
 delta <- as.numeric(as.Date(d$cog_date)-as.Date(d$first_post_dnam_dti_date))
 key <- paste(d$RID,d$cog_date)
 dup <- d[duplicated(key)|duplicated(key,fromLast=TRUE),c(keys,"source_sheet","source_row")]
 write_result(dup,paste0("duplicate_date_candidates_",y,".csv"),TRUE)
 days <- qd(rv$first_lag_days)
 visit_summary[[y]] <- data.frame(y,n=nrow(rv),rows=nrow(d),single_visit=sum(rv$single_visit),
  first_on_mri=sum(rv$first_lag_days==0),lag_min=days[3],lag_q1=days[4],lag_median=days[5],lag_q3=days[6],lag_max=days[7],
  baseline_equals_first=sum(rv$stored_equals_first,na.rm=TRUE),baseline_missing=sum(is.na(rv$stored_baseline)),
  baseline_diff=sum(!rv$stored_equals_first,na.rm=TRUE),dup_extra=sum(duplicated(key)),
  time_day_mismatches=sum(abs(d[[timevar]]-delta/365.25)>1e-8,na.rm=TRUE),
  value_min=min(d$value),value_max=max(d$value))
 coverage[[paste(y,"all_long")]]<-cover(d,"all_long",y)
 common <- calc_design(d,markers,y,TRUE)
 write_result(common,paste0("common11_",y,".csv"),TRUE)
 coverage[[paste(y,"common11")]]<-cover(common,"common11",y)
 j <- calc_design(h,mri,y,TRUE)
 write_result(j,paste0("joint_MRI_",y,".csv"),TRUE)
 coverage[[paste(y,"joint")]]<-cover(j,"joint_MRI",y)
 for (m in mri) scales[[paste(y,m,"joint")]]<-make_scale(j,j,y,m,"joint_MRI")
 for (m in markers) {
   a <- calc_design(d,m,y)
   original_membership[[paste(y,m)]] <- data.frame(key=paste(y,m),a[,c("RID","source_row","cog_date","cog_viscode","cog_viscode2")])
   scales[[paste(y,m)]] <- make_scale(d,a,y,m,"primary")
   if (y!=outcomes[3]) model_sets[[paste(y,m)]]<-a
 }
 if (y!=outcomes[3]) model_sets[[paste(y,"joint")]]<-j
 drift[[y]] <- data.frame(y,main_rows=nrow(d),old_rows=nrow(h),main_people=nrow(one(d)),old_people=nrow(one(h)),
          visit_sequence_equal=identical(d[,keys],h[,keys]),visit_content_equal=identical(
            unname(as.matrix(d[,keys])),unname(as.matrix(h[,keys]))),
          diagnosis_diffs=sum(as.character(d$baseline_diagnosis_dxsum)!=as.character(h$baseline_diagnosis_dxsum[match(d$RID,h$RID)]),na.rm=TRUE))
 if (y==outcomes[1]) {
   h$adni_phase <- phase_for(h,old_anchor,scanner)
   model_sets[["scanner_M2_PSMD"]] <- calc_design(h,"first_psmd",y,extra="adni_phase")
   model_sets[["scanner_M1_PSMD"]] <- calc_design(h,"first_psmd",y)
   model_sets[["PhenoAge_RI_RS"]] <- calc_design(d,"dnamphenoage",y)
 }
}
saveRDS(model_sets,file.path(restricted,"model_frames.rds"),version=3)
write_result(do.call(rbind,original_membership),"model_membership.csv",TRUE)
write_result(do.call(rbind,scales),"standardization.csv")
write_result(do.call(rbind,coverage),"sample_coverage.csv")
write_result(do.call(rbind,visit_summary),"visit_summary.csv")
write_result(do.call(rbind,drift),"source_input_differences.csv")
b$blood_to_mri_days <- as.numeric(as.Date(b$first_post_dnam_dti_date)-as.Date(b$dnam_date))
b$any_common11 <- as.integer(core_complete)
b$amy_pet_24_candidate <- ifelse(is.na(b$amy_pet_centiloids),NA,as.integer(b$amy_pet_centiloids>=24))
b$observed_followup_cdr <- as.integer(b$RID%in%main_cog$RID[main_cog$outcome==outcomes[1]])
b$observed_followup_mem <- as.integer(b$RID%in%main_cog$RID[main_cog$outcome==outcomes[2]])
b$observed_followup_ef <- as.integer(b$RID%in%main_cog$RID[main_cog$outcome==outcomes[3]])
num <- c("first_dti_age","dnam_age_at_blood","educ","first_dti_time_from_dnam_years","blood_to_mri_days",
 "first_bag","first_fwf_single_shell_b1000","first_psmd","first_fwf_multi_shell","baseline_cdr_cdrsb",
 "baseline_cog_ADNI_MEM","amy_pet_centiloids","csf_ab42_ab40_bl","csf_ptau_bl","plasma_ptau181_bl","plasma_gfap",
 "plasma_nfl_bl","tau_pet_meta_temporal_suvr","first_wmh_log1p","fs_hippocampal_total_icv_resid","fs_ad_signature_thinning_z",clock)
summ <- lapply(num,function(k) {
 x<-b[[k]]; d<-qd(x)
 data.frame(field=k,n=sum(is.finite(x)),missing=sum(!is.finite(x)),mean=d[1],SD=d[2],min=d[3],Q1=d[4],median=d[5],Q3=d[6],max=d[7])
})
write_result(do.call(rbind,summ),"baseline232_continuous.csv")
cats <- c("female","apoe4_carrier","baseline_diagnosis_dxsum","amy_pet_24_candidate","first_dti_group",
          "observed_followup_cdr","observed_followup_mem","observed_followup_ef","any_common11")
catr <- lapply(cats,function(k) {
 x<-b[[k]]; t<-table(x,useNA="no")
 data.frame(field=k,level=names(t),n=as.integer(t),nonmissing=sum(!is.na(x)),missing=sum(is.na(x)),
             proportion=as.integer(t)/sum(!is.na(x)))
})
write_result(do.call(rbind,catr),"baseline232_categorical.csv")
write_result(data.frame(n_total=nrow(b),n_complete11=sum(core_complete),
                        n_le1=sum(b$first_dti_time_from_dnam_years<=1),
                        n_le2=sum(b$first_dti_time_from_dnam_years<=2),
                        n_le3=sum(b$first_dti_time_from_dnam_years<=3),
                        time_mismatches=sum(abs(b$blood_to_mri_days/365.25-b$first_dti_time_from_dnam_years)>1e-8),
                        min_days=min(b$blood_to_mri_days),n_same_blood_mri=sum(b$blood_to_mri_days==0),
                        n_same_viscode_hint=sum(!is.na(b$first_dti_viscode))),
              "baseline232_summary.csv")
write_result(data.frame(field=c("first_bag","first_fwf_single_shell_b1000","first_psmd","amy_pet_centiloids",
 "csf_ab42_ab40_bl","csf_ptau_bl","fs_hippocampal_total_icv_resid","fs_ad_signature_thinning_z"),
 missing=vapply(b[,c("first_bag","first_fwf_single_shell_b1000","first_psmd","amy_pet_centiloids","csf_ab42_ab40_bl","csf_ptau_bl",
 "fs_hippocampal_total_icv_resid","fs_ad_signature_thinning_z")],function(x) sum(is.na(x)),integer(1))),"key_missing.csv")
cat("Prepared frozen model frames, audit tables and restricted memberships.\n")
