args <- commandArgs(TRUE)
phase <- normalizePath(args[1],mustWork=TRUE)
r <- file.path(phase,"results")
s <- file.path(r,"restricted")
raw <- file.path(s,"archived_inputs")
rc <- function(p) read.csv(p,check.names=FALSE)
write <- function(data,name) write.csv(data,file.path(r,name),row.names=FALSE,na="")
b <- rc(file.path(s,"baseline232.csv"))
a <- rc(file.path(raw,"anchor.csv"))
m <- rc(file.path(s,"matched_BAG_and_FA_provenance.csv"))
d <- merge(b,m,by="RID",suffixes=c("_baseline","_audit"))
m1 <- lm(first_expected_cn_brain_age_pyment3 ~ first_bag_mri_age_corrected_file + I(first_bag_mri_age_corrected_file^2) + female_audit,d)
m2 <- lm(first_expected_cn_brain_age_pyment3 ~ analysis_mri_age + I(analysis_mri_age^2) + female_audit,d)
models <- list(corrected_file_age=m1,baseline_analysis_mri_age=m2)
write(do.call(rbind,lapply(names(models),function(nm) {
 f<-models[[nm]]
 data.frame(model=nm,term=names(coef(f)),coefficient=unname(coef(f)),n=nobs(f),
            max_abs_residual=max(abs(residuals(f))),RMSE=sqrt(mean(residuals(f)^2)))
})),"bag_expected_values_coefficient_recovery.csv")
write(data.frame(n=nrow(d),CN_in_analytic_cohort=sum(d$baseline_diagnosis_dxsum=="CN"),
                 corrected_BAG_pearson=cor(d$first_bag,d$first_dti_age),
                 corrected_BAG_spearman=cor(d$first_bag,d$first_dti_age,method="spearman"),
                 raw_BAG_pearson=cor(d$first_bag_uncorrected_pyment3,d$first_bag_mri_age_corrected_file),
                 raw_BAG_spearman=cor(d$first_bag_uncorrected_pyment3,d$first_bag_mri_age_corrected_file,method="spearman"),
                 MRI_age_different=sum(abs(d$analysis_mri_age-d$first_bag_mri_age_corrected_file)>1e-8),
                 age_used_for_BAG_min=min(d$first_bag_mri_age_corrected_file),age_used_for_BAG_max=max(d$first_bag_mri_age_corrected_file)),
      "bag_age_diagnostics.csv")
clocks <- c("horvath2013","hannum","dnamphenoage","grimage","grimage2","dunedinpace","skinandblood","pcbrainage")
f3 <- a[complete.cases(a[,c(clocks,"first_bag","first_fwf","first_psmd")]),]
fs <- a[complete.cases(a[,c(clocks,"first_bag","first_fwf_single_shell_b1000","first_psmd")]),]
pairs <- function(df,grp,fwf) data.frame(sample_source=grp,n=nrow(df),BAG_FWF=cor(df$first_bag,df[[fwf]]),BAG_PSMD=cor(df$first_bag,df$first_psmd),FWF_PSMD=cor(df[[fwf]],df$first_psmd))
samp <- lapply(c("cdr_cdrsb","cog_ADNI_MEM","cog_ADNI_EF"),function(y) {
 a<-rc(file.path(s,paste0("common11_",y,".csv")))
 a<-a[!duplicated(a$RID),]
 subset_fa<-d[d$RID%in%a$RID & d$matched_DTI_ImageID==1 & !is.na(d$first_fwf_fa_wm_mean_new) & d$first_fwf_pipeline_group=="single_shell_b1000",]
 data.frame(y,n=nrow(a),FA_scalar_count=nrow(subset_fa),FA_EQly_complete=nrow(subset_fa)==nrow(a))
})
write(do.call(rbind,samp),"fa_available_per_outcome.csv")
j<-rc(file.path(s,"joint_MRI_cdr_cdrsb.csv"))
j<-j[!duplicated(j$RID),]
write(rbind(pairs(f3,"Figure 3 original pooled FWF","first_fwf"),pairs(fs,"232 anchor, primary single-shell FWF","first_fwf_single_shell_b1000"),pairs(j,"Results CDR-SB MRI joint sample","first_fwf_single_shell_b1000")),"correlation_input_reconstruction.csv")
p<-rc(file.path(s,"dementia_prediction_restricted.csv"))
eligible <- b$dxsum_incident_dementia_at_risk==1
duration <- as.numeric(as.Date(ifelse(b$dxsum_incident_dementia_event==1,b$dxsum_incident_dementia_event_date,b$dxsum_last_post_dti_date)) -
                       as.Date(b$first_post_dnam_dti_date))/365.25
eligible_valid <- eligible & is.finite(duration) & duration>0
allpred <- c("first_dti_age","female","educ","apoe4_carrier","amy_pet_centiloids","csf_ptau_bl","csf_ab42_ab40_bl",
             "first_bag","first_fwf_single_shell_b1000","first_psmd")
p_condition <- eligible_valid & complete.cases(b[,allpred])
p_condition[is.na(p_condition)]<-FALSE
write(data.frame(historical_riskflag=sum(eligible,na.rm=TRUE),valid_positive_time_risk_flag=sum(eligible_valid,na.rm=TRUE),
             complete_model_n=sum(p_condition),OOF_set_equal=setequal(b$RID[p_condition],p$RID),
             negative_plasma_Gfap_values=sum(b$plasma_gfap<0,na.rm=TRUE),
             missing_DTI_ImageID=sum(is.na(b$first_dti_image_id)|trimws(as.character(b$first_dti_image_id))=="")),
      "remaining_qc_counts.csv")
cat("Independent source consistency checks complete.\n")
