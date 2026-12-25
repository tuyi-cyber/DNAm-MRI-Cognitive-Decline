args=commandArgs(TRUE)
A=args[1]; O=args[2]; T=args[3]
source(file.path(A,"scripts/profile_lmm.R"))
frames=readRDS(file.path(A,"results/restricted/model_frames.rds"))
main=subset(read.csv(file.path(O,"MRI_marker_LMM_results.csv")),outcome=="cog_ADNI_MEM")
old=subset(read.csv(file.path(A,"results/fit_archive_branch_v4/table2_fits.csv")),outcome=="cog_ADNI_MEM" & domain=="MRI marker")
stopifnot(nrow(main)==3,all(main$random_effects=="random intercept"),all(old$archived_numeric_match))
main$marker=c("BAG","FWF","PSMD")[match(main$marker_var,c("first_bag","first_fwf_single_shell_b1000","first_psmd"))]
annual=cum=NULL
for(i in 1:3){
 r=main[i,];v=r$marker_var
 a=old[old$marker==v,];d=frames[[paste("cog_ADNI_MEM",v)]]
 d$cog_ADNI_MEM=d$value
 stopifnot(nrow(a)==1,abs(a$beta-r$beta)<1e-8,nrow(d)==r$n_observations,length(unique(d$RID))==r$n_participants,
 max(abs(scale(d[[v]])-d[[paste0(v,"_z")]]))<1e-9,all(d$time_from_first_dti_years>=0))
 first=d[order(d$RID,d$time_from_first_dti_years,d$source_row),]
 first=first[!duplicated(first$RID),]
 stopifnot(all(d$baseline_cog_ADNI_MEM==first$value[match(d$RID,first$RID)]))
 form=update(as.formula(a$model_formula),. ~ . + time_from_first_dti_years:first_dti_age)
 z=profile_lmm(d,form,c("time_from_first_dti_years:first_dti_age",a$term),FALSE)$result
 stopifnot(all(z$opt_code==0),all(!z$singular),all(z$min_hessian_eigen>0),all(is.finite(z$p_value)))
 for(k in c("beta","SE","CI_lower","CI_upper"))z[[k]]=z[[k]]*c(10,1)
 annual=rbind(annual,data.frame(marker=r$marker,contrast=c("Age +10 years","MRI +1 SD"),z))
 years=c(1,2,3,5)
 cum=rbind(cum,data.frame(marker=r$marker,n=r$n_participants,visits=r$n_observations,years,beta=r$beta*years,lower=r$CI_lower*years,upper=r$CI_upper*years,annual_p=r$p_value,annual_q=r$q_value))
}
write.csv(annual,file.path(T,"annual.csv"),row.names=FALSE)
write.csv(cum,file.path(T,"cumulative.csv"),row.names=FALSE)
print(annual[,c(1,2,4:9,12)],digits=7)
print(cum,digits=5)
sessionInfo()
