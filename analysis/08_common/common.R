args=commandArgs(TRUE)
a=args[1]; f=args[2]; o=args[3]
source(file.path(a,"scripts/profile_lmm.R"))
rd=function(x) read.csv(file.path(a,"results/restricted",paste0(x,".csv")))
raw=function(x)read.csv(file.path(f,"02_model_outputs/final_rebuilt_focused_BAG_FWF_PSMD_DNAm",paste0(x,"_LMM_results.csv")))
ref=rbind(raw("DNAm_clock"),raw("MRI_marker"))
b=rd("baseline232"); stopifnot(nrow(b)==232,!anyDuplicated(b$RID))
core=c("first_dti_age","female","educ","apoe4_carrier","baseline_diagnosis_dxsum","first_dti_time_from_dnam_years")
stopifnot(all(complete.cases(b[core])))
tm="time_from_first_dti_years"; fw="first_fwf_single_shell_b1000"
res=di=flow=NULL
keep=c("beta","CI_lower","CI_upper","p_value","n_participants","n_observations")
for(y in c("cdr_cdrsb","cog_ADNI_MEM","cog_ADNI_EF")){
 x=ref[ref$outcome==y,]; m=x$marker_var; stopifnot(length(m)==11)
 l=rd(paste0("long_",y));d=rd(paste0("common11_",y));base=paste0("baseline_",y)
 stopifnot(all(l$RID%in%b$RID),all(complete.cases(l[c(core,base,"value",tm)])),identical(sort(d$source_row),sort(l$source_row[complete.cases(l[m])])),identical(sort(d$source_row),sort(l$source_row[!is.na(l[[fw]])])),all(l[[tm]]>=0))
 for(v in m)stopifnot(max(abs(as.numeric(scale(d[[v]]))-d[[paste0(v,"_z")]]))<1e-10)
 d[[y]]=d$value
 flow=rbind(flow,data.frame(outcome=y,cohort=nrow(b),missing_outcome=nrow(b)-length(unique(l$RID)),observed=length(unique(l$RID)),visits=nrow(l),missing_covariates=sum(!complete.cases(l[c(core,base)])),FWF_only=length(unique(l$RID[is.na(l[[fw]])&!is.na(l$first_psmd)])),FWF_PSMD=length(unique(l$RID[is.na(l$first_psmd)])),common=length(unique(d$RID)),common_visits=nrow(d)))
 for(i in seq_along(m)){
 v=m[i];r=x[i,];stopifnot(r$n_observations==sum(!is.na(l[[v]])),r$n_participants==length(unique(l$RID[!is.na(l[[v]])])))
 if(v==fw){q=r[keep];re=if(r$random_effects=="random intercept")"RI" else "RS";src="frozen FWF"}else{
 z=paste0(v,"_z");form=reformulate(c(paste(tm,"*",z),core,base),y)
 for(s in c(TRUE,FALSE)){
 u=profile_lmm(d,form,paste0(tm,":",z),s)$result
 di=rbind(di,data.frame(outcome=y,marker=v,u))
 print(c(y,v,u$opt_code,u$singular,u$projected_gradient_max,u$min_hessian_eigen))
 if(!u$singular && u$opt_code==0)break
 }
 stopifnot(is.finite(u$p_value),!u$singular,u$opt_code==0)
 q=u[keep];re=if(s)"RS" else "RI";src="common ML"
 }
 names(q)=paste0("common_",keep)
 res=rbind(res,data.frame(r[c("outcome","marker","marker_var","domain",keep,"q_value","random_effects")],q,common_RE=re,source=src))
 }
}
res$common_q=ave(res$common_p_value,res$outcome,res$domain,FUN=function(p)p.adjust(p,"BH"))
stopifnot(max(abs(res$q_value-ave(res$p_value,res$outcome,res$domain,FUN=function(p)p.adjust(p,"BH"))))<1e-10)
for(k in c("comparison","diagnostics","flow"))write.csv(switch(k,comparison=res,diagnostics=di,flow=flow),file.path(o,if(k=="comparison")"initial_screen.csv" else paste0(k,".csv")),row.names=FALSE)
print(flow);print(sessionInfo())
