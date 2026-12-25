run_age <- function(confirm=FALSE,raw=NULL) {
out=NULL
for(y in ys)for(marker in c("first_bag","first_fwf_single_shell_b1000","first_psmd")){
 id=paste(y,marker)
 d=frames[[id]]
 if(is.null(d))d=read.csv(file.path(root,paste0('long_',y,'.csv')))
 m=mem[mem$key==id,]
 if(nrow(d)!=nrow(m))d=d[match(m$source_row,d$source_row),]
 a=orig[orig$outcome==y & orig$marker_var==marker,]
 stopifnot(nrow(a)==1,nrow(d)==nrow(m),all(d$RID==m$RID),all(d$source_row==m$source_row),all(as.character(d$cog_date)==m$cog_date),nrow(d)==a$n_observations,length(unique(d$RID))==a$n_participants)
 s=sc[sc$marker==marker & sc$model=='primary' & sc$y==y,]
 stopifnot(nrow(s)==1,abs(sd(d[[marker]])-s$historical_sd)<1e-8,abs(mean(d[[marker]])-s$historical_mean)<1e-8)
 d$baseline_diagnosis_dxsum=relevel(factor(d$baseline_diagnosis_dxsum),'CN')
 d[[paste0(marker,"_z")]]=as.numeric(scale(d[[marker]]))
 d$first_dti_age=(d$first_dti_age-75)/10
 d$age2=d$first_dti_age^2
 scenarios=c("linear","quadratic",if(y=="cog_ADNI_EF" && marker=="first_bag")c("linear_RI","quadratic_RI"))
 if(confirm) scenarios=c(if(a$random_effects=="random intercept plus slope") c("linear","quadratic"), "full", if(marker=="first_bag") "raw_full")
 for(test in scenarios){
  if(test=="raw_full"){
    d[[marker]]=raw[match(d$RID,b$RID)]
    d$first_bag_z=as.numeric(scale(d$first_bag))
  }
  print(c(y,marker,test))
  extra=c(paste0(time,":first_dti_age"),if(startsWith(test,"quadratic")||grepl("full",test))c("age2",paste0(time,":age2")))
  if(grepl("full",test)) extra=c(extra,paste0(time,":female"))
  fit=fit_for(d,y,marker,a$random_effects=="random intercept plus slope" && !endsWith(test,"_RI"),extra)
  z=data.frame(outcome=y,marker=marker,scenario=test,SD=sd(d[[marker]]),orig_beta=a$beta,orig_p=a$p_value,orig_q=a$q_value,fit$result)
  out=rbind(out,z)
  write.csv(fit$trace,file.path(outdir,paste0(if(confirm)"check_" else "",y,"_",marker,"_",test,"_trace.csv")),row.names=FALSE)
  if(!confirm) write.csv(out,file.path(outdir,"fits.csv"),row.names=FALSE)
 }
}
stopifnot(confirm || nrow(out)==20,all(is.finite(out$p_value)))
 out
}
