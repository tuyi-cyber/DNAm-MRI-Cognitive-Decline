source("clinical.R")
source("age_models.R")
options(age.confirm=TRUE)
e=read.csv('clinical_age.csv',check.names=FALSE)
e=e[!is.na(e$first_bag_correction_method)&nzchar(e$first_bag_correction_method),]
e=e[order(e$RID),];b=b[order(b$RID),]
stopifnot(nrow(e)==232,all(e$RID==b$RID),all(e$first_bag_mri_age_corrected_file==b$first_dti_age),max(abs(e$first_bag_cncorrected_pyment3-b$first_bag))<1e-7,all(e$first_bag_image_id==b$first_bag_image_id))
age=b$first_dti_age;raw=e$first_bag_uncorrected_pyment3
stopifnot(max(abs(raw-(e$first_brain_age_pyment3-age)))<1e-6)
set.seed(20261219)
ii=replicate(10000,sample.int(nrow(b),nrow(b),replace=T))
cors=NULL
for(method in c("pearson","spearman")){
 vals=function(i)c(cor(age[i],raw[i],method=method),cor(age[i],b$first_bag[i],method=method))
 boot=apply(ii,2,vals)
 r=vals(seq_len(nrow(b)))
 ci=t(apply(rbind(boot,boot[2,]-boot[1,]),1,quantile,c(.025,.975)))
 pv=sapply(list(raw,b$first_bag),function(v)cor.test(age,v,method=method,exact=FALSE)$p.value)
 cors=rbind(cors,data.frame(method,stage=c("raw","corrected","corrected minus raw"),estimate=c(r,diff(r)),lo=ci[,1],hi=ci[,2],p=c(pv,NA)))
}
write.csv(cors,file.path(outdir,"correlations.csv"),row.names=FALSE)
print(cors)
out=run_age(TRUE,raw)
out$q_MRI=NA_real_
for(y in ys){
 i=which(out$outcome==y & out$scenario=="full")
 stopifnot(length(i)==3)
 out$q_MRI[i]=p.adjust(out$p_value[i],"BH")
}
out$per_year=out$beta/out$SD
write.csv(out,file.path(outdir,"check.csv"),row.names=FALSE)
print(out[out$marker=="first_bag",c("outcome","scenario","beta","per_year","p_value","q_MRI","singular","opt_code")])
