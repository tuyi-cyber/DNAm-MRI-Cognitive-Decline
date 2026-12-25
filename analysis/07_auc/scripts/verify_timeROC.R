# Inputs: locked wide prediction file, 20-block checkpoint directory, paired summary, new results directory
args=commandArgs(TRUE)
stopifnot(length(args)==4L)
d=read.csv(args[1]);h=read.csv(args[3]);out=args[4]
labels=c("clinical","clinical_AD_pathology","clinical_AD_pathology_MRI")
scores=as.matrix(d[paste0("OOF_",labels)])
stopifnot(nrow(d)==134,!anyDuplicated(d$RID),all(is.finite(scores)),sum(d$event)==34,
 sum(d$event==1 & d$time_years<=3)==23,sum(d$time_years>3)==77)
z=do.call(rbind,lapply(file.path(args[2],sprintf("auc_paired_%04d.rds",seq(1,2000,100))),readRDS))
stopifnot(identical(dim(z),c(2000L,5L)),all(is.finite(z)),max(abs(z[,4]-z[,2]+z[,1]))<1e-12,max(abs(z[,5]-z[,3]+z[,2]))<1e-12)
ci=function(x) unname(quantile(x,c(.025,.975),type=7))
stopifnot(max(abs(t(apply(z,2,ci))-as.matrix(h[c("lower","upper")])))<1e-12)
paired=data.frame(contrast=c("M2-M1","M3-M2","M3-M1"),point=c(h$estimate[4:5],h$estimate[3]-h$estimate[1]),t(apply(cbind(z[,4:5],z[,3]-z[,1]),2,ci)),valid=2000,failed=0)
names(paired)[3:4]=c("lo","hi")
write.csv(paired,file.path(out,"paired.csv"),row.names=FALSE)
print(paired,digits=12)
# Reconstruct only the first three draws for a paired audit, without rerunning the bootstrap.
set.seed(20261128,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
idx=lapply(1:3,function(j)sample.int(134,134,TRUE))
km_auc=function(i){
 tt=d$time_years[i];ev=d$event[i]
 r=survival::survfit(survival::Surv(tt,1-ev)~1)
 ca=which(tt<=3&ev==1);co=which(tt>3)
 wt=1/vapply(tt[ca],function(u)tail(c(1,r$surv[r$time<u]),1),numeric(1))
 apply(scores[i,],2,function(s)weighted.mean(rowMeans(outer(s[ca],s[co],">")+.5*outer(s[ca],s[co],"==")),wt))
}
for(j in 1:3)stopifnot(max(abs(km_auc(idx[[j]])-z[j,1:3]))<1e-10)
cat("20 saved blocks verified; survival KM spot checks 1-3 matched.\n")
suppressPackageStartupMessages({
 library(survival)
 library(timeROC)
})
stopifnot(exists("Surv",mode="function"),requireNamespace("timeROC",quietly=TRUE),
 identical(get("Surv",mode="function"),survival::Surv))
print(find("Surv"))
stopifnot(inherits(eval(quote(Surv(time_years,event)),d,environment()),"Surv"))
roc=function(i,j,iid=TRUE)timeROC(T=d$time_years[i],delta=d$event[i],marker=scores[i,j],cause=1,weighting="marginal",times=3,iid=iid)
res=do.call(rbind,lapply(1:3,function(j){
 a=roc(1:134,j);ci=confint(a,level=.95)
 saveRDS(list(roc=a,ci=ci),file.path(out,paste0("M",j,".rds")))
 print(class(a));print(names(a));print(a$times);print(a$AUC);print(names(ci));print(ci$CI_AUC)
 k=match(3,a$times);valid=which(!is.na(a$AUC));row=match(k,valid)
 stopifnot(inherits(a,"ipcwsurvivalROC"),sum(a$times==3)==1L,!is.na(row),
           length(a$AUC)==length(a$times),nrow(ci$CI_AUC)==length(valid))
 point=unname(a$AUC[k]);se=a$inference$vect_sd_1[k]
 raw=as.numeric(ci$CI_AUC[row,])
 # timeROC 0.4 pointwise bounds are percentages rounded to 2 decimals.
 stopifnot(length(raw)==2,all(abs(raw-round(100*(point+c(-1,1)*qnorm(.975)*se),2))<1e-8))
 b=raw/100
 stopifnot(all(is.finite(c(point,se,b))),0<=b[1],b[1]<=point,point<=b[2],b[2]<=1)
 data.frame(model=labels[j],auc=point,lower=b[1],upper=b[2],SE=unname(se),time=a$times[k])
}))
write.csv(res,file.path(out,"timeROC_actual.csv"),row.names=FALSE)
print(res,digits=14)
sessionInfo()
