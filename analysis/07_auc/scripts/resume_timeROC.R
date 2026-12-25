# Frozen prediction file, verified paired.csv and fresh private output directory.
options(error=function(){traceback(3);quit(status=1)})
args=commandArgs(TRUE)
stopifnot(length(args)==3L)
d=read.csv(args[1]);paired=read.csv(args[2]);out=args[3]
stopifnot(nrow(paired)==3L,all(paired$valid==2000),all(paired$failed==0))
labels=c("clinical","clinical_AD_pathology","clinical_AD_pathology_MRI")
scores=as.matrix(d[paste0("OOF_",labels)])
stopifnot(nrow(d)==134,!anyDuplicated(d$RID),all(is.finite(scores)),sum(d$event)==34,
 sum(d$event==1 & d$time_years<=3)==23,sum(d$time_years>3)==77)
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
