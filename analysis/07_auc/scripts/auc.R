source("scripts/common.R")
horizon <- 3
km_censor_left <- function(time,status,count,cut) {
 u <- sort(unique(time[time<=cut]))
 D <- vapply(u,function(t)sum(count[time==t & status==0]),0)
 risk <- vapply(u,function(t)sum(count[time>=t]),0)
 ratio <- rep(1,length(u))
 ok <- risk>0
 ratio[ok] <- 1-D[ok]/risk[ok]
 survival <- cumprod(ratio)
 list(left=c(1,survival)[match(time,u,nomatch=length(u)+1L)],end=tail(c(1,survival),1))
}
pair_auc <- function(risk,tc,st,h=3) {
 ca <- which(tc<=h & st==1L)
 co <- which(tc>h)
 M <- lapply(seq_len(ncol(risk)),function(i) {
   r <- outer(risk[ca,i],risk[co,i],"-")
   (r>0)+.5*(r==0)
 })
 function(count) {
  km <- km_censor_left(tc,st,count,h)
  if(!is.finite(km$end)||km$end<=0||
     any(km$left[ca[count[ca]>0]]<=0)||sum(count[ca])==0||sum(count[co])==0) return(rep(NA_real_,5L))
  wa <- ifelse(count[ca]>0,count[ca]/km$left[ca],0)
  wb <- count[co]/km$end
  scores <- vapply(M,function(m)drop(crossprod(wa,m%*%wb))/(sum(wa)*sum(wb)),0)
  c(scores,diff(scores))
 }
}
toy <- cbind(c(3,2,3,1),c(3,3,1,2),c(4,3,2,1))
tT <- c(1,1.5,4,5)
dT <- c(1L,0L,0L,0L)
stopifnot(abs(pair_auc(toy,tT,dT)(rep(1,4))[1]-.75)<1e-12,
          identical(unname(pair_auc(toy,tT,dT)(rep(1,4))[2:3]),c(1,1)))
cat("Concordance, tie weighting and cumulative/dynamic cases validated\n")
d <- read_layer("dementia_prediction_restricted")
oof <- read_layer("archived_inputs/oof")
stopifnot(nrow(d)==134,nrow(oof)==402,!anyDuplicated(d$RID),sum(d$event)==34,
  sum(d$event==1 & d$time_years<=3)==23,sum(d$event==0 & d$time_years<=3)==34,
  sum(d$time_years>3)==77,max(abs(d$time_years-d$time_from_verified_anchor))<1e-9)
labels <- c("clinical","clinical_AD_pathology","clinical_AD_pathology_MRI")
S <- as.matrix(d[paste0("OOF_",labels)])
for(i in seq_along(labels)) {
  q <- oof[oof$model==labels[i],]
  j <- match(d$RID,q$RID)
  stopifnot(nrow(q)==134,!anyNA(j),all(d$event==q$event[j]),
    all(abs(d$time_years-q$time_years[j])<1e-10),all(abs(S[,i]-q$linear_predictor[j])<1e-10))
}
time <- d$time_years
event <- d$event
km <- km_censor_left(time,event,rep(1,nrow(d)),horizon)
r <- survival::survfit(survival::Surv(time,1-event)~1)
expected <- summary(r,times=3,extend=TRUE)$surv
stopifnot(abs(expected-km$end)<1e-12)
f <- pair_auc(S,time,event)
point <- f(rep(1,nrow(d)))
set.seed(20261128,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
n <- nrow(d)
values <- matrix(NA_real_,2000L,5L)
for (start in seq.int(1,2000,100)) {
 j <- start:min(start+99L,2000L)
 z <- t(vapply(j,function(i)f(tabulate(sample.int(n,n,TRUE),nbins=n)),numeric(5)))
 out <- file.path("checkpoints",sprintf("auc_paired_%04d.rds",start))
 if(file.exists(out))stopifnot(identical(readRDS(out),z)) else atomic(z,out)
 values[j,] <- z
}
name <- c(labels,"delta_pathology_minus_clinical","delta_MRI_minus_pathology")
rr <- data.frame(comparison=name,as.data.frame(t(vapply(seq_along(name),function(i)agg_sim(values[,i],point[i]),numeric(9)))))
names(rr)[2:10] <- names(agg_sim(values[,1],point[1]))
rr$se <- apply(values,2,sd,na.rm=TRUE)
rr$seed <- 20261128
rr$estimand <- "3-year marginal IPCW; fixed paired out-of-fold risk; conditional percentile intervals"
w_csv(rr,"auc_paired")
w_csv(data.frame(N=nrow(d),events=sum(event),cases_at_3=sum(event==1 & time<=3),
 early_censored=sum(event==0 & time<=3),dynamic_controls=sum(time>3),exactly_at_3=sum(time==3),
 censor_KM_at_3=km$end,distinct_RIDs=nrow(d),OOF_match=TRUE,death_status="UNKNOWN"),"auc_risk_audit")
cat("Risk and OOF matched; censoring at 3 years independently verified against survival::survfit\n")
print(rr[c("comparison","estimate","lower","upper","success")])
