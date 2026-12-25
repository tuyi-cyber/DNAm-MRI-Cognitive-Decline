# Targeted recheck using the frozen fixed5 input directory. No upstream models.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,!file.exists(args[2]))
read_input <- function(name) read.csv(file.path(args[1],name))
h <- read_input("adni_total_rebuilt_post_imaging_cognition_outcome_long.csv")
x <- read_input("rerun_subject_covariates_dxsum_three_imaging_fixed5.csv")
stopifnot(!anyDuplicated(x$RID),!anyNA(x$RID))
markers <- c("first_bag","first_fwf_single_shell_b1000","first_psmd")
results <- list()
dest <- paste0(args[2],".private")
dir.create(dest,showWarnings=FALSE,recursive=TRUE)
options(contrasts=c("contr.treatment","contr.poly"))
formula0 <- value~t*z*dx+first_dti_age+female+educ+apoe4_carrier+first_dti_time_from_dnam_years+base
design <- list()

for(y in c("cdr_cdrsb","cog_ADNI_MEM")){
 d <- merge(h[h$outcome==y,c("RID","time_from_first_dti_years","value")],x,all.x=TRUE)
 d$dx <- factor(d$baseline_diagnosis_dxsum,levels=c("CN","Dementia","MCI"))
 d$t <- d$time_from_first_dti_years
 d$base <- d[[paste0("baseline_",y)]]
 for(m in markers){
  d$z <- as.numeric(scale(d[[m]]))
  frame <- model.frame(formula0,data=d,na.action=na.omit)
  X <- model.matrix(formula0,frame)
  idx <- match(c("t:z:dxDementia","t:z:dxMCI"),colnames(X))
  stopifnot(!anyNA(idx),qr(X)$rank==ncol(X),all(attr(X,"assign")[idx]==max(attr(X,"assign"))))
  L0 <- diag(ncol(X))[idx,,drop=FALSE];colnames(L0)<-colnames(X)
  stopifnot(qr(L0)$rank==2L)
  key <- paste(y,m,sep="_")
  write.csv(L0,file.path(dest,paste0(key,"_L.csv")),row.names=FALSE)
  id <- d$RID[as.integer(rownames(frame))]
  design[[key]] <- data.frame(outcome=y,marker=m,n=length(unique(id)),obs=nrow(X),rank=qr(X)$rank,
   columns=ncol(X),rank_L=qr(L0)$rank,center=mean(d[[m]],na.rm=TRUE),scale=sd(d[[m]],na.rm=TRUE))
  if (!requireNamespace("lmerTest",quietly=TRUE)||!requireNamespace("lme4",quietly=TRUE)) next
  warn <- character()
  fit <- withCallingHandlers(lmerTest::lmer(value~t*z*dx+first_dti_age+female+educ+apoe4_carrier+
    first_dti_time_from_dnam_years+base+(1|RID),data=d,REML=FALSE,
    contrasts=list(dx="contr.treatment")),warning=function(w)warn<<-c(warn,conditionMessage(w)))
  nm <- names(lme4::fixef(fit))
  ix <- match(c("t:z:dxDementia","t:z:dxMCI"),nm)
  stopifnot(length(ix)==2L,!anyNA(ix),!anyDuplicated(ix),is.null(attr(lme4::getME(fit,"X"),"col.dropped")))
  L <- diag(length(nm))[ix,,drop=FALSE]
  stopifnot(identical(nm,colnames(X)),all(L==L0))
  saveRDS(fit,file.path(dest,paste0(key,".rds")))
  writeLines(c(warn,fit@optinfo$conv$lme4$messages),file.path(dest,paste0(key,".log")))
  if(lme4::isSingular(fit,tol=1e-4)||length(fit@optinfo$conv$lme4$messages)||fit@optinfo$conv$opt!=0||length(warn)) stop("Inspect flagged fit before proceeding")
  j <- lmerTest::contestMD(fit,L,ddf="Satterthwaite")
  stopifnot(j$NumDF==2)
  fr <- model.frame(fit)
  counts <- sapply(split(fr$RID,fr$dx),function(id)paste(length(unique(id)),length(id),sep="/"))
  results[[length(results)+1L]] <- data.frame(outcome=y,marker=m,F=j[["F value"]],Formula=paste(deparse(formula(fit)),collapse=" "),Random_effects="RI ML",Convergence="OK",Test_method="contestMD Satterthwaite",df1=j$NumDF,
    df2=j$DenDF,P=j[["Pr(>F)"]],N=length(unique(fr$RID)),visits=nrow(fr),CN=counts["CN"],
    MCI=counts["MCI"],Dementia=counts["Dementia"],optimizer=fit@optinfo$optimizer,
    singular=lme4::isSingular(fit),warnings=paste(c(warn,fit@optinfo$conv$lme4$messages),collapse=" | "))
 }
}
write.csv(do.call(rbind,design),file.path(dest,"design.csv"),row.names=FALSE)
if(length(results)!=6L) stop("BLOCKED: lme4/lmerTest unavailable. No formal result.")
a <- do.call(rbind,results)
stopifnot(identical(as.integer(a$N),c(209L,194L,208L,206L,192L,205L)),
          identical(as.integer(a$visits),c(760L,713L,756L,684L,652L,682L)))
a$q <- ave(a$P,a$outcome,FUN=function(p)p.adjust(p,"BH",n=3L))
write.csv(a,args[2],row.names=FALSE)
