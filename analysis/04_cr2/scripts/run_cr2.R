source("scripts/common.R")
source("scripts/cr2_math.R")
stopifnot(file.exists("logs/05_math_passed"))
mode <- commandArgs(TRUE)
mode <- if(length(mode))mode[1] else "independent"
stopifnot(mode%in%c("independent","official"))
if(mode=="official" && !requireNamespace("clubSandwich",quietly=TRUE))stop("Official M4 PENDING: clubSandwich missing")
p <- load_phase_inputs()
diag <- b_read("fit_diagnostics")
fixed <- b_read("all_fixed_coefficients")
pending <- subset(diag,structure=="M4")
p1 <- subset(diag,structure=="M1")
key <- function(x)paste(x$outcome,x$scenario,x$group,sep="|")
stopifnot(nrow(pending)==792L,all(pending$status=="PENDING_CR2"),
  !anyDuplicated(key(p1)))
pending$batch <- ifelse(pending$scenario=="A_full",1L,
           ifelse(pending$scenario%in%c("A_pair","B_full_pair","B_two_post","B_first_time","A_first_time","dx_interaction","legacy_bridge","A_no_T_conf"),2L,3L))
r <- pending[order(pending$batch,match(pending$outcome,outcomes)),]
calculate <- function(v) {
 d <- subset_data(p$long[[v$outcome]],v$scenario,v$group)
 def <- model_def(v$scenario,v$group)
 m <- prepare_model(d,def$formula)
 stopifnot(m$G==v$G,m$N==v$N,m$Xrank==v$rank)
 old <- p1[match(key(v),key(p1)),]
 ratio <- old$var_intercept/old$var_residual
 j <- fit_indices(def$terms,m$xnames)
 C <- diag(m$p)[j,,drop=FALSE]
 source_status <- if(mode=="official")"clubSandwich formal M4" else "independent CR2 math; package M4 PENDING"
 warn <- character()
 empty <- data.frame(beta=NA_real_,SE=NA_real_,df=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_,status="FAILED")
 e <- tryCatch(withCallingHandlers({
  a <- cr2_working_RI(m,ratio)
  official <- NULL
  ans <- cr2_contrast(a,C)
  if(mode=="official") {
    official <- fit_cr2(m,def$formula)
    one <- as.numeric(official$beta[match(m$xnames,names(official$beta))])
    stopifnot(max(abs(a$beta-one))<3e-5)
    n <- m$xnames[j]
    ss <- sqrt(diag(official$vcov))[n]
    dd <- official$df[n]
    point <- official$beta[n]
    ok <- is.finite(dd) & dd>1 & is.finite(ss)&ss>0
    cc <- qt_ci(point,ss,dd)
    ans <- data.frame(beta=ifelse(ok,point,NA_real_),SE=ifelse(ok,ss,NA_real_),
      df=dd,lower=ifelse(ok,cc[,1],NA_real_),upper=ifelse(ok,cc[,2],NA_real_),
      p=ifelse(ok,2*pt(-abs(point/ss),dd),NA_real_),status=ifelse(ok,"CALCULATED","FAILED_DF_OR_VARIANCE"))
  }
  cmp <- fixed[fixed$structure=="M1" & key(fixed)==key(v),]
  nr <- match(m$xnames,cmp$term)
  agree <- max(abs(a$beta-cmp$beta[nr]))
  stopifnot(is.finite(agree),agree<2e-7)
  stage <- NULL
  if (v$scenario=="dx_interaction") for (mm in def$marker) {
    idx <- fit_indices(paste0("t:dx",dx_levels[-1],":",mm,"_std"),m$xnames)
    mat <- diag(m$p)[idx,,drop=FALSE]
    stat <- tryCatch(if(is.null(official)) cr2_htz(a,mat) else {
      x <- clubSandwich::Wald_test(official$obj,constraints=mat,vcov=official$vcov,test="HTZ")
      c(F=x$Fstat,df_num=x$df_num,df_den=x$df_denom,p=x$p_val)
    },error=function(err) {
      warn <<- c(warn,conditionMessage(err))
      c(F=NA,df_num=2,df_den=NA,p=NA)
    })
    stage <- rbind(stage,data.frame(marker=mm,as.list(stat)))
  }
  list(ans=ans,htz=stage,maxlev=max(a$leverage),delta_beta=agree)
 },warning=function(w) {
  warn <<- c(warn,conditionMessage(w))
  invokeRestart("muffleWarning")
 }),error=function(err) {
   warn <<- c(warn,conditionMessage(err))
   list(ans=empty[rep(1,nrow(C)),],htz=NULL,maxlev=NA_real_,delta_beta=NA_real_)
 })
 main <- data.frame(v[c("outcome","scenario","group","batch","G","N","formula","rank","columns")],
  marker=def$marker,term=def$terms,e$ans,
  family=if(v$group=="joint")"MRI_joint_3" else if(v$group%in%mri)"MRI_single_3" else "DNAm_8",
  random_formula="(1 | RID)",working="Gaussian RI ML",var_intercept=old$var_intercept,
  var_residual=old$var_residual,convergence=old$convergence,optimizer_code=old$optimizer_code,
  max_cluster_leverage=e$maxlev,Phase02B_beta_max_abs_diff=e$delta_beta,
  mode=mode,formal_M4=if(mode=="official")e$ans$status else "PENDING_OFFICIAL_SOFTWARE",
  warning=paste(unique(warn),collapse=" | "),provenance=source_status)
 if(v$scenario=="dx_interaction" && is.null(e$htz))e$htz <- data.frame(marker=def$marker,F=NA,df_num=2,df_den=NA,p=NA)
 list(main=main,htz=if(is.null(e$htz))NULL else data.frame(v[c("outcome","scenario","group","G","N")],
    e$htz,family=main$family[1],mode=mode,provenance=source_status,warning=paste(unique(warn),collapse=" | ")))
}
apply_bh <- function(e) {
 e$q <- NA
 id <- interaction(e$outcome,e$scenario,e$family,drop=TRUE)
 for(i in split(seq_len(nrow(e)),id))e$q[i] <- p.adjust(e$p[i],"BH",n=if(e$family[i[1]]=="DNAm_8")8L else 3L)
 e
}
batch_files <- file.path("checkpoints",sprintf("cr2_%s_%04d.rds",mode,seq.int(1,nrow(r),by=18)))
for (i in seq_along(batch_files)) {
 f <- batch_files[i]
 j <- ((i-1)*18+1):min(i*18,nrow(r))
 if(file.exists(f))stop("Stale CR2 checkpoint. Start in a clean module.")
 {
   a <- list(key=key(r[j,]),answer=lapply(j,function(k)calculate(r[k,])))
   atomic(a,f)
 }
 cat(mode,min(j),max(j),"batch",r$batch[max(j)],"time",format(Sys.time(),"%H:%M:%S"),"\n")
 flush.console()
}
a <- unlist(lapply(batch_files,function(f)readRDS(f)$answer),recursive=FALSE)
co <- apply_bh(do.call(rbind,lapply(a,"[[","main")))
htz <- apply_bh(do.call(rbind,lapply(a,"[[","htz")))
stopifnot(nrow(co)==930,nrow(htz)==42)
w_csv(co,paste0("cr2_",mode,"_effects"))
w_csv(htz,paste0("cr2_",mode,"_HTZ"))
print(table(co$status))
print(table(co$batch,co$status))
writeLines(capture.output(sessionInfo()),file.path("logs",paste0("cr2_",mode,"_sessionInfo.txt")))
