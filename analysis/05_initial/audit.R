args <- commandArgs(TRUE)
dest <- normalizePath(args[1])
phase <- function(label) {
  stopifnot(length(path <- Sys.glob(label)) == 1L)
  path
}
hist <- phase("02_frames")
bdir <- phase("03_matched")
cdir <- phase("04_cr2")
official <- cdir
readcsv <- function(path) read.csv(path, check.names=FALSE, stringsAsFactors=FALSE)
writeout <- function(d,name) {
  write.csv(d,file.path(dest,paste0(name,".csv")),row.names=FALSE,na="")
}
source(file.path(bdir,"scripts/input.R"))
source(file.path(bdir,"scripts/models.R"))
old_dir <- function() hist
p <- load_phase_inputs()
source(file.path(cdir,"scripts/cr2_math.R"))
qt_ci <- function(beta,se,df) cbind(beta-qt(.975,df)*se,beta+qt(.975,df)*se)
family <- function(g) if (g=="joint") "MRI_joint_3" else if (g%in%mri) "MRI_single_3" else "DNAm_8"
sizes <- c(MRI_joint_3=3L,MRI_single_3=3L,DNAm_8=8L)
adjust <- function(d,by) {
  d$q <- NA_real_
  for (i in split(seq_len(nrow(d)),do.call(paste,c(d[c(by,"family")],sep="|"))))
    if (any(is.finite(d$p[i]))) d$q[i] <- p.adjust(d$p[i],"BH",n=sizes[[d$family[i[1]]]])
  d
}
zero_rows <- function(meta) data.frame(beta=NA_real_,SE=NA_real_,df=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_)
interval <- function(beta,se,df) {
  data.frame(beta=beta,SE=se,df=df,lower=beta-qt(.975,df)*se,
    upper=beta+qt(.975,df)*se,p=2*pt(-abs(beta/se),df),row.names=NULL)
}
rename_terms <- function(want,existing) {
  pick <- function(x) {
    key <- function(z) paste(sort(strsplit(z,":",fixed=TRUE)[[1]]),collapse=":")
    hit <- match(key(x),vapply(existing,key,""))
    if (is.na(hit)) stop(paste("missing coefficient",x))
    existing[hit]
  }
  unname(vapply(want,pick,""))
}
fit_checked <- function(d,f,which="M1") {
  d$id <- factor(d$RID,levels=unique(d$RID))
  random <- switch(which,M1=~1,M2=~t,M3=nlme::pdDiag(~t))
  fit <- nlme::lme(f,data=d,random=list(id=random),method="ML",na.action=na.fail,
    control=nlme::lmeControl(maxIter=100,msMaxIter=250,msMaxEval=400,returnObject=FALSE))
  stopifnot(nobs(fit)==nrow(d),isTRUE(all.equal(as.character(nlme::getGroups(fit)),as.character(d$id))),
    isTRUE(all.equal(as.numeric(resid(fit,level=0)),
      as.numeric(model.response(model.frame(f,d))-drop(model.matrix(f,d)%*%nlme::fixef(fit))), tolerance=1e-8)))
  V <- as.matrix(nlme::getVarCov(fit,type="random.effects"))
  list(fit=fit,re=V,d=d)
}
extract_ri <- function(a,term) {
  f <- a$fit
  label <- rename_terms(term,names(nlme::fixef(f)))
  v <- clubSandwich::vcovCR(f,type="CR2")
  vr <- clubSandwich::vcovCR(f,type="CR2",cluster=a$d$id)
  stopifnot(isTRUE(all.equal(as.matrix(v),as.matrix(vr),check.attributes=FALSE,tolerance=1e-10)))
  cc <- as.data.frame(clubSandwich::coef_test(f,vcov=v,test="Satterthwaite"))
  idx <- match(label,names(nlme::fixef(f)))
  z <- interval(nlme::fixef(f)[label],sqrt(diag(v))[label],cc$df_Satt[idx])
  stopifnot(max(abs(cc$SE[idx]-z$SE))<1e-11,
            max(abs(cc$p_Satt[idx]-z$p))<1e-11)
  covariance <- attr(v,"target")
  tau <- a$re[[1]]
  s2 <- f$sigma^2
  k <- vapply(covariance,nrow,0L)
  # A common scalar in the target leaves the CR2 adjustment invariant.
  target_scale <- covariance[[1]][1,1]/(tau+s2)
  target_error <- max(vapply(seq_along(k),function(j)
    max(abs(as.matrix(covariance[[j]])-target_scale*(diag(k[j])*s2+tau))),0))
  stopifnot(target_error<1e-7)
  U <- clubSandwich::vcovCR(f,type="CR2",form="estfun")
  u <- as.matrix(U)[label,,drop=FALSE]
  shares <- lapply(seq_len(nrow(u)),function(i) sort(u[i,]^2/sum(u[i,]^2),decreasing=TRUE))
  z$score_top1 <- vapply(shares,function(s)s[1],0)
  z$score_top3 <- vapply(shares,function(s)sum(head(s,3)),0)
  z$score_top5 <- vapply(shares,function(s)sum(head(s,5)),0)
  z$score_sumsq_error <- abs(rowSums(u^2)-z$SE^2)
  stopifnot(max(z$score_sumsq_error)<1e-8)
  z$target_abs_error <- target_error
  z
}
design_diagnose <- function(d,f,term,a=NULL) {
  x <- model.matrix(f,d)
  if (is.null(a)) {
    xw <- x
  } else {
    rr <- a$re[1,1]/a$fit$sigma^2
    xw <- x
    for (i in groupsplit(d)) xw[i,] <- forwardsolve(t(chol(diag(length(i))+rr)),x[i,,drop=FALSE])
  }
  nms <- rename_terms(term,colnames(x))
  lev <- NA_real_
  if (qr(xw)$rank == ncol(xw)) {
    bread <- chol2inv(chol(crossprod(xw)))
    lev <- max(vapply(groupsplit(d),function(i) {
      u <- xw[i,,drop=FALSE]; max(eigen(u%*%bread%*%t(u),symmetric=TRUE,only.values=TRUE)$values)
    },0))
  }
  value <- lapply(match(nms,colnames(x)),function(j) {
    target <- xw[,j]
    controls <- xw[,-j,drop=FALSE]
    e <- qr.resid(qr(controls),target)
    # Base keeps intercept, time, marker and all non-time-interaction covariate main effects.
    base <- controls[,!grepl(":",colnames(controls)),drop=FALSE]
    ref <- qr.resid(qr(base),target)
    shares <- sort(vapply(groupsplit(d),function(i)sum(e[i]^2)/sum(e^2),0),decreasing=TRUE)
    data.frame(relative_slope_information=sum(e^2)/sum(ref^2),
      contrast_design_top1=shares[1],contrast_design_top5=sum(head(shares,5)))
  })
  data.frame(rank=qr(x)$rank,columns=ncol(x),
    scaled_kappa=kappa(scale(x[,-1,drop=FALSE]),exact=TRUE),max_block_leverage=lev,
    do.call(rbind,value))
}
source(file.path(dest,"bridge.R"))
run_bridge()
