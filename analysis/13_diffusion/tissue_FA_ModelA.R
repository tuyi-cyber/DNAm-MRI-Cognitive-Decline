# Fit only the newly locked exploratory tissue FA models, with no writes of participant rows.
args <- commandArgs(TRUE)
for(out in args[1:2]) stopifnot(dir.exists(out))
reuse <- length(args)==3L && identical(args[3],"--diagnose-only")
freeze <- args[1]
region <- args[2]
if(reuse){
    prev_val <- read.csv(file.path(region,"tissue_FA_ModelA_CR2.csv"))
    prev_cov <- read.csv(file.path(region,"cluster_influence.csv"))
}
options(contrasts=c("contr.treatment","contr.poly"), warn=1)
read <- function(x)read.csv(file.path(freeze,paste0(x,".csv")),check.names=FALSE)
b <- read("baseline232")
p <- read("matched_BAG_and_FA_provenance")
stopifnot(!anyDuplicated(p$RID), !anyDuplicated(b$RID))
subset_p <- subset(p, matched_DTI_ImageID==1 & first_fwf_pipeline_group=="single_shell_b1000" &
                       is.finite(first_fwf_fa_wm_mean_new) & is.finite(first_fwf_single_shell_b1000))
stopifnot(nrow(subset_p)==211,
          all(subset_p$first_fwf_single_shell_b1000 == b$first_fwf_single_shell_b1000[match(subset_p$RID,b$RID)]),
          all(subset_p$first_fwf_fa_wm_mean_new==subset_p$first_fwf_fa_wm_mean))
zo <- c(B="cdr_cdrsb", M="cog_ADNI_MEM", E="cog_ADNI_EF")
labels <- c(B="CDR-SB",M="ADNI-MEM",E="ADNI-EF")
covariates <- "age + female + educ + apoe4_carrier + gap + dx + t:age + t:dx"
fa <- "tissue_FA"
deriv <- function(d) {
  d$tissue_FA <- subset_p$first_fwf_fa_wm_mean_new[match(d$RID,subset_p$RID)]
  d
}
cor_layer <- function(d,label) {
  one <- d[!duplicated(d$RID),]
  do.call(rbind,lapply(c("first_fwf_single_shell_b1000","first_psmd"),function(m){
    dd <- one[complete.cases(one[c(fa,m)]),c(fa,m)]
    test <- cor.test(dd[[fa]],dd[[m]])
    data.frame(sample=label, marker=m, participants=nrow(dd), Pearson=unname(test$estimate),
      Pearson_low=test$conf.int[1], Pearson_high=test$conf.int[2],
      Spearman=cor(dd[[fa]],dd[[m]],method="spearman"))
  }))
}
df_results <- list()
df_influence <- list()
samples <- list()
rows <- list(cor_layer(deriv(b),"Linked FWF sample"))
oldcom <- list()
for(k in names(zo)) {
  d0 <- read(paste0("common11_",zo[k]))
  d <- deriv(d0)
  d <- d[is.finite(d$tissue_FA),]
  d <- d[order(d$RID,d$cog_date,d$source_row),]
  if(!nrow(d)) stop("No usable common sample")
  d$t <- as.numeric(as.Date(d$cog_date)-as.Date(d$first_post_dnam_dti_date))/365.25
  d$gap <- as.numeric(as.Date(d$first_post_dnam_dti_date)-as.Date(d$dnam_date))/365.25
  d$age <- d$first_dti_age-75
  d$dx <- factor(d$baseline_diagnosis_dxsum, levels=c("CN","MCI","Dementia"))
  d$id <- factor(d$RID)
  stopifnot(max(abs(d$t-d$time_from_first_dti_years))<1e-8,
            max(abs(d$gap-d$first_dti_time_from_dnam_years))<1e-8,
            length(d$value)==nrow(d))
  ii <- split(seq_len(nrow(d)),d$id)
  n <- length(ii)
  once <- d[!duplicated(d$RID),]
  dates <- vapply(ii,function(j)length(unique(d$cog_date[j])),0L)
  stopifnot(sum(dates)==length(unique(paste(d$RID,d$cog_date))))
  rows[[length(rows)+1L]] <- cor_layer(d,labels[k])
  samples[[k]] <- data.frame(outcome=labels[k], G=n, N=nrow(d), parent_G=length(unique(d0$RID)),
       parent_N=nrow(d0), two_dates=sum(dates>=2L), three_dates=sum(dates>=3L),
       median_unique_dates=median(dates), median_last_MRI_years=median(vapply(ii,function(j)max(d$t[j]),0.0)),
       tissue_FA_mean=mean(once$tissue_FA), tissue_FA_SD=sd(once$tissue_FA))
  for(m in c(fa,"first_fwf_single_shell_b1000","first_psmd")){
    sd1 <- sd(once[[m]])
    stopifnot(is.finite(sd1),sd1>0)
    d[[paste0(m,"_std")]] <- (d[[m]]-mean(once[[m]]))/sd1
  }
  same <- n==length(unique(d0$RID)) && nrow(d)==nrow(d0)
  oldcom[[k]] <- data.frame(outcome=labels[k],G=n,N=nrow(d),frozen_comparable=same)
  for(group in c("Single tissue FA","Joint tissue FA + FWF")) {
    markers <- if(group=="Single tissue FA") c("tissue_FA_std") else c("tissue_FA_std","first_fwf_single_shell_b1000_std")
    f <- as.formula(paste("value ~ t * (",paste(markers,collapse=" + "),") +",covariates))
    X <- model.matrix(f,d)
    stopifnot(nrow(X)==nrow(d))
    terms <- paste0("t:",markers)
    val <- data.frame(outcome=labels[k],model=group,coefficient=terms,G=n,N=nrow(d),
             beta=NA_real_,SE=NA_real_,df=NA_real_,lower=NA_real_,upper=NA_real_,p=NA_real_,
             status="",design_rank=qr(X)$rank,design_columns=ncol(X),
             kappa_exact=kappa(X,exact=TRUE), stringsAsFactors=FALSE)
    if(val$design_rank[1L]!=ncol(X)) {
      val$status <- "RANK_DEFICIENT"
      df_results[[length(df_results)+1L]] <- val
      next
    }
    if(reuse){
      prev <- subset(prev_val, outcome==labels[k] & model==group)
      w <- subset(prev_cov, outcome==labels[k] & model==group)
      stopifnot(identical(prev$coefficient,terms),all(prev$G==n),all(prev$N==nrow(d)))
      est <- prev$beta
      se <- prev$SE
      sig2 <- w$error_sd[1]^2
      ri2 <- w$working_ri_sd[1]^2
    } else {
      fit <- tryCatch(nlme::lme(f,d,random=~1|id,method="ML",
        control=nlme::lmeControl(maxIter=100,msMaxIter=150,returnObject=FALSE)),error=identity)
      if(inherits(fit,"error")) {
        val$status <- paste0("FIT_FAILED: ",conditionMessage(fit))
        df_results[[length(df_results)+1L]] <- val
        next
      }
      V <- clubSandwich::vcovCR(fit,cluster=fit$groups$id,type="CR2")
      stat <- as.data.frame(clubSandwich::coef_test(fit,vcov=V,test="Satterthwaite"))
      sel <- match(terms,stat$Coef)
      stopifnot(!anyNA(sel),length(terms)==length(sel))
      df <- stat$df_Satt[sel]
      est <- stat$beta[sel]
      se <- stat$SE[sel]
      val$beta <- est
      val$SE <- se
      val$df <- df
      val$lower <- est - qt(.975,df)*se
      val$upper <- est + qt(.975,df)*se
      val$p <- stat$p_Satt[sel]
      val$status <- ifelse(df<4,"LOW_DF_LT4","CALCULATED")
      df_results[[length(df_results)+1L]] <- val
      # Conditional deletion at the fitted working covariance, not refitted models.
      sig2 <- fit$sigma^2
      ri2 <- as.numeric(nlme::VarCorr(fit)[1L,"Variance"]) 
    }
    proj <- lapply(ii,function(i){
      xv <- X[i,,drop=FALSE]
      yv <- d$value[i]
      vInv <- diag(1/sig2,length(i)) - matrix(ri2/(sig2*(sig2+length(i)*ri2)),length(i),length(i))
      list(A=crossprod(xv,vInv%*%xv), b=crossprod(xv,vInv%*%yv))
    })
    A <- Reduce("+",lapply(proj,"[[","A"))
    z <- Reduce("+",lapply(proj,"[[","b"))
    bhat <- solve(A,z)
    if(!reuse) stopifnot(max(abs(drop(bhat)-nlme::fixef(fit)))<1e-7)
    stopifnot(max(abs(drop(bhat)[match(terms,colnames(X))]-est))<1e-7)
    inverse_root <- backsolve(chol(A),diag(ncol(X)))
    lev <- vapply(proj,function(g) max(eigen(crossprod(inverse_root,g$A%*%inverse_root),
                                           symmetric=TRUE,only.values=TRUE)$values),0.0)
    del <- t(matrix(vapply(proj,function(g)
      drop(solve(A-g$A,z-g$b)-bhat)[match(terms,colnames(X))],numeric(length(terms))),nrow=length(terms)))
    stopifnot(nrow(del)==n, ncol(del)==length(terms))
    df_influence[[length(df_influence)+1L]] <- do.call(rbind,lapply(seq_along(terms),function(j) {
      magn <- sort(abs(del[,j]),decreasing=TRUE)
      data.frame(outcome=labels[k],model=group,term=terms[j],max_cluster_leverage=max(lev),
                 max_deletion_change=magn[1],second_deletion_change=magn[2],third_deletion_change=magn[3],
                 max_change_over_CR2_SE=magn[1]/se[j], working_ri_sd=sqrt(ri2), error_sd=sqrt(sig2),
                 joint_marker_VIF=if(length(markers)==2L)1/(1-cor(once[[fa]],once$first_fwf_single_shell_b1000)^2) else NA)
    }))
  }
}
emit <- function(data,f)write.csv(data,file.path(region,f),row.names=FALSE,na="")
emit(do.call(rbind,df_influence),"cluster_influence.csv")
if(reuse) {
  print("Influence regenerated using saved fitted covariance and effects. No model fitted.")
  quit(save="no")
}
res <- do.call(rbind,df_results)
res$q <- NA_real_
res$BH_family <- ifelse(res$model=="Single tissue FA","3 single-tissue-FA outcome slopes","6 joint-model FWF/tissue FA slopes")
for(family in unique(res$BH_family)){
  i <- which(res$BH_family==family)
  res$q[i] <- p.adjust(res$p[i],"BH",n=length(i))
}
emit(res,"tissue_FA_ModelA_CR2.csv")
emit(do.call(rbind,samples),"coverage.csv")
emit(do.call(rbind,rows),"tissue_FA_correlations.csv")
emit(do.call(rbind,oldcom),"references.csv")
print(res)
print(sessionInfo())
