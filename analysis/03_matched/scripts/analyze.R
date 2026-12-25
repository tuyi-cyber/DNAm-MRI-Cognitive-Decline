source("scripts/input.R")
source("scripts/models.R")
stopifnot(file.exists("logs/04_validation_passed"))
cr2_usable <- FALSE # Preserve the archived two-stage workflow. Module 04 runs official CR2.
input <- load_phase_inputs()
b2_write(input$scales,"participant_scales")
b2_write(input$flows,"sample_flow")
form_string <- function(f) paste(deparse(f,width.cutoff=500),collapse=" ")
normalize_term <- function(n) vapply(strsplit(n,":",fixed=TRUE),function(v)paste(sort(v),collapse=":"),"")
resolve <- function(a,b) match(normalize_term(a),normalize_term(b))
get_model_keys <- function(s,g) {
  primary <- c("M5","M4","M1")
  if (s %in% c("A_full","A_pair","B_full_pair","B_two_post") || g=="joint") primary <- c(primary,"M2","M3")
  if (s=="A_full") primary <- c(primary,"M5_exchange","M1_REML","M2_REML","M3_REML")
  primary
}
wrap <- function(f) {
 w <- character()
 a <- tryCatch(withCallingHandlers(f(),warning=function(s) {
    w <<- c(w,conditionMessage(s))
    invokeRestart("muffleWarning")
 }),error=function(e)e)
 list(a=a,warning=paste(unique(w),collapse=" | "))
}

rows_for <- function(y,s,g,d,target_terms,structure,prep,form) {
  method <- if(grepl("_REML$",structure))"REML" else if(grepl("^M[1234]",structure))"ML" else "Marginal"
  type <- sub("_REML$","",structure)
  model_status <- "COMPLETE"
  result <- NULL
  warning <- ""
  if(type=="M4" && !cr2_usable) {
     model_status <- "PENDING_CR2"
     warning <- "clubSandwich unavailable; see corresponding M5 for verified fallback"
  } else if (inherits(prep$a,"error")) {
     model_status <- "FAILED"
     warning <- conditionMessage(prep$a)
  } else {
    m <- prep$a
    if (m$Xrank!=m$p || m$N<=m$p || m$G<10L) {
      model_status <- "FAILED"
      warning <- "Rank deficiency, nonpositive residual df, or fewer than 10 clusters"
    } else {
      res <- wrap(function() {
        if(type=="M4") {
          gx <- fit_cr2(m,form)
          a <- fit_mixed(m,"M1","ML")
          a$leverage <- max(vapply(m$b,function(j) {
            z <- m$X[j,,drop=FALSE]
            n <- length(j)
            R <- chol(diag(n)+a$theta[1]^2)
            F <- forwardsolve(t(R),z)
            max(eigen(F %*% (a$vcov/a$sigma2) %*% t(F),symmetric=TRUE,only.values=TRUE)$values)
          },0))
          a$beta <- gx$beta
          a$vcov <- gx$vcov
          a$df <- gx$df
          a$engine <- paste("nlme ML + clubSandwich CR2",as.character(packageVersion("clubSandwich")))
          a
        } else if (grepl("^M5",type)) fit_marginal(m,type) else fit_mixed(m,type,method)
      })
      warning <- res$warning
      if(inherits(res$a,"error")) {
         model_status <- "FAILED"
         warning <- paste(warning,conditionMessage(res$a))
      } else result <- res$a
    }
  }
  xnames <- if (inherits(prep$a,"error")) NULL else prep$a$xnames
  design_rank <- if (inherits(prep$a,"error")) NA_integer_ else prep$a$Xrank
  design_kappa <- if (inherits(prep$a,"error")) NA_real_ else prep$a$kappa
  all_terms <- if (is.null(result)) target_terms else names(result$beta)
  df <- if(is.null(result)) rep(NA_real_,length(all_terms)) else
      if(length(result$df)==1L) rep(result$df,length(all_terms)) else unname(result$df[all_terms])
  beta <- if(is.null(result)) NA_real_ else unname(result$beta[all_terms])
  se <- if(is.null(result)) NA_real_ else sqrt(diag(result$vcov))[all_terms]
  z <- beta/se
  p <- 2*pt(-abs(z),df)
  h <- qt(.975,df)*se
  family <- if(g=="joint")"MRI_joint_3" else if(g %in% mri)"MRI_single_3" else "DNAm_8"
  st <- model_status
  if (!is.null(result) && type %in% c("M1","M2","M3") && result$convergence!="STATIONARY") st <- "DIAGNOSTIC_WARNING"
  fix <- data.frame(outcome=y,scenario=s,group=g,structure,method,
                 term=all_terms,beta=beta,SE=as.numeric(se),df,lower=beta-h,upper=beta+h,p=p,status=st)
  idx <- resolve(target_terms,all_terms)
  co <- fix[idx,]
  co$term <- target_terms
  co$marker <- groups[[g]]
  co$family <- family
  get <- function(x,j=1,default=NA) if(is.null(result) || is.null(result[[x]]))default else result[[x]][j]
  meta <- data.frame(outcome=y,scenario=s,group=g,structure,method,status=st,formula=form_string(form),
                     random_formula=switch(type,M1="RI",M2="correlated RI + time RS",M3="independent RI + time RS",M4="RI",
                                           M5="working independence",M5_exchange="working exchangeable moment"),
                     N=nrow(d),G=length(unique(d$RID)),rank=design_rank,columns=length(xnames),kappa=design_kappa,
                     optimizer=get("optimizer"),optimizer_code=get("opt_code"),optimizer_trace=get("opt_trace"),
                     convergence=get("convergence"),singular=get("singular"),gradient=get("grad"),
                     min_Hessian=get("hess_min"),max_Hessian=get("hess_max"),Hessian=get("hessian"),
                     deviance=get("dev"),var_intercept=get("random_var"),var_slope=get("random_var",2),
                     corr=get("correlation"),var_residual=get("sigma2"),marginal_working_corr=get("mean_pair_correlation"),
                     max_cluster_leverage=get("leverage"),residual_rms=get("residual_rms"),engine=get("engine"),warning)
  inter <- list()
  if(s=="dx_interaction" && type %in% c("M5","M4")) {
    for (mk in groups[[g]]) {
      td <- paste0("t:",mk,"_std:dx",dx_levels[-1])
      jj <- resolve(td,all_terms)
      pp <- stat <- NA_real_
      rank <- 0L
      if(!is.null(result) && !anyNA(jj)) {
        rr <- result$vcov[jj,jj,drop=FALSE]
        rank <- qr(rr)$rank
        if(rank==2 && type=="M5") {
          stat <- drop(crossprod(beta[jj],solve(rr,beta[jj])))/2
          pp <- pf(stat,2,m$G-1,lower.tail=FALSE)
        }
      }
      inter[[mk]] <- data.frame(outcome=y,scenario=s,group=g,structure,marker=mk,family,
                 statistic=stat,df_num=rank,df_den=if(type=="M5")nrow(unique_subjects(d))-1 else NA_real_,
                 p=pp,stage_CI_method="M5 CR1S t",status=st)
    }
  }
  list(fix=fix,co=co,meta=meta,inter=if(length(inter))do.call(rbind,inter) else NULL)
}

bins <- file.path("checkpoints",paste0("models_",rep(outcomes,each=nrow(scenario_info)),"_",scenario_info$scenario,".rds"))
for (y in outcomes) {
  for(s in scenario_info$scenario) {
    p <- file.path("checkpoints",paste0("models_",y,"_",s,".rds"))
    if(file.exists(p))stop("Stale model checkpoint. Use a fresh run.")
    batch <- list()
    for(g in scenario_groups(s)) {
      d <- subset_data(input$long[[y]],s,g)
      f <- model_def(s,g)
      model <- wrap(function()prepare_model(d,f$formula))
      for(k in get_model_keys(s,g)) batch[[paste(g,k)]] <- rows_for(y,s,g,d,f$terms,k,model,f$formula)
    }
    temp <- paste0(p,".tmp")
    saveRDS(batch,temp)
    stopifnot(file.rename(temp,p))
    cat("MODELS",y,s,length(batch),format(Sys.time(),"%H:%M:%S"),"\n")
    flush.console()
  }
}
allb <- do.call(c,lapply(bins,readRDS))
rbind_result <- function(k) do.call(rbind,lapply(allb,"[[",k))
bh <- function(d) {
 n <- ifelse(d$family=="DNAm_8",8L,3L)
 d$q <- ave(d$p,interaction(d$outcome,d$scenario,d$structure,d$family,drop=TRUE),
             FUN=function(p) p.adjust(p,"BH",n=max(length(p),if(length(p)>3L)8L else 3L)))
 ix <- split(seq_len(nrow(d)),interaction(d$outcome,d$scenario,d$structure,d$family,drop=TRUE))
 for (i in ix) d$q[i] <- p.adjust(d$p[i],"BH",n=max(n[i]))
 d
}
b2_write(bh(rbind_result("co")),"effects")
b2_write(rbind_result("fix"),"all_fixed_coefficients")
b2_write(rbind_result("meta"),"fit_diagnostics")
di <- rbind_result("inter")
if(!is.null(di)) b2_write(bh(di),"diagnosis_interaction_tests")
cat("Formal mixed/marginal fitting completed\n")
writeLines(capture.output(sessionInfo()),"logs/08_formal_sessionInfo.txt")
