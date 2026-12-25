bridge_row <- function(d,rhs,terms,outcome,group,step,origin,status="") {
  f <- reformulate(rhs,"value")
  meta <- data.frame(outcome=outcome,group=group,marker=groups[[group]],step=step,family=family(group),
    n=length(unique(d$RID)),visits=nrow(d),source=origin,formula=paste(deparse(f),collapse=" "))
  warn <- character()
  aa <- tryCatch(withCallingHandlers(fit_checked(d,f),warning=function(w) {
    warn <<- c(warn,conditionMessage(w)); invokeRestart("muffleWarning")
  }),error=function(e)e)
  if (inherits(aa,"error")) {
    return(list(row=cbind(meta,zero_rows(meta),status=conditionMessage(aa),warning=paste(warn,collapse=" | ")),fit=NULL))
  }
  get <- rename_terms(terms,names(nlme::fixef(aa$fit)))
  est <- nlme::fixef(aa$fit)[get]
  se <- sqrt(diag(vcov(aa$fit)))[get]
  list(row=cbind(meta,interval(est,se,Inf),status="OK",warning=paste(warn,collapse=" | ")),fit=aa,formula=f)
}
run_bridge <- function() {
  legacy <- readRDS(file.path(hist,"results/restricted/model_frames.rds"))
  old_ref <- file.path(hist,"results/fit_archive_branch_v4")
  old <- rbind(transform(readcsv(file.path(old_ref,"table2_fits.csv")),group=marker),
               transform(readcsv(file.path(old_ref,"joint_fits.csv")),group="joint"))
  input <- readcsv(file.path(hist,"results/standardization.csv"))
  ans <- layers <- dd <- list()
  add <- function(x) {ans[[length(ans)+1L]] <<- x}
  for (y in outcomes) for (g in names(groups)) {
    d <- p$long[[y]]
    m <- groups[[g]]
    zs <- paste0(m,"_std")
    oldzs <- paste0(m,"_historical")
    current <- d[d$is_common,]
    h <- legacy[[paste(y,g)]]
    basevar <- paste0("baseline_",y)
    exact <- !is.null(h)
    orig <- old[old$outcome==y & old$group==g,]
    if (exact) {
      j <- match(h$source_row,d$source_row)
      stopifnot(!anyNA(j),all(h$RID==d$RID[j]),all(h$value==d$value[j]))
      av <- d[j,]
      for (mark in m) av[[paste0(mark,"_historical")]] <- h[[paste0(mark,"_z")]]
      av$historic_baseline <- h[[basevar]]
      lj <- match(current$source_row,av$source_row)
      stopifnot(!anyNA(lj),all(current$value==av$value[lj]),all(current$RID==av$RID[lj]))
      cmp <- av[lj,]
      sx <- input[input$y==y & input$marker%in%m & input$model==if (g=="joint") "joint_MRI" else "primary",]
      stopifnot(nrow(sx)==length(m))
      for (i in seq_len(nrow(sx))) {
        mm <- sx$marker[i]
        stopifnot(max(abs((av[[mm]]-sx$historical_mean[i])/sx$historical_sd[i]-av[[paste0(mm,"_historical")]]))<1e-8)
      }
      src <- "Phase02A v4 fixed5 original matched frames"
      verified <- nrow(orig)==length(m) && all(orig$archived_numeric_match)
      stopifnot(verified)
      for (stage in c("00_As_submitted","01_Phase02A_reproduction")) {
        vals <- if (stage=="00_As_submitted") {
          data.frame(beta=orig$ref_beta,SE=orig$ref_SE,df=NA_real_,
            lower=orig$ref_CI_lower,upper=orig$ref_CI_upper,p=orig$ref_p,q_source=orig$ref_q)
        } else {
          data.frame(beta=orig$beta,SE=orig$SE,df=orig$df,lower=orig$CI_lower,upper=orig$CI_upper,p=orig$p_value,q_source=orig$q_value)
        }
        add(cbind(data.frame(outcome=y,group=g,marker=orig$marker,step=stage,family=family(g),n=orig$n_participants,
           visits=orig$n_observations,source=src,formula=orig$model_formula),vals[,names(vals)!="q_source"],
           status="ARCHIVE_REPRODUCED",warning=orig$ref_random_effects))
      }
    } else {
      stopifnot(y=="cog_ADNI_EF")
      av <- d[complete.cases(d[m]),]
      for (i in seq_along(m)) av[[oldzs[i]]] <- (av[[m[i]]]-mean(av[[m[i]]]))/sd(av[[m[i]]])
      av$historic_baseline <- av$first_score
      cmp <- av[match(current$source_row,av$source_row),]
      src <- "EF audit proxy only; current eligible inputs and visit-weighted SD"
      for (stage in c("00_As_submitted","01_Phase02A_reproduction")) {
        row <- data.frame(outcome=y,group=g,marker=m,step=stage,family=family(g),n=NA_integer_,visits=NA_integer_,
          source="No submitted EF model/results matching Table 2",formula="")
        add(cbind(row,zero_rows(row),status="NOT_ARCHIVED",warning=""))
      }
    }
    core <- c("age","female","educ","apoe4_carrier","gap","dx")
    interaction_rhs <- function(x) paste("t * (",paste(x,collapse="+"),")")
    dat <- cmp
    specs <- list(
      list("02_Historical_rows_RI",av,c(interaction_rhs(oldzs),core,"historic_baseline"),oldzs),
      list("03_Common_rows",cmp,c(interaction_rhs(oldzs),core,"historic_baseline"),oldzs),
      list("04_Participant_scale",cmp,c(interaction_rhs(zs),core,"historic_baseline"),zs),
      list("05_Remove_first_score",cmp,c(interaction_rhs(zs),core),zs),
      list("06_Add_age_time",cmp,c(interaction_rhs(zs),core,"t:age"),zs),
      list("07_Add_diagnosis_time",cmp,c(interaction_rhs(zs),core,"t:age","t:dx"),zs),
      list("10_Alternate_dx_first",cmp,c(interaction_rhs(zs),core,"t:dx"),zs),
      list("11_Paired_A",cmp[cmp$ndates>=2,],c(interaction_rhs(zs),core,"t:age","t:dx"),zs),
      list("12_Paired_A_add_first_score",cmp[cmp$ndates>=2,],c(interaction_rhs(zs),core,"t:age","t:dx","first_score"),zs),
      list("13_Paired_later_rows",cmp[cmp$cog_day>cmp$first_day,],c(interaction_rhs(zs),core,"t:age","t:dx","first_score"),zs),
      list("14_Paired_B",cmp[cmp$cog_day>cmp$first_day,],c(interaction_rhs(zs),core,"t:age","t:dx","first_score*t"),zs))
    # Current sort is preserved for identical official model matrices.
    for (k in seq_along(specs)) {
      sp <- specs[[k]]
      dloc <- sp[[2]]
      dloc$t <- dloc$time_mri
      terms <- paste0("t:",sp[[4]])
      fit <- bridge_row(dloc,sp[[3]],terms,y,g,sp[[1]],src)
      add(fit$row)
      if (sp[[1]]=="07_Add_diagnosis_time") {
        if (is.null(fit$fit)) stop(paste(y,g,fit$row$status))
        cr <- extract_ri(fit$fit,terms)
        meta <- fit$row[c("outcome","group","marker","step","family","n","visits","source","formula","status","warning")]
        for (j in 1:2) {
          meta$step <- c("08_CR2_normal","09_CR2_Satt_official")[j]
          z <- if (j==1) interval(cr$beta,cr$SE,Inf) else cr[1:6]
          add(cbind(meta,z))
        }
        dg <- design_diagnose(dloc,fit$formula,terms,fit$fit)
        dd[[length(dd)+1L]] <- cbind(meta[1:3],df=cr$df,dg,cr[-(1:6)])
      }
      if (sp[[1]]%in%c("11_Paired_A","12_Paired_A_add_first_score","13_Paired_later_rows","14_Paired_B") && !is.null(fit$fit)) {
        cr <- extract_ri(fit$fit,terms)
        layers[[length(layers)+1L]] <- cbind(fit$row[c("outcome","group","marker","step","family","n","visits")],cr[1:6])
      }
    }
  }
  all <- adjust(do.call(rbind,ans),c("outcome","step"))
  stopifnot(nrow(all)==630)
  writeout(all,"stepwise_models")
  writeout(adjust(do.call(rbind,layers),c("outcome","step")),"paired_baseline_CR2")
  writeout(do.call(rbind,dd),"primary_leverage_design")
  print(table(all$step,all$status))
}
