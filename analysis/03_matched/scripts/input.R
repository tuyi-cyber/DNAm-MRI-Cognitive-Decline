outcomes <- c("cdr_cdrsb","cog_ADNI_MEM","cog_ADNI_EF")
clocks <- c("horvath2013","hannum","dnamphenoage","grimage","grimage2","dunedinpace","skinandblood","pcbrainage")
mri <- c("first_bag","first_fwf_single_shell_b1000","first_psmd")
markers <- c(clocks,mri)
groups <- c(setNames(as.list(markers),markers),list(joint=mri))
dx_levels <- c("CN","MCI","Dementia")
old_dir <- function() normalizePath("../02_frames")
read_layer <- function(f) read.csv(file.path(old_dir(),"results/restricted",paste0(f,".csv")),check.names=FALSE)
b2_write <- function(a,name) write.csv(a,file.path("results",paste0(name,".csv")),row.names=FALSE)
unique_subjects <- function(d) d[!duplicated(d$RID),,drop=FALSE]
groupsplit <- function(d) split(seq_len(nrow(d)),match(d$RID,unique(d$RID)))

load_phase_inputs <- function() {
  b <- read_layer("baseline232")
  bag <- read_layer("matched_BAG_and_FA_provenance")
  b$raw_bag <- bag$first_bag_uncorrected_pyment3[match(b$RID,bag$RID)]
  results <- scales <- flows <- list()
  for (y in outcomes) {
    d <- read_layer(paste0("long_",y))
    common <- read_layer(paste0("common11_",y))
    expected <- switch(y,cdr_cdrsb=c(194,713),cog_ADNI_MEM=c(192,652),cog_ADNI_EF=c(190,638))
    stopifnot(length(unique(common$RID))==expected[1],nrow(common)==expected[2])
    d <- d[order(d$RID,d$cog_date,d$source_row),]
    d$cog_day <- as.numeric(as.Date(d$cog_date))
    d$MRI_day <- as.numeric(as.Date(d$first_post_dnam_dti_date))
    d$blood_day <- as.numeric(as.Date(d$dnam_date))
    d$time_mri <- (d$cog_day-d$MRI_day)/365.25
    d$gap <- (d$MRI_day-d$blood_day)/365.25
    stopifnot(max(abs(d$time_mri-d$time_from_first_dti_years))<1e-8,
              max(abs(d$gap-d$first_dti_time_from_dnam_years))<1e-8)
    d$dx <- factor(d$baseline_diagnosis_dxsum,levels=dx_levels)
    d$age <- d$first_dti_age-75
    d$raw_bag <- b$raw_bag[match(d$RID,b$RID)]
    d$first_score <- d$value[match(d$RID,d$RID)]
    d$first_day <- d$cog_day[match(d$RID,d$RID)]
    d$time_first <- (d$cog_day-d$first_day)/365.25
    d$lag_first <- (d$first_day-d$MRI_day)/365.25
    d$visits <- as.integer(ave(d$cog_day,d$RID,FUN=length))
    d$ndates <- as.integer(ave(d$cog_day,d$RID,FUN=function(a) length(unique(a))))
    d$end <- ave(d$time_mri,d$RID,FUN=max)
    d$dup_date <- duplicated(d[c("RID","cog_day")])
    d$is_common <- d$RID %in% common$RID
    bcomplete <- complete.cases(d[c("value","time_mri","age","dx","female","educ","apoe4_carrier","gap")])
    stopifnot(all(bcomplete),identical(d$is_common,complete.cases(d[markers])))
    dc <- d[d$is_common,]
    stopifnot(identical(sort(dc$source_row),sort(common$source_row)))
    c0 <- unique_subjects(dc)
    for (m in c(markers,"raw_bag")) {
      center <- mean(c0[[m]])
      scale <- sd(c0[[m]])
      stopifnot(is.finite(scale),scale>0)
      d[[paste0(m,"_std")]] <- (d[[m]]-center)/scale
      scales[[paste(y,m,"raw")]] <- data.frame(outcome=y,marker=m,scale_type="raw_unique_common",
          n=nrow(c0),center,scale,age_corr=cor(c0[[m]],if(m%in%mri || m=="raw_bag")c0$first_dti_age else c0$dnam_age_at_blood),
          age_slope=NA, nonlinear_p=NA)
    }
    for (m in setdiff(clocks,"dunedinpace")) {
      f <- lm(reformulate("dnam_age_at_blood",m),data=c0)
      nf <- update(f,.~.+I(dnam_age_at_blood^2))
      scale <- sd(resid(f))
      d[[paste0(m,"_resid")]] <- (d[[m]]-predict(f,newdata=d))/scale
      scales[[paste(y,m,"resid")]] <- data.frame(outcome=y,marker=m,scale_type="blood_age_residual_common",
         n=nrow(c0),center=coef(f)[1],scale,age_corr=cor(c0[[m]],c0$dnam_age_at_blood),
         age_slope=coef(f)[2],nonlinear_p=anova(f,nf)[2,"Pr(>F)"])
    }
    availability <- data.frame(outcome=y,reason=c("overall","no_eligible_cognition","no_complete_marker_set_after_cognition","common"),
                               n=c(nrow(b),sum(!b$RID %in% d$RID),length(unique(d$RID[!d$is_common])),nrow(c0)))
    flows[[y]] <- availability
    results[[y]] <- d
  }
  list(long=results,baseline=b,scales=do.call(rbind,scales),flows=do.call(rbind,flows))
}

scenario_info <- data.frame(
  scenario=c("A_full","A_pair","B_full_pair","B_two_post","A_first_time","B_first_time","A_no_T_conf","legacy_bridge","A_extended",
             "gap1","gap2","gap3","S1_two_dates","S2_three_dates","dedup","no_dementia","CN","MCI","Dementia",
             "dx_interaction","age_resid","raw_bag","bag_age_quad","available"),
  estimand=c("A","A","B","B","A","B",rep("A",18)),
  stringsAsFactors=FALSE
)
is_stage <- function(s) s %in% dx_levels
subset_data <- function(d,scenario,group) {
  ds <- if(scenario=="available") d[complete.cases(d[groups[[group]]]),] else d[d$is_common,]
  k <- switch(scenario,A_pair=ds$ndates>=2,B_full_pair=ds$cog_day>ds$first_day,
    B_two_post=ds$ndates>=3 & ds$cog_day>ds$first_day,B_first_time=ds$cog_day>ds$first_day,
    gap1=ds$gap<=1,gap2=ds$gap<=2,gap3=ds$gap<=3,
    S1_two_dates=ds$ndates>=2,S2_three_dates=ds$ndates>=3,dedup=!ds$dup_date,
    no_dementia=ds$dx!="Dementia",CN=ds$dx=="CN",MCI=ds$dx=="MCI",Dementia=ds$dx=="Dementia",
    rep(TRUE,nrow(ds)))
  ds <- droplevels(ds[k,])
  ds$t <- if(scenario %in% c("A_first_time","B_first_time")) ds$time_first else ds$time_mri
  ds
}

model_def <- function(s,g) {
  m <- groups[[g]]
  z <- paste0(m,"_std")
  if(s=="age_resid") z[m %in% setdiff(clocks,"dunedinpace")] <- paste0(m[m %in% setdiff(clocks,"dunedinpace")],"_resid")
  if(s=="raw_bag") z[m=="first_bag"] <- "raw_bag_std"
  terms <- paste0("t:",z)
  core_main <- c("age","female","educ","apoe4_carrier","gap",if(!is_stage(s)) "dx")
  rhs <- c(paste("t * (",paste(z,collapse=" + "),")"),core_main)
  if (!s %in% c("A_no_T_conf","legacy_bridge")) rhs <- c(rhs,"t:age",if(!is_stage(s)) "t:dx")
  if(s=="legacy_bridge") rhs <- c(rhs,"first_score")
  if(scenario_info$estimand[match(s,scenario_info$scenario)]=="B") rhs <- c(rhs,"first_score * t")
  if(s=="A_extended") rhs <- c(rhs,"t:(female+educ+apoe4_carrier+gap)")
  if(s=="bag_age_quad") rhs <- c(rhs,"I(age^2) * t")
  if(s=="dx_interaction") rhs <- c(rhs,paste("dx *",paste(z,collapse=" + dx * ")),paste("t:dx:",z))
  list(formula=reformulate(rhs,"value"),terms=terms,marker=m)
}

scenario_groups <- function(s) {
  if(s=="raw_bag" || s=="bag_age_quad") return(c("first_bag","joint"))
  if(s=="age_resid") return(clocks)
  names(groups)
}
