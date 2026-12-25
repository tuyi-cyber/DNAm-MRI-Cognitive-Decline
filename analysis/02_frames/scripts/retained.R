# Independent estimation conditional on archived random structure.
args <- commandArgs(TRUE)
phase <- args[1]
source("01_submission/guard.R")
source(file.path(phase,"scripts/profile_lmm.R"))
source(file.path(phase,"scripts/formula.R"))
read_ref <- function(name) strict_read(file.path(args[2],paste0(name,".csv")))
ad <- subset(read_ref("AD_pathology_structural_MRI_adjustment_results"),adjustment_block=="combined_AD_pathology_structure")
iv <- subset(read_ref("interval_sensitivity_results"),sample_restriction!="Three-way interaction")
ef <- subset(rbind(read_ref("DNAm_clock_LMM_results"),read_ref("MRI_marker_LMM_results")),outcome=="cog_ADNI_EF")
stopifnot(nrow(ad)==6,nrow(iv)==24,nrow(ef)==11)
est <- function(ref,kind) {
 rows <- lapply(seq_len(nrow(ref)),function(i) {
  a <- ref[i,]
  y <- a$outcome
  m <- a$marker_var
  d <- strict_read(file.path(phase,"results/restricted",paste0("long_",y,".csv")))
  lim <- Inf
  if(kind=="interval" && a$sample_restriction!="Full sample") {
   lim <- as.numeric(sub(" .*","",sub("^DNAm-to-DTI <= ","",a$sample_restriction)))
   stopifnot(lim %in% 1:3)
   d <- subset(d,first_dti_time_from_dnam_years<=lim)
  }
  z <- paste0(m,"_z")
  d[[z]] <- standard(d[[m]])
  b <- paste0("baseline_",y)
  if(!b%in%names(d)) {
   first <- d[order(d$RID,d[[time]]),]
   d[[b]] <- first$value[match(d$RID,first$RID)]
  }
  extra <- if(kind=="combined")pathology else character()
  cols <- c("RID","value",time,z,core,b,extra)
  d <- na.omit(d[,required(d,cols)])
  d$baseline_diagnosis_dxsum <- relevel(factor(d$baseline_diagnosis_dxsum),"CN")
  stopifnot(nrow(d)==a$n_observations,length(unique(d$RID))==a$n_participants)
  check_design(d,reformulate(c(paste(time,"*",z),core,b,extra),"value"))
  fit <- fit_for(d,y,m,a$random_effects=="random intercept plus slope",extra)$result
  data.frame(kind,y,m,limit=lim,domain=a$domain,fit,ref_beta=a$beta,ref_p=a$p_value,structure=a$random_effects)
 })
 do.call(rbind,rows)
}
out <- rbind(est(ad,"combined"),est(iv,"interval"),est(ef,"EF"))
out$q <- with(out,ave(p_value,y,kind,limit,domain,FUN=function(v)p.adjust(v,"BH")))
write.csv(out,file.path(phase,"results/conditional.csv"),row.names=FALSE)
