required <- function(d, cols) {
  missing <- setdiff(cols,names(d))
  if(length(missing)) stop("Missing required field(s): ",paste(missing,collapse=", "))
  if(anyDuplicated(names(d))) stop("Duplicate column")
  cols
}
keyed <- function(d) {
  required(d,"RID")
  if(anyNA(d$RID)||anyDuplicated(d$RID)||any(!nzchar(as.character(d$RID)))) stop("Missing or duplicate RID")
  invisible(d)
}
strict_read <- function(p) {
  if(!file.exists(p)) stop("Missing file: ",basename(p))
  read.csv(p,check.names=FALSE,na.strings=c("","NA","NaN"),fileEncoding="UTF-8-BOM")
}
check_inputs <- function(dir) {
  f <- file.path(dir,c("previous_rerun_tables/rerun_subject_covariates_dxsum_three_imaging.csv",
    "rerun_subject_covariates_dxsum_three_imaging_fixed5.csv",
    "adni_total_rebuilt_subject_anchor_dxsum_fixed5.csv",
    "adni_total_rebuilt_post_imaging_cognition_outcome_long.csv"))
  for(p in f) if(!file.exists(p)) stop("Missing file: ",basename(p))
  if(!identical(readBin(f[1],"raw",file.size(f[1])),readBin(f[2],"raw",file.size(f[2]))))
    stop("Historical covariates differ from fixed5")
  # Whole-file identity of the archived export, including row order.
  if(any(unname(tools::md5sum(f))!=c("f2dfb4e178c9c0d1a5ece7e19d285d9a","f2dfb4e178c9c0d1a5ece7e19d285d9a","3651a039169e3c13395d2a66ff9dbd44","0ac297bae96b64b7994a44a01c906ba8"))) stop("Frozen input identity mismatch: ",paste(basename(f),collapse=", "))
  x <- strict_read(f[1]); a <- strict_read(f[3]); d <- strict_read(f[4])
  validate_input(x,a,d)
  list(covars=x,anchor=a,cog=d)
}
core <- c("first_dti_age","female","educ","apoe4_carrier","baseline_diagnosis_dxsum","first_dti_time_from_dnam_years")
tm <- "time_from_first_dti_years"
pathology <- c("amy_pet_centiloids","csf_ab42_ab40_bl","csf_ptau_bl","fs_hippocampal_total_icv_resid","fs_ad_signature_thinning_z")
validate_input <- function(x,a,d) {
  keyed(x); keyed(a)
  required(x,c(core,"dnam_date","first_post_dnam_dti_date","first_fwf_single_shell_b1000","first_psmd"))
  required(d,c("RID","outcome","value","cog_date",tm))
  required(a,"first_post_dnam_dti_date")
  idx <- match(d$RID,x$RID)
  if(anyNA(idx)||!setequal(x$RID,a$RID)) stop("Unmatched RID")
  if(anyNA(d[c("value",tm)])||!all(is.finite(d$value))||any(d[[tm]]<0)) stop("Invalid observed outcome or time")
  if(!all(na.omit(x$female)%in%0:1)||!all(na.omit(x$apoe4_carrier)%in%0:1)||
     !all(na.omit(x$baseline_diagnosis_dxsum)%in%c("CN","Dementia","MCI"))) stop("Invalid baseline coding")
  scan <- as.Date(x$first_post_dnam_dti_date)
  if(!identical(scan,as.Date(a$first_post_dnam_dti_date[match(x$RID,a$RID)]))) stop("MRI anchor mismatch")
  days <- as.numeric(scan-as.Date(x$dnam_date))
  if(any(days<0,na.rm=TRUE)||any(abs(days/365.25-x$first_dti_time_from_dnam_years)>1e-8,na.rm=TRUE)||
     !all(abs(as.numeric(as.Date(d$cog_date)-scan[idx])/365.25-d[[tm]])<1e-8)) stop("Invalid time units or anchor")
  if(any(x$first_fwf_single_shell_b1000<0|x$first_fwf_single_shell_b1000>1,na.rm=TRUE)||
     any(x$first_psmd<=0|x$first_psmd>=1,na.rm=TRUE)) stop("Check FWF fraction and PSMD in square mm per second")
}
check_design <- function(d,f) {
  X <- model.matrix(f,model.frame(f,d,na.action=na.fail,drop.unused.levels=TRUE))
  if(any(!is.finite(X))||qr(X)$rank!=ncol(X)) stop("Rank deficient or nonfinite fixed design")
  colnames(X)
}
standard <- function(x) {
  v <- sd(x,na.rm=TRUE)
  if(!is.finite(v)||v<=0) stop("Zero or invalid marker SD")
  (x-mean(x,na.rm=TRUE))/v
}
select_fit <- function(attempt) {
  rs <- attempt(TRUE)
  if(is.null(rs$object)||isTRUE(rs$singular)) return(attempt(FALSE))
  rs
}
