args <- commandArgs(TRUE)
phase <- normalizePath(args[1],mustWork=TRUE)
root <- file.path(phase,"results","restricted")
run_id <- if(length(args)>1) args[2] else format(Sys.time(),"%Y%m%dT%H%M%S")
if(!grepl("^[A-Za-z0-9_-]+$",run_id)) stop("Invalid run ID")
out <- file.path(phase,"results")
restricted<-file.path(out,"restricted")
record <- file.path(out,paste0("fit_",run_id))
if(!dir.create(record)) stop("Fresh run ID required")
source(file.path(phase,"scripts/profile_lmm.R"))
set.seed(20261125)
options(digits=17)
frames <- readRDS(file.path(restricted,"model_frames.rds"))
manifest <- read.csv(file.path(out,"source_manifest.csv"),check.names=FALSE)
reference<-function(role) {
 p<-manifest$relative_path[match(role,manifest$role)]
 stopifnot(length(p)==1,!is.na(p),!grepl("..",p,fixed=TRUE))
 read.csv(file.path(root,p),check.names=FALSE)
}
mr <- reference("main_ref")
jr <- subset(reference("joint_ref"),joint_model=="BAG+FWF+PSMD")
sc <- subset(reference("scan_ref"),outcome=="cdr_cdrsb" & marker=="PSMD" & model_name%in%c("Model 1","Model 2"))
source(file.path(phase,"scripts/formula.R"))
trace <- list()
do_one <- function(id,d,y,m,re,extra=character()) {
 obj <- fit_for(d,y,m,re,extra)
 trace[[id]] <<- data.frame(id,obj$trace)
 obj$result
}
compare <- function(new,old) {
 data.frame(new,
     ref_n=old$n_participants,ref_visits=old$n_observations,ref_beta=old$beta,ref_SE=old$SE,
     ref_CI_lower=old$CI_lower,ref_CI_upper=old$CI_upper,ref_p=old$p_value,ref_q=old$q_value,
     ref_random_effects=old$random_effects,ref_convergence=old$convergence_status,ref_warnings=if("warning_flag" %in% names(old)) old$warning_flag else rep("",nrow(old)))
}
main<-list(); joint<-list(); diag<-list()
for(i in seq_len(nrow(mr))) {
 a<-mr[i,]
 id<-paste(a$outcome,a$marker_var)
 d<-frames[[id]]
 re<-a$random_effects=="random intercept plus slope"
 fitted<-do_one(paste0("PRIMARY ",id),d,a$outcome,a$marker_var,re)
 main[[id]]<-data.frame(outcome=a$outcome,marker=a$marker_var,domain=a$domain,compare(fitted,a))
 if(!re) {
  diag[[id]]<-data.frame(scenario="recorded RI / independent RS check",outcome=a$outcome,marker=a$marker_var,
    do_one(paste0("DIAG RS ",id),d,a$outcome,a$marker_var,TRUE))
 }
 if(a$outcome=="cdr_cdrsb" && a$marker_var=="dnamphenoage")
   diag[["PhenoAge RI"]]<-data.frame(scenario="PhenoAge original RI",outcome=a$outcome,marker=a$marker_var,fitted)
 cat("fit ",id,"\n")
}
for(y in unique(jr$outcome)) {
 a<-jr[jr$outcome==y,]
 d<-frames[[paste(y,"joint")]]
 re<-unique(a$random_effects)=="random intercept plus slope"
 fitted<-do_one(paste0("JOINT ",y),d,y,a$marker_var,re)
 joint[[y]]<-data.frame(outcome=y,marker=a$marker_var,domain="MRI joint",compare(fitted,a))
 if(!re) {
  diag[[paste(y,"joint")]]<-data.frame(scenario="joint recorded RI / independent RS check",outcome=y,marker=a$marker_var,
   do_one(paste0("DIAG JOINT RS ",y),d,y,a$marker_var,TRUE))
 }
}
for(k in 1:2) {
 a<-sc[sc$model_name==paste("Model",k),]; d<-frames[[paste0("scanner_M",k,"_PSMD")]]
 for(re in c(TRUE,FALSE)) {
  extra<-if(k==2)"adni_phase" else character()
  scenario<-paste0("eTable11 M",k," ",if(re)"RI+RS" else "RI")
  f<-do_one(scenario,d,"cdr_cdrsb","first_psmd",re,extra)
  diag[[scenario]]<-data.frame(scenario,outcome="cdr_cdrsb",marker="first_psmd",f)
 }
}
summarize <- function(candidates) {
 s<-do.call(rbind,candidates)
 s$q_value<-ave(s$p_value,paste(s$outcome,s$domain),FUN=function(x)p.adjust(x,method="BH"))
 s$abs_beta_diff<-abs(s$beta-s$ref_beta)
 s$abs_SE_diff<-abs(s$SE-s$ref_SE)
 s$max_abs_CI_diff<-pmax(abs(s$CI_lower-s$ref_CI_lower),abs(s$CI_upper-s$ref_CI_upper))
 s$relative_p_diff<-abs(s$p_value-s$ref_p)/s$ref_p
 s$relative_q_diff<-abs(s$q_value-s$ref_q)/s$ref_q
 s$exact_n<-s$n_participants==s$ref_n & s$n_observations==s$ref_visits
 s$archived_numeric_match<-with(s,exact_n & abs_beta_diff<=1e-5 & abs_SE_diff<=1e-5 & max_abs_CI_diff<=1e-5 &
                               relative_p_diff<=1e-3 & relative_q_diff<=1e-3)
 s
}
stopifnot(length(main)==22L,length(joint)==2L)
main_all<-summarize(main); joint_all<-summarize(joint)
stopifnot(nrow(joint_all)==6L)
write.csv(main_all,file.path(record,"table2_fits.csv"),row.names=FALSE,na="")
write.csv(joint_all,file.path(record,"joint_fits.csv"),row.names=FALSE,na="")
write.csv(do.call(rbind,diag),file.path(record,"random_effect_diagnostics.csv"),row.names=FALSE,na="")
write.csv(do.call(rbind,trace),file.path(record,"optimizer_attempts.csv"),row.names=FALSE,na="")
writeLines(capture.output(sessionInfo()),file.path(record,"sessionInfo.txt"))
cat("Archive numerical acceptance: ", sum(main_all$archived_numeric_match,na.rm=TRUE),"/",nrow(main_all),
    "; joint ",sum(joint_all$archived_numeric_match,na.rm=TRUE),"/",nrow(joint_all),"\n",sep="")
