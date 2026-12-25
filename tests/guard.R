source("analysis/01_submission/guard.R")
fails <- function(expr,pattern) {
 problem <- tryCatch({force(expr);""},error=conditionMessage)
 if(!grepl(pattern,problem,fixed=TRUE))stop("Expected error containing ",pattern,". Received ",problem)
}
fails(check_inputs(tempfile()),"Missing file")
x <- data.frame(RID=c("a","b"),first_dti_age=c(67,71),female=0:1,educ=c(16,14),
 apoe4_carrier=1:0,baseline_diagnosis_dxsum=c("CN","MCI"),first_dti_time_from_dnam_years=c(1,3)/365.25,
 dnam_date=as.Date(c(1,2),origin=as.Date(ISOdate(2000,1,1))),first_post_dnam_dti_date=as.Date(c(2,5),origin=as.Date(ISOdate(2000,1,1))),
 first_fwf_single_shell_b1000=c(.1,.2),first_psmd=c(.0001,.0002))
a <- x[2:1,c("RID","first_post_dnam_dti_date")]
d <- data.frame(RID=c("b","a"),outcome="test",value=2:1,cog_date=as.Date(c(5,4),origin=as.Date(ISOdate(2000,1,1))),
 time_from_first_dti_years=c(0,2)/365.25)
validate_input(x,a,d)
fails(validate_input(subset(x,select=-educ),a,d),"educ")
fails(validate_input(rbind(x,x),a,d),"duplicate RID")
fails(validate_input(x,a,transform(d,value=NA)),"Invalid observed")
fails(validate_input(x,a,transform(d,time_from_first_dti_years=c(0,2))),"Invalid time")
fails(validate_input(transform(x,female=3),a,d),"coding")
fails(validate_input(transform(x,first_psmd=40),a,d),"PSMD")
fails(validate_input(x,transform(a,RID=rev(RID)),d),"anchor mismatch")
fails(standard(c(2,2,NA)),"Zero")
fails(check_design(x,~female+apoe4_carrier),"Rank deficient")
fails(check_design(transform(x,educ=NA_real_),~educ),"missing")
for(mode in c("error","singular","warning","both")) {
 calls <- 0L
 chosen <- select_fit(function(rs) {
   calls <<- calls+1L
   list(object=if(mode=="both" || (rs && mode=="error")) NULL else 1,singular=rs && mode=="singular",
        warning=mode=="warning",slope=rs)
 })
 stopifnot(calls==if(mode=="warning")1L else 2L,chosen$slope==(mode=="warning"),is.null(chosen$object)==(mode=="both"))
}
cat("Passed input, matching, rank and fallback tests\n")
