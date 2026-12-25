core <- c("first_dti_age","female","educ","apoe4_carrier","baseline_diagnosis_dxsum","first_dti_time_from_dnam_years")
time <- "time_from_first_dti_years"
fit_for <- function(d,y,markers,do_slope,extra=character()) {
 d[[y]]<-d$value
 z<-paste0(markers,"_z")
 formula <- reformulate(c(paste(time,"*",z),core,paste0("baseline_",y),extra),y)
 profile_lmm(d,formula,paste0(time,":",z),do_slope)
}
