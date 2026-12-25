phase_b <- normalizePath("../03_matched")
source(file.path(phase_b,"scripts/input.R"))
source(file.path(phase_b,"scripts/models.R"))
res <- function(x) file.path("results",paste0(x,".csv"))
b_read <- function(x) read.csv(file.path(phase_b,"results",paste0(x,".csv")),check.names=FALSE)
w_csv <- function(d,n) write.csv(d,res(n),row.names=FALSE,na="")
norm_name <- function(x) vapply(strsplit(x,":",fixed=TRUE),function(a)paste(sort(a),collapse=":"),"")
fit_indices <- function(label,columns) {
 idx <- match(norm_name(label),norm_name(columns))
 if(anyNA(idx))stop(paste("Missing term",paste(label[is.na(idx)],collapse=" / ")))
 idx
}
qt_ci <- function(b,se,df) cbind(lower=b-qt(.975,df)*se,upper=b+qt(.975,df)*se)
agg_sim <- function(z,est) {
 med <- function(x)if(any(is.finite(x)))as.numeric(quantile(x,c(.025,.975),na.rm=TRUE))else c(NA_real_,NA_real_)
 n <- length(z)
 ok <- is.finite(z)
 q <- med(z); a <- med(z[seq_len(floor(n/2))]); b <- med(z[seq.int(floor(n/2)+1,n)])
 c(estimate=unname(est),lower=q[1],upper=q[2],success=sum(ok),failure_rate=1-mean(ok),lower_first=a[1],upper_first=a[2],lower_last=b[1],upper_last=b[2])
}
atomic <- function(x,f) {
 p <- paste0(f,".tmp")
 saveRDS(x,p)
 stopifnot(file.rename(p,f))
}

old_dir <- function() normalizePath("../02_frames")
