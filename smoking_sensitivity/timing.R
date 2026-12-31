# Calendar intervals only. The common subset is checked solely for descriptive provenance.
a <- commandArgs(TRUE); root <- a[1];out <- a[2]
options(digits=17,warn=1)
read <- function(p) read.csv(file.path(root,p),fileEncoding="UTF-8-BOM",na.strings=c("","NA"))
date <- function(x) {
 d <- as.Date(x,format="%Y-%m-%d")
 stopifnot(!anyNA(d),all(format(d,"%Y-%m-%d")==x));d
}
b <- read("baseline232.csv")
raw <- read("archived_inputs/main_long.csv")
cov <- read("archived_inputs/main_cov.csv")
scan <- read("archived_inputs/scanner.csv")
stopifnot(!anyDuplicated(b$RID),!anyDuplicated(cov$RID),
          all(b$first_post_dnam_dti_date==cov$first_post_dnam_dti_date[match(b$RID,cov$RID)]))
for(seq in c("T1","DTI")){
 s <- scan[scan$sequence_type==seq,]
 k <- paste(s$RID_420,s$acq_date);k0 <- paste(b$RID,b$first_post_dnam_dti_date)
 stopifnot(all(table(k)[k0]==1))
 id <- if(seq=="T1")b$first_bag_image_id else b$first_dti_image_id
 stopifnot(all(is.na(id)|id==s$image_data_id[match(k0,k)]))
 cat(seq,"verified by ID",sum(!is.na(id)),"unique same-participant/date links",sum(k0%in%k),"of",nrow(b),"\n")
}
res <- list()
ys <- c("cdr_cdrsb","cog_ADNI_MEM","cog_ADNI_EF")
for(i in seq_along(ys)){
 y <- ys[i]
 v <- read(paste0("long_",y,".csv"))
 u <- read(paste0("common11_",y,".csv"))
 r <- raw[v$source_row,]
 mri <- b$first_post_dnam_dti_date[match(v$RID,b$RID)]
 stopifnot(!anyDuplicated(v$source_row),setequal(v$source_row,which(raw$outcome==y)),
    all(v$RID==r$RID),all(v$cog_date==r$cog_date),all(v$first_post_dnam_dti_date==mri),
    all(r$first_post_dnam_dti_date==mri),all(is.finite(v$value)),max(abs(v$value-r$value))<1e-9,
    max(abs(v$time_from_first_dti_years-r$time_from_first_dti_years))<1e-10)
 v$days <- as.numeric(date(v$cog_date)-date(mri))
 v$from_time <- v$time_from_first_dti_years*365.25
 stopifnot(all(v$days>=0),all(v$from_time[v$days==0]==0),max(abs(v$days-v$from_time))<1e-7)
 v <- v[order(v$RID,v$days,v$source_row),]
 first <- v[!duplicated(v$RID),]
 stopifnot(all(abs(v[[paste0("baseline_",y)]]-first$value[match(v$RID,first$RID)])<1e-9))
 incommon <- v$RID%in%u$RID
 stopifnot(identical(sort(v$source_row[incommon]),sort(u$source_row)))
 for(g in c("eligible","common11")){
  d <- if(g=="eligible")v else v[incommon,]
  first <- d[!duplicated(d$RID),]
  x <- first$days
  stopifnot(all(as.numeric(tapply(d$days,d$RID,min))==x))
  z <- as.numeric(tapply(d$from_time,d$RID,min))
  res[[paste(y,g)]] <- data.frame(outcome=c("CDR-SB","ADNI-MEM","ADNI-EF")[i],sample=g,
    N=nrow(first),visits=nrow(d),same_day=sum(x==0),median=median(x),Q1=quantile(x,.25,names=FALSE,type=7),
    Q3=quantile(x,.75,names=FALSE,type=7),min=min(x),max=max(x),
    middle_low=sort(x)[floor((length(x)+1)/2)],middle_high=sort(x)[ceiling((length(x)+1)/2)],
    median_time_days=median(z),first_mismatch=sum(abs(x-z)>1e-7),
    max_abs_time_diff_days=max(abs(d$from_time-d$days)),all_visit_mismatch=sum(abs(d$from_time-d$days)>1e-7),
    before_MRI=sum(d$days<0),invalid_dates=sum(is.na(d$days)),duplicate_extra=sum(duplicated(d[,c("RID","cog_date")])),
    same_day_if_plus_one=sum(x+1==0),median_if_plus_one=median(x+1),baseline_score_match=nrow(first))
 }
}
x <- do.call(rbind,res);print(x)
write.csv(x,file.path(out,"timing_recomputed.csv"),row.names=FALSE)
