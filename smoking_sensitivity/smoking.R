# Run with restricted data directory, aggregate output directory, and smoking CSV (or - for stdin).
a <- commandArgs(TRUE)
stopifnot(length(a)==3)
root <- a[1]; out <- a[2]
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(here,"profile_lmm.R"))
options(digits=17,warn=1,contrasts=c("contr.treatment","contr.poly"))
cat("Engine: independent Gaussian profile ML in base R; numerical Satterthwaite df, Wald CI\n")
read <- function(x) read.csv(file.path(root,x),fileEncoding="UTF-8-BOM",na.strings=c("","NA"))
put <- function(x,f){
 for(j in names(x)) if(is.double(x[[j]])) x[[j]] <- ifelse(is.na(x[[j]]),"",sprintf("%.17g",x[[j]]))
 write.csv(x,file.path(out,f),row.names=FALSE,na="")
}
b <- read("baseline232.csv")
s <- read.csv(if(a[3]=="-") file("stdin") else a[3])
stopifnot(identical(names(s),c("RID","smoking_history")),!anyNA(s),nrow(s)==nrow(b),nrow(b)==232,
          !anyDuplicated(b$RID),!anyDuplicated(s$RID),setequal(b$RID,s$RID),all(s$smoking_history%in%0:1))
frames <- readRDS(file.path(root,"model_frames.rds"))
scale0 <- read("../standardization.csv")
ys <- c("cdr_cdrsb","cog_ADNI_MEM")
markers <- c("horvath2013","hannum","dnamphenoage","grimage","grimage2","dunedinpace","skinandblood","pcbrainage")
label <- c("Horvath","Hannum","PhenoAge","GrimAge","GrimAge2","DunedinPACE","Skin and Blood","PCBrainAge")
tm <- "time_from_first_dti_years"
core <- c("first_dti_age","female","educ","apoe4_carrier","baseline_diagnosis_dxsum","first_dti_time_from_dnam_years")
models <- traces <- list()
for(i in seq_along(ys)){
 y <- ys[i];long <- read(paste0("long_",y,".csv"))
 for(j in seq_along(markers)){
  m <- markers[j]; z <- paste0(m,"_z")
  d <- frames[[paste(y,m)]]
  base <- paste0("baseline_",y)
  sc <- subset(scale0,scale0$y==ys[i] & marker==m & model=="primary")
  stopifnot(nrow(sc)==1,nrow(d)==c(760,684)[i],length(unique(d$RID))==c(209,206)[i],
    all(d$RID%in%b$RID),!anyDuplicated(d$source_row),identical(sort(d$source_row),sort(long$source_row)))
  l <- long[match(d$source_row,long$source_row),]
  for(n in c("RID","cog_date","value",tm,core,base,m)){
    if(is.numeric(d[[n]]))stopifnot(max(abs(d[[n]]-l[[n]]))<1e-9) else stopifnot(all(as.character(d[[n]])==as.character(l[[n]])))
  }
  zerr <- max(abs(d[[z]]-(d[[m]]-sc$historical_mean)/sc$historical_sd))
  stopifnot(zerr<1e-10)
  d$baseline_diagnosis_dxsum <- relevel(factor(d$baseline_diagnosis_dxsum),"CN")
  d[[y]] <- d$value
  d$smoking_history <- s$smoking_history[match(d$RID,s$RID)]
  stopifnot(!anyNA(d$smoking_history))
  slope <- i==1 && j!=3
  term <- paste0(tm,":",z)
  for(k in 0:1){
   extra <- if(k==1)c("smoking_history",paste0(tm,":smoking_history")) else character()
   f <- reformulate(c(paste(tm,"*",z),core,base,extra),y)
   X <- model.matrix(f,model.frame(f,d,na.action=na.fail))
   stopifnot(qr(X)$rank==ncol(X),nrow(X)==nrow(d))
   if(!k) X0 <- X else stopifnot(ncol(X)==ncol(X0)+2,all(X[,colnames(X0)]==X0))
   fit <- profile_lmm(d,f,term,slope)
   r <- fit$result
   stopifnot(r$term==term,all(is.finite(c(r$beta,r$SE,r$p_value,r$df))),r$SE>0,r$df>0)
   group <- data.frame(outcome=c("CDR-SB","ADNI-MEM")[i],clock=label[j],marker=m,adjusted=k)
   id <- length(models)+1
   models[[id]] <- cbind(group,r,smokers=sum(d$smoking_history[!duplicated(d$RID)]),
     historical_mean=sc$historical_mean,historical_sd=sc$historical_sd,z_error=zerr,
     design_rank=ncol(X),same_source_rows=TRUE,gradient_flag=r$projected_gradient_max>.002,hessian_flag=r$min_hessian_eigen<=1e-8)
   traces[[id]] <- cbind(group[rep(1,nrow(fit$trace)),],fit$trace)
   cat(y,m,k,r$beta,r$opt_code,r$opt_message,r$warnings,"\n")
  }
 }
}
x <- do.call(rbind,models)
x$q <- ave(x$p_value,x$outcome,x$adjusted,FUN=function(p){stopifnot(length(p)==8);p.adjust(p,"BH")})
put(x,"models.csv")
put(do.call(rbind,traces),"optimizer_attempts.csv")
cat("Finished",format(Sys.time()),"\n")
