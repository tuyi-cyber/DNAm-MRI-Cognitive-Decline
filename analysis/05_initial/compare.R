# Independent random-intercept check of the initial-score comparisons.
# Start in analysis. The scale uses unique common participants by outcome.
source("03_matched/scripts/input.R")
source("06_random/scripts/cr2_math.R")
source("06_random/scripts/package_geometry.R")
qt_ci <- function(b,se,df)cbind(lower=b-qt(.975,df)*se,upper=b+qt(.975,df)*se)
old_dir <- function() "02_frames"
dat <- load_phase_inputs()
dest <- "05_initial/initial_score_checks.csv"
if(file.exists(dest)) stop("Use a fresh working tree")
rows <- list()
for(y in outcomes[1:2]) for(scope in c("common","matched")) {
  d <- subset_data(dat$long[[y]],if(scope=="matched") "A_pair" else "A_full","joint")
  for(k in markers) for(arm in if(scope=="matched") c("A","B","C") else c("A","B")) {
    a <- if(arm=="C") d[d$cog_day>d$first_day,] else d
    stopifnot(setequal(a$RID,d$RID))
    z <- paste0(k,"_std")
    f <- reformulate(c(paste("t *",z),"age","female","educ","apoe4_carrier","gap","dx",
                      if(arm!="B") "first_score",if(scope=="matched") c("t:age","t:dx")),"value")
    obj <- nlme::lme(f,data=a,random=~1|RID,method="ML",na.action=na.fail,
                     control=nlme::lmeControl(maxIter=100,msMaxIter=250,msMaxEval=400))
    X <- model.matrix(f,a)
    groups0 <- split(seq_len(nrow(a)),a$RID)
    m <- list(X=X,y=a$value,b=groups0,G=length(groups0),p=ncol(X),Xrank=qr(X)$rank,xnames=colnames(X))
    cr <- cr2_package_geometry(m,as.numeric(nlme::getVarCov(obj))[1]/obj$sigma^2)
    j <- match(paste0("t:",z),colnames(X))
    tst <- cr2_contrast(cr,diag(ncol(X))[j,,drop=FALSE])
    stopifnot(tst$status=="CALCULATED",abs(tst$beta-nlme::fixef(obj)[j])<1e-7)
    se <- tst$SE; df <- tst$df; b <- tst$beta
    rows[[length(rows)+1L]] <- data.frame(y,scope,arm,k,family=if(k%in%mri)"MRI" else "clock",
      n=m$G,records=nrow(a),beta=b,se,df,lower=b-qt(.975,df)*se,upper=b+qt(.975,df)*se,p=2*pt(-abs(b/se),df))
  }
}
z <- do.call(rbind,rows)
z$q <- with(z,ave(p,y,scope,arm,family,FUN=function(v)p.adjust(v,"BH")))
write.csv(z,dest,row.names=FALSE)
