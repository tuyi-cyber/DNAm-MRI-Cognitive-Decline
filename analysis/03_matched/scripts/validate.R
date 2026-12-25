source("scripts/input.R")
source("scripts/models.R")
set.seed(724)
G <- 54
id <- rep(seq_len(G),each=5)
d <- data.frame(RID=id,t=rep(seq(0,4,length.out=5),G),z=rep(rnorm(G),each=5))
u0 <- rnorm(G,sd=.9)
u1 <- .35*u0+rnorm(G,sd=.65)
d$value <- .3+ .4*d$t + .1*d$z - .2*d$t*d$z+u0[id]+u1[id]*d$t+rnorm(nrow(d),sd=.6)
f <- value~t*z
m <- prepare_model(d,f)
tol <- 3e-4
for (method in c("ML","REML")) {
  for (ty in c("M1","M2","M3")) {
    a <- fit_mixed(m,ty,method)
    z <- nlme_fit(f,d,ty,method)
    bdiff <- max(abs(a$beta-nlme::fixef(z)))
    devdiff <- abs(a$dev+2*as.numeric(logLik(z)))
    sdiff <- max(abs(a$random_var[seq_len(if(ty=="M1")1 else 2)]-
      as.numeric(nlme::VarCorr(z)[seq_len(if(ty=="M1")1 else 2),"Variance"])))
    vdiff <- max(abs(a$vcov-vcov(z)))
    cat(ty,method,"max_beta_delta",bdiff,"objective_delta",devdiff,"random_variance_delta",sdiff,
         "max_coef_cov_delta",vdiff,"gradient",a$grad,"\n")
    stopifnot(bdiff<tol,devdiff<tol,sdiff<tol,vdiff<tol)
  }
}
a <- fit_marginal(m)
fx <- lm(f,d)
si <- rowsum(model.matrix(fx)*residuals(fx),d$RID)
B <- solve(crossprod(model.matrix(fx)))
V <- B%*%crossprod(si)%*%B * (m$G/(m$G-1))*((m$N-1)/(m$N-m$p))
set.seed(8)
reordered <- prepare_model(d[sample(nrow(d)),],f)
z <- fit_marginal(reordered)
stopifnot(max(abs(V-a$vcov))<1e-10,max(abs(a$vcov-z$vcov))<1e-10,
          max(abs(coef(fx)-a$beta))<1e-10,a$df==G-1)
cat("CR1S matches independent sandwich and scrambled cluster order; t df",a$df,
    "t CI half-width on interaction",qt(.975,a$df)*sqrt(a$vcov[4,4]),"\n")
if(requireNamespace("clubSandwich",quietly=TRUE)) {
 r <- fit_cr2(m,f)
 stopifnot(all(is.finite(r$df)),all(r$df>0),min(eigen(r$vcov,symmetric=TRUE,only.values=TRUE)$values)>0)
 cat("CR2 synthetic test completed\n")
} else cat("Formal CR2 PENDING: clubSandwich unavailable\n")
draw <- sample.int(G,G,replace=TRUE)
w <- tabulate(draw,nbins=G)
wfn <- profile_function(m,"M1",counts=w)
q1 <- wfn(fit_ri_theta(wfn),TRUE)
rr <- do.call(rbind,lapply(seq_along(draw),function(i) {
    dd <- d[d$RID==draw[i],]
    dd$RID <- i
    dd
}))
repfn <- profile_function(prepare_model(rr,f),"M1")
q2 <- repfn(fit_ri_theta(repfn),TRUE)
stopifnot(abs(q1$dev-q2$dev)<1e-8,max(abs(q1$beta-q2$beta))<1e-6)
cat("Bootstrap copy-ID equivalence: weighted likelihood and expanded independent clusters match\n")
inputs <- load_phase_inputs()
cat("Input sample scale rows",nrow(inputs$scales),"\n")
for (y in outcomes) {
 d <- inputs$long[[y]]
 cat(y,"all",nrow(d),"duplicate date rows",sum(d$dup_date),"common",nrow(d[d$is_common,]),"\n")
}
print(sessionInfo())

stopifnot(file.create("logs/04_validation_passed"))
