source("scripts/common.R")
source("scripts/cr2_math.R")
# Intercept-only balanced clusters, with a closed form variance and df.
set.seed(79155)
d <- data.frame(RID=rep(1:24,each=3),value=rnorm(72),t=rep(0:2,24))
m <- prepare_model(d,value~1)
for(rr in c(0,.3,1.3)) {
  o <- cr2_working_RI(m,rr)
  z <- cr2_contrast(o,matrix(1,1,1))
  means <- as.numeric(tapply(d$value,d$RID,mean))
  stopifnot(abs(z$SE^2-var(means)/24)<1e-13,abs(z$df-23)<1e-10)
  hh <- cr2_htz(o,matrix(1,1,1))
  stopifnot(abs(hh[["p"]]-z$p)<1e-10)
}
cat("Balanced cluster analytic CR2 and df match at three RI variances\n")

# Unbalanced cluster lengths, independently derive scores via full n x n residual projection.
set.seed(951)
G <- 29L
study <- data.frame(RID=rep(seq_len(G),sample(2:6,G,replace=TRUE)))
study$t <- ave(seq_len(nrow(study)),study$RID,FUN=seq_along)/2
study$z <- rnorm(G)[study$RID]
study$value <- .9+.1*study$t+.2*study$t*study$z+
    rnorm(G)[study$RID]+rnorm(nrow(study),sd=.8)
m <- prepare_model(study,value~t*z)
o <- cr2_working_RI(m,.43)
k <- qr(o$XX)
P <- diag(nrow(o$XX))-tcrossprod(qr.Q(k))
full <- function(C) {
  g <- lapply(o$ii,function(i) {
     R <- chol(P[i,i,drop=FALSE])
     eg <- eigen(P[i,i,drop=FALSE],symmetric=TRUE)
     wi <- eg$vectors%*%diag(sqrt(1/eg$values),length(i))%*%t(eg$vectors)
     P[,i,drop=FALSE]%*%wi%*%o$XX[i,,drop=FALSE]%*%o$M%*%t(C)
  })
  g
}
C <- rbind(c(0,0,0,1),c(0,0,1,1))
g <- full(C)
cr <- cr2_contrast(o,C)
for(j in 1:2) {
 Gm <- crossprod(do.call(cbind,lapply(g,function(v)v[,j])))
 direct <- sum(diag(Gm))^2/sum(Gm^2)
 stopifnot(abs(cr$df[j]-direct)<1e-10)
}
v <- do.call(rbind,lapply(g,function(z)drop(crossprod(z,o$yy))))
stopifnot(max(abs(crossprod(v)-C%*%o$V%*%t(C)))<1e-12)
# Multivariate q=2 covariance mass checked through full block cross-products.
M <- C%*%o$M%*%t(C)
f <- full(forwardsolve(t(chol(M)),C))
gm <- lapply(1:2,function(k)do.call(cbind,lapply(f,function(a)a[,k])))
tot <- sum(vapply(1:2,function(i)sum(vapply(1:2,function(j){
 d1 <- crossprod(gm[[i]])
 d2 <- crossprod(gm[[j]])
 c1 <- crossprod(gm[[i]],gm[[j]])
 sum(d1*d2)+sum(c1*t(c1))
},0)),0))
ht <- cr2_htz(o,C)
stopifnot(abs(ht[["df_den"]]-(6/tot-1))<1e-10)
# Reorder visits and clusters, preserving matching identities.
m1 <- prepare_model(study[sample(nrow(study)),],value~t*z)
o1 <- cr2_working_RI(m1,.43)
stopifnot(max(abs(o$V-o1$V))<1e-11,max(abs(cr$df-cr2_contrast(o1,C)$df))<1e-10)
cat("Unbalanced simulated full-matrix SE, df and 2-df HTZ moment validated; order invariance passed\n")
print(sessionInfo())

stopifnot(file.create("logs/05_math_passed"))
