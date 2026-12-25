# Bias-reduced GLS cluster covariance in the exact whitened working model.
# The whitened hat matrix gives the within-cluster residual covariance.
symmetric_power <- function(A,power,tol=1e-10) {
  e <- eigen((A+t(A))/2,symmetric=TRUE)
  if(any(e$values<=tol)) stop("Nonpositive eigenvalue in CR2 residual or contrast target")
  tcrossprod(sweep(e$vectors,2,e$values^power,"*"),e$vectors)
}
cr2_working_RI <- function(m,ratio) {
  ii <- m$b
  if (m$Xrank!=m$p || m$G<3 || !is.finite(ratio) || ratio<0) stop("Unusable full design or covariance")
  XX <- m$X
  yy <- m$y
  for (k in ii) {
    A <- t(chol(diag(length(k))+ratio))
    XX[k,] <- forwardsolve(A,XX[k,,drop=FALSE])
    yy[k] <- forwardsolve(A,yy[k])
  }
  M <- chol2inv(chol(crossprod(XX)))
  lmfit <- lm.fit(XX,yy)
  beta <- lmfit$coefficients
  e <- lmfit$residuals
  Z <- lapply(ii,function(k) XX[k,,drop=FALSE])
  A <- lapply(Z,function(U) {
    H <- U%*%M%*%t(U)
    list(mat=symmetric_power(diag(nrow(U))-H,-.5),leverage=max(eigen(H,symmetric=TRUE,only.values=TRUE)$values))
  })
  ZX <- Map(function(U,adj)adj$mat%*%U,Z,A)
  score <- t(matrix(vapply(seq_along(ii),function(i)drop(crossprod(ZX[[i]],e[ii[[i]]])),numeric(m$p)),nrow=m$p))
  V <- M%*%crossprod(score)%*%M
  dimnames(V) <- list(m$xnames,m$xnames)
  list(beta=beta,V=V,M=M,Z=Z,ZX=ZX,ii=ii,
       leverage=vapply(A,"[[",0,"leverage"),ratio=ratio,XX=XX,yy=yy)
}
cr2_design <- function(o,C) {
  LM <- o$M %*% t(C)
  U <- lapply(o$ZX,function(A)A%*%LM)
  S <- lapply(seq_len(nrow(C)),function(k)
    t(matrix(vapply(seq_along(U),function(i)drop(crossprod(o$Z[[i]],U[[i]][,k])),numeric(nrow(LM))),nrow=nrow(LM))))
  K <- function(a,b) diag(vapply(U,function(V)sum(V[,a]*V[,b]),0))-S[[a]]%*%o$M%*%t(S[[b]])
  list(K=K,U=U)
}
cr2_contrast <- function(o,C) {
  d <- cr2_design(o,C)
  df <- vapply(seq_len(nrow(C)),function(i) {
    K <- d$K(i,i)
    sum(diag(K))^2/sum(K*K)
  },0)
  beta <- drop(C%*%o$beta)
  SE <- sqrt(diag(C%*%o$V%*%t(C)))
  ok <- is.finite(df) & df>1 & is.finite(SE) & SE>0
  bounds <- qt_ci(beta,SE,df)
  data.frame(beta=ifelse(ok,beta,NA_real_),SE=ifelse(ok,SE,NA_real_),df,
    lower=ifelse(ok,bounds[,1],NA_real_),upper=ifelse(ok,bounds[,2],NA_real_),
    p=ifelse(ok,2*pt(-abs(beta/SE),df),NA_real_),status=ifelse(ok,"CALCULATED","FAILED_DF_OR_VARIANCE"))
}
cr2_htz <- function(o,C) {
  q <- nrow(C)
  dev <- drop(C%*%o$beta)
  Vq <- C%*%o$V%*%t(C)
  Vmodel <- C%*%o$M%*%t(C)
  # Standardize the expected covariance to I before the Wishart moment match.
  Cs <- forwardsolve(t(chol(Vmodel)),C)
  s <- cr2_design(o,Cs)
  variation <- 0
  for(i in seq_len(q)) for(j in seq_len(q)) {
    a <- s$K(i,i)
    b <- s$K(j,j)
    c <- s$K(i,j)
    variation <- variation+sum(a*b+c*t(c))
  }
  eta <- q*(q+1)/variation
  nu <- eta-q+1
  if(nu<=1 || qr(Vq)$rank!=q) stop("CR2 HTZ low denominator df or singular covariance")
  stat <- (nu/(eta*q))*drop(crossprod(dev,solve(Vq,dev)))
  c(F=stat,df_num=q,df_den=nu,p=pf(stat,q,nu,lower.tail=FALSE))
}
