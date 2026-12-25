prepare_model <- function(d, form) {
  mf <- model.frame(form, d, na.action=na.fail)
  X <- model.matrix(form,mf)
  y <- model.response(mf)
  dimx <- ncol(X)
  b <- groupsplit(d)
  for_time <- cbind(1,d$t)
  W <- cbind(X,y)
  ss <- lapply(b,function(j) {
    w <- W[j,,drop=FALSE]
    tt <- for_time[j,,drop=FALSE]
    list(m=as.vector(crossprod(w)),one=colSums(w),time=drop(crossprod(tt[,2],w)),
         tt=c(nrow(tt),sum(tt[,2]),sum(tt[,2]^2)))
  })
  assemble <- function(name) t(vapply(ss,function(s)s[[name]],ss[[1]][[name]]))
  list(X=X,y=y,b=b,d=d,Xrank=qr(X)$rank,p=dimx,G=length(b),N=nrow(X),
       xx=assemble("m"),u=assemble("one"),v=assemble("time"),tt=assemble("tt"),
       kappa=kappa(X,exact=TRUE),xnames=colnames(X))
}

profile_function <- function(m, type, method="ML", counts=rep(1,m$G)) {
  k <- m$p+1
  S <- matrix(drop(crossprod(counts,m$xx)),k,k)
  N <- sum(counts*m$tt[,1])
  dof <- N-if(method=="REML")m$p else 0
  i <- seq_len(m$p)
  RI <- type=="M1"
  slope <- type!="M1"
  correlated <- type=="M2"
  function(theta, full=FALSE) {
    a <- theta[1]
    if (RI) {
      determinant <- 1+a^2*m$tt[,1]
      V <- S-crossprod(m$u,m$u*(counts*a^2/determinant))
    } else {
      b <- if(correlated)theta[2] else 0
      c <- theta[length(theta)]
      left <- a*m$u+b*m$v
      right <- c*m$v
      v11 <- 1+a^2*m$tt[,1]+2*a*b*m$tt[,2]+b^2*m$tt[,3]
      v22 <- 1+c^2*m$tt[,3]
      v12 <- c*(a*m$tt[,2]+b*m$tt[,3])
      determinant <- v11*v22-v12^2
      off <- crossprod(left,right*(counts*v12/determinant))
      V <- S-crossprod(left,left*(counts*v22/determinant))-
        crossprod(right,right*(counts*v11/determinant))+off+t(off)
    }
    C <- chol(V[i,i,drop=FALSE])
    s <- forwardsolve(t(C),V[i,k])
    rss <- V[k,k]-sum(s*s)
    if (!is.finite(rss) || rss<=0 || dof<=0L) stop("Nonpositive residual SS or degrees of freedom")
    sigma2 <- rss/dof
    obj <- N*0 + dof*(log(2*pi*sigma2)+1)+sum(counts*log(determinant))
    if (method=="REML") obj <- obj+2*sum(log(diag(C)))
    if (!full) return(obj)
    effect <- setNames(backsolve(C,s),m$xnames)
    Vb <- sigma2*chol2inv(C)
    dimnames(Vb) <- list(m$xnames,m$xnames)
    b <- if(correlated) theta[2] else 0
    c <- if(slope) theta[length(theta)] else 0
    random_var <- sigma2*c(a^2,b^2+c^2)
    rc <- if(slope && a>0 && b^2+c^2>0)b/sqrt(b^2+c^2) else NA_real_
    list(beta=effect,vcov=Vb,theta=theta,sigma2=sigma2,random_var=random_var,
         correlation=rc,dev=obj)
  }
}

fit_ri_theta <- function(fn,tol=1e-7) {
  o <- optimize(fn,c(0,8),tol=tol)
  if(o$minimum>7.95) o <- optimize(fn,c(0,64),tol=tol)
  x <- c(0,o$minimum)
  y <- c(fn(0),o$objective)
  x[which.min(y)]
}
num_grad <- function(fn,x,h=1e-5) {
  E <- diag(h,length(x))
  vapply(seq_along(x),function(i)(fn(x+E[,i])-fn(x-E[,i]))/(2*h),0)
}
fit_mixed <- function(m,type,method="ML") {
  f <- profile_function(m,type,method)
  if (type=="M1") {
    theta <- fit_ri_theta(f)
    opt <- "bounded optimize and explicit zero"
    code <- 0L
    trail <- NA_character_
  } else {
    d <- type=="M2"
    if (d) {
      starts <- list(c(.8,0,.3),c(.5,-.3,.6),c(.6,.3,.6),c(.5,-.3,0))
      lo <- c(0,-Inf,0)
    } else {
      starts <- list(c(.8,.3),c(.3,1),c(.8,0))
      lo <- c(0,0)
    }
    candidates <- lapply(starts,function(s) tryCatch(nlminb(s,f,lower=lo,
            control=list(eval.max=250L,iter.max=180L,rel.tol=1e-10,x.tol=1e-9)),
            error=function(e) list(par=s,objective=Inf,convergence=99L,message=conditionMessage(e))))
    valid <- vapply(candidates,function(o)is.finite(o$objective),FALSE)
    if(!any(valid)) stop("No finite optimizer result")
    best <- candidates[[which.min(vapply(candidates,function(o)o$objective,0))]]
    theta <- best$par
    opt <- "nlminb multi-start"
    code <- best$convergence
    trail <- paste(vapply(candidates,function(o)paste(format(o$objective,digits=12),o$convergence,
                   o$message,paste(format(o$par,digits=7),collapse="/"),sep=":"),""),collapse=" | ")
  }
  ans <- f(theta,TRUE)
  h <- optimHess(theta,f,control=list(ndeps=rep(0.00025,length(theta))))
  ev <- eigen(h,symmetric=TRUE,only.values=TRUE)$values
  gd <- num_grad(f,theta)
  constrained <- if(type=="M2")c(1,3) else seq_along(theta)
  at <- constrained[theta[constrained]<1e-6]
  projected <- gd
  projected[at] <- pmin(0,gd[at])
  condition <- if(any(theta[constrained]<1e-4))"BOUNDARY" else "INTERIOR"
  conv <- if(max(abs(projected))<.005 && min(ev)>-.005) "STATIONARY"
          else if(max(abs(projected))<.005) "STATIONARY_NEGATIVE_CURVATURE" else "CHECK_GRADIENT"
  c(ans,list(df=Inf,optimizer=opt,opt_code=code,opt_trace=trail,convergence=conv,
             singular=condition,grad=max(abs(projected)),hess_min=min(ev),hess_max=max(ev),
             hessian=paste(format(as.vector(h),digits=7),collapse=";"),
             leverage=NA_real_,mean_pair_correlation=NA_real_,engine="base R Gaussian profile GLS",
             residual_rms=sqrt(mean((m$y-drop(m$X%*%ans$beta))^2))))
}

fit_marginal <- function(m,type="M5") {
  X <- m$X
  y <- m$y
  b <- m$b
  sizes <- lengths(b)
  W <- diag(nrow(X))
  correlation <- 0
  if(type=="M5_exchange") {
    max_change <- Inf
    for(iter in seq_len(60L)) {
      e <- qr.resid(qr(W%*%X),drop(W%*%y))
      raw <- y-drop(X%*%qr.solve(W%*%X,drop(W%*%y)))
      rho <- sum(vapply(b,function(j)sum(raw[j])^2-sum(raw[j]^2),0))/
        (sum(sizes*(sizes-1))*mean(raw^2))
      rho <- min(.95,max(-.95/max(sizes-1),rho))
      max_change <- abs(rho-correlation)
      correlation <- rho
      for(j in b) W[j,j] <- forwardsolve(t(chol(diag(length(j))*(1-rho)+rho)),diag(length(j)))
      if(max_change<1e-7)break
    }
  }
  WX <- if(type=="M5")X else W%*%X
  Wy <- if(type=="M5")y else drop(W%*%y)
  ff <- lm.fit(WX,Wy)
  iR <- chol2inv(chol(crossprod(WX)))
  score <- t(vapply(b,function(j)drop(crossprod(WX[j,,drop=FALSE],ff$residuals[j])),numeric(m$p)))
  multiplier <- (m$G/(m$G-1))*((m$N-1)/(m$N-m$p))
  vv <- multiplier * iR %*% crossprod(score) %*% iR
  dimnames(vv) <- list(m$xnames,m$xnames)
  max_hat <- max(vapply(b,function(j) {
    z <- WX[j,,drop=FALSE]
    max(eigen(z%*%iR%*%t(z),symmetric=TRUE,only.values=TRUE)$values)
  },0))
  list(beta=ff$coefficients,vcov=vv,df=m$G-1,grad=NA_real_,hess_min=NA_real_,hess_max=NA_real_,hessian="",
       dev=NA_real_,random_var=c(NA_real_,NA_real_),sigma2=mean(ff$residuals^2),correlation=NA_real_,
       optimizer=if(type=="M5")"OLS QR" else "iterated equicorrelation moment GLS",
       opt_code=if(type=="M5" || max_change<1e-7)0L else 1L,opt_trace=NA_character_,
       convergence=if(type=="M5" || max_change<1e-7)"SOLVED" else "MOMENT_ITERATION_LIMIT",
       singular="NOT_APPLICABLE",leverage=max_hat,mean_pair_correlation=correlation,
       residual_rms=sqrt(mean((y-drop(X%*%ff$coefficients))^2)),
       engine=if(type=="M5")"base R working independence CR1S" else "base R feasible exchangeable GLS CR1S")
}

nlme_fit <- function(form,d,type,method) {
  data <- d
  data$id <- factor(data$RID,levels=unique(data$RID))
  random <- switch(type,M1=~1,M2=~t,M3=nlme::pdDiag(~t))
  nlme::lme(form,data,random=list(id=random),method=method,
            control=nlme::lmeControl(maxIter=100,msMaxIter=150,returnObject=FALSE))
}
fit_cr2 <- function(m,form) {
  obj <- nlme_fit(form,m$d,"M1","ML")
  V <- clubSandwich::vcovCR(obj,type="CR2")
  co <- as.data.frame(clubSandwich::coef_test(obj,vcov=V,test="Satterthwaite"))
  df <- setNames(co$df_Satt,names(nlme::fixef(obj)))
  list(beta=nlme::fixef(obj),vcov=V,df=df,obj=obj)
}
