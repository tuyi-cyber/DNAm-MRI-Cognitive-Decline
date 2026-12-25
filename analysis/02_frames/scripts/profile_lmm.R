# Independent Gaussian LMM reconstruction in base R.
# Covariance is sigma^2 (I + Z L L' Z'), and L uses the lme4 relative
# Cholesky parameterization. ML profiles fixed effects and residual variance.
# See lmerTest Satterthwaite derivation in J Stat Softw 82(13), DOI 10.18637/jss.v082.i13.
profile_lmm <- function(data, fixed, terms, random_slope) {
  data$baseline_diagnosis_dxsum <- relevel(factor(data$baseline_diagnosis_dxsum), "CN")
  form <- model.frame(fixed, data=data, na.action=na.fail, drop.unused.levels=TRUE)
  X <- model.matrix(fixed, form)
  if(qr(X)$rank!=ncol(X)) stop("Rank deficient design")
  y <- model.response(form)
  combined <- cbind(X,y)
  blocks <- split(seq_len(nrow(X)), data$RID)
  t <- data$time_from_first_dti_years
  N <- nrow(X); p <- ncol(X)
  n <- lengths(blocks)
  project <- function(v) t(vapply(blocks,function(ii) colSums(combined[ii,,drop=FALSE]*v[ii]),numeric(p+1)))
  one_proj <- project(rep(1,N))
  time_proj <- project(t)
  t1 <- vapply(blocks,function(ii)sum(t[ii]),numeric(1))
  t2 <- vapply(blocks,function(ii)sum(t[ii]^2),numeric(1))
  normal <- crossprod(combined)
  calc <- function(theta) {
    x <- theta[1]
    if (random_slope) {
      u <- theta[2]; v <- theta[3]
      l1 <- x*one_proj + u*time_proj
      l2 <- v*time_proj
      a <- 1 + x*x*n + 2*x*u*t1 + u*u*t2
      b <- v*(x*t1+u*t2)
      d <- 1 + v*v*t2
      det <- a*d-b*b
      adjustment <- crossprod(l1,l1*(d/det)) + crossprod(l2,l2*(a/det))
      off <- crossprod(l1,l2*(b/det))
      adjusted <- normal - adjustment + off + t(off)
    } else {
      det <- 1 + x*x*n
      adjusted <- normal - crossprod(one_proj,one_proj*(x*x/det))
    }
    info <- adjusted[seq_len(p),seq_len(p),drop=FALSE]
    inv <- chol2inv(chol(info))
    beta <- drop(inv %*% adjusted[seq_len(p),p+1L])
    residual <- drop(y-X%*%beta)
    coef <- c(-beta,1)
    r0 <- drop(one_proj%*%coef)
    r1 <- drop(time_proj%*%coef)
    if (random_slope) {
      a1 <- x*r0+u*r1
      a2 <- v*r1
      h1 <- (d*a1-b*a2)/det
      h2 <- (a*a2-b*a1)/det
      rss <- sum(residual^2) - sum(a1*h1+a2*h2)
      q0 <- r0-(x*n+u*t1)*h1-v*t1*h2
      q1 <- r1-(x*t1+u*t2)*h1-v*t2*h2
      ldgrad <- c(sum((d*(2*x*n+2*u*t1)-2*b*v*t1)/det),
                  sum((d*(2*x*t1+2*u*t2)-2*b*v*t2)/det),
                  sum((a*2*v*t2-2*b*(x*t1+u*t2))/det))
      diff <- 2*c(sum((x*q0+u*q1)*q0),sum((x*q0+u*q1)*q1),sum(v*q1^2))
    } else {
      rss <- sum(residual^2) - sum((x*r0)^2/det)
      ldgrad <- sum(2*x*n/det)
      diff <- 2*x*sum((r0/det)^2)
    }
    list(beta=beta,unscaled=inv,rss=rss,ld=sum(log(det)),prof_grad=ldgrad-N*diff/rss)
  }
  prof <- function(theta) {
    a <- calc(theta)
    if(!is.finite(a$rss)||a$rss<=0)return(1e80)
    a$ld + N*(1+log(2*pi*a$rss/N))
  }
  starts <- if(random_slope) list(c(1,0,1),c(1,-.2,.2),c(1,-.2,0),c(.3,0,.3)) else list(c(0,0.25),c(0.25,1),c(1,4),c(4,32))
  lower <- if(random_slope) c(0,-Inf,0) else 0
  attempts <- lapply(starts,function(s) {
    msgs <- character()
    fit_start <- function() {
      if(random_slope && isTRUE(getOption("age.confirm",FALSE))) {
        u <- optim(s,prof,gr=function(theta) calc(theta)$prof_grad,method="L-BFGS-B",lower=lower,
                   control=list(factr=10,pgtol=1e-8,maxit=1500))
        return(list(par=u$par,objective=u$value,convergence=u$convergence,message=u$message,iterations=u$counts[[1]]))
      }
      if (random_slope) return(nlminb(s,prof,gradient=function(theta) calc(theta)$prof_grad,
             lower=lower,control=list(eval.max=1000,iter.max=600,rel.tol=1e-13,x.tol=1e-10)))
      a <- optimize(prof,s,tol=1e-11)
      candidates <- c(a$minimum,s)
      values <- c(a$objective,vapply(s,prof,numeric(1)))
      best <- which.min(values)
      list(par=candidates[best],objective=values[best],convergence=0L,
           message="1D bounded profile search completed",iterations=NA_integer_)
    }
    res <- tryCatch(withCallingHandlers(fit_start(),
       warning=function(w) {msgs<<-c(msgs,conditionMessage(w));invokeRestart("muffleWarning")}),
       error=function(e)list(par=rep(NA_real_,length(s)),objective=Inf,convergence=99,message=conditionMessage(e),iterations=0))
    data.frame(start=paste(s,collapse=";"), parameters=paste(format(res$par,digits=12),collapse=";"),
               opt_par1=res$par[1],opt_par2=if(random_slope)res$par[2] else NA_real_,
               opt_par3=if(random_slope)res$par[3] else NA_real_, deviance=res$objective,
               projected_gradient_max=if(all(is.finite(res$par))) max(abs(ifelse(res$par<=lower+1e-8,pmin(0,calc(res$par)$prof_grad),calc(res$par)$prof_grad))) else NA_real_,
               optimizer_code=res$convergence,optimizer_message=res$message,iterations=res$iterations,warning=paste(msgs,collapse=" / "))
  })
  trace <- do.call(rbind,attempts)
  stopifnot(any(is.finite(trace$deviance)))
  best <- which.min(trace$deviance)
  trace$selected <- seq_len(nrow(trace))==best
  theta <- as.numeric(trace[best,if(random_slope)c("opt_par1","opt_par2","opt_par3") else "opt_par1"])
  a <- calc(theta)
  sigma <- sqrt(a$rss/N)
  x <- c(theta,sigma)
  cov_effect <- a$unscaled*sigma^2
  dimnames(cov_effect) <- list(colnames(X),colnames(X))
  theta_cols <- seq_along(theta)
  dev <- function(par) {
    g <- calc(par[theta_cols])
    pp <- par[length(par)]
    N*log(2*pi*pp^2) + g$ld + g$rss/pp^2
  }
  # Richardson-extrapolated central derivatives for Satterthwaite
  # degrees of freedom. Terms on covariance boundaries are flagged.
  q <- length(x)
  gradient <- function(fn,h) {
    delta<-diag(h,q)
    vapply(seq_len(q),function(j)(fn(x+delta[,j])-fn(x-delta[,j]))/(2*h[j]),numeric(1))
  }
  hessian <- function(fn,h) {
    M <- matrix(0,q,q)
    E <- diag(h,q)
    f0 <- fn(x)
    for (i in seq_len(q)) {
      M[i,i] <- (fn(x+E[,i])-2*f0+fn(x-E[,i]))/h[i]^2
      for(j in seq_len(i-1L)) {
        M[i,j] <- (fn(x+E[,i]+E[,j])-fn(x+E[,i]-E[,j])-fn(x-E[,i]+E[,j])+fn(x-E[,i]-E[,j]))/(4*h[i]*h[j])
        M[j,i]<-M[i,j]
      }
    }
    M
  }
  derivative <- function(op,fn) {
    steps <- .008 * pmax(abs(x),.4)
    d <- lapply(0:3,function(i)op(fn,steps/(2^i)))
    for(i in 1:3) d<-lapply(seq_len(length(d)-1L),function(j)(4^i*d[[j+1L]]-d[[j]])/(4^i-1))
    d[[1]]
  }
  H <- derivative(hessian,dev)
  eig <- eigen(H,symmetric=TRUE)
  keep <- eig$values>1e-8
  V <- if(any(keep)) {
    vec <- eig$vectors[,keep,drop=FALSE]
    tcrossprod(sweep(vec,2,sqrt(2/eig$values[keep]),"*"))
  } else matrix(NA_real_,q,q)
  random <- if(random_slope) "(1 + time_from_first_dti_years | RID)" else "(1 | RID)"
  sing <- any(theta[if(random_slope)c(1,3) else 1]<1e-4)
  rvar <- (theta[1]*sigma)^2
  svar <- if(random_slope) sum(theta[2:3]^2)*sigma^2 else NA_real_
  rcor <- if(random_slope && rvar>0 && svar>0) theta[2]*theta[1]*sigma^2/sqrt(rvar*svar) else NA_real_
  result<-lapply(terms,function(term) {
    j<-match(term,colnames(X))
    stopifnot(!is.na(j))
    vari<-cov_effect[j,j]
    g<-derivative(gradient,function(par) calc(par[theta_cols])$unscaled[j,j]*par[length(par)]^2)
    def<-drop(crossprod(g,V%*%g))
    df<-if(is.finite(def)&&def>0)2*vari^2/def else NA_real_
    b<-a$beta[j]
    se<-sqrt(vari)
    warn<-unique(c(trace$warning[best],if(any(!keep))"non-positive variance Hessian eigenvalue",
                   if(sing)"relative Cholesky boundary at tolerance 1e-4"))
    data.frame(term=term,beta=b,SE=se,CI_lower=b-1.96*se,CI_upper=b+1.96*se,
               p_value=2*pt(-abs(b/se),df),df=df,model_formula=paste(deparse(fixed),collapse=" "),
               random_formula=random,intercept_variance=rvar,slope_variance=svar,intercept_slope_cor=rcor,
               residual_variance=sigma^2,singular=sing,min_hessian_eigen=min(eig$values),
               projected_gradient_max=trace$projected_gradient_max[best],opt_code=trace$optimizer_code[best],opt_message=trace$optimizer_message[best],
               warnings=paste(warn[nzchar(warn)],collapse=" / "),deviance=trace$deviance[best],
               n_participants=length(blocks),n_observations=N,
               optimizer=if(random_slope && isTRUE(getOption("age.confirm",FALSE))) "L-BFGS-B, four starts" else if(random_slope)"stats::nlminb with analytic profile gradient, four starts" else "stats::optimize (4 fixed intervals; include endpoints)",
               estimation="Gaussian ML, Satterthwaite numerical df, Wald beta ±1.96SE",
               engine="INDEPENDENT_BASE_R_RECONSTRUCTION",stringsAsFactors=FALSE)
  })
  list(result=do.call(rbind,result),trace=trace)
}
