# Independent reconstruction of the symmetric adjustment in response coordinates.
cr2_package_geometry <- function(m, ratio) {
 o <- cr2_working_RI(m,ratio)
 o$ZX <- lapply(o$Z,function(Z){
   n <- nrow(Z)
   chol_lower <- t(chol(diag(n)+ratio))
   metric <- crossprod(chol_lower)
   block <- diag(n)-Z%*%o$M%*%t(Z)
   metric %*% symmetric_power(metric%*%block%*%metric,-.5) %*% Z
 })
 all_scores <- t(vapply(seq_along(o$ii),function(i) {
   e <- o$yy[o$ii[[i]]] - drop(o$Z[[i]]%*%o$beta)
   drop(crossprod(o$ZX[[i]],e))
 },numeric(m$p)))
 o$V <- o$M %*% crossprod(all_scores) %*% o$M
 dimnames(o$V) <- list(m$xnames,m$xnames)
 o
}
