tol=sqrt(.Machine$double.eps)
bound=6*0.5e-4
types=c("CD8T","CD4T","NK","Bcell","Mono","Neu")
qc=function(p,r,ind,ids){
 for(x in list(p,r,ind)){
  if(!is.matrix(x)||!is.numeric(x)||length(ids)==0||anyNA(ids)||anyDuplicated(ids)||!identical(rownames(x),ids)||!identical(colnames(x),types))stop("STRUCTURE")
  if(any(!is.finite(x)))stop("NONFINITE")
 }
 s=rowSums(p);u=rowSums(r);v=rowSums(ind)
 anyrow=function(x)rowSums(x)>0
 a=ifelse(anyrow(p<0|p>1)|s>1+bound+tol,"FAIL",ifelse(s<1-bound-tol,"REVIEW","OK"))
 b=ifelse(anyrow(r< -tol|r>1+tol|ind< -tol|ind>1+tol)|pmax(u,v)>1+tol,"FAIL",ifelse(pmin(u,v)<1-tol,"REVIEW","PASS"))
 match=!anyrow(round(ind,4)!=p|round(r,4)!=p|abs(ind-r)>tol)&abs(s-u)<=bound+tol
 verdict=ifelse(a=="FAIL"|b=="FAIL"|!match,"FAIL",ifelse(a=="REVIEW"|b=="REVIEW","REVIEW","PASS"))
 data.frame(id=ids,official_sum=s,official_delta=s-1,official_abs=abs(s-1),official=a,solver_sum=u,solver_delta=u-1,solver_abs=abs(u-1),solver=b,crosscheck=match,old=ifelse(abs(s-1)<1e-5,"PASS","FAIL"),verdict)
}
