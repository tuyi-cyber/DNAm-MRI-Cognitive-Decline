old="cells"
options(digits=17)
library(minfi); library(FlowSorted.Blood.EPIC)
library(IlluminaHumanMethylationEPICmanifest)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
source("code/qc.R")
stopifnot(getRversion()=="4.3.3",as.character(packageVersion("FlowSorted.Blood.EPIC"))=="2.6.0")
print(sessionInfo())
fn=FlowSorted.Blood.EPIC::estimateCellCounts2;pr=FlowSorted.Blood.EPIC::projectCellType_CP
refFrozen=readRDS(file.path(old,"reference.rds"))
print(dim(refFrozen));print(table(refFrozen$CellType))
stopifnot(all(dim(refFrozen)==c(1051815,49)),sum(refFrozen$CellType=="MIX")==12)

tag=commandArgs(TRUE)[1];dest=file.path('cells',tag);dir.create(dest,showWarnings=FALSE)
ids=readLines(file.path("cells",paste0(tag,".txt")))
stopifnot(!anyDuplicated(ids),length(ids)>0)
p=if(tag=="pilot")file.path(Sys.getenv('RUN'),'pilot4') else Sys.getenv('IDAT')
rg=read.metharray(basenames=file.path(p,ids),extended=TRUE,force=FALSE)
print(annotation(rg));stopifnot(identical(basename(sampleNames(rg)),ids),annotation(rg)[1]=="IlluminaHumanMethylationEPIC")
sampleNames(rg)=ids
dp=minfi::detectionP(rg)
stopifnot(identical(colnames(dp),ids),all(IDOLOptimizedCpGs%in%rownames(dp)))
dq=data.frame(missing=colSums(!is.finite(dp)),failed=colMeans(dp>.05,na.rm=T),failed_idol=colSums(dp[IDOLOptimizedCpGs,,drop=F]>.05),probes=nrow(dp))
print(dq);saveRDS(dp,file.path(dest,"dp.rds"),compress=FALSE);rm(dp);gc()
# Local copies observe only. Return the exact solver object to package code.
scope=new.env(parent=environment(fn));state=new.env();state$log=list()
scope$solve.QP=function(...){
 a=list(...);z=quadprog::solve.QP(...)
 state$log[[length(state$log)+1L]]=list(inputs=a,output=z)
 z
}
obsProject=pr;environment(obsProject)=scope
scope$projectCellType_CP=function(Y,coefWBC,lessThanOne){
 stopifnot(isTRUE(lessThanOne))
 state$xy=list(Y=Y,X=coefWBC)
 obsProject(Y,coefWBC,lessThanOne=lessThanOne)
}
obs=fn;environment(obs)=scope
options(warn=1);options(warning.expression=NULL)
ans=withCallingHandlers(obs(rgSet=rg,compositeCellType="Blood",processMethod="preprocessNoob",probeSelect="IDOL",cellTypes=types,referencePlatform="IlluminaHumanMethylationEPIC",referenceset="refFrozen",returnAll=TRUE,meanPlot=FALSE,verbose=TRUE,lessThanOne=TRUE),warning=function(w){print(conditionMessage(w));print(conditionCall(w))})
stopifnot(identical(fn,FlowSorted.Blood.EPIC::estimateCellCounts2),identical(pr,FlowSorted.Blood.EPIC::projectCellType_CP))

a=list(xy=state$xy,log=state$log,prop=ans$prop,idol=IDOLOptimizedCpGs)
saveRDS(a,file.path(dest,'capture.rds'))
if(tag=="pilot")saveRDS(ans,file.path(dest,"ans.rds"),compress=FALSE)
X=a$xy$X;Y=a$xy$Y;p=a$prop
stopifnot(length(a$log)==length(ids),identical(colnames(X),types),identical(colnames(Y),ids),identical(rownames(X),rownames(Y)),nrow(X)==450,length(unique(a$idol))==450,setequal(rownames(X),a$idol),all(is.finite(X)),all(is.finite(Y)),qr(X)$rank==6)

res=active=iterations=numeric(length(ids))
A=cbind(-rep(1,6),diag(6));b=c(-1,rep(0,6))
raw=ind=matrix(NA_real_,length(ids),6,dimnames=list(ids,types))
for(i in seq_along(ids)){
 z=a$log[[i]]
 stopifnot(length(z$inputs)==4,identical(z$inputs[[3]],A),identical(z$inputs[[4]],b),identical(z$inputs[[1]],crossprod(X)),identical(z$inputs[[2]],crossprod(X,Y[,i])))
 raw[i,]=z$output$solution
 # Rebuild D and d from immutable design and target, not solver logs.
 fit=quadprog::solve.QP(Dmat=crossprod(X),dvec=drop(crossprod(X,Y[,i])),Amat=A,bvec=b,meq=0)
 ind[i,]=fit$solution;res[i]=sqrt(sum((X%*%ind[i,]-Y[,i])^2));active[i]=1%in%fit$iact;iterations[i]=fit$iterations[1]
 cat(ids[i],"active",fit$iact,"residual L2",sqrt(sum((X%*%ind[i,]-Y[,i])^2)),"\n")
}

out=qc(p,raw,ind,ids)
out=cbind(out,dq,res,active,iterations,rank=qr(X)$rank,kappa=kappa(X,exact=T),idol=nrow(X),maxdiff=apply(abs(raw-ind),1,max),raw)
colnames(p)=paste0("official_",types);out=cbind(out,p)
out$detect=out$failed<.01 & out$missing==0
out$KKT=sapply(seq_along(ids),function(i){z=a$log[[i]];max(abs(z$inputs[[1]]%*%raw[i,]-z$inputs[[2]]-A%*%z$output$Lagrangian))})
print(out)
saveRDS(list(out=out,raw=raw,ind=ind),file.path(dest,"results.rds"))
write.csv(out,file.path(dest,"out.tmp"),row.names=FALSE)
stopifnot(file.rename(file.path(dest,"out.tmp"),file.path(dest,"out.csv")))
