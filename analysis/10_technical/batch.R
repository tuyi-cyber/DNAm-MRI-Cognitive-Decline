args=commandArgs(TRUE)
setwd(args[1])
source('profile_lmm.R')
root=args[2]
src=read.delim(args[3],check.names=FALSE)
loadcsv=function(k)read.csv(src[src[[1]]==k,3],stringsAsFactors=FALSE)
frames=readRDS(file.path(root,'results/restricted/model_frames.rds'))
tech=loadcsv('L05')
orig=loadcsv('M08')
raw=loadcsv('L13')
stopifnot(nrow(tech)==232,!anyDuplicated(tech$RID))
target=c('hannum','dnamphenoage','grimage','dunedinpace','pcbrainage')
ans=diag=tr=NULL
keep=c('beta','SE','CI_lower','CI_upper','p_value')
fitone=function(add,slope){
 form=if(add)update(form0,.~.+PlateNumber+Array) else form0
 X=model.matrix(form,d)
 stopifnot(qr(X)$rank==ncol(X),nrow(X)==760)
 a=profile_lmm(d,form,paste0('time_from_first_dti_years:',z),slope)
 u=a$result
 print(c(v,add,slope,u$beta,u$singular,u$opt_code,u$projected_gradient_max,u$min_hessian_eigen))
 diag<<-rbind(diag,data.frame(marker=v,adjusted=add,u))
 tr<<-rbind(tr,data.frame(marker=v,adjusted=add,slope,a$trace))
 u
}
for(y in c('cdr_cdrsb','cog_ADNI_MEM')){
 for(v in unique(raw$marker_var)){
  a=subset(orig,outcome==y & marker_var==v)
  b=subset(raw,outcome==y & marker_var==v & startsWith(model_name,'Model B'))
  d=frames[[paste(y,v)]]
  ix=match(d$RID,tech$RID)
  d$PlateNumber=factor(tech$PlateNumber[ix]); d$Array=factor(tech$Array[ix])
  z=paste0(v,'_z')
  stopifnot(!anyNA(ix),all(as.Date(tech$DateDrawn[ix])==as.Date(d$dnam_date)),nrow(d)==a$n_observations,length(unique(d$RID))==a$n_participants,nlevels(d$Array)==8,nlevels(d$PlateNumber)==20,max(abs(scale(d[[v]])-d[[z]]))<1e-9)
  d[[y]]=d$value
  form0=reformulate(c(paste('time_from_first_dti_years *',z),'first_dti_age','female','educ','apoe4_carrier','baseline_diagnosis_dxsum','first_dti_time_from_dnam_years',paste0('baseline_',y)),y)
  emit=function(run,arm,x,re,source,flag,usable){
    ans<<-rbind(ans,data.frame(outcome=y,marker=v,comparison=run,arm,structure=re,n=a$n_participants,visits=nrow(d),x[keep],source,flag,usable))
  }
  re=if(a$random_effects=='random intercept')'RI' else 'RI+RS'
  emit('main','A',a,re,'M08',a$convergence_status,TRUE)
  if(y=='cdr_cdrsb' && v%in%target){
   stopifnot(a$random_effects!=b$random_effects)
   u=fitone(TRUE,re=='RI+RS')
   valid=function(q)!q$singular && q$opt_code==0 && q$min_hessian_eigen>0 && q$projected_gradient_max<.002
   emit('main','B',u,re,'new',if(u$singular)'singular' else if(!valid(u))'check convergence' else 'OK',valid(u))
   if(!valid(u) && re=='RI+RS'){
    stopifnot(b$random_effects=='random intercept')
    w=fitone(FALSE,FALSE)
    emit('additional','A',w,'RI','new',if(valid(w))'OK' else 'check',valid(w))
    emit('additional','B',b,'RI','L13',b$convergence_status,TRUE)
   }
  }else{
   stopifnot(a$random_effects==b$random_effects)
   emit('main','B',b,re,'L13',b$convergence_status,TRUE)
  }
 }
}
ans$q=NA_real_
for(i in split(seq_len(nrow(ans)),interaction(ans$outcome,ans$comparison,ans$arm,drop=TRUE))){
 j=i[ans$usable[i]]
 if(length(j))ans$q[j]=p.adjust(ans$p_value[j],'BH',n=8)
}
write.csv(ans,'results/paired.csv',row.names=FALSE,na='')
write.csv(diag,'logs/diagnostics.csv',row.names=FALSE)
write.csv(tr,'logs/optimization.csv',row.names=FALSE)
print(sessionInfo())
