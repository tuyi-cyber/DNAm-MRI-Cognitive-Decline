source("code/profile_lmm.R")
root=Sys.getenv("BASE"); M=Sys.getenv('PRIMARY')
m=read.csv(file.path(M,'DNAm_clock_LMM_results.csv'))
frames=readRDS(file.path(root,'model_frames.rds'))
vars=unique(m$marker_var)
ys=c('cdr_cdrsb','cog_ADNI_MEM','cog_ADNI_EF')
stopifnot(length(vars)==8)
cells=c('CD8T','CD4T','NK','Bcell','Mono')
stopifnot(commandArgs(TRUE)[1]%in%c("base","adjusted"))
dir.create("cells",showWarnings=FALSE)
baseline=commandArgs(TRUE)[1]=='base'
if(!baseline)cell=read.csv('cells/master.csv')
if(!baseline){
 stopifnot(all(c("RID","DateDrawn","include","strict",cells,vars)%in%names(cell)),!anyNA(cell$RID),!anyDuplicated(cell$RID),
 all(cell$include%in%0:1),all(cell$strict%in%0:1),all(cell$strict<=cell$include))
 v=unlist(cell[cell$include==1,cells])
 stopifnot(all(is.finite(v)),all(v>=0 & v<=1))
}
if(!baseline)baseout=readRDS("cells/base.rds")
if(!baseline)baseout$q=NULL
tab=trace=listed=NULL
for(y in ys) for(v in vars){
 orig=subset(m,outcome==y & marker_var==v)
 stopifnot(nrow(orig)==1)
 z=paste0(v,'_z')
 d=frames[[paste(y,v)]]
 if(is.null(d)){
  d=read.csv(file.path(root,paste0("long_",y,".csv")))
  d[[z]]=as.numeric(scale(d[[v]]))
 }
 d[[y]]=d$value
 d$baseline_diagnosis_dxsum=relevel(factor(d$baseline_diagnosis_dxsum),'CN')
 f=reformulate(c(paste('time_from_first_dti_years *',z),'first_dti_age','female','educ','apoe4_carrier','baseline_diagnosis_dxsum','first_dti_time_from_dnam_years',paste0('baseline_',y)),y)
 stopifnot(nrow(d)==orig$n_observations,length(unique(d$RID))==orig$n_participants,max(abs(scale(d[[v]])-d[[z]]))<1e-8)
 if(!baseline){
 ix=match(d$RID,cell$RID)
 stopifnot(!anyNA(ix),all(as.Date(d$dnam_date)==as.Date(cell$DateDrawn[ix])),max(abs(d[[v]]-cell[[v]][ix]))<1e-7)
 d[cells]=cell[ix,cells]*10
 d$keep=cell$include[ix]==1
 d$strict=cell$strict[ix]==1
 }
 slope=orig$random_effects!='random intercept'
 fit=function(df,adj,rs,analysis){
 form=if(adj)update(f,.~.+CD8T+CD4T+NK+Bcell+Mono) else f
 X=model.matrix(form,df)
 stopifnot(nrow(X)==nrow(df),qr(X)$rank==ncol(X))
 C=cor(X[,-1]);V=diag(solve(C))
 a=profile_lmm(df,form,paste0("time_from_first_dti_years:",z),rs)
 u=a$result
 valid=!u$singular && u$opt_code==0 && u$min_hessian_eigen>0 && u$projected_gradient_max<.002 && is.finite(u$p_value)
 rec=data.frame(y,v,analysis,adj,rs,valid,rank=ncol(X),condition=kappa(scale(X[,-1]),exact=TRUE),maxVIF=max(V),cellVIF=if(adj)max(V[cells]) else NA,termVIF=V[u$term],u,orig_beta=orig$beta,orig_SE=orig$SE,orig_p=orig$p_value,orig_q=orig$q_value,orig_status=orig$convergence_status,orig_warning=orig$warning_flag)
 tab<<-rbind(tab,rec);trace<<-rbind(trace,data.frame(y,v,analysis,adj,rs,a$trace))
 valid
 }
 if(baseline){fit(d,FALSE,slope,'full');next}
 for(g in c('keep',if(any(d$keep!=d$strict))'strict')){
 df=d[d[[g]],]
 listed=rbind(listed,data.frame(y,v,g,df[c('RID','source_row','cog_date','time_from_first_dti_years')]))
 if(nrow(df)==nrow(d)){
 a=baseout[baseout$y==y & baseout$v==v,]; a$analysis=g;tab=rbind(tab,a);a=a$valid
 }else a=fit(df,FALSE,slope,g)
 b=fit(df,TRUE,slope,g)
 if((!a||!b)&&slope){fit(df,FALSE,FALSE,paste0(g,'_RI'));fit(df,TRUE,FALSE,paste0(g,'_RI'))}
 }
}
tab$q=NA_real_
for(k in split(seq_len(nrow(tab)),interaction(tab$y,tab$analysis,tab$adj))){
 j=k[tab$valid[k]]
 if(length(j))tab$q[j]=p.adjust(tab$p_value[j],'BH',n=8)
}
if(baseline){
 print(tab[,c('y','v','valid','beta','orig_beta','p_value','orig_p')])
 saveRDS(tab,'cells/base.rds')
}else write.csv(listed,'cells/paired_visits.csv',row.names=FALSE)
prefix=if(baseline)'base' else 'fitted'
write.csv(tab,paste0('cells/',prefix,'.csv'),row.names=FALSE)
write.csv(trace,paste0('logs/',prefix,'-trace.csv'),row.names=FALSE)
