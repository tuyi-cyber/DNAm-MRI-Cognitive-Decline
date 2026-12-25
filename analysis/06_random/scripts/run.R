args=commandArgs(TRUE)
root=args[1];g=args[2];prev=args[3];out=args[4];setwd(args[5])
source('scripts/profile_lmm.R')
source('scripts/cr2_math.R')
source('scripts/package_geometry.R')
qt_ci=function(b,se,df)cbind(lower=b-qt(.975,df)*se,upper=b+qt(.975,df)*se)
frames=readRDS(file.path(root,'results/restricted/model_frames.rds'))
tab=read.csv(file.path(g,'table2_fits.csv'))
diag0=read.csv(file.path(g,'random_effect_diagnostics.csv'))
prior=subset(read.csv(file.path(prev,'logs/diagnostics.csv')),!adjusted)
orig=do.call(rbind,lapply(c("DNAm_clock","MRI_marker"),function(n)read.csv(file.path(out,paste0(n,"_LMM_results.csv")))))
stopifnot(nrow(tab)==22,all(tab$archived_numeric_match))
result=checks=newri=NULL
fields=c("beta","SE","CI_lower","CI_upper","p_value")
for(i in seq_len(nrow(tab))){
 a=tab[i,];y=a$outcome;v=a$marker;z=paste0(v,"_z")
 o=subset(orig,outcome==y & marker_var==v)
 d=frames[[paste(y,v)]];d[[y]]=d$value
 l=read.csv(file.path(root,'results/restricted',paste0('long_',y,'.csv')))
 idx=match(d$source_row,l$source_row)
 core=c('first_dti_age','female','educ','apoe4_carrier','baseline_diagnosis_dxsum','first_dti_time_from_dnam_years',paste0('baseline_',y))
 stopifnot(nrow(o)==1,all(d$RID==l$RID[idx]),!anyDuplicated(d$source_row),setequal(d$source_row,l$source_row[complete.cases(l[,c('RID','value','time_from_first_dti_years',v,core)])]),all(d$value==l$value[idx]),max(abs(d[[z]]-as.numeric(scale(l[[v]]))[idx]))<1e-9,nrow(d)==o$n_observations,length(unique(d$RID))==o$n_participants,abs(a$beta-o$beta)<1e-5)
 for(k in c(core,'time_from_first_dti_years',v))stopifnot(all(as.character(d[[k]])==as.character(l[[k]][idx])))
 d$baseline_diagnosis_dxsum=relevel(factor(d$baseline_diagnosis_dxsum),"CN")
 form=as.formula(a$model_formula);X=model.matrix(form,d)
 stopifnot(nrow(X)==nrow(d),qr(X)$rank==ncol(X))
 sameform=function(r)stopifnot(nrow(r)==1,isTRUE(all.equal(model.matrix(as.formula(r$model_formula),d),X)))
 primaryRI=o$random_effects=='random intercept'
 if(primaryRI){
  rs=subset(diag0,outcome==y & marker==v & scenario=='recorded RI / independent RS check')
  sameform(rs);ax=rs[fields];asrc='Module 02 RS'
  stat=if(rs$singular)'Singular' else 'Original singular / optimizer warning'
  stopifnot(rs$singular||rs$opt_code!=0)
  ri=a;bx=o[fields];bsrc='Table 2 RI'
 }else{
  rs=a;ax=o[fields];asrc='Table 2 RS'
  stat=if(nzchar(o$warning_flag))'Gradient warning' else o$convergence_status
  if(v%in%prior$marker){
   ri=subset(prior,marker==v);bsrc='Module 10 unadjusted RI'
  }else if(v=='first_psmd'){
   ri=subset(diag0,scenario=='eTable11 M1 RI');bsrc='Module 02 PSMD M1 RI'
   s=frames[['scanner_M1_PSMD']];s=s[match(d$source_row,s$source_row),];s[[y]]=s$value
   s$baseline_diagnosis_dxsum=relevel(factor(s$baseline_diagnosis_dxsum),'CN')
   stopifnot(all(s$RID==d$RID),all(s$value==d$value),max(abs(model.matrix(form,s)-X))<1e-9)
  }else{
   stopifnot(v%in%c('horvath2013','grimage2','skinandblood','first_bag'))
   fit=profile_lmm(d,form,a$term,FALSE)
   ri=fit$result;bsrc='New RI'
   newri=rbind(newri,data.frame(marker=v,ri))
   write.csv(fit$trace,paste0('results/RI_',v,'.csv'),row.names=FALSE)
  }
  bx=ri[fields]
 }
 sameform(ri)
 stopifnot(!ri$singular,ri$opt_code==0,ri$min_hessian_eigen>0,ri$n_participants==o$n_participants,ri$n_observations==nrow(X),rs$n_observations==nrow(X))
 m=list(X=X,y=d$value,b=split(seq_len(nrow(d)),d$RID),G=o$n_participants,p=ncol(X),Xrank=qr(X)$rank,xnames=colnames(X))
 obj=cr2_package_geometry(m,ri$intercept_variance/ri$residual_variance)
 j=match(a$term,m$xnames);tst=cr2_contrast(obj,diag(m$p)[j,,drop=FALSE])
 delta=abs(bx$beta-tst$beta);deltaSE=abs(sqrt(obj$M[j,j]*ri$residual_variance)-bx$SE)
 stopifnot(delta<1e-6,deltaSE<1e-6,tst$status=='CALCULATED')
 cx=data.frame(beta=bx$beta,SE=tst$SE,CI_lower=bx$beta-qt(.975,tst$df)*tst$SE,CI_upper=bx$beta+qt(.975,tst$df)*tst$SE,p_value=2*pt(-abs(bx$beta/tst$SE),tst$df))
 checks=rbind(checks,data.frame(y,v,source_rows_verified=TRUE,design_rank=m$Xrank,scale_verified=TRUE,primary=o$random_effects,primary_warning=o$warning_flag,rs_source=asrc,rs_refit_code=rs$opt_code,rs_refit_message=rs$opt_message,rs_singular=rs$singular,rs_min_eigen=rs$min_hessian_eigen,ri_source=bsrc,ri_code=ri$opt_code,ri_min_eigen=ri$min_hessian_eigen,beta_diff=delta,SE_diff=deltaSE,formula=a$model_formula))
 result=rbind(result,data.frame(y,domain=a$domain,v,n=m$G,visits=nrow(X),method=c('A','B','CR2'),rbind(ax,bx,cx),df=c(rs$df,ri$df,tst$df),status=c(stat,'converged','RID CR2'),source=c(asrc,bsrc,'CR2 on B'),original=c(!primaryRI,primaryRI,FALSE)))
}
result$q=NA_real_
for(ix in split(seq_len(nrow(result)),interaction(result$y,result$domain,result$method,drop=TRUE))){
 stopifnot(length(ix)==if(result$domain[ix[1]]=='DNAm clock')8 else 3)
 ok=ix[result$status[ix]%in%c('converged','RID CR2')]
 if(length(ok))result$q[ok]=p.adjust(result$p_value[ok],'BH',n=length(ix))
}
stopifnot(nrow(result)==66,nrow(newri)==4)
write.csv(result,'results/estimates.csv',row.names=FALSE,na='')
write.csv(checks,'results/checks.csv',row.names=FALSE)
write.csv(newri,'results/newRI.csv',row.names=FALSE)
print(table(result$source));print(max(checks$beta_diff));print(max(checks$SE_diff));print(sessionInfo())
