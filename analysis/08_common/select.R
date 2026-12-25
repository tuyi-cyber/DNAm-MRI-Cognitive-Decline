# Use recorded fits only. nlminb warning 7 is distinct from rank deficiency.
o=commandArgs(TRUE)[1]
d=read.csv(file.path(o,"diagnostics.csv"));r=read.csv(file.path(o,"initial_screen.csv"))
for(i in which(r$source!="frozen FWF")){
 rows=subset(d,outcome==r$outcome[i] & marker==r$marker_var[i])
 rs=rows[1,]; stopifnot(grepl("time_from",rs$random_formula))
 if(!rs$singular){
  stopifnot(rs$min_hessian_eigen>0,rs$projected_gradient_max<0.002)
  u=rs;r$common_RE[i]="RS"
 }else{u=rows[2,];stopifnot(!u$singular,u$opt_code==0,r$common_RE[i]=="RI")}
 for(k in c("beta","CI_lower","CI_upper","p_value"))r[i,paste0("common_",k)]=u[[k]]
}
r$common_q=ave(r$common_p_value,r$outcome,r$domain,FUN=function(p)p.adjust(p,"BH"))
write.csv(r,file.path(dirname(o),"common_comparison.csv"),row.names=FALSE)
print(r[,c("marker","common_beta","common_q","common_RE")])
