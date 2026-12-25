source("clinical.R")
source("age_models.R")
out=run_age()
stopifnot(nrow(out)==20,all(is.finite(out$p_value)))
out$q_MRI=NA_real_
for(y in ys)for(test in c("linear","quadratic")){
 k=which(out$outcome==y & out$scenario==test)
 stopifnot(length(k)==3)
 out$q_MRI[k]=p.adjust(out$p_value[k],"BH")
}
write.csv(out,file.path(outdir,"all_models.csv"),row.names=FALSE)
write.csv(subset(out,marker=="first_bag"),file.path(outdir,"BAG.csv"),row.names=FALSE)
print(sessionInfo())
