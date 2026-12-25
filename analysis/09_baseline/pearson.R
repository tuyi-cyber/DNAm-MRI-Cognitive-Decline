# Input: 02_frames/results/restricted/{baseline232,baseline_11_complete_RIDs,archived_inputs/anchor}.csv
# Output: 11×11 unadjusted Pearson r only. No outcome or visit filter.
a=commandArgs(TRUE);src=file.path(a[1],"results","restricted")
rd=function(f)read.csv(file.path(src,paste0(f,".csv")),check.names=FALSE)
d=rd('baseline232');ids=rd("baseline_11_complete_RIDs")$RID;ref=rd('archived_inputs/anchor')
cols=c("horvath2013","hannum","dnamphenoage","grimage","grimage2","dunedinpace","skinandblood","pcbrainage","first_bag","first_fwf_single_shell_b1000","first_psmd")
labels=c('Horvath','Hannum','PhenoAge','GrimAge','GrimAge2','DunedinPACE','Skin&Blood','PCBrainAge','BAG','FWF','PSMD')
d1=d[complete.cases(d[cols]),]
stopifnot(nrow(d)==232,!anyDuplicated(d$RID),nrow(d1)==211,length(ids)==211,setequal(d1$RID,ids),!anyDuplicated(ref$RID))
z=ref[complete.cases(ref[cols]),];stopifnot(setequal(z$RID,ids))
for(k in cols)stopifnot(max(abs(d1[[k]]-z[[k]][match(d1$RID,z$RID)]))<1e-10)
M=cor(d1[cols],method="pearson",use="all.obs");dimnames(M)=list(labels,labels)
h=read.csv(file.path(a[1],"results","correlation_input_reconstruction.csv"))
stopifnot(max(abs(M-t(M)))<1e-14,all(diag(M)==1),max(abs(c(M[9,10],M[9,11],M[10,11])-as.numeric(h[h$n==211,3:5])))<1e-12)
write.csv(M,file.path(a[2],"Figure_3_Pearson_n211.csv"))
print(round(M,3))
