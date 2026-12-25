root=Sys.getenv("BASE")
b=read.csv(file.path(root,"baseline232.csv"))
stopifnot(nrow(b)==232,!anyDuplicated(b$RID))
vars=c("ADSL","STUDYSUM","ADVERSE","RECADV","NPSTATUS","NEUROPATH","REGISTRY")
files=paste0('ADNIMERGE2/data/',vars,'.rda')
stopifnot(file.exists(Sys.getenv("Z")),all(files%in%untar(Sys.getenv("Z"),list=TRUE)))
untar(Sys.getenv("Z"),files=files,exdir=tempdir())
for(i in seq_along(files)){
 e=new.env(parent=emptyenv())
 stopifnot(identical(load(file.path(tempdir(),files[i]),envir=e),vars[i]))
 v=as.data.frame(get(vars[i],envir=e,inherits=FALSE)); if(i==1)v$RID=as.integer(v$SUBJID); assign(vars[i],v[v$RID%in%b$RID,])
}
