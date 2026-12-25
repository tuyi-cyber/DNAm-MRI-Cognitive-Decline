# Extract from the archived paired-difference check. Load the 20 generated blocks.
h <- read.csv("results/auc_paired.csv")
p <- file.path("checkpoints",sprintf("auc_paired_%04d.rds",seq(1,2000,100)))
z <- do.call(rbind,lapply(p,readRDS))
stopifnot(identical(dim(z),c(2000L,5L)),all(is.finite(z)),max(abs(z[,4]-z[,2]+z[,1]))<1e-12,
 max(abs(z[,5]-z[,3]+z[,2]))<1e-12)
ci <- function(x) unname(quantile(x,c(.025,.975),type=7))
stopifnot(max(abs(t(apply(z,2,ci))-as.matrix(h[c("lower","upper")])))<1e-12)
cat("PASS 20 archived blocks, 2000 paired draws, both historical differences and all five intervals verified.\n")
v <- z[,3]-z[,1]
stopifnot(max(abs(v-z[,4]-z[,5]))<1e-12)
out <- rbind(as.matrix(h[4:5,c("estimate","lower","upper")]),c(h$estimate[3]-h$estimate[1],ci(v)))
out <- data.frame(contrast=c("M2 - M1","M3 - M2","M3 - M1"),out,valid=nrow(z))
write.csv(out,"results/paired.csv",row.names=FALSE)
print(out,digits=10)
print(sessionInfo())
