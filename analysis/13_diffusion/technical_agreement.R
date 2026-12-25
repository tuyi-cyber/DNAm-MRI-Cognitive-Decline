args <- commandArgs(TRUE)
dest <- args[1]
fig <- args[2]
d <- read.csv(file("stdin"), stringsAsFactors=FALSE)
stopifnot(nrow(d)==189,!anyDuplicated(d$uid),all(is.finite(d$single)),all(is.finite(d$multi)))
d$delta <- d$multi - d$single
d$average <- (d$single+d$multi)/2
date_missing <- is.na(d$date) | d$date==""
d <- d[order(d$person,date_missing,d$date,d$uid,na.last=TRUE),]
a <- d[!duplicated(d$person),]
stopifnot(nrow(a)==163L)
per <- table(d$person)
per_date <- table(d$person[date_missing[order(d$person,date_missing,d$date,d$uid,na.last=TRUE)]])
icc <- function(a,b) {
  arr <- cbind(a,b)
  n <- nrow(arr)
  nr <- rowMeans(arr); nc <- colMeans(arr); mu <- mean(arr)
  MSC <- n*sum((nc-mu)^2)
  MSR <- 2*sum((nr-mu)^2)/(n-1)
  residual <- sweep(sweep(arr,1,nr),2,nc)+mu
  MSE <- sum(residual^2)/(n-1)
  (MSR-MSE)/(MSR+MSE+2*(MSC-MSE)/n)
}
ccc <- function(a,b) {
  2*mean((a-mean(a))*(b-mean(b)))/
      (mean((a-mean(a))^2)+mean((b-mean(b))^2)+(mean(a)-mean(b))^2)
}
n <- nrow(a)
sd_delta <- sd(a$delta)
bias <- mean(a$delta)
mi <- bias-1.96*sd_delta
ma <- bias+1.96*sd_delta
loa_err <- sd_delta*sqrt(1/n+1.96^2/(2*(n-1)))
crit <- qt(.975,n-1)
rr <- cor.test(a$single,a$multi,method="pearson")
tt <- t.test(a$delta)
set.seed(20261202)
boot <- replicate(2000,{
  i <- sample.int(n,n,replace=TRUE)
  c(icc(a$single[i],a$multi[i]),ccc(a$single[i],a$multi[i]))
})
balanced_diff <- unname(tapply(d$delta,d$person,mean))
balanced_boot <- replicate(2000,mean(sample(balanced_diff,replace=TRUE)))
table <- data.frame(metric=c("Scans","Unique participants","Participants with repeat scans","Max scans per participant",
       "Earliest eligible scans used","Known acquisition date","b0/b1000 mean","b0/b1000 SD","Multi-shell mean","Multi-shell SD",
       "Pearson r","Spearman rho","Paired difference mean (multi minus b0/b1000)","Paired difference SD",
       "Bland–Altman lower limit","Bland–Altman upper limit","ICC(A,1)","Lin CCC",
       "Participant-balanced all-scan difference"),
       estimate=c(nrow(d),length(per),sum(per>1),max(per),n,sum(!is.na(a$date)&a$date!=""),
         mean(a$single),sd(a$single),mean(a$multi),sd(a$multi),unname(rr$estimate),
         cor(a$single,a$multi,method="spearman"),bias,sd_delta,mi,ma,
         icc(a$single,a$multi),ccc(a$single,a$multi),mean(balanced_diff)),
       lower=c(rep(NA,10),rr$conf.int[1],NA,tt$conf.int[1],NA,
                mi-crit*loa_err,ma-crit*loa_err,quantile(boot[1,],.025),
                quantile(boot[2,],.025),quantile(balanced_boot,.025)),
       upper=c(rep(NA,10),rr$conf.int[2],NA,tt$conf.int[2],NA,
                mi+crit*loa_err,ma+crit*loa_err,quantile(boot[1,],.975),
                quantile(boot[2,],.975),quantile(balanced_boot,.975)))
write.csv(table,file.path(dest,"agreement.csv"),row.names=FALSE,na="")
repeats <- as.data.frame(table(as.integer(per)));names(repeats)<-c("Scans per participant","N participants")
write.csv(repeats,file.path(dest,"repeat_coverage.csv"),row.names=FALSE)
dt <- function() {
  par(mfrow=c(1,2),mar=c(4.2,4.55,1.6,.9),mgp=c(2.9,.75,0),las=1,bty="l",
      fg="#000000",col.axis="#000000",col.lab="#000000",bg="#FFFFFF",cex=1)
  lim <- range(c(a$single,a$multi))
  plot(a$single,a$multi,xlim=lim,ylim=lim,asp=1,pch=16,col="#527FA5",
       cex=.7,xlab="b0/b1000 workflow FWF",ylab="Multi-shell workflow FWF")
  abline(0,1,col="#A1A1A1",lty=2,lwd=.8)
  mtext("A",side=3,line=.31,adj=0,font=2,cex=11/9)
  plot(a$average,a$delta,pch=16,col="#0F5968",cex=.7,xlab="Mean of the two workflow FWF values",
       ylab="Difference (multi-shell minus b0/b1000)",ylim=range(a$delta,mi,ma,0))
  abline(h=0,col="#A1A1A1",lty=3,lwd=.75)
  abline(h=bias,col="#0F5968",lwd=1.05)
  abline(h=c(mi,ma),col="#424242",lty=2,lwd=.85)
  mtext("B",side=3,line=.31,adj=0,font=2,cex=11/9)
}
name <- file.path(fig,"Phase06C_FWF_two_workflows")
w <- 165.1/25.4
h <- 85/25.4
svg(paste0(name,".svg"),width=w,height=h,pointsize=9,family="Arial",bg="white");dt();dev.off()
cairo_pdf(paste0(name,".pdf"),width=w,height=h,pointsize=9,family="Arial",bg="white");dt();dev.off()
png(paste0(name,".png"),width=w,height=h,units="in",res=600,pointsize=9,type="cairo",family="Arial",bg="white");dt();dev.off()
tiff(paste0(name,"_600dpi.tiff"),width=w,height=h,units="in",res=600,pointsize=9,type="cairo",family="Arial",bg="white",compression="lzw");dt();dev.off()
print(table)
print(sessionInfo())
