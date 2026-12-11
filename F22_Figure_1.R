#!/usr/bin/env Rscript
# Use a private results directory or the reviewed aggregate display file.
study <- "F22"
a <- commandArgs(trailingOnly=TRUE)
if(length(a)!=2L) stop("Supply the results directory or aggregate CSV, then a new figure directory.")
dest <- a[2]
if(file.exists(dest) || !dir.create(dest,recursive=TRUE,mode="0700")) stop("Choose a new directory")
src <- function(file) read.csv(file,colClasses="character",check.names=FALSE,na.strings=NULL)
if(dir.exists(a[1])){
  loadcsv <- function(f) src(file.path(a[1],paste0(f,".csv")))
  s <- loadcsv("survey_estimates")
  # Freeze output schema so a row change cannot silently move an estimate.
  stopifnot(identical(s$measure,c("Individual named as covered","Lives in a health-insured household","Primary: household proxy minus individually named","Household proxy 0 / individual 0","Household proxy 0 / individual 1","Household proxy 1 / individual 0","Household proxy 1 / individual 1","Named among people in health-insured households","Households reporting health cover","Individuals named for life cover","Proxy gap in children","Proxy gap in adults","Child minus adult coverage gap","Coverage-attribution gap by sex male","Coverage-attribution gap by residence urban","Coverage-attribution gap by sex female","Coverage-attribution gap by residence rural","Average within-household gap, each household weighted once")))
  i <- seq_len(nrow(s))
  d <- data.frame(study=study,key=i,s[,c("measure","n","PSUs","unit","estimate","lower95","upper95","status")])
  d[d$status=="empty domain",c("n","PSUs")] <- ""
  d <- d[!i %in% c(4:7,10),]
} else d <- src(a[1])
stopifnot(all(d$study==study),!anyDuplicated(d$key))
write.csv(d,file.path(dest,paste0(study,"_Aggregate.csv")),row.names=FALSE,na="")
ink <- "#132F42"; teal <- "#006D70"; pale <- "#D7E2E6"; warm <- "#A9471F"
pdf(file.path(dest,paste0(study,"_Figure_1.pdf")),width=7.1,height=4.35,pointsize=11,useDingbats=FALSE)
par(family="Helvetica",fg=ink,col.axis=ink,col.lab=ink,xaxs="i",yaxs="i",las=1)
s <- d[match(c(11,12,14,16,15,17),d$key),]
v <- as.numeric(s$estimate); l <- as.numeric(s$lower95); h <- as.numeric(s$upper95)
stopifnot(all(is.finite(c(v,l,h))),all(l<=v & v<=h))
labels <- c("Children","Adults","Male","Female","Urban","Rural")
y <- rev(seq_along(v))
ticks <- pretty(c(0,h),n=5); end <- max(ticks)
par(mar=c(3.2,0.2,0.3,0.3))
plot.new();plot.window(xlim=c(-.69*end,1.43*end),ylim=c(.4,max(y)+.7))
abline(v=ticks,col=pale)
segments(0,y,end,y,col="#EFF3F5")
segments(l,y,h,y,col=teal,lwd=2)
segments(l,y-.09,l,y+.09,col=teal);segments(h,y-.09,h,y+.09,col=teal)
points(v,y,pch=21,bg=ink,col="white",cex=1.45)
text(-.68*end,y,labels,adj=0,cex=.91,col=ink)
text(1.40*end,y,sprintf("%.2f",v),adj=1,font=2,col=ink)
axis(1,at=ticks,tck=-.015,col=pale,cex.axis=.9)
mtext("Household attribution gap (points per 100 members)",side=1,line=2.15,cex=.92,col=ink)
invisible(dev.off())
