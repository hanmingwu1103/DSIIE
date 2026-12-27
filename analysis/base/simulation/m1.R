# Draw the sample-size comparison. Rscript --vanilla m1.R [release folder]
args <- commandArgs(trailingOnly=TRUE)
cc <- normalizePath(if(length(args))args[1] else "../../../current",mustWork=TRUE)
files <- list.files(file.path(cc,"integration_work/author_revision/simulation/results_v8"),pattern="^cell_SIM-N.*rds$",full.names=TRUE)
old <- do.call(rbind,lapply(files,readRDS))
new <- subset(read.csv("replications.csv"),grepl("^SIM-N",id))
stopifnot(nrow(old)==6400,nrow(new)==800,all(table(new$n)==200))
means <- function(y)c(mean=mean(y),half=1.96*sd(y)/sqrt(length(y)))
xx <- sort(unique(new$n))
tab <- do.call(rbind,lapply(xx,function(nn){
 z <- subset(new,n==nn); q <- subset(old,n==nn)
 base <- do.call(rbind,lapply(split(q$r_ave,q$method_id),means))
 stopifnot(abs(mean(z$D_avg)-base["DSIIE",1])<1e-9)
 base <- rbind(base,Fine=means(z$F_avg))
 data.frame(n=nn,method=rownames(base),base,row.names=NULL)
}))
write.csv(tab,"m1.csv",row.names=FALSE)
palette0 <- c(DSIIE="#003D60",Fine="#A23C16",SIIE="#007266",SIR="#6F4C9B",SAVE="#526D36",DR="#0084A6",pHd="#BA5065",SIME="#B77300",csMAVE="#4A4E55")
sy <- c(DSIIE=16,Fine=17,SIIE=15,SIR=2,SAVE=5,DR=0,pHd=4,SIME=1,csMAVE=6)
sty <- c(DSIIE=1,Fine=2,SIIE=4,SIR=3,SAVE=5,DR=4,pHd=2,SIME=1,csMAVE=6)
labs <- c(DSIIE="DSIIE(4,2)",Fine="SIIE(8)",SIIE="SIIE(4)",SIR="SIR",SAVE="SAVE",DR="DR",pHd="pHd",SIME="SIME",csMAVE="csMAVE")
plotpanel <- function(nms,title0,first) {
  par(mar=c(5.55,if(first)3.5 else 1.8,1.7,.65))
  plot.new();plot.window(xlim=c(.7,4.3),ylim=c(.10,1.022),xaxs="i",yaxs="i")
  ys <- seq(.2,1,.2)
  abline(h=ys,lwd=.6,col="#D7DFE4")
  axis(1,1:4,xx,mgp=c(1.7,.35,0),tcl=-.20,col="#667887")
  axis(2,ys,las=1,mgp=c(1.7,.27,0),tcl=-.20,col="#667887",cex.axis=.93)
  if(first)mtext("Mean recovery",2,line=2.1)
  mtext("Sample size",1,line=1.5)
  mtext(title0,3,line=.50,font=2,adj=0,col="#152F48",cex=.91)
  dx <- setNames(seq(-.115,.115,length.out=length(nms)),nms)
  for(nm in rev(nms)) {
    b <- tab[tab$method==nm,]; i <- 1:4+dx[nm]
    col <- palette0[nm]; bold <- nm=="DSIIE"
    lines(i,b$mean,lty=sty[nm],col=col,lwd=if(bold)1.6 else 1.05)
    for(side in c(-1,1))segments(i-.025,b$mean+side*b$half,i+.025,b$mean+side*b$half,col=col,lwd=.75)
    segments(i,b$mean-b$half,i,b$mean+b$half,col=col,lwd=.85)
    points(i,b$mean,pch=sy[nm],cex=if(bold).83 else .68,col=col)
  }
  legend(2.5,-.084,xjust=.5,yjust=.5,xpd=NA,legend=unname(labs[nms]),col=unname(palette0[nms]),
         lty=unname(sty[nms]),pch=unname(sy[nms]),lwd=1.05,bty="n",cex=.88,seg.len=1.55,
         ncol=if(first)3 else 4,x.intersp=.45,y.intersp=1.1)
}
cairo_pdf("m1.pdf",width=7.15,height=3.83,pointsize=9.6,family="Arial")
par(mfrow=c(1,2),fg="#46586A",col.axis="#1D3244",col.lab="#1D3244")
plotpanel(c("DSIIE","Fine","SIIE"),"(a)  Interval methods",TRUE)
plotpanel(c("DSIIE","SIR","SIME","SAVE","DR","pHd","csMAVE"),"(b)  Other estimators",FALSE)
invisible(dev.off())

