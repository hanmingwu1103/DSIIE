# Fresh matched comparisons in M2. Run after summarize.R.
z <- subset(read.csv("summary.csv"),model=="M2" & series=="signal")
stopifnot(nrow(z)==10,all(z$R==500))
z$q <- z$n/(8*z$p)
y <- z[c("n","p","q","DminusF","DminusF_half","DminusH","DminusH_half","H_avg_low","F_avg_low","D_avg_low")]
write.csv(y,"m2.csv",row.names=FALSE)
colors <- c(F="#A23C16",H="#007266",D="#003D60")
symbols <- c(F=17,H=15,D=16)
styles <- c(F=2,H=4,D=1)
xk <- c(1,1.5,2,3,5)
panel <- function(p0,top) {
  a <- y[y$p==p0,]; stopifnot(all(a$q==xk))
  left <- p0==10
  par(mar=c(if(top)1.45 else 2.8,if(left)3.65 else 2.45,if(top)1.65 else .45,.7))
  plot.new()
  yl <- if(top)c(-.022,.223) else c(-.012,.305)
  plot.window(xlim=c(.92,5.42),ylim=yl,log="x",xaxs="i",yaxs="i")
  ys <- if(top)seq(0,.20,.05) else seq(0,.30,.10)
  labs <- if(top)formatC(ys,digits=2,format="f") else paste0(round(100*ys),"%")
  abline(h=ys,lwd=.6,col="#D7DFE4")
  abline(h=0,lwd=.90,col="#8799A7")
  axis(1,xk,if(top)FALSE else as.character(xk),mgp=c(1.7,.35,0),tcl=-.20,col="#667887")
  axis(2,ys,labels=labs,las=1,mgp=c(1.7,.30,0),tcl=-.20,col="#667887",cex.axis=.92)
  title <- paste0(if(left)"(a)" else "(b)","   p = ",p0)
  if(top)mtext(title,3,line=.52,font=2,adj=0,col="#152F48",cex=.97)
  if(left)mtext(if(top)"Mean paired gain" else "Recovery below 0.5",2,line=2.34,cex=.91)
  if(!top)mtext("Observations per cell / p",1,line=1.61,cex=.92)
  for(nm in if(top)c("H","F") else c("D","H","F")){
    dx <- if(top)c(H=-.017,F=.017) else c(H=-.023,D=0,F=.023)
    i <- xk*exp(dx[nm])
    v <- if(top)a[[paste0("Dminus",nm)]] else a[[paste0(nm,"_avg_low")]]
    col <- colors[nm]
    lines(i,v,lty=styles[nm],col=col,lwd=1.28)
    if(top){
      e <- a[[paste0("Dminus",nm,"_half")]]
      for(side in c(-1,1))segments(i/1.011,v+side*e,i*1.011,v+side*e,col=col,lwd=.8)
      segments(i,v-e,i,v+e,col=col,lwd=.90)
    }
    points(i,v,pch=symbols[nm],cex=.79,col=col)
  }
  if(top && left)legend("topright",inset=c(.008,.012),bty="o",box.col=NA,bg="white",legend=c("DSIIE minus SIIE(8)","DSIIE minus SIIE(4)"),
    col=colors[c("F","H")],lty=styles[c("F","H")],pch=symbols[c("F","H")],cex=.87,lwd=1.3,y.intersp=1.14,seg.len=1.85)
  if(!top && !left)legend("topright",inset=c(.008,.012),bty="o",box.col=NA,bg="white",legend=c("SIIE(8)","SIIE(4)","DSIIE(4,2)"),
    col=colors,lty=styles,pch=symbols,cex=.87,lwd=1.3,y.intersp=1.14,seg.len=1.85)
}
cairo_pdf("m2.pdf",width=7.15,height=4.50,pointsize=9.6,family="Arial")
par(mfrow=c(2,2),fg="#46586A",col.axis="#1D3244",col.lab="#1D3244",cex=1)
for(top in c(TRUE,FALSE)) for(p in c(10,50))panel(p,top)
invisible(dev.off())

