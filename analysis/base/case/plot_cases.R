# Recreates the vector case-study figures (base R, no external fonts).
lev <- read.csv("profiles_leverage.csv")
oof <- read.csv("profiles_oof1.csv")
cel <- read.csv("profiles_cells.csv")
vars <- c(long="Longitude",dist_MRT="MRT distance",n_stores="Stores",lat="Latitude",
          house_age="House age",txn_date="Sale date",age="Age",bmi="BMI",calories="Calories",
          fat="Fat",fiber="Fibre",alcohol="Alcohol",cholesterol="Cholesterol",betadiet="Dietary \u03b2-carotene",
          retdiet="Dietary retinol")
ink <- "#172F43"; teal <- "#006C6F"; red <- "#AD4824"; mute <- "#3E5566"
grid <- "#D9E2E6"; shade <- "#F0F4F6"
axisx <- function(x,l=x) axis(1,x,labels=l,line=0,cex.axis=.90,col=grid,col.ticks=mute)
axisy <- function(y,l=y,tick=TRUE,cex=.90) axis(2,y,labels=l,tick=tick,las=1,cex.axis=cex,col=grid,col.ticks=mute)
heading <- function(x) mtext(x,side=3,at=par("usr")[1],line=.48,adj=0,font=2,col=ink,cex=.96)
caseplot <- function(id,name) {
  cairo_pdf(paste0(name,".pdf"),width=7.20,height=5.12,pointsize=10,onefile=TRUE,
      family="Arial")
  on.exit(dev.off())
  par(mfrow=c(2,2), family="Arial",cex=1,mar=c(2.9,6.60,1.65,.90),mgp=c(1.62,.38,0),
      xaxs="i",yaxs="i",las=1,tcl=-.22,fg=ink,col.axis=mute,col.lab=ink,cex.lab=.91,bty="n")
  a <- lev[lev$id==id,]
  a <- a[order(a$full),]
  j <- seq_len(nrow(a))
  plot.new(); plot.window(xlim=c(-.02,1.02),ylim=c(.4,nrow(a)+.55))
  abline(v=seq(0,1,by=.25),col=grid,lwd=.8)
  segments(a$q10,j,a$q90,j,col="#769DA1",lwd=3.3,lend="round")
  points(a$full,j,pch=21,bg=teal,col="white",lwd=.9,cex=1.16)
  axisx(seq(0,1,.25),c("0","0.25","0.50","0.75","1"))
  axisy(j,unname(vars[a$var]),FALSE,.86)
  title(xlab="Projector diagonal")
  heading("A   Predictor alignment")
  par(mar=c(2.9,4.4,1.65,1))
  b <- oof[oof$dataset==id,]
  house <- id=="RD16"; xt <- if(house) 0:4*30 else 0:5*300
  yt <- if(house) 0:3*20 else 0:5*100
  plot.new(); plot.window(xlim=c(-.016*max(xt),max(xt)*1.025),ylim=c(0,max(yt)*1.025))
  abline(v=xt,h=yt,col=grid,lwd=.8)
  abline(a=0,b=1,lty=2,col=red,lwd=1.55)
  points(b$yobs,b$yhat_primary,pch=19,col="#006C6F86",cex=.61)
  axisx(xt); axisy(yt)
  title(xlab=if(house) "Observed price (10,000 NT$/ping)" else "Observed concentration (ng/mL)")
  mtext("Predicted",2,line=2.60,las=0,cex=.91,col=ink)
  heading("B   Out-of-fold predictions")
  for(d in 1:2) {
    par(mar=c(2.7,if(d==1) 3.62 else 4.4,1.74,1))
    a <- cel[cel$id==id&cel$d==d,]
    xx <- a$h+ifelse(a$k==1,-.15,.15)
    col <- ifelse(a$k==1,teal,red)
    plot.new(); plot.window(xlim=c(.48,5.52),ylim=c(-3.84,2.36))
    rect(c(1.5,3.5),-4,c(2.5,4.5),2.5,border=NA,col=shade)
    abline(h=c(-3,-2,-1,1,2),col=grid,lwd=.74)
    abline(h=0,lty=3,col=mute,lwd=.94)
    y <- a$center
    segments(xx,y-a$radius,xx,y+a$radius,col=col,lwd=1.58)
    for(s in c(-1,1)) segments(xx-.061,y+s*a$radius,xx+.061,y+s*a$radius,col=col,lwd=1.15)
    idx <- a$k==1
    segments(xx[idx],y[idx],xx[!idx],y[!idx],col=ink,lwd=.99)
    points(xx,y,pch=ifelse(idx,21,22),bg=col,col="white",cex=1.08,lwd=.82)
    axisy(-3:2); axisx(1:5)
    title(xlab="Primary slice (low to high response)")
    mtext("Score",2,line=1.86,las=0,cex=.91,col=ink)
    heading(if(d==1) "C   First direction" else "D   Second direction")
  }
  invisible(NULL)
}
caseplot("RD16","fig_realestate")
caseplot("RD06","fig_plasma")


