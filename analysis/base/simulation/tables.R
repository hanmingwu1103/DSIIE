# Run after summarize.R or source in a clean R session from this folder.
x <- read.csv("replications.csv")
cells <- split(x,factor(x$id,levels=unique(x$id)))
signal <- cells[vapply(cells,function(z)z$series[1]=="signal",logical(1))]
control <- cells[vapply(cells,function(z)z$series[1]=="control",logical(1))]
arch <- cells[vapply(cells,function(z)z$series[1]=="archive",logical(1))]
fmt <- function(v,j=3) sprintf("%.*f",j,ifelse(abs(v)<.5*10^(-j),0,v))
dec <- function(v,j=3)sub("^(-?)0\\.","\\1.",fmt(v,j))
math <- function(z)paste0("$",z,"$")
f <- function(y,j=3)math(dec(mean(y),j))
pm <- function(y,j=3)math(paste0(dec(mean(y),j),"\\pm",dec(1.96*sd(y)/sqrt(length(y)),j)))
tag <- function(z) {
  if(z$model[1]=="M1")return(paste0("M1 (",dec(z$alpha[1],2),")"))
  if(z$model[1]=="M2")return(sprintf("M2 (%d, %d)",z$n[1],z$p[1]))
  z$model[1]
}
row <- function(...) paste0(paste(c(...),collapse=" & ")," \\\\")
write_tab <- function(name,fmt,title,rows,cuts=integer(),sep=3.5) {
  b <- c("{\\centering\\footnotesize",sprintf("\\setlength{\\tabcolsep}{%.1fpt}",sep),
         paste0("\\begin{tabular}{@{}",fmt,"@{}}"),"\\toprule",title,"\\midrule")
  for(i in seq_along(rows)){
    b <- c(b,rows[[i]])
    if(i%in%cuts)b<-c(b,"\\addlinespace[3pt]")
  }
  writeLines(c(b,"\\bottomrule","\\end{tabular}\\par}"),paste0(name,".tex"))
}
fresh <- lapply(signal,function(z)with(z,row(tag(z),f(H_avg),f(F_avg),f(D_avg),
     pm(D_avg-F_avg,4),sum(D_avg>F_avg),pm(D_avg-H_avg,4),sum(D_avg>H_avg))))
write_tab("fresh","lrrrrrrr",row("Design","$H$","$HK$","DSIIE","$\\Delta_{HK}$","Wins","$\\Delta_H$","Wins"),fresh,c(2,7,12))
mech <- lapply(signal,function(z)with(z,row(tag(z),pm(A_avg-F_avg,4),pm(B_avg-A_avg,4),pm(D_avg-B_avg,4),f(V_avg,4),pm(V_avg-D_avg,4))))
write_tab("mechanism","lrrrrr",row("Design","$K_1-K_0$","$K_2-K_1$","$K_3-K_2$","Cov.","Cov. minus DSIIE"),mech,c(2,7,12),4)
spread <- lapply(signal,function(z)with(z,{
  v <- D_avg-F_avg; u <- D_avg-H_avg
  row(tag(z),math(dec(quantile(v,c(.1,.5,.9)),4)),f(median(u),4),sum(H_avg<.5),sum(F_avg<.5),sum(D_avg<.5))
}))
write_tab("spread","lrrrrrrr",row("Design","$q_{.10}$","$q_{.50}$","$q_{.90}$","Median vs. $H$","$H$","$HK$","DSIIE"),spread,c(2,7,12),4)
ax <- lapply(signal[c("M4","M5","M6")],function(z)with(z,row(tag(z),f(H_minimum),f(F_minimum),f(D_minimum),pm(D_minimum-F_minimum,4),pm(D_minimum-H_minimum,4),f(D_axis1),f(D_axis2))))
write_tab("axes","lrrrrrrr",row("Model","$H$","$HK$","DSIIE","$\\Delta_{HK}$","$\\Delta_H$","Axis 1","Axis 2"),ax)
diag <- lapply(signal[3:12],function(z)with(z,row(tag(z),f(H_off),f(F_off),f(D_off),f(H_pre),f(F_pre),f(D_pre),f(H_post),f(F_post),f(D_post))))
write_tab("angles","lrrrrrrrrr",c(row("","\\multicolumn{3}{c}{Cross-block / gap}","\\multicolumn{3}{c}{Before back-transform}","\\multicolumn{3}{c}{After back-transform}"),
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",row("Design",rep(c("$H$","$HK$","DSIIE"),3))),diag,5,4)
ct <- list()
for(z in control){
  if(z$c[1]==0 && z$clean[1]==2)next
  ct[[length(ct)+1]] <- with(z,row(dec(c[1],2),if(c[1]==0)"All" else clean[1],if(signal[1])"Signal" else "Null",
         pm(SIME_avg),pm(H_avg),pm(F_avg),pm(D_avg),pm(V_avg)))
}
for(z in control){
  if(z$clean[1]==1)next
  ct[[length(ct)+1]] <- with(z,row(dec(c[1],2),if(c[1]==0)"All" else clean[1],if(signal[1])"Signal" else "Null",
         pm(SIME_plane),pm(H_plane),pm(F_plane),pm(D_plane),pm(V_plane)))
}
ct[[1]] <- c(row("\\multicolumn{8}{l}{\\textit{Alignment with the first rotated axis}}"),ct[[1]])
ct[[11]] <- c(row("\\multicolumn{8}{l}{\\textit{Projection length on the first two rotated axes}}"),ct[[11]])
write_tab("contamination","rclrrrrr",row("$c$","Clean","Response","SIME","$H$","$HK$","DSIIE","Cov."),ct,c(2,6,10,12),3.3)
o <- order(sapply(arch,function(z)match(sub("_.*","",z$id[1]),c("SIM-PRIMARY","SIM-RANK","SIM-P50","SIM-C","M5C1","SIM-N","SIM-H","SIM-K","SIM-A"))),
  sapply(arch,function(z)z$n[1]))
allold <- lapply(arch[o],function(z)with(z,{
  id0 <- sub("_.*","",id[1]); suffix <- switch(id0,
    "SIM-A"=paste0("$\\alpha=",dec(alpha[1],2),"$"),
    "SIM-N"=sprintf("$n=%d$",n[1]),
    "SIM-H"=sprintf("$H=%d$",H[1]),
    "SIM-K"=sprintf("$K=%d$",K[1]),
    "SIM-C"=paste0("$c=",dec(c[1],2),"$"),
    "SIM-PRIMARY"="primary",
    "M5C1"="C1",
    sprintf("$(%d,%d)$",n[1],p[1]))
  row(paste(model[1],suffix),nrow(z),f(H_avg),f(F_avg),f(D_avg),pm(D_avg-F_avg,4),sum(D_avg>F_avg),pm(D_avg-H_avg,4))
}))
write_tab("legacy","lrrrrrrr",row("Design","$R$","$H$","$HK$","DSIIE","$\\Delta_{HK}$","Wins","$\\Delta_H$"),allold,c(6,10,14,18,22,26),3.5)
comparators <- lapply(signal,function(z)with(z,row(tag(z),f(SIR_avg),f(SAVE_avg),f(DR_avg),f(SIME_avg),f(H_avg),f(F_avg),f(D_avg))))
write_tab("comparators","lrrrrrrr",row("Design","SIR","SAVE","DR","SIME","$H$","$HK$","DSIIE"),comparators,c(2,7,12),5)

