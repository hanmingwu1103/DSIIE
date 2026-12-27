# Supplemental archive check. No candidate selection or new data seeds.
# This script extends the three M5 sensitivity samples cited in the two-index subsection.
args <- commandArgs(trailingOnly=TRUE)
cc <- normalizePath(if(length(args))args[1] else "../../../current",mustWork=TRUE)
source("engine.R")
y <- readRDS(file.path(a,"R1/candidates/records_sens.rds"))
x <- y[y$method_id=="DSIIE",]; stopifnot(nrow(x)==600,all(x$model_id=="M5"),all(x$H==4 & x$K==2 & x$alpha==.2),!anyDuplicated(x$data_seed))
h <- y[y$method_id=="SIIE",];h <- h[match(x$data_seed,h$data_seed),]
check <- function(i){
  set.seed(x$data_seed[i]);g <- gen_M5(x$n[i],x$p[i]);Q <- qr.Q(qr(g$B_true));P <- tcrossprod(Q)
  score <- function(b)c(avg=r_ave(P,b$projector),minimum=r_min(Q,b$projector))
  u <- list(D=dsiie(g$X,g$Y,2,4,2),H=siie_q(g$X,g$Y,2,4),S5=siie_q(g$X,g$Y,2,5),F=siie_q(g$X,g$Y,2,8))
  v <- unlist(lapply(u,score))
  stopifnot(max(abs(v[1:4]-c(x$r_ave[i],x$r_min[i],h$r_ave[i],h$r_min[i])))<1e-10)
  v
}
out <- t(vapply(seq_len(nrow(x)),check,numeric(8)))
z <- data.frame(x[c("design_id","data_seed","n","p")],out)
write.csv(z,"m5_sensitivity_rows.csv",row.names=FALSE)
agg <- do.call(rbind,lapply(split(z,z$design_id),function(b) do.call(rbind,lapply(c("avg","minimum"),function(metric){
  d <- b[[paste("D",metric,sep=".")]]
  do.call(rbind,lapply(c("H","S5","F"),function(method){
    v <- b[[paste(method,metric,sep=".")]]
    data.frame(n=b$n[1],p=b$p[1],R=length(d),metric=metric,method=method,D=mean(d),S=mean(v),delta=mean(d-v),half=1.96*sd(d-v)/sqrt(length(d)),wins=sum(d>v))
  }))
}))))
write.csv(agg,"m5_sensitivity_summary.csv",row.names=FALSE)
print(agg,row.names=FALSE)
