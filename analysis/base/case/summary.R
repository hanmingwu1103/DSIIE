source("common.R")
ids <- c("Mussels","RD16","RD06","RD14")
allpred <- list.files("oof",pattern="^[A-Za-z0-9]+_[0-9]+[.]csv$",full.names=TRUE)
stopifnot(length(allpred)==40L)
x <- do.call(rbind,lapply(allpred,read.csv))
stopifnot(!anyDuplicated(x[c("id","method","r","variant","row_id")]),all(is.finite(x$yp+x$yw)))
# Check every held-out prediction for both archived interval methods, both grids.
check <- list()
for(id in ids) {
  f <- baseline(id)
  b <- f[f$method%in%c("SIIE","DSIIE"),]
  g <- x[x$id==id&x$variant==0&x$method%in%c("SIIE","DSIIE"),]
  b <- b[order(b$method,b$repeat_,b$row_id),]
  g <- g[order(g$method,g$r,g$row_id),]
  stopifnot(nrow(b)==nrow(g),all(b$row_id==g$row_id),all(b$method==g$method),all(b$fold==g$k),all(b$repeat_==g$r))
  check[[id]] <- data.frame(id=id,nrow=nrow(g),maxabs_primary=max(abs(g$yp-b$yhat_primary)),
             maxabs_wide=max(abs(g$yw-b$yhat_wide)),tune_changes=sum(g$gp!=b$gamma_mult_primary|
              g$gw!=b$gamma_mult_wide|g$lp!=b$lambda_primary|g$lw!=b$lambda_wide))
}
check <- do.call(rbind,check)
print(check)
tofile(check,"baseline_check")
stopifnot(all(check$maxabs_primary<1e-6),all(check$maxabs_wide<1e-6),all(check$tune_changes==0L))
scores <- do.call(rbind,lapply(split(x,x[c("id","method","r","variant")],drop=TRUE),function(z) {
  stopifnot(all(sort(z$row_id)==seq_along(APPS[[z$id[1]]]$load()$y)),length(unique(z$k))==10L)
  den <- sum((z$yobs-mean(z$yobs))^2)
  data.frame(z[1,c("id","method","r","variant")],primary=sqrt(sum((z$yobs-z$yp)^2)/den),wide=sqrt(sum((z$yobs-z$yw)^2)/den))
}))
scores <- scores[order(scores$id,scores$method,scores$variant,scores$r),]
stopifnot(nrow(scores)==450)
tofile(scores,"sensitivity_reps")
s <- do.call(rbind,lapply(split(scores,scores[c("id","method","variant")],drop=TRUE),function(z) {
  stopifnot(nrow(z)==10L)
  b <- scores[scores$id==z$id[1L]&scores$method==z$method[1L]&scores$variant==0,]
  stopifnot(all(z$r==b$r))
  data.frame(z[1,c("id","method","variant")],primary=mean(z$primary),sd_pri=sd(z$primary),
    wide=mean(z$wide),sd_wide=sd(z$wide),change_pri=mean(z$primary-b$primary),
    change_wide=mean(z$wide-b$wide),max_rep_pri=max(abs(z$primary-b$primary)),max_rep_wide=max(abs(z$wide-b$wide)))
}))
s <- s[order(s$id,s$method,s$variant),]
ff <- x[!duplicated(x[c("id","r","k","method","variant")]),]
ff <- ff[order(ff$id,ff$method,ff$variant,ff$r,ff$k),]
ss <- do.call(rbind,lapply(split(ff,ff[c("id","method","variant")],drop=TRUE),function(z) {
  b <- ff[ff$id==z$id[1L]&ff$method==z$method[1L]&ff$variant==0,]
  stopifnot(nrow(z)==100,all(z$r==b$r),all(z$k==b$k))
  data.frame(z[1,c("id","method","variant")],min_gap=min(z$min_gap),max_std_proj=max(z$proj_change),
    changed_std_proj=sum(z$proj_change>1e-8),changed_primary=sum(z$gp!=b$gp|z$lp!=b$lp),
    changed_wide=sum(z$gw!=b$gw|z$lw!=b$lw))
}))
s <- merge(s,ss)
print(s[,c("id","method","variant","primary","wide","max_std_proj","changed_primary","changed_wide")],row.names=FALSE,digits=6)
tofile(s,"sensitivity_summary")
tofile(ff[,setdiff(names(ff),c("row_id","yobs","yp","yw"))],"sensitivity_folds")
# Cross-check diagnostic flags against the separate full nested audit.
audit <- file.path("..","empirical","audit_all.csv")
if(file.exists(audit)) {
  v <- read.csv(audit)
  # The final empirical export uses explicit training-fold field names.
  if ("outer_fold" %in% names(v)) v$k <- v$outer_fold
  if ("inner_fold" %in% names(v)) v$j <- v$inner_fold
  stopifnot(all(c("r","k","j","tiedCells") %in% names(v)))
  v <- v[v$id=="RD14"&v$K==1,]
  z <- subset(ff,id=="RD14"&method=="SIIE"&variant==0)
  q <- merge(z,aggregate(tiedCells~r+k,v,sum))
  stopifnot(nrow(q)==100,all(q$tiedCells==q$outer_ties+q$inner_ties))
  cat("Yacht H folds flagged:",sum(v$j==0&v$tiedCells>0),"outer and",
      sum(v$j!=0&v$tiedCells>0),"inner.\n")
}
cat(nrow(x),"OOF rows;",nrow(ff),"fold fits;",nrow(s),"scenarios.\n")

