# Reconstruct paired OOF comparisons and archive agreement from individual predictions.
input_dir <- Sys.getenv("DSIIE_ROOT",Sys.getenv("DSIIE_CURRENT",""))
if(!nzchar(input_dir)){
 input_dir <- "../../../current"
}
root <- normalizePath(input_dir,mustWork=TRUE)
a <- file.path(root,"integration_work/author_revision/realdata")
baselines <- read.csv(file.path(a,"nrmse_summary_v8.csv"))
diag <- read.csv("cell_diagnostics.csv")
ids <- c("RD01","RD02","RD06","RD07","RD08","RD09","RD10","RD11","RD13","RD14",
         "RD15","RD16","RD17","RD19","RD20","Mussels","Hitters","College")
ints <- c("DSIIE","SIIE","SIIE2")
slice <- c("SIR","SAVE","DR","SIME")
main <- c("SIR","SAVE","pHd","DR","SIME","csMAVE","SIIE","SIIE2","DSIIE")
grid <- c("primary","wide")
means <- paired <- per <- tuning <- stable <- contrasts <- scorechecks <- list()
key <- function(x)paste(x$method,x$repeat_,x$row_id,sep=".")
compute <- function(dat,m,g,reps,n){
 z <- dat[dat$method==m,]
 stopifnot(nrow(z)==n*reps,!anyDuplicated(key(z)))
 vapply(seq_len(reps),function(i){
  q <- z[z$repeat_==i,]; q <- q[order(q$row_id),]
  stopifnot(nrow(q)==n,all(q$row_id==seq_len(n)),all(1:10%in%q$fold))
  if(any(q$fit_status!="ok"))return(NA_real_)
  yh <- q[[paste0("yhat_",g)]]
  stopifnot(all(is.finite(yh)))
  sqrt(sum((q$yobs-yh)^2)/sum((q$yobs-mean(q$yobs))^2))
 },numeric(1))
}
for(id in ids) {
 arch <- read.csv(file.path(a,"results_v8",paste0("oof_",id,".csv")),colClasses=c(H_inner="character"))
 cc <- c("dataset","method","repeat_","fold","row_id","yobs","yhat_primary","yhat_wide",
           "gamma_mult_primary","lambda_primary","gamma_mult_wide","lambda_wide","H_outer","H_inner","fit_status")
 arch <- arch[,cc]
 est <- arch[arch$method=="DSIIE",]
 reps <- max(est$repeat_); n <- max(est$row_id)
 ex <- id%in%c("Mussels","RD09")
 files <- list.files("result",paste0("^",id,"_[0-9]+_(core|extra)_oof.csv$"),full.names=TRUE)
 stopifnot(length(files)==reps*(1+ex))
 fresh <- do.call(rbind,lapply(files,read.csv,colClasses=c(H_inner="character")))
 fresh$fit_status <- "ok"; fresh <- fresh[,cc]
 mm <- c(ints,if(ex)c(slice,paste0(slice,"_H")))
 stopifnot(all(fresh$dataset==id),!anyDuplicated(key(fresh)),
           setequal(unique(fresh$method),mm), nrow(fresh)==n*reps*length(mm))
 mapped <- fresh; mapped$method <- "DSIIE"
 ref <- est[match(key(mapped),key(est)),]
 stopifnot(all(fresh$fold==ref$fold),max(abs(fresh$yobs-ref$yobs))<1e-7,
           all(fresh$H_outer==ref$H_outer),all(gsub(";","",fresh$H_inner)==gsub(";","",ref$H_inner)))
 applyto <- intersect(unique(arch$method),mm)
 old <- arch[arch$method%in%applyto,]
 new <- fresh[match(key(old),key(fresh)),]
 stopifnot(all(key(old)==key(new)))
 for(m in applyto)for(g in grid){
   om <- old[old$method==m,]; nm <- new[new$method==m,]
   changed <- abs(om[[paste0("gamma_mult_",g)]]-nm[[paste0("gamma_mult_",g)]])>1e-12 |
              abs(om[[paste0("lambda_",g)]]-nm[[paste0("lambda_",g)]])>1e-12
   err <- abs(om[[paste0("yhat_",g)]]-nm[[paste0("yhat_",g)]])
   stable[[length(stable)+1L]] <- data.frame(dataset=id,method=m,grid=g,N=length(err),nfits=reps*10,
                     changed=length(unique(paste(om$repeat_,om$fold)[changed])),
                     max_abs=max(err),max_in_sd=max(err)/sd(om$yobs),
                     mean_nrmse_shift=mean(compute(new,m,g,reps,n)-compute(old,m,g,reps,n)))
 }
 dat <- rbind(arch[!arch$method%in%applyto,],fresh)
 methods <- c(main,if(ex)paste0(slice,"_H"))
 folds <- dat[!duplicated(dat[,c("method","repeat_","fold")]),]
 for(m in methods){
   f <- folds[folds$method==m,]; good <- f[f$fit_status=="ok",]
   stopifnot(nrow(f)==reps*10)
   tuning[[length(tuning)+1L]] <- data.frame(dataset=id,method=m,source=if(m%in%mm)"refit" else "archived",
    attempts=nrow(f),failed=nrow(f)-nrow(good),success=nrow(good),
    primary_gmin=sum(good$gamma_mult_primary==.25),primary_lmax=sum(good$lambda_primary==1),
    wide_gmin=sum(good$gamma_mult_wide==1/64),wide_lmax=sum(good$lambda_wide==100))
 }
 for(g in grid) {
  aa <- subset(baselines,dataset==id&grid==g)
  for(m in unique(arch$method)){
   base <- mean(compute(arch,m,g,reps,n))
   scorechecks[[length(scorechecks)+1L]] <- data.frame(dataset=id,method=m,grid=g,
                          original=aa$nrmse[aa$method==m],rechecked=base)
  }
  V <- matrix(unlist(lapply(methods,function(m)compute(dat,m,g,reps,n))),nrow=reps,dimnames=list(NULL,methods))
  rk <- rank(colMeans(V[,main,drop=FALSE]),na.last="keep",ties.method="min")
  for(m in methods){
    v <- V[,m]
    means[[length(means)+1L]] <- data.frame(dataset=id,method=m,grid=g,n=n,reps=reps,complete=sum(is.finite(v)),
                 source=if(m%in%mm)"refit" else "archived",mean=mean(v),sd=sd(v),rank=unname(rk[m]))
    per[[length(per)+1L]] <- data.frame(dataset=id,method=m,grid=g,repeat_=seq_len(reps),nrmse=v,
                             DSIIE_minus_method=V[,"DSIIE"]-v)
    if(m!="DSIIE") {
     dd <- V[,"DSIIE"]-v
     paired[[length(paired)+1L]] <- data.frame(dataset=id,grid=g,comparator=m,reps=reps,
         complete=sum(is.finite(dd)),mean=mean(dd),sd=sd(dd),median=median(dd),min=min(dd),max=max(dd),wins=sum(dd<0),ties=sum(dd==0))
    }
  }
  if(ex)for(m in slice) {
    h <- V[,paste0(m,"_H")]; hk <- V[,m]; d <- hk-h
    contrasts[[length(contrasts)+1L]] <- data.frame(dataset=id,grid=g,method=m,H=mean(h),HK=mean(hk),
        diff=mean(d),sd=sd(d),wins_hk=sum(d<0))
  }
 }
}
bind <- function(l,n){x <- do.call(rbind,l);write.csv(x,paste0(n,".csv"),row.names=FALSE);x}
S <- bind(means,"nrmse")
P <- bind(paired,"paired")
D <- bind(per,"repetition")
A <- bind(contrasts,"slice_sensitivity")
Tn <- bind(tuning,"fold_status")
St <- bind(stable,"refit_comparison")
Check <- bind(scorechecks,"archive_check")
stopifnot(nrow(Check)==288,sum(is.finite(Check$rechecked))==286,
          max(abs(Check$original-Check$rechecked),na.rm=TRUE)<1e-11,
          sum(Tn$failed)==79,all(Tn$method[Tn$failed>0]=="csMAVE"),
          all(Tn$dataset[Tn$failed>0]=="RD14"))
cat("Checked",sum(is.finite(Check$rechecked)),"original complete means. Maximum absolute deviation",
    max(abs(Check$original-Check$rechecked),na.rm=TRUE),"\n")
cat("Refit overlap with archive:",sum(St$nfits),"fold/grid pairs.",sum(St$changed),"changes.",
    "Largest absolute prediction shift in response SD",max(St$max_in_sd),
    "Largest absolute mean NRMSE shift",max(abs(St$mean_nrmse_shift)),"\n")
print(subset(St,changed>0|max_in_sd>1e-6))
for(g in grid) {
  p <- subset(P,grid==g&comparator%in%c("SIIE","SIIE2"))
  ds <- subset(S,grid==g&method=="DSIIE")
  s <- subset(S,grid==g&method%in%main)
  cat("\nGrid",g,"\n")
  print(data.frame(id=ds$dataset,mean=ds$mean,rank=ds$rank,
   H=p$mean[p$comparator=="SIIE"],wH=p$wins[p$comparator=="SIIE"],
   HK=p$mean[p$comparator=="SIIE2"],wHK=p$wins[p$comparator=="SIIE2"]),row.names=FALSE,digits=6)
  cat("Lower against H, HK: ",sum(p$mean[p$comparator=="SIIE"]<0),sum(p$mean[p$comparator=="SIIE2"]<0),
  " median gap to best",median(ds$mean-tapply(s$mean,s$dataset,min,na.rm=TRUE)[ds$dataset]),"\n")
}
print(A,digits=5,row.names=FALSE)
for(ms in list(main,ints,"DSIIE","SIIE2")){
 v <- subset(Tn,method%in%ms)
 print(ms);print(colSums(v[,7:10])/sum(v$success))
}



