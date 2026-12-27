# Independent direct-solve check of two influential mussel folds and a
# paired summary of all original partitions. No fit is removed or replaced.
where <- getwd()
cc <- normalizePath(Sys.getenv("DSIIE_CURRENT"),mustWork=TRUE)
base <- normalizePath(Sys.getenv("DSIIE_BASE"),mustWork=TRUE)
Sys.setenv(DSIIE_WORK=cc,DSIIE_ANALYSIS_READY="data/analysis_ready",
           DSIIE_USE_SOURCE_DATA="0",DSIIE_SIM_SRC="external/DSIIE_simulation_all.R")
setwd(cc)
orig <- "integration_work/author_revision/realdata/run_apps_v8.R"
init <- Filter(function(u) is.call(u) && identical(u[[1L]],as.name("<-")) &&
               identical(u[[2L]],as.name("worker_init")),as.list(parse(orig)))
stopifnot(length(init)==1L)
source(file.path(base,"case","common.R"))
source("integration_work/author_revision/methods_v8.R")
for (stmt in as.list(init[[1]][[3L]][[3L]])[-1L]) {
  if (is.call(stmt) && identical(stmt[[1]],as.name("<<-")) &&
    as.character(stmt[[2L]]) %in% c("GM_W","LAM_W","GRID","PRIM","H_rule","score_map","rbf","g0f","krr_sse")) eval(stmt)
}
app <- APPS[["Mussels"]]; dat <- app$load()
setwd(where)
out <- commandArgs(TRUE)
if(!length(out))out <- "replayed"
stopifnot(out %in% c("record","replayed"))
dir.create(out,showWarnings=FALSE)
save_table <- function(x,name) write.csv(x,file.path(out,paste0("mussels_",name,".csv")),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"mussels_R.txt"))
X <- dat$X; y <- dat$y
stopifnot(nrow(X)==82,length(y)==82)
metrics <- read.csv(file.path(base,"empirical/repetition.csv"))
metrics <- metrics[metrics$dataset=="Mussels",]
pre <- file.path(base,"empirical/result")
scores <- list(); folds <- list(); probes <- list(); details <- list()
splitlog <- list()
for(r in 1:10) {
  fo <- outer_folds(app,dat,r)
  for(m in c("SIR_H","SIR","SIIE")) {
    mode <- if(m=="SIIE") "core" else "extra"
    nm <- if(m=="SIIE") "SIIE" else "SIR"
    code <- file.path(pre,paste("Mussels",r,mode,sep="_"))
    x <- read.csv(paste0(code,"_oof.csv"))
    x <- x[x$method==m,]; x <- x[order(x$row_id),]
    s <- read.csv(paste0(code,"_sse.csv"),check.names=FALSE)
    s <- s[s$method==m,]; s <- s[order(s$fold),]
    stopifnot(all(x$row_id==seq_along(y)),all(x$fold==fo),max(abs(x$yobs-y))<1e-12,
              all(s$fold==1:10),ncol(s)==67)
    tags <- strsplit(names(s)[5:67],"_")
    stopifnot(max(abs(as.numeric(sapply(tags,"[",2))-GRID$gm))<1e-12,
              max(abs(as.numeric(sapply(tags,"[",4))-GRID$lam))<1e-12)
    for(grid in c("primary","wide")) {
      sel <- if(grid=="primary")PRIM else seq_len(nrow(GRID))
      yp <- x[[paste0("yhat_",grid)]]
      err <- (yp-y)^2
      sc <- sqrt(sum(err)/sum((y-mean(y))^2))
      ref <- metrics$nrmse[metrics$method==m & metrics$grid==grid & metrics$repeat_==r]
      stopifnot(length(ref)==1,abs(sc-ref)<1e-12)
      scores[[length(scores)+1L]] <- data.frame(r,m,grid,nrmse=sc)
      for(k in 1:10) {
        te <- which(fo==k); tr <- which(fo!=k)
        fi <- inner_folds(app,dat,tr,r,k)
        fl <- integer(nrow(X)); fl[tr] <- fi
        splitlog[[paste0("r",r,"_k",k)]] <- fl
        target <- as.numeric(s[k,5:67])
        ii <- sel[which.min(target[sel])]
        stopifnot(all(x[[paste0("gamma_mult_",grid)]][te]==GRID$gm[ii]),
                  all(x[[paste0("lambda_",grid)]][te]==GRID$lam[ii]))
        i <- te[which.max(err[te])]
        folds[[length(folds)+1L]] <- data.frame(r,m,k,grid,n=length(te),mult=GRID$gm[ii],
                 lambda=GRID$lam[ii],sse_inner=target[ii],runnerup=sort(target[sel])[2],
                 sse_outer=sum(err[te]),share=sum(err[te])/sum(err),worst_id=i,
                 worst_share=err[i]/sum(err[te]),worst_overall=err[i]/sum(err))
        if(!(r==4 && k==8 || r==5 && k==4))next
        # Do the refit in direct solves, independently of the NumPy spectral solver.
        map <- function(a,b) {
          X0 <- X[a,,drop=FALSE]; h <- H_rule(length(a),ncol(X0),2)
          stopifnot(h==5,!length(intersect(a,b)),!length(intersect(a,te)))
          fit <- if(m=="SIIE") siie_q(X0,y[a],2L,h,.20) else fit_SIR_eq(X0,y[a],2L,if(m=="SIR_H")h else 2L*h)
          stopifnot(!isTRUE(fit$fail),qr(fit$beta)$rank==2)
          f <- score_map(X0,fit$beta)
          list(train=f(X0),valid=f(X[b,,drop=FALSE]))
        }
        sse <- numeric(nrow(GRID))
        for(j in 1:5) {
          a <- tr[fi!=j]; b <- tr[fi==j]
          z <- map(a,b)
          sse <- sse+krr_sse(z$train,y[a],z$valid,y[b])
        }
        stopifnot(sel[which.min(sse[sel])]==ii,max(abs(target-sse))<1e-6)
        z <- map(tr,te)
        gy <- g0f(z$train)*GRID$gm[ii]
        K <- rbf(z$train,z$train,gy)+GRID$lam[ii]*diag(length(tr))
        W <- rbf(z$valid,z$train,gy)
        pred <- as.numeric(W%*%solve(K,y[tr]-mean(y[tr])))+mean(y[tr])
        stopifnot(max(abs(pred-yp[te]))<1e-7)
        # Weights on raw y include the correction due to response centring.
        L <- t(solve(K,t(W)))
        L <- L+(1-rowSums(L))/length(tr)
        stopifnot(max(abs(as.numeric(L%*%y[tr])-pred))<1e-7)
        obs <- match(78,te)
        probes[[length(probes)+1L]] <- data.frame(r,m,k,grid,mult=GRID$gm[ii],lambda=GRID$lam[ii],
           sse_inner=sse[ii],runnerup=sort(sse[sel])[2],max_sse_error=max(abs(target-sse)),
           max_oof_error=max(abs(pred-yp[te])),row_78_prediction=pred[obs],
           share_fold_78=err[78]/sum(err[te]),share_rep_78=err[78]/sum(err),
           weight_norm_78=sqrt(sum(L[obs,]^2)),max_other_norm=max(sqrt(rowSums(L[-obs,]^2))))
        details[[length(details)+1L]] <- data.frame(r,m,k,grid,GRID,
                 inner_sse=sse,archived=target,selected=seq_along(sse)==ii)
      }
    }
  }
}
sc <- do.call(rbind,scores)
allf <- do.call(rbind,folds)
pr <- do.call(rbind,probes)
stopifnot(nrow(sc)==60,nrow(pr)==12,nrow(allf)==600)
pairs <- merge(subset(sc,m=="SIR_H"),subset(sc,m=="SIR"),by=c("r","grid"))
pairs <- data.frame(r=pairs$r,grid=pairs$grid,SIR5=pairs$nrmse.x,SIR10=pairs$nrmse.y,
                    delta=pairs$nrmse.y-pairs$nrmse.x)
summ <- do.call(rbind,lapply(split(pairs,pairs$grid),function(x){
  data.frame(grid=x$grid[1],SIR5=mean(x$SIR5),SIR10=mean(x$SIR10),
        mean=mean(x$delta),median=median(x$delta),wins=sum(x$delta<0),
        delta_share45=sum(x$delta[x$r %in% 4:5])/sum(x$delta))
}))
stopifnot(all(summ$wins==c(7,5)),abs(summ$delta_share45[1]-.96)<.01)
save_table(sc,"scores"); save_table(allf,"folds")
save_table(pr,"refits"); save_table(pairs,"paired")
save_table(summ,"summary"); save_table(do.call(rbind,details),"criteria")
save_table(data.frame(row_id=seq_along(y),splitlog),"splits")
print(summ,row.names=FALSE,digits=8)
print(pr[pr$m=="SIR_H",],row.names=FALSE,digits=7)
cat("Across targeted refits, largest absolute SSE and prediction differences:",
    max(pr$max_sse_error),max(pr$max_oof_error),"\n")

