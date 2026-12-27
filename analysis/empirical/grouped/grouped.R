# Grouped prediction using the same training routines as base/empirical/score.R.
args <- commandArgs(TRUE)
id <- args[1]; repno <- as.integer(args[2]); mode <- "core"
stopifnot(id %in% c("RD07","RD10","RD20"),repno %in% 1:10)
cc <- normalizePath(Sys.getenv("DSIIE_CURRENT"),mustWork=TRUE)
here <- getwd()
dest <- file.path(here,"maps",paste(id,repno,mode,sep="_"))
dir.create(dirname(dest), showWarnings=FALSE)
setwd(cc)
Sys.setenv(DSIIE_ANALYSIS_READY="data/analysis_ready",DSIIE_USE_SOURCE_DATA="0",
           DSIIE_SIM_SRC="external/DSIIE_simulation_all.R")
ar <- "integration_work/author_revision"
src <- file.path(ar,"realdata","run_apps_v8.R")
# Only import definitions. Never call the package's original run driver.
init <- Filter(function(u) is.call(u)&&identical(u[[1]],as.name('<-'))&&
                 identical(u[[2]],as.name("worker_init")),as.list(parse(src)))
stopifnot(length(init)==1)
Sys.setenv(DSIIE_WORK=cc)
eval(init[[1]]); worker_init()
id <- args[1] # apps_data.R uses an id loop when attaching the processed data
stopifnot(names(APPS)[match(id,names(APPS))]==id,identical(unname(basename(dest)),paste(id,repno,mode,sep="_")))
app <- APPS[[id]]; dat <- app$load()
X <- dat$X; y <- dat$y
p <- ncol(X)
stopifnot(app$design=="random")
randomfo <- outer_folds(app,dat,repno)
# Equality of all analysis predictors, with no response input. Hexadecimal
# floating point strings are lossless. Treat signed zeros as equal.
xkey <- function(x){
  x[x==0] <- 0
  apply(x,1L,function(z)paste(sprintf("%a",z),collapse="|"))
}
key <- xkey(X)
groups <- paste0("g",match(key,unique(key)))
stopifnot(length(unique(groups))==c(RD07=184,RD10=535,RD20=190)[id],
          nrow(unique(as.data.frame(X)))==length(unique(groups)))
fo <- grouped_folds(groups,10L,2000L*repno+11L)
assignments <- data.frame(dataset=id,repeat_=repno,row_id=seq_len(nrow(X)),group=groups,
                          original=randomfo,outer=fo)
stopifnot(!any(duplicated(unique(cbind(groups,fo))[,1])))
archive <- file.path(ar,"realdata","results_v8",paste0("oof_",id,".csv"))
old <- read.csv(archive,colClasses=c(H_inner="character"))
old <- old[old$method=="DSIIE"&old$repeat_==repno,]
old <- old[order(old$row_id),]
stopifnot(nrow(old)==nrow(X), all(old$row_id==seq_along(y)), all(randomfo==old$fold),
          max(abs(old$yobs-y))<=1e-7, all(old$fit_status=="ok"))
methods <- c("DSIIE","SIIE","SIIE2")
if(repno==1 && id=="RD07"){
 writeLines(c(capture.output(sessionInfo()),capture.output(RNGkind()),"MD5",
               capture.output(tools::md5sum(c(src,file.path(ar,c("methods_v8.R","realdata/apps_data.R")),
                                                   "integration_work/simulation/lib_sim.R",SIM_SRC)))),
            file.path(here,"R_versions.txt"))
}
audit <- list(); status <- list(); records <- list()
# Relative numerical diagnostics, not changes to the predecessor's thresholds.
audit_cells <- function(X,y,H){
  p <- ncol(X)
  v <- eigen(cov_n(X),symmetric=TRUE,only.values=TRUE)$values
  stopifnot(min(v)>1e-12,nrow(X)>=H*(p+1))
  Z <- std_n(X)$Z
  b <- cumsum(tabulate(rank_split(length(y), H)))[-H]
  sy <- sort(y); t <- sy[b][sy[b]==sy[b+1L]]
  cs <- vapply(slice_list(y,H),function(i){
    z <- Z[i,,drop=FALSE]
    e <- eigen(cov_n(z),symmetric=TRUE)
    l <- e$values
    pos <- l > 1e-10*max(l[1],1)
    gap <- if (sum(pos)>1) min(-diff(l[pos]))/l[1] else NA_real_
    w <- .5*apply(scale(z,center=TRUE,scale=FALSE)%*%e$vectors,2,
                 function(u)diff(quantile(u,c(.1,.9),type=7,names=FALSE)))
    c(n=length(i),rank=sum(pos),minGap=gap,
      positiveTies=as.numeric(is.finite(gap)&&gap<=1e-10),
      zeroWidth=sum(w<=1e-10),positiveZeroWidth=sum(w[pos]<=1e-10))
  },numeric(6))
  c(p=p,n=length(y),slices=H,minGlobal=min(v),condition=max(v)/min(v),ties=length(t),
    affected=sum(y%in%t),minCell=min(cs[1,]),minRank=min(cs[2,]),
    singularCells=sum(cs[2,]<p),minGap=min(cs[3,],na.rm=TRUE),tiedCells=sum(cs[4,]),
    zeroWidths=sum(cs[5,]),positiveZeroWidths=sum(cs[6,]))
}
fh <- file(paste0(dest,".bin.tmp"),"wb")
for(k in 1:10){
 tr <- which(fo!=k); te <- which(fo==k); fi <- grouped_folds(groups[tr],5L,100000L+100L*repno+k)
 assignments[tr,paste0("inner",k)] <- fi
 stopifnot(!any(duplicated(unique(cbind(groups[tr],fi))[,1])))
 stopifnot(identical(sort(unique(as.integer(fi))),1:5))
 maps <- lapply(c(1:5,0L),function(j){
   ti <- if(j) tr[fi!=j] else tr
   vi <- if(j) tr[fi==j] else te
   h <- H_rule(length(ti),p,2)
   stopifnot(h>=3,!length(intersect(ti,vi)),!length(intersect(ti,te)))
   if(j)stopifnot(!length(intersect(vi,te)))
   for(kk in 1:2){
     ac <- audit_cells(X[ti,,drop=FALSE],y[ti],h*kk)
     audit[[length(audit)+1L]] <<- data.frame(id=id,r=repno,k=k,j=j,K=kk,H=h,t(ac))
   }
   list(ti=ti,vi=vi,h=h)
 })
 Hout <- maps[[6]]$h; Hin <- paste(vapply(maps[1:5],function(m)m$h,0),collapse=";")
 stopifnot(!length(intersect(groups[te],groups[tr])))
 for(nm in methods){
   msg <- ""
   block <- tryCatch({
      lapply(seq_along(maps),function(ij) {
        m <- maps[[ij]]; ti <- m$ti; vi <- m$vi; h <- m$h
        xa <- X[ti,,drop=FALSE]; ya <- y[ti]
        fit <- fit_one8(if(nm=="SIIE2")"SIIE" else nm,xa,ya,2,
                    if(nm=="SIIE2") 2*h else h, 2,.20)
        if(isTRUE(fit$fail))stop(fit$msg %||% "SDR failure")
        stopifnot(qr(fit$beta)$rank==2L)
        sm <- score_map(xa,fit$beta); St <- sm(xa); Sv <- sm(X[vi,,drop=FALSE])
        e <- fit$eigenvalues
        records[[length(records)+1L]] <<- data.frame(id=id,r=repno,k=k,j=ij%%6,method=nm,
                       n=length(ti),H=h,rank=qr(fit$beta)$rank,lambda1=e[1],lambda2=e[2],
                       lambda3=e[3],gap=e[2]-e[3],relGap=(e[2]-e[3])/e[1])
        g0 <- g0f(St)
        stopifnot(is.finite(g0), g0>0, max(abs(crossprod(St)/nrow(St)-diag(2)))<1e-7)
        as.double(c(length(ti),length(vi),g0,
            t(cbind(rbind(St,Sv),c(ya,y[vi]),c(ti,vi)))))
      })
   },error=function(e){msg<<-conditionMessage(e);NULL})
   if(!is.null(block)) writeBin(unlist(block),fh,size=8,endian="little")
   status[[length(status)+1L]] <- data.frame(id=id,r=repno,k=k,method=nm,H_outer=Hout,H_inner=Hin,
                                success=!is.null(block),error=msg)
 }
}
close(fh)
write.csv(assignments,paste0(dest,"_splits.csv"),row.names=FALSE,na="")
write.csv(do.call(rbind,audit),paste0(dest,"_audit.csv"),row.names=FALSE)
write.csv(do.call(rbind,records),paste0(dest,"_gaps.csv"),row.names=FALSE)
stat <- do.call(rbind,status)
write.csv(stat,paste0(dest,"_index.csv"),row.names=FALSE)
if(any(!stat$success))print(subset(stat,!success))
stopifnot(all(stat$success))
stopifnot(file.rename(paste0(dest,".bin.tmp"),paste0(dest,".bin")))
