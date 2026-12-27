# Nested KRR perturbations. Precompute the same score maps and split format
# as ../empirical/prepare.R. No test information affects fitting or tuning.
source("common.R")
arg <- commandArgs(trailingOnly=TRUE)
id <- arg[1L]; repno <- as.integer(arg[2L])
stopifnot(id%in%c("RD14","Mussels","RD16","RD06"),repno %in% 1:10)
dat <- APPS[[id]]$load(); X <- dat$X; y <- dat$y
loc <- file.path("scores",paste0(id,"_",repno))
dir.create("scores",showWarnings=FALSE)
# Import only score features, not the run driver.
orig <- file.path(rev,"realdata/run_apps_v8.R")
init <- Filter(function(u) is.call(u) && identical(u[[1L]],as.name("<-")) &&
               identical(u[[2L]],as.name("worker_init")),as.list(parse(orig)))
stopifnot(length(init)==1L)
for (stmt in as.list(init[[1]][[3L]][[3L]])[-1L]) {
  if (is.call(stmt) && identical(stmt[[1]],as.name("<<-")) &&
    as.character(stmt[[2L]])%in%c("score_map","g0f")) eval(stmt)
}
stopifnot(exists("score_map"),exists("g0f"))
truth <- baseline(id)
truth <- truth[truth$method=="DSIIE" & truth$repeat_==repno,]
truth <- truth[order(truth$row_id),]
stopifnot(nrow(truth)==length(y), all(truth$row_id==seq_along(y)),
          all(abs(truth$yobs-y)<1e-7), all(truth$fit_status=="ok"))
out <- list()
npack <- 0
fh <- file(paste0(loc,".bin.tmp"),"wb")
for (fold in 1:10) {
  fo <- getfolds(id,dat,repno,fold)
  stopifnot(identical(fo$te,which(truth$fold==fold)))
  splits <- lapply(c(1:5,0L),function(j) {
    tr <- if(j==0L) fo$tr else fo$tr[fo$fi!=j]
    te <- if(j==0L) fo$te else fo$tr[fo$fi==j]
    stopifnot(!length(intersect(tr,te)), !length(intersect(tr,fo$te)))
    if (j!=0L) stopifnot(!length(intersect(te,fo$te)))
    list(tr=tr,te=te)
  })
  for (m in c("SIIE","fine","DSIIE")) {
    variants <- if (id=="RD14") c(0,22.5,45) else 0:3
    saved <- list(); idx <- integer()
    for (s in variants) {
      angle <- if (id=="RD14") pi*s/180 else 0
      key <- keymap(id,if(id=="RD14") 0L else s)
      z <- lapply(splits,function(sp){
        tr <- sp$tr; te <- sp$te
        Xtr <- X[tr,,drop=FALSE]; Xte <- X[te,,drop=FALSE]
        mod <- fitinfo(id,dat,tr,m,key,angle)
        if (s==0) {
          f0 <- dsiie(Xtr,y[tr],2L,mod$H,mod$K,.2)
          stopifnot(identical(mod$fit$beta,f0$beta))
        }
        sm <- score_map(Xtr,mod$fit$beta)
        St <- sm(Xtr); Sv <- sm(Xte); g0 <- g0f(St)
        stopifnot(is.finite(g0),g0>0, max(abs(crossprod(St)/nrow(St)-diag(2)))<1e-7)
        list(b=as.double(c(length(tr),length(te),g0,
            t(cbind(rbind(St,Sv),c(y[tr],y[te]),c(tr,te))))),
            P=mod$P, gap=mod$gap, tied=mod$flag, coupled=mod$coupled)
      })
      block <- unlist(lapply(z,"[[","b"))
      if (s==0L) ref <- z
      # Identical score inputs can use a single prediction.
      nh <- which(vapply(saved,identical,logical(1L),block))
      if (!length(nh)) {
        npack <- npack+1L
        writeBin(block,fh,size=8,endian="little")
        saved[[length(saved)+1L]] <- block
        idx <- c(idx,npack)
        nh <- length(idx)
      }
      o <- z[[6L]]
      out[[length(out)+1L]] <- data.frame(id=id,r=repno,k=fold,method=m,variant=s,job=idx[nh[1L]],
        outer_ties=o$tied, inner_ties=sum(vapply(z[1:5],"[[",numeric(1),"tied")),
        max_mult=max(vapply(z,"[[",numeric(1),"coupled")),
        gap_outer=o$gap,min_gap=min(vapply(z,"[[",numeric(1),"gap")),
        proj_change=norm(o$P-ref[[6L]]$P,"2"))
    }
  }
}
close(fh)
stopifnot(file.rename(paste0(loc,".bin.tmp"),paste0(loc,".bin")))
tofile(do.call(rbind,out),paste0(loc,"_index"))
cat(id,repno,npack,"unique maps\n")

