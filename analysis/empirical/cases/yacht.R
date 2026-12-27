# Preserve or replay the local bases from the pinned training samples.
# Run with Rscript --vanilla yacht.R capture|replay. No source inputs are changed.
opt <- commandArgs(TRUE)
stopifnot(length(opt)==1L, opt %in% c("capture","replay"))
capture <- opt=="capture"
base <- normalizePath(Sys.getenv("DSIIE_BASE"),mustWork=TRUE)
source(file.path(base,"case","common.R"))
orig <- file.path(rev,"realdata/run_apps_v8.R")
init <- Filter(function(u) is.call(u) && identical(u[[1L]],as.name("<-")) &&
               identical(u[[2L]],as.name("worker_init")),as.list(parse(orig)))
stopifnot(length(init)==1L)
for (stmt in as.list(init[[1]][[3L]][[3L]])[-1L]) {
  if (is.call(stmt) && identical(stmt[[1]],as.name("<<-")) &&
    as.character(stmt[[2L]]) %in% c("score_map","g0f")) eval(stmt)
}
stopifnot(exists("score_map"),exists("g0f"))
app <- APPS[["RD14"]]
dat <- app$load()
X <- dat$X
y <- dat$y
stopifnot(identical(dim(X),c(308L,6L)))
truth <- subset(baseline("RD14"),method=="SIIE")
out <- if(capture)"record" else "replayed"
dir.create(out,showWarnings=FALSE)
maps <- file.path(out,"maps")
dir.create(maps,showWarnings=FALSE)
writeLines(c(capture.output(sessionInfo()),capture.output(RNGkind()),capture.output(extSoftVersion()),
             capture.output(La_version()),"Methods", unname(tools::md5sum(c(src,orig)))),
           file.path(out,"R_version.txt"))
# The saved object contains neither predictors nor responses.
axesfile <- "record/bases.rds"
if(capture) {
  if(file.exists(axesfile))stop("Capture requires a new directory. Use replay with locally captured record/bases.rds.")
  ledger <- new.env(parent=emptyenv())
  ledger$V <- array(NA_real_,c(6,6,3000))
  ledger$lambda <- matrix(NA_real_,6,3000)
} else {
  ledger <- readRDS(axesfile)
  stopifnot(identical(dim(ledger$V),c(6L,6L,3000L)),all(is.finite(ledger$V)))
}
state <- new.env(parent=emptyenv())
state$checks <- vector("list",3000)
state$maxorth <- state$maxresid <- 0
# Only select the in-cell axes. The original sign rule is applied afterwards.
trace_axes <- function(eg, Gam, h, angle) {
  u <- state$offset+h
  if(capture && angle==0) {
    ledger$V[,,u] <- eg$vectors
    ledger$lambda[,u] <- eg$values
  }
  B <- ledger$V[,,u]
  ev <- ledger$lambda[,u]
  orth <- max(abs(crossprod(B)-diag(6)))
  resid <- max(abs(Gam %*% B-sweep(B,2,ev,"*")))
  stopifnot(orth<1e-9,resid<1e-8,max(abs(ev-eg$values))<1e-8)
  state$maxorth <- max(state$maxorth,orth)
  state$maxresid <- max(state$maxresid,resid)
  if(angle==0) state$checks[[u]] <- list(B=B,ev=ev,orth=orth,resid=resid)
  rotateaxes(list(vectors=B,values=ev),angle)
}
code <- lines[55:166]
stopifnot(sum(grepl("Vv <- eg$vectors",code,fixed=TRUE))==1L)
code <- sub("Vv <- eg$vectors","Vv <- trace_axes(eg, Gam, h, angle)",code,fixed=TRUE)
code <- sub("dsiie <- function(X, Y, d, H, K, alpha = 0.20)",
            "archived_fit <- function(X, Y, d, H, K, alpha = 0.20, angle=0)",code,fixed=TRUE)
eval(parse(text=code,encoding="UTF-8"))
splitlog <- list()
check <- list()
allcells <- list()
id <- 0L
audit <- subset(read.csv(file.path(base,"empirical/audit_all.csv")),id=="RD14" & K==1)
stopifnot(nrow(audit)==600L)
for(r in 1:10) {
  path <- file.path(maps,paste0("r",r,".bin"))
  con <- file(path,"wb")
  for(k in 1:10) {
    f <- getfolds("RD14",dat,r,k)
    held <- subset(truth, repeat_==r & fold==k)
    stopifnot(identical(as.integer(sort(held$row_id)),f$te),max(abs(held$yobs-y[held$row_id]))<1e-7)
    # One column per outer fit. Zero denotes held-out outer observations.
    member <- integer(nrow(X)); member[f$tr] <- f$fi
    splitlog[[paste0("r",r,"_k",k)]] <- member
    for(deg in c(0,22.5,45)) for(j in c(1:5,0L)) {
      tr <- if(j) f$tr[f$fi!=j] else f$tr
      te <- if(j) f$tr[f$fi==j] else f$te
      stopifnot(!length(intersect(tr,te)),!length(intersect(tr,f$te)))
      if(j) stopifnot(!length(intersect(te,f$te)))
      A <- X[tr,,drop=FALSE]
      yr <- y[tr]
      h0 <- min(5L,floor(length(tr)/(2L*(ncol(A)+1L))))
      stopifnot(h0==5L)
      state$offset <- (((r-1L)*10L+k-1L)*6L+j)*5L
      flag$n <- 0L; flag$mult <- integer()
      fit <- archived_fit(A,yr,2L,h0,1L,alpha=0.20,angle=deg*pi/180)
      stopifnot(qr(fit$beta)$rank==2L)
      if(capture && deg==0) {
        unmodified <- dsiie(A,yr,2L,h0,1L,alpha=0.20)
        stopifnot(identical(fit$beta,unmodified$beta))
      }
      sm <- score_map(A,fit$beta)
      St <- sm(A); Sv <- sm(X[te,,drop=FALSE]); g0 <- g0f(St)
      stopifnot(is.finite(g0),g0>0,max(abs(crossprod(St)/nrow(St)-diag(2)))<1e-7)
      writeBin(as.double(c(length(tr),length(te),g0,
                 t(cbind(rbind(St,Sv),c(yr,y[te]),c(tr,te))))),con,size=8,endian="little")
      if(deg!=0)next
      ref <- audit[audit$r==r & audit$outer_fold==k & audit$inner_fold==j,]
      stopifnot(nrow(ref)==1L,ref$tiedCells==flag$n,ref$n==length(yr))
      # For every training split check the Cartesian product before investigating ties.
      hull <- match(app$group(A),unique(app$group(A)))
      speed <- match(A[,6],sort(unique(A[,6])))
      m <- max(hull)
      z <- scale(A,center=TRUE,scale=FALSE)%*%fit$Sx_isqrt
      stopifnot(all(table(hull,speed)==1L),max(speed)==14L)
      id <- id + 1L
      check[[id]] <- data.frame(r,k,j,n=length(tr),m,g0,tied=flag$n,lambda2=fit$eigenvalues[2],
                                 lambda3=fit$eigenvalues[3])
      for(h in 1:5){
        u <- state$offset+h
        q <- state$checks[[u]]
        l <- q$ev
        i <- order(yr)[rank_split(length(yr),5L)==h]
        pp <- which(-diff(l)<=1e-10*l[1] & l[-1L]>1e-10*l[1])
        freq <- table(hull[i],speed[i])
        pat <- ncol(freq)==3L && nrow(freq)==m &&
               all(sort(as.numeric(colSums(freq)))==c(m-3L,m,m)) && all(freq<=1L)
        # Directly test the structural criterion and the independent spectral flag.
        stopifnot(identical(pat,length(pp)>0L))
        ev <- width1 <- width2 <- residual <- missing_rank <- NA_real_
        if(pat) {
          ev <- 3*m/(3*m-3)
          stopifnot(identical(pp,1L),max(abs(l[1:2]-ev))<1e-8)
          missing <- which(rowSums(freq)==2L)
          z1 <- z[match(missing,hull),1:5,drop=FALSE]
          missing_rank <- qr(z1)$rank
          stopifnot(length(missing)==3L,missing_rank==3L)
          U <- rbind(qr.Q(qr(t(z1)),complete=TRUE)[,4:5],0)
          residual <- max(abs(cov_n(z[i,])%*%U-ev*U))
          stopifnot(residual<1e-8)
          w0 <- scale(z[i,],center=TRUE,scale=FALSE)%*%q$B[,1:2]
          widths <- apply(w0,2,function(b)diff(quantile(b,c(.1,.9),type=7,names=FALSE))/2)
          width1 <- widths[1];width2 <- widths[2]
        }
        allcells[[u]] <- data.frame(u,r,k,j,h,m,ncell=length(i),flag=length(pp),pat,
                                    expected=ev,eval1=l[1],eval2=l[2],missing_rank,
                                    geom_error=residual,width1,width2)
      }
    }
  }
  close(con)
  cat("Completed",r,"of 10 partitions.\n")
}
stopifnot(length(check)==600L,length(allcells)==3000L)
fits <- do.call(rbind,check)
cells <- do.call(rbind,allcells)
parts <- data.frame(row_id=1:nrow(X),splitlog)
stopifnot(sum(fits$j==0 & fits$tied>0)==11L,sum(fits$j>0 & fits$tied>0)==398L,
          sum(cells$pat)==477L,sum(cells$pat & cells$j==0)==11L)
tofile(parts,file.path(out,"folds"))
tofile(fits,file.path(out,"fits"))
tofile(cells,file.path(out,"cells"))
if(capture){
  saveRDS(list(V=ledger$V,lambda=ledger$lambda),axesfile,version=3)
} else {
  stopifnot(identical(read.csv("record/folds.csv"),read.csv("replayed/folds.csv")))
  keep <- c("u","r","k","j","h","m","ncell","flag","pat")
  stopifnot(identical(read.csv("record/cells.csv")[keep],read.csv("replayed/cells.csv")[keep]))
}
report <- c(paste("mode",opt),paste("max orthogonality error",state$maxorth),
   paste("max eigen residual",state$maxresid),
   paste("max geometric residual",max(cells$geom_error,na.rm=TRUE)),
   capture.output(print(table(fits$j==0,fits$tied))),
   capture.output(print(with(subset(cells,pat),table(m,h)))),
   capture.output(print(subset(cells,r==7 & k==1 & j==0 & h==1))))
writeLines(report,file.path(out,"structure.txt"))
cat(paste(report,collapse="\n"),"\n")

