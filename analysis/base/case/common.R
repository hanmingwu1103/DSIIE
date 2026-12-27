# Case analyses. Run scripts from the case/ directory.
options(stringsAsFactors=FALSE, warn=1)
root <- normalizePath(Sys.getenv("DSIIE_CURRENT","../../../current"),mustWork=TRUE)
rev <- file.path(root,"integration_work/author_revision")
src <- file.path(root,"external/DSIIE_simulation_all.R")
stopifnot(unname(tools::md5sum(src))=="ef880bd18eab2e6c66ffd2838a3851b1")
lines <- readLines(src,encoding="UTF-8",warn=FALSE)
eval(parse(text=lines[55:166],encoding="UTF-8"))
Sys.setenv(DSIIE_ANALYSIS_READY=file.path(root,"data/analysis_ready"), DSIIE_USE_SOURCE_DATA="0")
source(file.path(rev,"realdata/apps_data.R"),encoding="UTF-8")
tofile <- function(x,name) write.csv(x,paste0(name,".csv"),row.names=FALSE)
# Explicit IDs are assigned before subsetting. A tie key follows the same
# observation through every fold and every method in a given sensitivity run.
keymap <- function(id, s) {
  n <- length(APPS[[id]]$load()$y)
  if (s==0L) return(seq_len(n))
  set.seed(28800000L + 100L*match(id,names(APPS))+s)
  sample.int(n)
}
# Inputs at estimation time are canonically restored to original ID order first.
# Return rank labels only; no distances in response space are used by DSIIE.
yorder <- function(y,key) order(order(y,key))
gaps <- function(g) {
  ev <- eigen(g,symmetric=TRUE,only.values=TRUE)$values
  pos <- ev[ev>1e-10*ev[1L]]
  c(gap=if (length(pos)>1L) min(-diff(pos))/ev[1L] else Inf,rank=length(pos))
}
projstd <- function(x,b) {
  z <- sweep(b,1,apply(x,2,sd),"*")
  stopifnot(qr(z)$rank==2L)
  proj_of(z)
}
split_counts <- function(y,nc) {
  ord <- sort(y)
  lim <- head(cumsum(tabulate(rank_split(length(y),nc))),-1)
  tied <- ord[lim][ord[lim]==ord[lim+1L]]
  c(cuts=length(tied),rows=sum(y%in%tied))
}
# Instrument the original cell eigendecomposition without changing any other
# numerical operation. Apply a Givens rotation in each flagged positive block.
# Adjacent gaps are scaled by the largest eigenvalue in that cell.
rotateaxes <- function(eg,angle) {
  v <- eg$values; B <- eg$vectors
  sel <- which(-diff(v)<=1e-10*v[1L] & v[-1L]>1e-10*v[1L])
  if(length(sel)) {
    flag$n <- flag$n + 1L
    flag$mult <- c(flag$mult,length(sel))
    if (angle!=0) for(j in sel) {
      idx <- c(j,j+1L)
      B[,idx] <- B[,idx,drop=FALSE] %*% matrix(c(cos(angle),sin(angle),-sin(angle),cos(angle)),2L)
    }
  }
  B
}
flag <- new.env(parent=emptyenv())
flag$n <- 0L; flag$mult <- integer(0)
aa <- lines[55:166]
stopifnot(sum(grepl("Vv <- eg$vectors",aa,fixed=TRUE))==1L)
aa <- sub("Vv <- eg$vectors","Vv <- rotateaxes(eg,angle)",aa,fixed=TRUE)
aa <- sub("dsiie <- function(X, Y, d, H, K, alpha = 0.20)","rotate_fit <- function(X, Y, d, H, K, alpha = 0.20, angle=0)",aa,fixed=TRUE)
eval(parse(text=aa,encoding="UTF-8"))
stopifnot(exists("rotate_fit"))
fitinfo <- function(id, dat, ix, method="DSIIE", key=seq_along(dat$y), angle=0) {
  ix <- sort(ix); X <- dat$X[ix,,drop=FALSE]; y <- dat$y[ix]
  H <- min(5L, floor(length(ix)/(2L*(ncol(X)+1L))))
  K <- if (method=="DSIIE") 2L else 1L
  if (method=="fine") H <- 2L*H
  flag$n <- 0L; flag$mult <- integer(0)
  fit <- rotate_fit(X, yorder(y,key[ix]), 2L, H, K, angle=angle)
  stopifnot(all(is.finite(fit$beta)), qr(fit$beta)$rank==2L)
  list(fit=fit,H=H,K=K,P=projstd(X,fit$beta),flag=flag$n,
       coupled=sum(flag$mult), gap=fit$eigenvalues[2L]-fit$eigenvalues[3L])
}
getfolds <- function(id,dat,r,k) {
  app <- APPS[[id]]
  fo <- outer_folds(app,dat,r)
  tr <- which(fo!=k); te <- which(fo==k)
  fi <- inner_folds(app,dat,tr,r,k)
  list(tr=tr,te=te,fi=fi)
}
baseline <- function(id) {
  f <- file.path(rev,"realdata/results_v8",paste0("oof_",id,".csv"))
  read.csv(f,colClasses=c(H_inner="character"))
}

