# Independent diagnostic checks of the original computation.
# Rscript --vanilla DSIIE_SJS_Audit_checks.R <path-to-current>
# Tested on R 4.6.1, MASS, DSIIE-analysis-R2-20261024-public1.
# Use the local, trusted release only. Reads method definitions from that version.
options(warn=1)
args <- commandArgs(trailingOnly=TRUE)
cc <- normalizePath(if(length(args)) args[1] else "../../../current", mustWork=TRUE)
a <- file.path(cc,"integration_work","author_revision")
library(MASS)
mf <- file.path(a,"methods_v8.R")
stopifnot(unname(tools::md5sum(mf))=="5b914c84dc347a68904be94ef3cb2019")
stopifnot(unname(tools::md5sum(file.path(cc,"external/DSIIE_simulation_all.R")))=="ef880bd18eab2e6c66ffd2838a3851b1")
L <- readLines(file.path(cc,"external/DSIIE_simulation_all.R"),encoding="UTF-8",warn=FALSE)
defs <- parse(text=c(L[55:166],L[253:332]),encoding="UTF-8")
stopifnot(all(vapply(defs,function(x) is.call(x) && identical(x[[1]],quote(`<-`)) && identical(x[[3]][[1]],quote(`function`)),logical(1))))
eval(defs)
source(mf,encoding="UTF-8")
mc <- function(z)c(avg=mean(z),half=1.96*sd(z)/sqrt(length(z)),median=median(z),wins=sum(z>0))
# Recalculate archived fold predictions. 'wide' is a sensitivity grid, not another independent sample.
summ <- read.csv(file.path(a,"realdata","nrmse_summary_v8.csv"))
fs <- list.files(file.path(a,"realdata/results_v8"),"^oof_.*csv$",full.names=TRUE)
stopifnot(length(fs)==18L)
err <- numeric()
fits <- list()
for(f in fs){
 d <- read.csv(f,colClasses=c(H_inner="character"))
 key <- d$dataset[1]
 stopifnot(!anyDuplicated(d[c("method","repeat_","row_id")]))
 fits[[key]] <- d[!duplicated(d[c("method","repeat_","fold")]),]
 for(g in c("primary","wide"))for(m in unique(d$method)){
  z <- d[d$method==m,]
  y <- vapply(split(z,z$repeat_),function(t)sqrt(sum((t$yobs-t[[paste0("yhat_",g)]])^2)/sum((t$yobs-mean(t$yobs))^2)),numeric(1))
  s <- subset(summ,dataset==key & grid==g & method==m)$nrmse
  if(all(is.finite(y)))err <- c(err,abs(mean(y)-s)) else stopifnot(m=="csMAVE",key=="RD14",is.na(s))
 }
 y <- sort(read.csv(file.path(cc,"data/analysis_ready",paste0(key,".csv")))$y)
 b <- cumsum(tabulate(rank_split(length(y),10)))[1:9]
 tied <- y[b][y[b]==y[b+1]]
 h <- subset(fits[[key]],method=="DSIIE")
 cat(key, "tied cuts/affected at H5 K2",length(tied),sum(y%in%tied),
     "outer/inner H",unique(h$H_outer),unique(h$H_inner),"\n")
}
stopifnot(length(err)==286, max(err)<1e-11)
print(c(complete=length(err),maxerr=max(err)))
z <- do.call(rbind,fits)
print(table(z$dataset[z$fit_status!="ok"],z$method[z$fit_status!="ok"]))
print(with(subset(z,fit_status=="ok"),c(mean(gamma_mult_primary==.25),mean(lambda_primary==1),mean(gamma_mult_wide==1/64),mean(lambda_wide==100))))
for(g in c("primary","wide")){
 s <- subset(summ,grid==g)
 print(sapply(split(s,s$dataset),function(q)with(q,c(rank=rank[method=="DSIIE"],diff=nrmse[method=="DSIIE"]-nrmse[method=="SIIE"],excess=nrmse[method=="DSIIE"]-min(nrmse,na.rm=TRUE)))))
}
# Paired diagnostics on the ten displayed settings. All have H=4, K=2 and equal counts.
files <- list.files(file.path(a,"simulation/results_v8"),pattern="rds$",full.names=TRUE)
Z <- lapply(files,readRDS)
names(Z) <- sub("_v8.rds","",sub("^cell_","",basename(files)))
V <- do.call(rbind,Z)
stopifnot(length(Z)==29,nrow(V)==48400,all(V$fit_status=="success"))
M5 <- readRDS(file.path(a,"R1/candidates/records_confirm.rds"))
Z[["M5"]] <- subset(M5,candidate=="C1")
ntot <- 0
for(s in names(Z)[grepl("^SIM-(C|PRIMARY|RANK|P50)|^M5",names(Z))]){
 x <- subset(Z[[s]],method_id=="DSIIE")
 ntot <- ntot+nrow(x)
 c0 <- x$c[1]; m <- x$model_id[1]; alpha <- x$alpha[1]; n <- x$n[1]; p <- x$p[1]; d <- x$d[1]
 stopifnot(n%%8==0,all(x$H==4),all(x$K==2))
 cat(s,nrow(x),"\n")
 out <- t(sapply(x$data_seed,function(i){
  set.seed(i)
  dat <- if(m=="M7") gen_M7(n,p,c=c0) else get(paste0("gen_",m))(n,p)
  X <- dat$X; Y <- dat$Y; B <- qr.Q(qr(dat$B_true)); P <- tcrossprod(B)
  ds <- dsiie(X,Y,d,4,2,alpha)
  w <- ds$Sx_isqrt; z <- scale(X,center=TRUE,scale=FALSE)%*%w
  G <- lapply(slice_list(Y,4),function(k)cov_n(z[k,,drop=FALSE]))
  agg <- function(l) Reduce("+",l)/length(l)
  C <- lapply(ds$c_hk,function(l)tcrossprod(l[[1]]-l[[2]])/4)
  Ob <- lapply(ds$Om_hk,agg)
  SH <- agg(lapply(ds$c_h,tcrossprod))
  sumsq <- function(l){u <- agg(l);agg(lapply(l,function(z)tcrossprod(z-u)))}
  K2 <- SH+sumsq(Ob); K1 <- K2+agg(C)
  lam <- qnorm(1-alpha/2)^2/3
  Kcov <- SH+sumsq(Map(function(g,c)lam*g+(1-lam)*c,G,C))
  K0 <- SH+agg(C)+sumsq(do.call(c,ds$Om_hk))
  score <- function(z)r_ave(P,z$projector)
  val <- function(K)score(basis_out(w,K,d))
  D <- score(ds); F <- val(K0); F1 <- val(K1); F2 <- val(K2)
  fine <- siie_q(X,Y,d,8,alpha)
  stopifnot(max(abs(fine$M-K0))<1e-9)
  aux <- if(m=="M5") D-score(siie_q(X,Y,d,5,alpha)) else NA_real_
  c(DS=D,coarse=D-score(siie_q(X,Y,d,4,alpha)),fine=F,delta=D-F,deltaMin=r_min(B,ds$projector)-r_min(B,fine$projector),
    th1=F1-F,th2=F2-F1,th3=D-F2,covdelta=val(Kcov)-D,vsS5=aux)
 }))
 stopifnot(max(abs(out[,1]-x$r_ave))<1e-10)
 print(round(apply(out,2,mc),6))
 print(c(lowDS=mean(out[,"DS"]<.5),lowH=mean(out[,"DS"]-out[,"coarse"]<.5),lowHK=mean(out[,"fine"]<.5)))
}
stopifnot(ntot==2250)
# Independent response diagnostics. The true dimension is zero, so measure alignment only.
for(w in c(.10,.05,0)){
 v <- t(sapply((1:200)+round(1000000*w)+22260001,function(i){
  set.seed(i); dt <- gen_M7(400,10,w)
  y <- rnorm(400); x <- dt$X; b <- as.vector(dt$B_true)
  align <- function(f){beta <- as.vector(f$beta);abs(sum(b*beta))/sqrt(sum(beta^2))}
  c(sime=align(fit_SIME(x,y,1,8)),sh=align(siie_q(x,y,1,4)),sf=align(siie_q(x,y,1,8)),ds=align(dsiie(x,y,1,4,2)))
 }))
 print(w); print(apply(v,2,mc)[1:2,])
}


if(file.exists(file.path(dirname(dirname(cc)),"SIIE-Rcode/SIIE-functions.R"))) {
# R3-15. Predecessor program and K=1. Optional if local SIIE-Rcode is unavailable.
# Reads only local estimator definitions, archived rows and saved outer folds.
local({
  arg <- commandArgs(trailingOnly=TRUE)
  cc <- normalizePath(if(length(arg)) arg[1] else "../../../current",mustWork=TRUE)
  src <- c(file.path(dirname(dirname(cc)),"SIIE-Rcode/SIIE-functions.R"),
           file.path(cc,"external/DSIIE_simulation_all.R"))
  stopifnot(identical(unname(tools::md5sum(src)),
                      c("b15be86803c5761b19232769e4aa7320","ef880bd18eab2e6c66ffd2838a3851b1")))
  use <- c(".siie_normalize_method",".siie_slice_ids",".siie_check_scalar_tol",
           "siie_kernel","siie_fit","proj_of","dsiie","siie_q","sym_inv_sqrt","cov_n","q7","rank_split")
  for(path in src) for(ex in parse(file=path,encoding="UTF-8"))
    if(is.call(ex) && identical(ex[[1]],as.name("<-")) && is.name(ex[[2]]) &&
       as.character(ex[[2]]) %in% use && is.call(ex[[3]]) &&
       identical(ex[[3]][[1]],as.name("function"))) eval(ex)
  stopifnot(all(use %in% ls(all.names=TRUE)))
  set.seed(20261226)
  seed0 <- .Random.seed
  paths <- list.files(file.path(cc,"data/analysis_ready"),"[.]rds$",full.names=TRUE)
  stopifnot(length(paths)==18)
  output <- list()
  for(path in paths) {
    dat <- readRDS(path)
    id <- sub("[.]rds$","",basename(path))
    f <- read.csv(file.path(cc,"integration_work/author_revision/realdata/results_v8",
                            paste0("oof_",id,".csv")))
    f <- f[f$method=="SIIE",]
    stopifnot(max(abs(f$yobs-dat$y[f$row_id]))<1e-7)
    for(z in split(f,list(f$repeat_,f$fold),drop=TRUE)) {
      ix <- setdiff(seq_along(dat$y),z$row_id)
      x <- dat$X[ix,,drop=FALSE]; y <- dat$y[ix]
      h <- min(5L,floor(nrow(x)/(2*(ncol(x)+1L))))
      stopifnot(all(z$H_outer==h))
      for(k in 1:2) {
        b <- h*k
        ds <- siie_q(x,y,2,b,.2)
        # Re-run an original relative-PD rejection on training-scaled predictors.
        # All other errors stop the check. No test data used for scaling.
        so <- tryCatch(suppressWarnings(siie_fit(x,y,2,b,"Rob",.2)),error=function(e) {
          if(!grepl("relative floor tol_pd",conditionMessage(e),fixed=TRUE))stop(e)
          NULL
        })
        scaled <- is.null(so)
        if(scaled) so <- siie_fit(scale(x),y,2,b,"Rob",.2)
        stopifnot(all(so$kernel$slice_id[order(y)]==rank_split(length(y),b)),
                  all(unlist(ds$n_hk)==so$kernel$n_h))
        beta <- so$directions
        if(scaled) beta <- sweep(beta,1,apply(x,2,sd),"/")
        output[[length(output)+1L]] <- data.frame(id=id,r=z$repeat_[1],fold=z$fold[1],
            k=k,scaled=scaled,tied=length(so$kernel$flagged_tied_slices)>0L,
            kernel=if(scaled) NA_real_ else max(abs(so$kernel$M-ds$M)),
            projector=norm(proj_of(beta)-ds$projector,"2"))
        if(id=="RD14" && z$repeat_[1]==7 && z$fold[1]==1 && k==1) {
          w <- so$kernel; e <- w$slice_eigen[[1]]
          print(table(x[,6],w$slice_id==1))
          print(e$values,digits=16)
          q <- w$Z[w$slice_id==1,] %*% e$vectors[,1:2]
          for(t in c(0,pi/4)) {
            rot <- matrix(c(cos(t),sin(t),-sin(t),cos(t)),2)
            print(.5*apply(q%*%rot,2,function(v)diff(quantile(v,c(.1,.9)))))
          }
        }
      }
    }
  }
  out <- do.call(rbind,output)
  stopifnot(nrow(out)==3420,identical(seed0,.Random.seed))
  print(with(out,table(id,k,scaled)))
  print(aggregate(projector~id+k+scaled,out,max))
  print(subset(out,projector>1e-8))
  print(with(out,tapply(kernel,k,max,na.rm=TRUE)))
  cat("Seed unchanged. No inner fits or prediction scores recalculated.\n")
})

} else message("Predecessor check skipped: missing SIIE-Rcode/SIIE-functions.R")
cat("Audit complete.\n")
