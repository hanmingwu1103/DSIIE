# Usage: Rscript --vanilla run.R [1..8]. See README.md.
args <- commandArgs(trailingOnly=TRUE)
Sys.setenv(OPENBLAS_NUM_THREADS=1L,OMP_NUM_THREADS=1L,MKL_NUM_THREADS=1L,VECLIB_MAXIMUM_THREADS=1L)
cc <- normalizePath(Sys.getenv("DSIIE_CURRENT"),mustWork=TRUE,winslash="/")
base <- file.path(normalizePath(Sys.getenv("DSIIE_BASE"),mustWork=TRUE,winslash="/"),"simulation")
source(file.path(base,"engine.R"))
# A fixed direction in population-whitened coordinates. In M2 Sigma = I.
m2check <- function(r){
  dat <- make_dat(r)
  X <- dat$X; y <- dat$Y; B <- qr.Q(qr(dat$B_true)); P <- tcrossprod(B)
  Q <- qr.Q(qr(B),complete=TRUE)[,-1L,drop=FALSE]
  stopifnot(max(abs(crossprod(B,Q)))<1e-12)
  kernels <- list(D=dsiie(X,y,1,4,2,.20),F=siie_q(X,y,1,8,.20))
  ans <- numeric()
  for(nm in names(kernels)){
    obj <- kernels[[nm]]
    score <- r_ave(P,obj$projector)
    err <- abs(score-r[[paste0(nm,"_avg")]])
    stopifnot(err<1e-9)
    a1 <- drop(crossprod(B,obj$M %*% B))
    l1 <- eigen(crossprod(Q,obj$M %*% Q),symmetric=TRUE,only.values=TRUE)$values[1L]
    z <- c(avg=score,err=err,a=a1,lmax=l1,reversal=as.numeric(a1<l1),low=as.numeric(score<.5))
    names(z) <- paste(nm,names(z),sep="_")
    ans <- c(ans,z)
  }
  ans
}
if(length(args)==3L){
  k <- as.integer(args[1]); ncpu <- as.integer(args[2]); tmp <- args[3]
  runpart <- function(){
    setup <- readRDS(file.path(tmp,"setup.rds"))
    ans <- list()
    for(nm in names(setup)){
      task <- setup[[nm]]
      idx <- seq(k,nrow(task),by=ncpu)
      fun <- if(nm=="signal")fitrow else m2check
      ys <- lapply(idx,function(i)tryCatch(fun(task[i,]),error=function(e)conditionMessage(e)))
      ans[[nm]] <- list(i=idx,y=ys)
    }
    f <- file.path(tmp,paste0(k,".rds"))
    saveRDS(ans,paste0(f,".part"))
    stopifnot(file.rename(paste0(f,".part"),f))
  }
  tryCatch(runpart(),error=function(e){
    writeLines(conditionMessage(e),file.path(tmp,paste0(k,".failed")))
    quit(status=1L)
  })
  quit(status=0L)
}
cores <- if(length(args)) as.integer(args[1]) else 4L
stopifnot(cores>=1,cores<=8)
old <- read.csv(file.path(base,"replications.csv"))
design <- do.call(rbind,lapply(20:27,function(i){
  j <- (i-20)%%4+1L
  p <- c(10,10,50,50)[j]; n <- c(80,120,400,600)[j]
  m <- if(i<24)"M3" else "M5"
  data.frame(series="extension",id=sprintf("%s_p%d_q%.1f",m,p,n/(8*p)),model=m,i=i,rep=1:500,
            seed=61000000+10000*i+1:500,n=n,p=p,H=4,K=2,alpha=.20,signal=TRUE,ref=NA_real_)
}))
stopifnot(!anyDuplicated(design$seed),!any(design$seed%in%old$seed),nrow(design)==4000L)
m2 <- subset(old,series=="signal" & model=="M2" & n==8*p,select=c(id,model,rep,seed,n,p,H,K,alpha,D_avg,F_avg))
stopifnot(nrow(m2)==1000L)
write.csv(design,"design.csv",row.names=FALSE)
pilot <- design[!duplicated(design$id),]
pilot$seed <- 72000000 + seq_len(nrow(pilot))
pre <- do.call(rbind,lapply(1:8,function(i)fitrow(pilot[i,],TRUE)[c("identity_error","minrank","smallgap","flagged","singular","min_cell","changes","D_avg","F_avg","H_avg")]))
write.csv(cbind(pilot,pre),"preflight.csv",row.names=FALSE)
stopifnot(all(pre[pilot$n==8*pilot$p,"singular"]==8L),all(pre[,"changes"]==0L),max(pre[,"identity_error"])<1e-8)
invisible(m2check(m2[1,]))
files <- c("protocol.md","run.R","design.csv",file.path(base,"engine.R"),ext,mf,file.path(cc,"integration_work/simulation/methods_corrected.R"))
digests <- paste(unname(tools::md5sum(files)),basename(files))
writeLines(c(capture.output(sessionInfo()),"",paste("Workers",cores),paste("RNG",paste(RNGkind(),collapse=" ")),digests),"versions.txt")
cat("Preflight complete. Launching",cores,"workers\n")
tasks <- list(signal=design,diagnostics=m2)
tmp <- tempfile("paired_",tmpdir="."); dir.create(tmp)
saveRDS(tasks,file.path(tmp,"setup.rds"))
exe <- file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe" else "Rscript")
parts <- file.path(tmp,paste0(seq_len(cores),".rds"))
for(k in seq_len(cores)){
  system2(exe,args=c("--vanilla","run.R",k,cores,shQuote(tmp)),
     stdout=file.path(tmp,paste0(k,".out")),stderr=file.path(tmp,paste0(k,".err")),wait=FALSE)
}
for(step in 1:2400){
  Sys.sleep(1)
  if(all(file.exists(parts)))break
  files <- list.files(tmp,pattern="failed$",full.names=TRUE)
  logs <- unlist(lapply(files[file.size(files)>0],readLines,warn=FALSE))
  if(any(grepl("Execution halted",logs))||any(grepl("failed$",files))) stop(paste(logs,collapse="\n"))
  if(step%%20==0) cat(step,"seconds,",sum(file.exists(parts)),"workers done\n")
}
stopifnot(all(file.exists(parts)))
Sys.sleep(1)
res <- lapply(parts,readRDS)
for(nm in names(tasks)){
  ds <- tasks[[nm]]
  ys <- vector("list",nrow(ds))
  for(blk in res) ys[blk[[nm]]$i] <- blk[[nm]]$y
  fail <- which(vapply(ys,is.character,logical(1)))
  if(length(fail)){
    write.csv(cbind(ds[fail,],msg=unlist(ys[fail])),"failures.csv",row.names=FALSE)
    stop("See failures.csv")
  }
  cols <- unique(unlist(lapply(ys,names)))
  mat <- do.call(rbind,lapply(ys,function(y)unname(y[cols])))
  colnames(mat) <- cols
  ds <- ds[,setdiff(names(ds),c("ref",cols))]
  write.csv(cbind(ds,mat),if(nm=="signal")"replications.csv" else "m2_diagnostics.csv",row.names=FALSE)
}
unlink(list.files(tmp,full.names=TRUE))
unlink(tmp,recursive=TRUE)
cat("Finished 4000 new samples plus 1000 M2 diagnostic checks.\n")
