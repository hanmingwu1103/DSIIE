# From analysis/base/simulation run Rscript --vanilla run.R [path to release] [workers]
args <- commandArgs(trailingOnly=TRUE)
cc <- normalizePath(if(length(args))args[1] else "../../../current",mustWork=TRUE,winslash="/")
cores <- if(length(args)>=2)as.integer(args[2]) else 10L
Sys.setenv(OPENBLAS_NUM_THREADS=1L,OMP_NUM_THREADS=1L,MKL_NUM_THREADS=1L)
source("engine.R")
fl <- list.files(file.path(a,"simulation/results_v8"),pattern="rds$",full.names=TRUE)
arch <- lapply(fl,readRDS)
names(arch) <- sub("_v8.rds","",sub("^cell_","",basename(fl)))
arch[["M5C1"]] <- subset(readRDS(file.path(a,"R1/candidates/records_confirm.rds")),candidate=="C1")
legacy <- do.call(rbind,lapply(names(arch),function(k){
  x <- arch[[k]]; u <- x[x$method_id=="DSIIE",]
  bymethod <- function(id) {
    b <- x[x$method_id==id,]
    b <- b[match(u$data_seed,b$data_seed),]
    stopifnot(all(b$data_seed==u$data_seed))
    b
  }
  h <- bymethod("SIIE")
  data.frame(series="archive",id=k,model=u$model_id,rep=u$replication,seed=u$data_seed,n=u$n,p=u$p,H=u$H,K=u$K,
             alpha=u$alpha,c=u$c,clean=1,signal=TRUE,ref=u$r_ave,href=h$r_ave,rmin=u$r_min,hmin=h$r_min,
             sir=bymethod("SIR")$r_ave,save=bymethod("SAVE")$r_ave,dr=bymethod("DR")$r_ave,sime=bymethod("SIME")$r_ave)
}))
stopifnot(nrow(legacy)==6250)
fresh <- list()
add_design <- function(id,m,i,n=400,p=10,alpha=.2,c=0,clean=1,signal=TRUE){
  x <- data.frame(series=if(m=="M7")"control" else "signal",id=id,model=m,rep=1:500,seed=61000000+10000*i+1:500,
     n=n,p=p,H=4,K=2,alpha=alpha,c=c,clean=clean,signal=signal,ref=NA_real_,href=NA_real_,rmin=NA_real_,hmin=NA_real_,
     sir=NA_real_,save=NA_real_,dr=NA_real_,sime=NA_real_)
  fresh[[id]] <<- x
}
add_design("M1_a20","M1",1)
add_design("M1_a50","M1",2,alpha=.5)
for(p in c(10,50)) for(z in c(1,1.5,2,3,5))add_design(sprintf("M2_p%d_q%.1f",p,z),"M2",length(fresh)+1,8*p*z,p)
for(m in c("M3","M4","M5","M6")) add_design(m,m,length(fresh)+1)
for(ii in 1:3)for(k in 1:2)for(s in c(TRUE,FALSE)){
  contam <- c(0,.05,.10)[ii]
  add_design(sprintf("M7_%02d_%d_%s",100*contam,k,if(s)"sig" else "null"),"M7",16+ii,c=contam,clean=k,signal=s)
}
design <- rbind(legacy,do.call(rbind,fresh))
rownames(design) <- NULL
stopifnot(length(unique(design$seed[design$series!="archive"]))==9500L,nrow(design)==20250,!any(design$seed[design$series=="archive"]>=61000001))
write.csv(design,"design.csv",row.names=FALSE)
writeLines(c(capture.output(sessionInfo()),"",capture.output(tools::md5sum(c("protocol.md","engine.R","run.R","worker.R","design.csv",ext,mf,file.path(cc,"integration_work/simulation/methods_corrected.R"))))),"versions.txt")
# One pilot for every archived setting and an independent diagnostic seed for each new design.
pilot <- design[!duplicated(design$id),]
pilot$seed[pilot$series!="archive"] <- 71000000+seq_len(sum(pilot$series!="archive"))
cat("Preflight",nrow(pilot),"design rows\n")
pr <- lapply(seq_len(nrow(pilot)),function(i)fitrow(pilot[i,],TRUE))
m <- do.call(rbind,lapply(pr,function(x)x[c("identity_error","minrank","smallgap","flagged","singular","min_cell","changes","D_avg","F_avg","H_avg")]))
write.csv(cbind(pilot,m),"preflight.csv",row.names=FALSE)
stopifnot(max(m[,1])<1e-8,all(m[pilot$model=="M2"&pilot$n==8*pilot$p,"singular"]==8))
cat("Preflight passed",max(m[,1]),"\n")
if(cores<1)quit(status=0L)
dir.create("chunks",showWarnings=FALSE)
saveRDS(list(design=design,cc=cc),"chunks/setup.rds")
run <- function(k,wait=FALSE) {
  system2(file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe" else "Rscript"),args=c("--vanilla","worker.R",k,cores),wait=wait,
    stdout=sprintf("chunks/%02d.out",k),stderr=sprintf("chunks/%02d.err",k))
}
parts <- sprintf("chunks/%02d.rds",seq_len(cores))
if(any(file.exists(parts)))stop("Use an empty chunks subdirectory for a fresh analysis")
for(k in seq_len(cores))run(k)
for(i in 1:2400){
  Sys.sleep(2)
  if(i%%10==0)cat(format(Sys.time()),sum(file.exists(parts)),"workers complete\n")
  if(all(file.exists(parts)))break
  errors <- list.files("chunks",pattern="err$",full.names=TRUE)
  if(any(file.size(errors)>0,na.rm=TRUE)){
    msg <- unlist(lapply(errors,function(f) tryCatch(suppressWarnings(readLines(f,warn=FALSE)),error=function(e) character())))
    if(any(grepl("Execution halted",msg)))stop(msg)
  }
}
stopifnot(all(file.exists(parts)))
Sys.sleep(1)
res <- vector("list",nrow(design))
for(f in parts){
 v <- readRDS(f);res[v$ix] <- v$x
}
fail <- which(vapply(res,is.character,logical(1)))
if(length(fail)){
  write.csv(cbind(design[fail,],msg=unlist(res[fail])),"failures.csv",row.names=FALSE)
  saveRDS(res,"diagnose.rds");stop("see failures.csv")
}
cols <- unique(unlist(lapply(res,names)))
vals <- do.call(rbind,lapply(res,function(z)unname(z[cols])))
colnames(vals) <- cols
x <- cbind(design,as.data.frame(vals))
write.csv(x,"replications.csv",row.names=FALSE)
cat("Done",nrow(x),"\n")
