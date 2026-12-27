# Recompute the reported half-widths directly from frozen axes for the
# first coarse slice of the outer training fit of repetition 7, fold 1.
dest <- commandArgs(TRUE)
if(!length(dest))dest <- "replayed"
stopifnot(dest %in% c("record","replayed"))
dir.create(dest,showWarnings=FALSE)
base <- normalizePath(Sys.getenv("DSIIE_BASE"),mustWork=TRUE)
source(file.path(base,"case","common.R"))
dat <- APPS[["RD14"]]$load()
tr <- getfolds("RD14",dat,7,1)$tr
A <- dat$X[tr,]
stopifnot(identical(tr,which(read.csv("record/folds.csv")$r7_k1!=0)))
Z <- scale(A,center=TRUE,scale=FALSE)%*%sym_inv_sqrt(cov_n(A))
i <- order(dat$y[tr])[rank_split(length(tr),5)==1]
W <- sweep(Z[i,],2,colMeans(Z[i,]),"-")
u <- 1801L
ref <- read.csv("record/cells.csv")[u,]
stopifnot(ref$r==7,ref$k==1,ref$j==0,ref$h==1,ref$m==19,ref$ncell==54)
z <- readRDS("record/bases.rds")
B <- z$V[,,u]
ev <- z$lambda[,u]
stopifnot(max(abs(ev[1:2]-57/54))<1e-8,
          max(abs((crossprod(W)/54)%*%B[,1:2]-57/54*B[,1:2]))<1e-8)
result <- do.call(rbind,lapply(c(0,22.5,45),function(d) {
    V <- rotateaxes(list(vectors=B,values=ev),d*pi/180)
    for(j in 1:6){
      if(V[which(abs(V[,j])>1e-12)[1],j]<0)V[,j] <- -V[,j]
    }
    U <- W%*%V
    widths <- (apply(U,2,q7,p=.90)-apply(U,2,q7,p=.10))/2
    Om <- V%*%diag(widths^2)%*%t(V)/3
    actual <- rotate_fit(A,dat$y[tr],2,5,1,.20,d*pi/180)
    if(dest=="record")stopifnot(max(abs(actual$Om_hk[[1]][[1]]-Om))<1e-12)
    data.frame(r=7,k=1,j=0,h=1,angle=d,width1=unname(widths[1]),width2=unname(widths[2]))
}))
stopifnot(all(is.finite(result$width1)), all(is.finite(result$width2)),
          all(result$width1>=0), all(result$width2>=0))
write.csv(result,file.path(dest,"widths.csv"),row.names=FALSE)
print(result,digits=9,row.names=FALSE)

