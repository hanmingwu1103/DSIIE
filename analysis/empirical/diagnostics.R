# Run with DSIIE_BASE and DSIIE_CURRENT set. No archived inputs are edited.
out <- normalizePath(getwd())
base <- normalizePath(Sys.getenv("DSIIE_BASE"),mustWork=TRUE)
setwd(file.path(base,"case"))
source("common.R")
setwd(out)
emp <- file.path(base,"empirical")
tied <- read.csv(file.path(base,"case","tie_summary.csv"))
ids <- unique(read.csv(file.path(emp,"nrmse.csv"))$dataset)
stopifnot(length(ids)==18L)
dir.create("design",showWarnings=FALSE)
endpoints <- list()
directions <- list()
for(id in ids) {
  app <- APPS[[id]]
  dat <- app$load()
  X <- dat$X
  n <- nrow(X)
  nr <- n_repeats(app)
  old <- baseline(id)
  o <- old[old$method=="DSIIE",]
  xids <- seq_len(n)
  splits <- list()
  if(id %in% c("RD16","RD06")) {
    b <- fitinfo(id,dat,xids)
    D0 <- apply(X,2L,sd)
    axes <- b$fit$Sx_isqrt %*% eigen(b$fit$M,symmetric=TRUE)$vectors[,1:2]
    U <- sweep(axes,1,D0,"*")
    U <- sweep(U,2,sqrt(colSums(U^2)),"/")
    stopifnot(max(abs(b$P %*% U - U))<1e-8)
  }
  for(r in 1:nr){
    fo <- outer_folds(app,dat,r)
    ord <- o[o$repeat_==r,]
    stopifnot(all(ord$fold==fo[ord$row_id]))
    key <- data.frame(rep_id=r,row_id=xids,outer=fo)
    for(k in 1:10){
      train <- which(fo!=k)
      fi <- inner_folds(app,dat,train,r,k)
      stopifnot(length(fi)==length(train),setequal(fi,1:5))
      ik <- integer(n)
      ik[train] <- fi
      key[[paste0("inner_",k)]] <- ik
      if(id %in% c("RD16","RD06")){
        z <- fitinfo(id,dat,train)
        P <- proj_of(sweep(z$fit$beta,1,D0,"*"))
        e <- sqrt(colSums((U-P%*%U)^2))
        delta <- norm(b$P-P,"2")
        stopifnot(max(e)<delta+1e-8,abs(sum(diag(P))-2)<1e-8)
        directions[[length(directions)+1L]] <- data.frame(id,r,k,
          own=norm(b$P-z$P,"2"),common=delta,first=e[1],second=e[2])
      }
    }
    splits[[r]] <- key
  }
  write.csv(do.call(rbind,splits),file.path("design",paste0(id,"_folds.csv")),row.names=FALSE)
  write.csv(data.frame(row_id=xids,primary=xids,setNames(as.data.frame(sapply(1:20,function(s)keymap(id,s))),paste0("key",1:20))),
            file.path("design",paste0(id,"_keys.csv")),row.names=FALSE)
  fresh <- do.call(rbind,lapply(list.files(file.path(emp,"result"),
     paste0("^",id,"_[0-9]+_(core|extra)_oof.csv$"),full.names=TRUE),function(nm)
       read.csv(nm,colClasses=c(H_inner="character"))))
  fresh$fit_status <- "ok"
  fresh <- fresh[fresh$method %in% c("DSIIE","SIIE","SIIE2","SIR","SAVE","DR","SIME"),]
  cols <- c("method","repeat_","fold","gamma_mult_primary","gamma_mult_wide","lambda_primary","lambda_wide","fit_status")
  ft <- unique(rbind(old[!old$method%in%fresh$method,cols],fresh[,cols]))
  stopifnot(nrow(ft)==nr*90L,length(unique(ft$method))==9L)
  ok <- ft[ft$fit_status=="ok",]
  edgeflag <- function(g,l,w){
    a <- if(w)1/64 else 1/4
    b <- if(w)100 else 1
    stopifnot(all(g>=a & g<=4),all(l>=.0001-1e-14 & l<=b))
    g==a | g==4 | abs(l-.0001)<1e-14 | l==b
  }
  p <- edgeflag(ok$gamma_mult_primary,ok$lambda_primary,FALSE)
  w <- edgeflag(ok$gamma_mult_wide,ok$lambda_wide,TRUE)
  # Avoid data mask resolving the local loop variable to a column.
  cut <- tied$cuts[tied$id==id & tied$method=="DSIIE"]
  stopifnot(length(cut)==1)
  endpoints[[id]] <- data.frame(id,n_ok=nrow(ok),failed=nrow(ft)-nrow(ok),
     primary=sum(p),wide=sum(w),primary_pct=100*mean(p),wide_pct=100*mean(w),cuts=cut)
}
ed <- do.call(rbind,endpoints)
dr <- do.call(rbind,directions)
med <- aggregate(cbind(own,common,first,second)~id,dr,median)
stopifnot(sum(ed$n_ok)==15311,sum(ed$primary)==12467,sum(ed$wide)==4433,nrow(dr)==200)
for(nm in c("ed","dr","med"))write.csv(get(nm),switch(nm,ed="endpoints.csv",dr="directions.csv",med="medians.csv"),row.names=FALSE)
print(ed,digits=4)
print(med,digits=5)
writeLines(capture.output(sessionInfo()),"session.txt")
