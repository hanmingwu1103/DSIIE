# Full-data profiles are descriptive. The fold-specific leverages and scores
# use only training observations. This script never modifies source files.
source("common.R")
project <- function(id, dat) {
  X <- dat$X; y <- dat$y; n <- nrow(X); p <- ncol(X)
  base <- fitinfo(id,dat,seq_along(y))
  fit <- base$fit; H <- base$H; K <- base$K
  stopifnot(H==5L,K==2L,base$flag==0L)
  # Directions are in whitened predictor coordinates, normalized to unit
  # variance with denominator n and oriented toward higher response.
  Z <- scale(X,center=TRUE,scale=FALSE)%*%fit$Sx_isqrt
  U <- eigen(fit$M,symmetric=TRUE)$vectors[,1:2,drop=FALSE]
  U <- sweep(U,2,ifelse(drop(cor(y,Z%*%U))<0,-1,1),"*")
  score <- Z%*%U
  stopifnot(max(abs(crossprod(score)/n-diag(2)))<1e-6)
  yc <- y[order(y)]; tc <- rank_split(n,H*K)
  ix <- order(y)
  om <- fit$weights$om; W <- fit$weights$q
  PM <- Reduce("+",Map("*",fit$Psi_h,om))
  cm <- Reduce("+",Map("*",fit$c_h,om))
  hh <- list(); cc <- list()
  for(h in seq_len(H)) {
    ctr <- matrix(0,p,p); Om <- matrix(0,p,p)
    for(k in seq_len(K)) {
      j <- (h-1L)*K+k
      ccx <- fit$c_hk[[h]][[k]]
      omega <- fit$Om_hk[[h]][[k]]
      center <- drop(crossprod(U,ccx))
      radius <- sqrt(3*diag(crossprod(U,omega%*%U)))
      G <- cov_n(Z[ix[tc==j],,drop=FALSE]); eg <- gaps(G)
      idx <- ix[tc==j]
      cc[[j]] <- data.frame(id=id,h=h,k=k,j=j,d=1:2,n=length(idx),
         response_min=min(y[idx]),response_max=max(y[idx]),positive_gap=unname(eg[1]),
         effective_rank=unname(eg[2]),center=center,radius=radius,
         direct_halfwidth=apply(score[idx,,drop=FALSE],2,function(v)diff(quantile(v,c(.1,.9)))/2))
      ctr <- ctr+W[[h]][k]*tcrossprod(ccx-fit$c_h[[h]])
      Om <- Om+W[[h]][k]*omega
    }
    ps <- fit$Psi_h[[h]]
    stopifnot(max(abs(ps-(ctr+Om)))<1e-9)
    hh[[h]] <- data.frame(id=id,h=h,d=1:2,weight=om[h],
      between=diag(crossprod(U,ctr%*%U)),within=diag(crossprod(U,Om%*%U)),
      projected=diag(crossprod(U,ps%*%U)),
      loc_kernel=om[h]*drop(crossprod(U,fit$c_h[[h]]-cm))^2,
      disp_kernel=om[h]*colSums(((ps-PM)%*%U)^2))
  }
  hh <- do.call(rbind,hh); cc <- do.call(rbind,cc)
  ker <- aggregate(cbind(loc_kernel,disp_kernel)~id+d,hh,sum)
  ker$total <- ker$loc_kernel+ker$disp_kernel
  stopifnot(max(abs(ker$total-fit$eigenvalues[1:2]))<1e-9)
  ker$disp_share <- ker$disp_kernel/ker$total
  ker$cor_y <- drop(cor(y,score))
  ker$gap <- base$gap
  ker$minCellGap <- min(cc$positive_gap)
  ker$corr_MRT_long <- if (id=="RD16") cor(X[,"dist_MRT"],X[,"long"]) else NA_real_
  # Each standardized basis uses the marginal scales of its own training set.
  fold <- list()
  ref <- baseline(id)
  for (r in 1:10) for (k in 1:10) {
    fo <- getfolds(id,dat,r,k)
    z <- fitinfo(id,dat,fo$tr)
    u <- ref[ref$method=="DSIIE"&ref$repeat_==r&ref$fold==k,]
    stopifnot(identical(u$row_id,fo$te),max(abs(u$yobs-y[fo$te]))<1e-7,all(u$fit_status=="ok"))
    fold[[length(fold)+1L]] <- data.frame(id=id,r=r,k=k,var=colnames(X),lev=diag(z$P),
      norm_from_full=norm(base$P-z$P,"2"),gap=z$gap,positive_ties=z$flag)
  }
  fold <- do.call(rbind,fold)
  lev <- do.call(rbind,lapply(seq_len(ncol(X)),function(j){
    v <- fold$lev[fold$var==colnames(X)[j]]
    data.frame(id=id,var=colnames(X)[j],full=base$P[j,j],q10=quantile(v,.1,names=FALSE),
               median=median(v),q90=quantile(v,.9,names=FALSE))
  }))
  obs <- ref[ref$method=="DSIIE" & ref$repeat_==1L,c("dataset","fold","row_id","yobs","yhat_primary")]
  obs <- obs[order(obs$row_id),]
  list(cells=cc,slices=hh,kernel=ker,folds=fold,leverage=lev,oof1=obs)
}
res <- lapply(c("RD16","RD06"),function(id)project(id,APPS[[id]]$load()))
for (nm in names(res[[1]])) {
  both <- rbind(res[[1]][[nm]],res[[2]][[nm]])
  tofile(both,paste0("profiles_",nm))
  if(!nm%in%c("oof1","folds"))print(both,digits=4,row.names=FALSE)
}


# Raw covariate summaries for the illustrated pairs and slices.
for(id in c("RD16","RD06")) {
  dat <- APPS[[id]]$load()
  j <- rank_split(length(dat$y),10L)[order(order(dat$y))]
  z <- cbind(dat$X,y=dat$y)
  tofile(aggregate(z,list(cell=j),median),paste0("median_cells_",id))
  tofile(aggregate(z,list(slice=ceiling(j/2)),median),paste0("median_slices_",id))
}
fold_vec <- rbind(res[[1]]$folds,res[[2]]$folds)
fold_vec <- fold_vec[!duplicated(fold_vec[c("id","r","k")]),]
tofile(do.call(rbind,lapply(split(fold_vec,fold_vec$id),function(x) {
  q <- quantile(x$norm_from_full,c(.1,.5,.9),names=FALSE)
  data.frame(id=x$id[1L],q10=q[1L],median=q[2L],q90=q[3L])
})),"profiles_distance")
