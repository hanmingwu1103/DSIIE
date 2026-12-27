# Run from the simulation folder through run.R. source only local, versioned definitions.
suppressPackageStartupMessages(library(MASS))
RNGkind("Mersenne-Twister","Inversion","Rejection")
ext <- file.path(cc,"external/DSIIE_simulation_all.R")
a <- file.path(cc,"integration_work/author_revision")
mf <- file.path(a,"methods_v8.R")
stopifnot(identical(unname(tools::md5sum(c(ext,mf))),c("ef880bd18eab2e6c66ffd2838a3851b1","5b914c84dc347a68904be94ef3cb2019")))
L <- readLines(ext,encoding="UTF-8",warn=FALSE)
defs <- parse(text=c(L[55:166],L[253:332]),encoding="UTF-8")
stopifnot(all(vapply(defs,function(x) is.call(x) && identical(x[[1]],as.name('<-')) && identical(x[[3]][[1]],as.name('function')),logical(1))))
eval(defs)
source(file.path(cc,"integration_work/simulation/methods_corrected.R"),encoding="UTF-8")
source(mf,encoding="UTF-8")
make_dat <- function(r){
  set.seed(r$seed)
  if(r$model!="M7") return(get(paste0("gen_",r$model))(r$n,r$p))
  if(r$series=="archive") return(gen_M7(r$n,r$p,r$c))
  n <- r$n; p <- r$p; co <- r$clean
  d <- gen_M3(n,p); rot <- Rp_reflector(p)
  z <- d$X%*%rot
  m <- floor(r$c*n)
  if(m>0){
    idx <- sample.int(n,m); un <- matrix(runif(m*(p-1),-20,20),m,p-1)
    z[idx,(co+1):p] <- un[,co:(p-1)]
  }
  d$X <- z%*%t(rot)
  if(!r$signal)d$Y <- rnorm(n)
  d
}
m2gap <- function(H,K,alpha) {
  s <- qnorm((1+(seq_len(H*K)-alpha)/(H*K))/2)^2/3
  mean((colMeans(matrix(s,K,H))-mean(s))^2)
}
wavg <- function(l,w) Reduce("+",Map("*",l,w))
wsq <- function(l,w) {
  m <- wavg(l,w)
  wavg(lapply(l,function(x)tcrossprod(x-m)),w)
}
inspect <- function(e) {
  ev <- e[e>1e-10*e[1]]
  c(rank=length(ev),relgap=if(length(ev)>1)min(-diff(ev))/e[1] else Inf)
}
fitrow <- function(r,pilot=FALSE) {
  dat <- make_dat(r)
  X <- dat$X; y <- dat$Y; d <- dat$d; B <- qr.Q(qr(dat$B_true)); P <- tcrossprod(B)
  p <- r$p; n <- r$n; H <- r$H; K <- r$K; N <- H*K; alpha <- r$alpha
  stopifnot(!anyDuplicated(y))
  ds <- dsiie(X,y,d,H,K,alpha)
  coarse <- siie_q(X,y,d,H,alpha)
  fine <- siie_q(X,y,d,N,alpha)
  stopifnot(identical(unlist(ds$n_hk),unlist(fine$n_hk)),all(unlist(ds$n_hk)==tabulate(rank_split(n,N))))
  wh <- ds$weights$om; q <- ds$weights$q
  W <- ds$Sx_isqrt; Z <- scale(X,center=TRUE,scale=FALSE)%*%W
  sl <- slice_list(y,N)
  G <- lapply(sl,function(i)cov_n(Z[i,,drop=FALSE]))
  ee <- vapply(G,function(g)inspect(eigen(g,symmetric=TRUE,only.values=TRUE)$values),numeric(2))
  L <- wsq(ds$c_h,wh)
  Ch <- Map(wsq,ds$c_hk,q); C <- wavg(Ch,wh)
  Bh <- Map(wavg,ds$Om_hk,q)
  V <- wavg(Map(wsq,ds$Om_hk,q),wh)
  K2 <- L+wsq(Bh,wh)
  K1 <- K2+C; K0 <- K1+V
  K3 <- L+wsq(Map("+",Bh,Ch),wh)
  lam <- qnorm(1-alpha/2)^2/3
  Gbar <- lapply(seq_len(H),function(h)wavg(G[(h-1L)*K+seq_len(K)],q[[h]]))
  KC <- L+wsq(Map(function(B,C)lam*B+C,Gbar,Ch),wh)
  id <- max(abs(K0-fine$M),abs(K3-ds$M))
  stopifnot(id<1e-8,all(is.finite(KC)))
  if(K==1)stopifnot(max(abs(ds$projector-coarse$projector))<1e-12)
  out <- c(identity_error=id,minrank=min(ee[1,]),smallgap=min(ee[2,]),flagged=sum(ee[2,]<=1e-8),
           singular=sum(ee[1,]<p),min_cell=min(unlist(ds$n_hk)),changes=sum((rank_split(n,N)-1)%/%K+1!=rank_split(n,H)),
           d=if(r$signal)d else 0)
  units <- list(D=ds,H=coarse,F=fine,A=basis_out(W,K1,d),B=basis_out(W,K2,d),V=basis_out(W,KC,d))
  if(r$model=="M5")units$S5 <- siie_q(X,y,d,5,alpha)
  # Benchmarks that do not depend on dr or MAVE.
  units$SIR <- fit_SIR_eq(X,y,d,N)
  units$SAVE <- fit_SAVE_eq(X,y,d,N)
  units$DR <- fit_DR_LW(X,y,d,N)
  units$SIME <- fit_SIME(X,y,d,N)
  if(r$model=="M7" && r$series=="control") B2 <- Rp_reflector(p)[,1:2]
  for(nm in names(units)){
    u <- units[[nm]]; e <- u$eigenvalues
    PP <- u$projector
    stopifnot(abs(sum(diag(PP))-d)<1e-7)
    z <- c(avg=r_ave(P,PP),gap=(e[d]-e[d+1])/e[1])
    if(d==2){
      pr <- sqrt(pmax(0,diag(crossprod(B,PP%*%B))))
      z <- c(z,minimum=r_min(B,PP),axis1=pr[1],axis2=pr[2])
    }
    if(r$model=="M7" && r$series=="control"){
      z <- c(z,plane=sqrt(sum(diag(crossprod(B2,PP%*%B2)))))
    }
    if(r$model=="M2" && nm%in%c("D","F","H")){
      gap <- switch(nm,D=m2gap(H,K,alpha),H=m2gap(H,1,alpha),F=m2gap(N,1,alpha))
      cross <- (diag(p)-P)%*%u$M%*%B
      u1 <- eigen(u$M,symmetric=TRUE)$vectors[,1]
      z <- c(z,off=sqrt(sum(cross^2))/gap,pre=sqrt(max(0,1-sum(u1*B)^2)),post=sqrt(max(0,1-z[[1]]^2)))
    }
    names(z) <- paste(nm,names(z),sep="_")
    out <- c(out,z)
  }
  if(pilot){
    stopifnot(abs(sum(unname(c(out["A_avg"]-out["F_avg"],out["B_avg"]-out["A_avg"],out["D_avg"]-out["B_avg"])))-(out["D_avg"]-out["F_avg"]))<1e-12)
    if(!is.na(r$ref)) stopifnot(abs(out["D_avg"]-r$ref)<1e-10)
    if(r$model=="M7" && r$clean==1 && r$signal){
      set.seed(r$seed); d0 <- gen_M7(n,p,r$c)
      stopifnot(identical(X,d0$X),identical(y,d0$Y))
    }
  }
  out
}
batch <- function(rows){
  lapply(rows,function(i)tryCatch(fitrow(design[i,]),error=function(e)conditionMessage(e)))
}

