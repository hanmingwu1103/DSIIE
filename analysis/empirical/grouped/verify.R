# Run from empirical/grouped. Verify both split designs, then regenerate summaries.
base <- file.path(Sys.getenv("DSIIE_BASE"),"empirical")
cc <- file.path(Sys.getenv("DSIIE_CURRENT"),"data","analysis_ready")
stopifnot(file.exists(file.path(base,"repetition.csv")),dir.exists(cc))
rr <- read.csv(file.path(base,"repetition.csv"))
allres <- xs <- diagout <- tuneargs <- list()
choose <- data.frame(g=rep(2^(-6:2),each=7L),lambda=rep(10^(-4:2),9L))
grids <- list(primary=which(choose$g>=.25 & choose$lambda<=1),wide=1:63)
methods <- c("DSIIE","SIIE","SIIE2")
# Independently reproduce the random ordering and greedy placement of groups.
assign_group <- function(g,K,s){
  set.seed(s)
  counts <- rep(0L,K)
  out <- rep(NA_integer_,length(g))
  for (id in sample(unique(g))){
    fold <- which.min(counts)
    counts[fold] <- counts[fold]+sum(g==id)
    out[g==id] <- fold
  }
  out
}
for (d in c("RD07","RD10","RD20")){
  xy <- readRDS(file.path(cc,paste0(d,".rds")))
  n <- nrow(xy$X)
  distinct <- which(!duplicated(xy$X,MARGIN=1L))
  stopifnot(length(distinct)==c(RD07=184,RD10=535,RD20=190)[d])
  # Matrix comparisons (not the production string key) assign every row its
  # first-occurrence group number. No response appears in this calculation.
  g <- integer(n)
  for (i in seq_along(distinct)){
    eq <- rowSums(xy$X!=matrix(xy$X[distinct[i],],n,ncol(xy$X),byrow=TRUE))==0L
    stopifnot(all(g[eq]==0L))
    g[eq] <- i
  }
  stopifnot(min(g)==1L)
  nxy <- n-sum(!duplicated(cbind(xy$X,xy$y),MARGIN=1L))
  for (r in 1:10){
    pre <- paste(d,r,"core",sep="_")
    readmap <- function(key) read.csv(file.path("maps",paste0(pre,"_",key,".csv")))
    idx <- readmap("index")
    a <- readmap("audit")
    gaps <- readmap("gaps")
    z <- readmap("splits")
    stopifnot(nrow(z)==n,all(z$row_id==seq_len(n)),all(z$dataset==d),all(z$repeat_==r),
              all(z$group==paste0("g",g)),all(z$outer==assign_group(g,10,2000L*r+11L)),
              nrow(idx)==30L,all(idx$success),all(idx$id==d),all(idx$r==r),
              nrow(a)==120L,nrow(gaps)==180L,all(gaps$rank==2L),all(a$minGlobal>1e-12),
              all(table(a$j,a$k,a$K)==1),all(table(gaps$j,gaps$k,gaps$method)==1))


    cross <- function(gs,fs) sum(table(unique(data.frame(group=gs,fold=fs))$group)>1L)
    stopifnot(cross(g,z$outer)==0)
    inner_cross <- 0L
    for (k in 1:10){
      fit <- idx[idx$k==k,]
      oi <- a[a$k==k & a$K==1L,]
      stopifnot(all(fit$H_outer==oi$H[oi$j==0L]),
                all(fit$H_inner==paste(oi$H[match(1:5,oi$j)],collapse=";")))
      tr <- z$outer!=k
      f <- z[[paste0("inner",k)]]
      inner_cross <- inner_cross + cross(g[tr],f[tr])
      stopifnot(all(is.na(f[!tr])),all(f[tr]==assign_group(g[tr],5L,100000L+100L*r+k)),
                cross(g[tr],f[tr])==0L)
      for (j in 0:5){
        nt <- if(j==0) sum(tr) else sum(f[tr]!=j)
        hh <- min(5L,floor(nt/(2*(ncol(xy$X)+1))))
        stopifnot(all(a$n[a$k==k & a$j==j]==nt),all(a$H[a$k==k & a$j==j]==hh),
                  all(gaps$n[gaps$k==k & gaps$j==j]==nt),all(gaps$H[gaps$k==k & gaps$j==j]==hh))
      }
    }
    xs[[length(xs)+1L]] <- data.frame(dataset=d,repeat_=r,n=n,distinctX=length(distinct),
      repeatedXY_rows=nxy,original_outer_X_crossings=cross(g,z$original),
      grouped_outer_X_crossings=cross(g,z$outer),grouped_inner_X_crossings=inner_cross,
      min_test=min(table(z$outer)),max_test=max(table(z$outer)))
    diagout[[length(diagout)+1L]] <- data.frame(dataset=d,repeat_=r,
       minGlobal=min(a$minGlobal),minRelGap=min(gaps$relGap),tiedCells=sum(a$tiedCells),
       singularCells=sum(a$singularCells),minH=min(a$H),maxH=max(a$H),
       inner_H4=sum(a$j>0L & a$K==1L & a$H==4L),failed=sum(!idx$success),outer_method_fits=nrow(idx),inner_method_fits=5*nrow(idx))
    ss <- read.csv(file.path("result",paste0(pre,"_sse.csv")),check.names=FALSE)
    stopifnot(nrow(ss)==30L,ncol(ss)==67L,all(table(ss$method,ss$fold)==1L),
              all(ss$dataset==d),all(ss$repeat_==r),all(is.finite(as.matrix(ss[,5:67]))))
    pars <- t(vapply(strsplit(names(ss)[5:67],"_",fixed=TRUE),function(v)as.numeric(v[c(2,4)]),numeric(2)))
    stopifnot(max(abs(pars-as.matrix(choose)))<1e-12)
    for (design in c("row","grouped")){
      path <- file.path(if(design=="row")base else ".", "result",paste0(pre,"_oof.csv"))
      pred <- read.csv(path)
      stopifnot(nrow(pred)==3*n,all(pred$dataset==d),all(pred$repeat_==r))
      for(m in methods){
        x <- pred[pred$method==m,];x <- x[order(x$row_id),]
        stopifnot(nrow(x)==n,all(x$row_id==seq_len(n)),max(abs(x$yobs-xy$y))<1e-10,
                  all(x$fold==(if(design=="row")z$original else z$outer)))
        for(grid in names(grids)){
          if(design=="grouped")for(k in 1:10){
            loss <- as.numeric(ss[ss$method==m & ss$fold==k,5:67])
            stopifnot(length(loss)==63L,all(loss>=0))
            whichg <- grids[[grid]]
            best <- whichg[which.min(loss[whichg])]
            use <- x$fold==k
            stopifnot(all(x[[paste0("gamma_mult_",grid)]][use]==choose$g[best]),
                      all(abs(x[[paste0("lambda_",grid)]][use]-choose$lambda[best])<1e-13))
            hit <- choose$g[best] %in% range(choose$g[whichg]) ||
                    choose$lambda[best] %in% range(choose$lambda[whichg])
            tuneargs[[length(tuneargs)+1L]] <- data.frame(dataset=d,repeat_=r,fold=k,
              method=m,grid=grid,gamma_mult=choose$g[best],lambda=choose$lambda[best],
              min_sse=loss[best],boundary=hit)
          }
          y <- xy$y
          err <- sqrt(sum((y-x[[paste0("yhat_",grid)]])^2)/sum((y-mean(y))^2))
          stopifnot(is.finite(err))
          if(design=="row"){
            frozen <- rr$nrmse[rr$dataset==d & rr$method==m & rr$repeat_==r & rr$grid==grid]
            stopifnot(length(frozen)==1,abs(err-frozen)<1e-11)
          }
          allres[[length(allres)+1L]] <- data.frame(dataset=d,design=design,grid=grid,repeat_=r,
                                                    method=m,nrmse=err)
        }
      }
    }
  }
}
tab <- function(x)do.call(rbind,x)
folds <- tab(xs); diagout <- tab(diagout); tune <- tab(tuneargs); scores <- tab(allres)
stopifnot(nrow(scores)==360,nrow(tune)==1800,nrow(folds)==30,sum(diagout$failed)==0L)
scores$diff <- NA_real_
contrasts <- list()
for(d in unique(scores$dataset)) for(grid in names(grids)) for(m in methods[-1L]){
  out <- data.frame(dataset=d,grid=grid,comparator=m)
  for(t in c("row","grouped")){
    keep <- scores$dataset==d & scores$grid==grid & scores$design==t
    s <- scores$nrmse[keep & scores$method=="DSIIE"]
    b <- scores$nrmse[keep & scores$method==m]
    stopifnot(length(s)==10L,length(b)==10L,all(scores$repeat_[keep & scores$method==m]==1:10))
    scores$diff[keep & scores$method==m] <- s-b
    scores$diff[keep & scores$method=="DSIIE"] <- 0
    one <- data.frame(DSIIE=mean(s),comparator=mean(b),diff=mean(s-b),
                      median_diff=median(s-b),sd_diff=sd(s-b),wins=sum(s<b),ties=sum(s==b))
    names(one) <- paste(t,names(one),sep="_")
    out <- cbind(out,one)
  }
  out$sign_change <- sign(out$row_diff)!=sign(out$grouped_diff)
  contrasts[[length(contrasts)+1L]] <- out
}
means <- tab(contrasts)
stopifnot(nrow(means)==12L,all(is.finite(scores$diff)))
write.csv(scores,"scores.csv",row.names=FALSE)
write.csv(means,"contrasts.csv",row.names=FALSE)
write.csv(folds,"partitions.csv",row.names=FALSE)
write.csv(tune,"selected.csv",row.names=FALSE)
write.csv(diagout,"diagnostics.csv",row.names=FALSE)
cat("Verified",nrow(folds),"partitions,",sum(diagout$outer_method_fits),"outer and",
    sum(diagout$inner_method_fits),"inner method fits.\n")
cat("Verified",nrow(tune),"selected grid points and 360 scores (180 per design).\n")
print(means[,c("dataset","grid","comparator","row_diff","row_wins","grouped_diff","grouped_wins","sign_change")],
      row.names=FALSE,digits=6)
print(aggregate(original_outer_X_crossings~dataset,folds,range))
print(aggregate(cbind(tiedCells,singularCells,inner_H4,failed)~dataset,diagout,sum))
print(aggregate(cbind(minGlobal,minRelGap,minH)~dataset,diagout,min))
print(aggregate(boundary~dataset+grid,tune,mean))


