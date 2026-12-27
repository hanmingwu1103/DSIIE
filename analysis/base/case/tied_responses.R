# Full-sample tie audit. Membership rules are compared on a fixed ID universe.
source("common.R")
out <- list()
for(id in names(APPS)) {
 dat <- APPS[[id]]$load()
 n <- nrow(dat$X); ix <- seq_len(n)
 # The permutation check restores ID order before whitening. This also
 # removes differences due only to the floating-point order of sums.
 set.seed(59100000L+match(id,names(APPS)))
 ii <- sample(ix)
 re <- list(X=dat$X[ii,,drop=FALSE],y=dat$y[ii],id=ix[ii])
 restore <- order(re$id)
 dd <- list(X=re$X[restore,,drop=FALSE],y=re$y[restore])
 for(m in c("SIIE","fine","DSIIE")) {
   ref <- fitinfo(id,dat,ix,m)
   gt <- split_counts(dat$y,ref$H*ref$K)
   for(s in 1:20) {
     key <- keymap(id,s)
     z <- fitinfo(id,dat,ix,m,key)
     # Test the actual permuted input before restoring ID order as well.
     stopifnot(identical(re$id[order(re$y,key[re$id])],ix[order(dat$y,key)]))
     zs <- fitinfo(id,re,ix,m,key[re$id])
     uncanonical <- norm(z$P-zs$P,"2")
     recovered.key <- key[re$id][restore]
     zr <- fitinfo(id,dd,ix,m,recovered.key)
     stopifnot(identical(z$P,zr$P),identical(z$fit$M,zr$fit$M))
     delta <- norm(ref$P-z$P,"2")
     if (gt[1]==0) stopifnot(delta<1e-8)
     out[[length(out)+1L]] <- data.frame(id=id,method=m,s=s,H=z$H,K=z$K,cuts=unname(gt[1]),
       affected=unname(gt[2]),positive_ties=z$flag,lambda_gap=z$gap,
       std_projector_change=delta,permuted_change=uncanonical,reorder_change=norm(z$P-zr$P,"2"))
   }
 }
}
a <- do.call(rbind,out)
tofile(a,"tie_audit")
d <- do.call(rbind,lapply(split(a,list(a$method,a$id)),function(x) {
 data.frame(x[1,c("id","method","H","K","cuts","affected")],max_ties=max(x$positive_ties),
  min_gap=min(x$lambda_gap),median=median(x$std_projector_change),
  max=max(x$std_projector_change),max_after_reordering=max(x$reorder_change),max_unsorted=max(x$permuted_change))}))
tofile(d,"tie_summary")
print(d[d$method=="DSIIE",])
stopifnot(nrow(a)==1080)


