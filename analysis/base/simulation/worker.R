args <- commandArgs(trailingOnly=TRUE)
k <- as.integer(args[[1]]); ncpu <- as.integer(args[[2]])
setup <- readRDS("chunks/setup.rds")
cc <- setup$cc; design <- setup$design
source("engine.R")
idx <- seq.int(k,nrow(design),by=ncpu)
out <- vector("list",length(idx))
for(b in split(seq_along(idx),ceiling(seq_along(idx)/100))){
  out[b] <- batch(idx[b])
  cat(format(Sys.time()),max(b),"done of",length(idx),"\n",file=sprintf("chunks/%02d.log",k),append=TRUE)
}
saveRDS(list(ix=idx,x=out),sprintf("chunks/%02d.rds",k))
