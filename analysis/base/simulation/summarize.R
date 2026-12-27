# Run from the simulation folder after run.R. All numeric results are read from local rows.
options(stringsAsFactors=FALSE,digits=15)
x <- read.csv("replications.csv")
stopifnot(nrow(x)==20250,length(unique(x$id))==58,!anyDuplicated(x[c("id","rep")]))
old <- subset(x,series=="archive")
stopifnot(nrow(old)==6250,all(is.finite(x$D_avg+x$F_avg+x$H_avg+x$V_avg+x$A_avg+x$B_avg+x$SIME_avg)))
check <- function(z,z0){stopifnot(identical(is.na(z),is.na(z0)));max(abs(z-z0),na.rm=TRUE)}
errors <- with(old,c(D=check(D_avg,ref),H=check(H_avg,href),Dmin=check(D_minimum,rmin),Hmin=check(H_minimum,hmin),
                    SIR=check(SIR_avg,sir),SAVE=check(SAVE_avg,save),DR=check(DR_avg,dr),SIME=check(SIME_avg,sime)))
cat("Maximum absolute discrepancy in archived scores\n");print(errors)
stopifnot(max(errors)<1e-8)
stopifnot(max(x$identity_error)<1e-8,all(x$D_avg[x$K==1]==x$F_avg[x$K==1]))
ctl <- subset(x,series=="control")
stopifnot(all(ctl$D_avg[ctl$c==0&ctl$clean==1]==ctl$D_avg[ctl$c==0&ctl$clean==2]))
# Every method was checked for full output rank within fitrow.
flags <- function(z){
 c(sample_rows=nrow(z),min_eigengap=min(z$smallgap),near_positive_ties=sum(z$flagged),
   singular_cells=sum(z$singular),min_sample_rank=min(z$minrank),unequal_primary_membership=sum(z$changes>0),
   near_kernel_ties_D=sum(z$D_gap<=1e-8),near_kernel_ties_F=sum(z$F_gap<=1e-8),near_kernel_ties_H=sum(z$H_gap<=1e-8),
   min_D_gap=min(z$D_gap),min_F_gap=min(z$F_gap),min_H_gap=min(z$H_gap),max_identity_error=max(z$identity_error),
   failures=0L)
}
x$step1 <- with(x,A_avg-F_avg)
x$step2 <- with(x,B_avg-A_avg)
x$step3 <- with(x,D_avg-B_avg)
x$VminusD <- with(x,V_avg-D_avg)
x$DminusH <- with(x,D_avg-H_avg)
x$DminusF <- with(x,D_avg-F_avg)
x$Dminus5 <- with(x,D_avg-S5_avg)
x$DminMinusH <- with(x,D_minimum-H_minimum)
x$DminMinusF <- with(x,D_minimum-F_minimum)
stopifnot(max(abs(with(x,step1+step2+step3-DminusF)))<1e-12)
cells <- split(x,factor(x$id,levels=unique(x$id)))
fl <- do.call(rbind,lapply(cells,flags))
write.csv(data.frame(id=rownames(fl),fl),"diagnostics.csv",row.names=FALSE)
print(t(sapply(split(x,x$series),flags)))
se <- function(y)sd(y)/sqrt(length(y))
mc <- function(y) c(mean=mean(y),se=se(y),half=1.96*se(y),median=median(y),trim10=mean(y,trim=.10),
                     q05=quantile(y,.05,names=FALSE),q10=quantile(y,.10,names=FALSE),q90=quantile(y,.90,names=FALSE),
                     q95=quantile(y,.95,names=FALSE),positive=sum(y>0),negative=sum(y<0),ties=sum(y==0),below_half=mean(y<.5))
stats <- function(z){
  fields <- grep("(_avg|_minimum|_axis1|_axis2|_plane|_off|_pre|_post|^step[123]|^VminusD|^Dminus[HF5]|^DminMinus[HF])$",names(z),value=TRUE)
  fields <- fields[!vapply(z[fields],function(v)all(is.na(v)),logical(1))]
  stopifnot(!anyNA(z[fields]))
  vals <- t(vapply(z[fields],mc,numeric(13)))
  data.frame(id=z$id[1],N=nrow(z),term=fields,vals,check.names=FALSE)
}
d <- do.call(rbind,lapply(cells,stats))
write.csv(d,"all_summaries.csv",row.names=FALSE)
# Wide index for manuscript checks. Positive contrast = higher recovery for DSIIE, except for the ablation steps and VminusD.
one <- function(z){
  keys <- c("series","id","model","n","p","H","K","alpha","c","d","clean","signal")
  nr <- z[1,keys,drop=FALSE];nr$R <- nrow(z)
  main <- c("H_avg","F_avg","D_avg","V_avg","S5_avg","SIR_avg","SAVE_avg","DR_avg","SIME_avg",
            "H_minimum","F_minimum","D_minimum","D_axis1","D_axis2","D_pre","D_off","D_post",
            "F_pre","F_off","F_post","SIME_plane","D_plane","F_plane","H_plane","V_plane")
  for(key in main)nr[[key]] <- mean(z[[key]])
  diffs <- c("DminusF","DminusH","Dminus5","DminMinusF","DminMinusH","step1","step2","step3","VminusD")
  for(key in diffs){
    b <- z[[key]];nr[[key]] <- mean(b)
    nr[[paste0(key,"_half")]] <- 1.96*se(b)
    nr[[paste0(key,"_med")]] <- median(b)
    nr[[paste0(key,"_wins")]] <- sum(b>0)
  }
  for(key in c("D_avg","F_avg","H_avg"))nr[[paste0(key,"_low")]] <- mean(z[[key]]<.5)
  nr
}
sm <- do.call(rbind,lapply(cells,one))
write.csv(sm,"summary.csv",row.names=FALSE)
cat("New signal means and contrasts\n")
print(round(subset(sm,series=="signal",select=c(H_avg,F_avg,D_avg,DminusF,DminusF_half,DminusF_med,DminusF_wins,DminusH,DminusH_wins,step1,step2,step3,VminusD)),5))
cat("Contamination diagnostics\n")
print(round(subset(sm,series=="control",select=c(SIME_avg,H_avg,F_avg,D_avg,V_avg,SIME_plane,H_plane,F_plane,D_plane,V_plane)),5))
cat("Separate replications are paired across control variants, not between contamination levels.\n")
checks <- lapply(split(ctl,list(ctl$c,ctl$clean),drop=TRUE),function(z){
  u <- z[z$signal,];v <- z[!z$signal,]
  stopifnot(identical(u$seed,v$seed))
  items <- grep("_(avg|plane)$",names(u),value=TRUE)
  items <- setdiff(items,"S5_avg");vals <- t(vapply(items,function(key)mc(u[[key]]-v[[key]]),numeric(13)))
  data.frame(c=u$c[1],clean=u$clean[1],term=items,vals)
})
write.csv(do.call(rbind,checks),"signal_minus_null.csv",row.names=FALSE)
write.csv(data.frame(metric=names(errors),max_abs_difference=errors),"archive_checks.csv",row.names=FALSE)

