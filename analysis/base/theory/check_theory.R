# Independent population calculations for sections 2-3 and Appendix A.
# Base R only. Integrals are deterministic. No simulation output is read.
options(digits=10,warn=2)
cat(R.version.string,"\n")
I <- function(f,a=0,b=Inf) integrate(f,a,b,abs.tol=2e-11,rel.tol=1e-10,subdivisions=500)$value
root <- function(f,a=0,b=10) uniroot(f,c(a,b),tol=1e-10)$root
vpop <- function(x) mean((x-mean(x))^2)
near <- function(a,b,tol=1e-8) stopifnot(max(abs(a-b))<tol)
# Proposition 1. Integrate the conditional skew-normal density.
sk <- function(a,alpha) {
  f <- function(x) 2*dnorm(x)*pnorm(a*x)
  Q <- function(p) root(function(u) I(f,-Inf,u)-p,-7,7)
  m <- I(function(x)x*f(x),-Inf)
  near(m,sqrt(2/pi)*a/sqrt(1+a^2))
  w <- (Q(1-alpha/2)-Q(alpha/2))/2
  c(m2=m^2,omega=w^2/3,g=m^2+w^2/3)
}
M1 <- function(alpha) {
 s <- sapply(c(.2,5),sk,alpha=alpha)
 z <- qnorm(1-alpha/2)
 k <- vpop(s["g",])
 odd <- vpop((2*s["g",]+z^2/3)/3)
 near(odd,4*k/9)
 c(alpha=alpha,kappa=k,odd3=odd,delta_width_sq_over_3=unname(s[2,1]-s[2,2]),
   fine=mean(s[1,])+vpop(s[2,]))
}
m1 <- t(sapply(c(.5,.3,.2,.1),M1))
cat("\nSkew-normal pair and sufficient trimming threshold\n")
print(m1)
print(2*pnorm(-sqrt(6/pi)))
near(m1[1:3,2],c(.0620,.0348,.0166),5e-5)
near(m1[4,2],.00039,5e-6)
# Loss relative to a coarse partition.
z <- qnorm(.9); m <- .5
sig2 <- 1-.5*m^2*(1+3/z^2); s2 <- sig2+3*m^2/z^2
Fmix <- function(x) mean(pnorm((x+c(-m,m))/sqrt(sig2)))
w1 <- z*sqrt(s2); w2 <- root(function(x) Fmix(x)-.9)
near((s2+sig2+m^2)/2,1)
near(w1^2/3,m^2+z^2*sig2/3)
cat("\nReverse coarse example\n")
print(c(F_at_w1=Fmix(w1),w1=w1,w2=w2,coarse=vpop(c(w1,w2)^2/3)))
stopifnot(w1>w2,s2>1,sig2+m^2<1)
# Matrix ordering can reverse even when the complete ranges coincide.
a <- c(-sqrt(2),sqrt(2),rep(0,6))
centres <- matrix(a,2,4)
stopifnot(max(abs(colMeans(centres)))==0)
near(vpop(a)+.5,1)
contrast <- c(fine=vpop(a),grouped=vpop(apply(centres,2,vpop)))
near(contrast,c(.5,.75))
cat("\nOrdering reversal\n"); print(contrast)
# Recovery without the independence condition, eta=0.5.
Fplus <- function(x) 2*dnorm(x)*pnorm(x)
eta <- .5
mu <- I(function(x)tanh(x*x)*dnorm(x),-Inf)
s_sq <- function(x) 1+eta*(tanh(x*x)-mu)
mpos <- I(function(x)x*Fplus(x),-Inf)
varpos <- I(function(x)x*x*Fplus(x),-Inf)-mpos^2
var2 <- I(function(x)s_sq(x)*Fplus(x),-Inf)
near(c(mpos,varpos,var2),c(1/sqrt(pi),1-1/pi,1))
cat("\nDependent complement, positive response slice\n")
print(c(mean1=mpos,var1=varpos,var2=var2,kappa=mpos^2))
# Common t scale. Use the standardized marginal density of |Z1| and
# integrate the conditional t6 CDF over each of the three response bands.
sc <- sqrt(3/5); ends <- c(0,sc*qt(c(.9,.95),5),Inf)
shared <- function(eta) {
  E <- function(fun) sum(vapply(1:3,function(i) {
    w <- c(1,1-2*eta,1+2*eta)[i]
    w*I(function(t) 2*dt(t/sc,5)/sc*fun(t),ends[i],ends[i+1])
  },numeric(1)))
  near(E(function(t) rep(1,length(t))),1)
  v <- E(function(t)t*t)
  w2 <- root(function(x) E(function(t)pt(x/sqrt((3+t*t)/6),6))-.9)
  c(v1=v,v2=(3+v)/4,w1=ends[2],w2=w2)
}
sh <- rbind(D0=shared(-.25),D1=shared(.25))
cat("\nShared-scale counterexample, eta = .25\n");print(sh)
near(colMeans(sh[,1:2]),c(1,1))
stopifnot(sh[1,1]<1,sh[2,1]>1,sh[1,4]<sh[2,4])
print(c(kappa1=vpop(sh[,3]^2/3),kappa2=vpop(sh[,4]^2/3)))
# Example 1. Exact conditional second moments and folded-normal quantiles.
b <- qnorm((1+(0:8)/8)/2)
v <- sapply(1:8,function(i)16*I(function(t)t*t*dnorm(t),b[i],b[i+1]))
rho <- qnorm((1+((0:7)+.8)/8)/2)
cat("\nQuadratic example\n")
print(c(minGap=min(abs(v-1)),grouped=vpop(colMeans(matrix(rho^2/3,2,4))),fine=vpop(rho^2/3)))
near(min(abs(v-1)),.032,.0005)
# Example 2. Condition on |Z1|, giving P(|Y|<=x | |Z1|=t)=2 Phi(x/t)-1.
folded <- function(x,t) if(x==0) rep(0,length(t)) else 2*pnorm(x/t)-1
scale_example <- function(H) {
 cut <- c(0,sapply(seq_len(H-1)/H,function(p)
     root(function(x) I(function(t) 2*dnorm(t)*folded(x,t))-p)),Inf)
 cells <- sapply(seq_len(H),function(i) {
   f <- function(t) H*2*dnorm(t)*(folded(cut[i+1],t)-folded(cut[i],t))
   near(I(f),1)
   c(v=I(function(t)t^2*f(t)),rho=root(function(x)I(f,0,x)-.8))
 })
 widths <- c(rev(cells[2,]),cells[2,])
 c(H=H,minGap=min(abs(cells[1,]-1)),grouped=vpop(colMeans(matrix(widths^2/3,2,H))),
   fine=vpop(widths^2/3))
}
cat("\nProduct example K=2\n")
p <- t(sapply(2:5,scale_example));print(p)
near(p[,3],c(0,.061,.085,.101),.0005)
stopifnot(p[1,4]>0)


# Noncommuting positive scatters and unequal weights in the partition identity.
sq <- function(A) A%*%A
avg <- function(x,w) Reduce("+",Map("*",x,w))
cen <- function(x,w) {
  m <- avg(x,w)
  avg(lapply(x,function(u) tcrossprod(u-m)),w)
}
disp <- function(A,w) {
  m <- avg(A,w)
  avg(lapply(A,function(u)sq(u-m)),w)
}
omega <- c(.4,.6); q <- list(c(.25,.75),c(.6,.4))
wt <- unlist(Map("*",omega,q))
ctr <- list(c(2,0),c(0,1),c(-1,0),c(.25,.1))
om <- list(matrix(c(2,1,1,2),2),diag(c(2,1)),diag(c(1,3)),matrix(c(3,-1,-1,2),2))
stopifnot(max(abs(om[[1]]%*%om[[2]]-om[[2]]%*%om[[1]]))>.1)
ix <- list(1:2,3:4)
B <- Map(function(i,w)avg(om[i],w),ix,q)
C <- Map(function(i,w)cen(ctr[i],w),ix,q)
L <- cen(Map(function(i,w)avg(ctr[i],w),ix,q),omega)
W <- avg(Map(function(i,w)disp(om[i],w),ix,q),omega)
MN <- cen(ctr,wt)+disp(om,wt)
err <- max(abs(MN-(L+avg(C,omega)+disp(B,omega)+W)))
cat("\nCommon-partition identity, maximum entrywise discrepancy\n")
print(err)
near(err,0)
near(Fmix(w1),.9214,5e-5)
stopifnot(min(p[2:4,2])>.019)
cat("\nAll checks passed.\n")
