# Standardized nuisance half-widths at total trimming level .2.
# For equal weights on two axes, the uniform part is triangular.
for (w in c(.05, .10)) {
  variance <- 1 - w + 400 * w / 3
  half <- function(G) uniroot(function(t) (1 - w) * pnorm(t) + w * G(t) - .90,
                             c(0, 3), tol = 1e-12)$root / sqrt(variance)
  out <- c(axis = half(function(t) .5 + t / 40),
           diagonal = half(function(t) .5 + sqrt(2) * t / 40 - t^2 / 1600))
  stopifnot(out[[1]] > out[[2]])
  if (w == .10) stopifnot(all(round(out,4)==c(.4124,.4089)))
  print(c(contamination=w,out),digits=10)
}
