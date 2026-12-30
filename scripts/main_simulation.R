source("R/bounds.R"); source("R/designs.R")
library(parallel); RNGkind("L'Ecuyer-CMRG")
args <- commandArgs(TRUE); reps <- as.integer(args[1]); seed <- as.integer(args[2])
f <- 1:12
designs$kink <- kinkfit(f)
lowband <- function(x, y, top, M = 1000) {
  q <- seq(0, top, by = .02)
  G <- vapply(q, function(u) { a <- support(x, -1, u); b <- support(y, 1, u)
    c(a$gh * sqrt(x$vh), a$gr * sqrt(x$vr), b$gh * sqrt(y$vh), b$gr * sqrt(y$vr)) }, numeric(46))
  G <- sweep(G, 2, sqrt(colSums(G^2)), "/")
  E <- matrix(rnorm(46 * M), M)
  crit <- quantile(do.call(pmax, as.data.frame(E %*% G)), .975, names = FALSE)
  e <- ends(x, y, q)
  list(crit = crit, q = q, pass = e$lower > crit * e$se_lower)
}
wald <- function(x, y, star) {
  low <- function(q) ends(x, y, q)$lower
  if (low(0) <= 0) return(FALSE)
  if (low(1) > 0) return(NA)
  t <- uniroot(low, c(0, 1), tol = 1e-7)$root
  slope <- support(x, -1, t)$price * sum(x$d) + support(y, 1, t)$price * sum(y$d)
  t - 1.959964 * ends(x, y, t)$se_lower / slope > star
}
one <- function(d, n, star, cut) {
  a <- if (cut) entry else no
  X <- draw(n, d$h1, d$r1, a); Y <- draw(n, d$h0, d$r0, a)
  x <- try(arm(X, f), silent = TRUE); y <- try(arm(Y, f), silent = TRUE)
  if (inherits(x, "try-error") || inherits(y, "try-error")) return(rep(NA, 18))
  e <- ends(x, y, c(0, .1, .2, star))
  band <- lowband(x, y, 1); at <- c(star, .1, .2)
  t <- e$lower / e$se_lower
  above <- function(x, y, wide) { g <- vapply(at, function(q) guard(x, y, q, wide = wide), 0) > 0
    if (any(g)) g & first(x, y, wide = wide, top = max(at[g])) > at else g }
  over <- function(q, v) v > band$crit && all(band$pass[band$q < q])
  up <- guard(x, y, 1) > 0; own <- above(x, y, 1); one <- above(x, y, 0)
  y1 <- added(y, 1); more <- c(TRUE, TRUE, TRUE)
  for (j in spots(x)) if (any(more)) { x1 <- added(x, -1, j); more <- more & (guard(x1, y1, 1) > 0 | above(x1, y1, 1)) }
  c(up || own[1], over(star, t[4]), up || own[2], over(.1, t[2]), up || own[3], over(.2, t[3]), e$lower[4], e$se_lower[4], wald(x, y, star), up | one, own[1], guard(x, y, star) > 0, up, more)
}
out <- NULL
set.seed(seed)
for (nm in if (length(args) > 3) args[4] else names(designs)) for (cut in c(FALSE, TRUE)) for (n in c(100, 250, 1000)) {
  d <- designs[[nm]]; tr <- truth(d, f)
  z <- do.call(rbind, mclapply(seq_len(reps), function(i) one(d, n, tr["star"], cut), mc.cores = 2))
  bad <- sum(is.na(z[, 1])); m <- colMeans(z, na.rm = TRUE)
  out <- rbind(out, data.frame(design = nm, cutoff = cut, n, reps, failed = bad, star = tr["star"], low20 = tr["at20"],
    err_inv = m[1], err_band = m[2], pow10_inv = m[3], pow10_band = m[4], pow20_inv = m[5], pow20_band = m[6],
    bias = m[7], se = m[8], sd = sd(z[, 7], na.rm = TRUE), err_wald = m[9], err_single = m[10], pow10_single = m[11], pow20_single = m[12], first_only = m[13], point_star = m[14], at_one = m[15], err_added = m[16], pow10_added = m[17], pow20_added = m[18], row.names = NULL))
}
print(out, digits = 3); write.csv(out, args[3], row.names = FALSE)
