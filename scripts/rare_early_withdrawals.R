source("R/bounds.R"); source("R/designs.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(515); reps <- 4000; f <- 1:12; stay <- rep(0, 12)
law <- function(early) {
  h <- c(rep(0, 10), .05); r <- replace(replace(stay, 11, .02), 1, early); h0 <- function(v) c(rep(0, 10), v)
  list(early = early, h1 = h, r1 = r, h0 = h0(uniroot(function(v) ends(model(h, r, f), model(h0(v), stay, f), .5)$lower, c(.0001, .9999), tol = 1e-13)$root))
}
one <- function(d, n) {
  x <- try(arm(draw(n, d$h1, d$r1, stay), f), TRUE); y <- try(arm(draw(n, d$h0, stay, stay), f), TRUE)
  if (inherits(x, "try-error") || inherits(y, "try-error")) return(rep(NA, 3))
  c(x$raw$w[1] == 0, exceeds(x, y, .5), passes(x, y, .5))
}
out <- do.call(rbind, lapply(c(.005, .01, .02, .04), function(e) { d <- law(e); do.call(rbind, lapply(c(85, 250, 1000), function(n) {
  z <- do.call(rbind, mclapply(seq_len(reps), function(i) one(d, n), mc.cores = 4)); m <- colMeans(z, na.rm = TRUE)
  data.frame(early = e, n, reps, failed = mean(is.na(z[, 1])), unseen = m[1], false = m[2], added = m[3], row.names = NULL) })) }))
print(out, digits = 3); write.csv(out, "results/rare_withdrawal.csv", row.names = FALSE)
