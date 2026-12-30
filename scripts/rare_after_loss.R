source("R/bounds.R"); source("R/designs.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(414); reps <- 4000; f <- 1:12
law <- function(kind, share, early, spread) {
  h <- c(0, rep(early / spread, spread), rep(0, 9 - spread), .2); gone <- replace(no, 2, share); tip <- if (kind == "closure") .5 else 0; r <- replace(no, 11, .1)
  if (kind == "withdrawal") r <- r + gone
  g <- function(x) ends(model(h, r, f), model(c(rep(0, 10), x), no, f), tip)$lower
  list(kind = kind, share = share, early = early, spread = spread, tip = tip, h1 = h, r1 = r, a = if (kind == "closure") gone else no, h0 = c(rep(0, 10), uniroot(g, c(.0001, .9999), tol = 1e-13)$root))
}
one <- function(d, n) {
  x <- try(arm(draw(n, d$h1, d$r1, d$a), f), TRUE); y <- try(arm(draw(n, d$h0, no, d$a), f), TRUE)
  if (inherits(x, "try-error") || inherits(y, "try-error")) return(rep(NA, 4))
  c(sum(x$raw$e[1 + seq_len(d$spread)]) == 0, exceeds(x, y, d$tip), exceeds(added(x, -1), added(y, 1), d$tip), passes(x, y, d$tip))
}
g <- rbind(expand.grid(early = c(.02, .05, .07), share = c(.5, .75, .9), kind = c("closure", "withdrawal"), spread = 1, stringsAsFactors = FALSE),
  expand.grid(early = c(.02, .05, .07), share = c(.5, .75, .9), kind = "closure", spread = 4, stringsAsFactors = FALSE))
out <- do.call(rbind, lapply(seq_len(nrow(g)), function(v) { d <- law(g$kind[v], g$share[v], g$early[v], g$spread[v]); do.call(rbind, lapply(c(85, 250, 1000), function(n) {
  z <- do.call(rbind, mclapply(seq_len(reps), function(i) one(d, n), mc.cores = 4)); m <- colMeans(z, na.rm = TRUE)
  data.frame(kind = d$kind, share = d$share, early = d$early, spread = d$spread, tip = d$tip, n, reps, failed = mean(is.na(z[, 1])), unseen = m[1], false = m[2], first_step = m[3], added = m[4], row.names = NULL) })) }))
print(out, digits = 3); write.csv(out, "results/closure.csv", row.names = FALSE)
