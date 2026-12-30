source("R/bounds.R"); source("R/designs.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(212); reps <- 4000
law <- function(early, k, small = 0, tip = .5) {
  h <- rep(small, k - 1); h[c(1, k - 1)] <- c(early, .20); r <- rep(small, k); r[k - 1] <- .10; r0 <- rep(small, k)
  h0 <- function(x) c(rep(small, k - 2), x)
  list(h1 = h, r1 = r, r0 = r0, k = k, early = early,
    h0 = h0(uniroot(function(x) ends(model(h, r, 1:k), model(h0(x), r0, 1:k), tip)$lower, c(.0001, .9999), tol = 1e-13)$root),
    null = h0(uniroot(function(x) model(h0(x), 0 * r, 1:k)$m[1] - model(h, 0 * r, 1:k)$m[1], c(.0001, .9999), tol = 1e-13)$root))
}
one <- function(d, n) {
  f <- 1:d$k; stay <- rep(0, d$k)
  x <- try(arm(draw(n, d$h1, d$r1, stay), f), TRUE); y <- try(arm(draw(n, d$h0, d$r0, stay), f), TRUE)
  if (inherits(x, "try-error") || inherits(y, "try-error")) return(rep(NA, 5))
  e <- ends(arm(draw(n, d$h1, stay, stay), f), arm(draw(n, d$null, stay, stay), f), 0)
  c(guard(x, y, 1) > 0, first(x, y, top = .5) > .5, limit(x, y, top = .5) > .5, passes(x, y, .5), e$lower > qnorm(.975) * e$se_lower)
}
cases <- c(lapply(c(.002, .005, .01, .02, .03), law, k = 22), lapply(c(.005, .01, .02, .04), law, k = 12), list(law(.01, 22, .0001)))
out <- do.call(rbind, lapply(cases, function(d) do.call(rbind, lapply(c(85, 250, 1000), function(n) {
  z <- do.call(rbind, mclapply(seq_len(reps), function(i) one(d, n), mc.cores = 4)); m <- colMeans(z, na.rm = TRUE)
  data.frame(steps = d$k, early = d$early, elsewhere = max(d$r0), n, reps, unseen = (1 - d$early)^n, failed = mean(is.na(z[, 1])), at_one = m[1], first_only = m[2], false = m[3], added = m[4], ordinary = m[5], row.names = NULL) }))))
print(out, digits = 3); write.csv(out, "results/rare.csv", row.names = FALSE)
g <- expand.grid(i = 0:84, j = 0:85); a <- g$i / 85; b <- g$j / 85
ok <- b - a > qnorm(.975) * sqrt((a * (1 - a) + b * (1 - b)) / 85)
stopifnot(abs(sum((.99^85 * dbinom(g$i, 85, .28) * dbinom(g$j, 85, .4476))[ok]) - .26961) < 1e-5)
