source("R/bounds.R"); source("R/designs.R"); set.seed(303); f <- 1:12
both <- function(d, q, n) {
  a <- model(d$h1, d$r1, f); b <- model(d$h0, d$r0, f)
  size <- function(x, u) list(h = x$h * (1 - x$h) / (n * x$reach[-12] * (1 - x$r[-12])), r = x$r * (1 - x$r) / (n * x$reach))
  p <- size(a); s <- size(b)
  g <- vapply(c(q, 1), function(u) { v <- support(a, -1, u); w <- support(b, 1, u)
    c(v$gh * sqrt(p$h), v$gr * sqrt(p$r), w$gh * sqrt(s$h), w$gr * sqrt(s$r)) }, numeric(46))
  se <- sqrt(colSums(g^2)); rho <- min(1, sum(g[, 1] * g[, 2]) / prod(se)); shift <- ends(a, b, 1)$lower / se[2]
  z <- qnorm(.975)
  if (rho > 1 - 1e-9) return(c(max(.025, pnorm(shift - z)), se[2] / se[1]))
  c(.025 + integrate(function(t) dnorm(t) * pnorm((z - shift - rho * t) / sqrt(1 - rho^2), lower.tail = FALSE), -8, z, rel.tol = 1e-8)$value, se[2] / se[1])
}
out <- NULL
while (is.null(out) || max(out$law) < 300) {
  d <- list(h1 = runif(11, 0, .12), h0 = runif(11, .02, .15), r1 = runif(12, 0, runif(1, .02, .3)), r0 = runif(12, 0, runif(1, .02, .3)))
  if (runif(1) < .5) { u <- sample(4:11, 1); d$h0[u:11] <- d$h0[u:11] * 10^-runif(1, 1, 4) }
  if (runif(1) < .3) d$r1[] <- 0
  law <- if (is.null(out)) 1 else max(out$law) + 1; done <- FALSE
  for (q in c(.3, .5, .7, .8, .9, .95, .99)) {
    g <- function(x) ends(model(d$h1, d$r1, f), model(pmin(d$h0 * x, .9), d$r0, f), q)$lower
    if (g(.01) > 0 || g(6) < 0) next
    e <- d; e$h0 <- pmin(d$h0 * uniroot(g, c(.01, 6), tol = 1e-13)$root, .9); done <- TRUE
    for (n in c(100, 250, 1000, 10000)) { v <- both(e, q, n); out <- rbind(out, data.frame(law, q, n, either = v[1], ratio = v[2])) }
  }
}
print(aggregate(either ~ n + q, out, function(v) c(median(v), max(v))), digits = 4); print(out[order(-out$either), ][1:8, ])
s <- do.call(rbind, by(out, list(out$n, out$q), function(v) data.frame(n = v$n[1], tip = v$q[1], laws = nrow(v), median = median(v$either), largest = max(v$either))))
write.csv(s, "results/near_one.csv", row.names = FALSE)
