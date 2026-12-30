source("R/bounds.R"); source("R/designs.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(808); f <- 1:12
exact <- function(p, n, tip = .9) {
  g <- expand.grid(i = 0:(n - 1), j = 0:n); a <- g$i / n; b <- g$j / n
  above <- function(q) b - q * a > qnorm(.975) * sqrt((b * (1 - b) + q^2 * a * (1 - a)) / n)
  ok <- above(tip) | above(1)
  sum(dbinom(g$i[ok], n, p) * dbinom(g$j[ok], n, tip * p))
}
tail <- expand.grid(n = c(85, 250, 1000), withdrawal = c(.95, .8, .6, .4, .2)); tail$false <- mapply(exact, tail$withdrawal, tail$n)
print(tail); write.csv(tail, "results/tail.csv", row.names = FALSE)
solve0 <- function(d, q) { g <- function(x) { b <- d; b$h0 <- d$h0 * x; ends(model(b$h1, b$r1, f), model(b$h0, b$r0, f), q)$lower }
  d$h0 <- d$h0 * uniroot(g, c(.2, 9), tol = 1e-13)$root; d }
double <- function() { d <- designs$kink; a <- model(d$h1, d$r1, f); q <- a$d[1] / sum(a$d)
  g <- function(r) { b <- d; b$r0[9] <- r; b <- solve0(b, q); y <- model(b$h0, b$r0, f); y$d[1] / sum(y$d) - q }
  d$r0[9] <- uniroot(g, c(.01, .6), tol = 1e-12)$root; solve0(d, q) }
tied <- designs$heavy; tied$h0 <- c(rep(0, 5), rep(.12, 6))
level <- tied; level$h0 <- c(rep(.12, 6), rep(0, 5)); level$r1 <- no; almost <- level; almost$h0[7:11] <- .002
early <- function(d) { b <- model(d$h0, d$r0, f); sum(b$d[b$up > 1e-12]) / sum(b$d) }
near0 <- function(n, side) { a <- model(designs$kink$h1, designs$kink$r1, f); q <- a$d[1] / sum(a$d); kinkfit(f, side * sqrt(q * (1 - q) / n / sum(a$d))) }
cases <- list(
  "Tip at 0" = function(n) solve0(designs$heavy, 0), "Tip at 1" = function(n) solve0(within(designs$heavy, { r1[12] <- 0; r0[12] <- 0 }), 1),
  "Ties in the control arm" = function(n) solve0(tied, .4), "Gap in both arms" = function(n) double(),
  "Just below a gap" = function(n) near0(n, -1), "Just above a gap" = function(n) near0(n, 1),
  "Tip at 0.9" = function(n) solve0(designs$heavy, .9), "Tip at 0.95" = function(n) solve0(designs$heavy, .95),
  "Zero from the tip to 1" = function(n) solve0(level, 1), "Nearly zero from the tip to 1" = function(n) solve0(almost, .9))
out <- NULL
for (nm in names(cases)) for (n in c(100, 250, 1000)) { d <- cases[[nm]](n)
  s <- switch(nm, "Tip at 0" = 0, "Tip at 1" = 1, "Zero from the tip to 1" = early(d), truth(d, f)["star"])
  z <- do.call(rbind, mclapply(1:4000, function(i) { x <- try(arm(draw(n, d$h1, d$r1, entry), f), TRUE); y <- try(arm(draw(n, d$h0, d$r0, entry), f), TRUE)
    if (inherits(x, "try-error") || inherits(y, "try-error")) return(rep(NA, 4))
    up <- guard(x, y, 1) > 0; p <- guard(x, y, s) > 0; q <- guard(x, y, s, wide = 0) > 0; p <- p && first(x, y, top = s) > s; c(p, up || p, up || (q && first(x, y, wide = 0, top = s) > s), passes(x, y, s)) }, mc.cores = 4))
  out <- rbind(out, data.frame(case = nm, n, reps = 4000, tip = s, failed = mean(is.na(z[, 1])), first_only = mean(z[, 1], na.rm = TRUE), false = mean(z[, 2], na.rm = TRUE), single = mean(z[, 3], na.rm = TRUE), added = mean(z[, 4], na.rm = TRUE), row.names = NULL)) }
print(out); write.csv(out, "results/stress.csv", row.names = FALSE)
