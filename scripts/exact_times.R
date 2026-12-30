source("R/bounds.R"); source("R/designs.R"); library(parallel); RNGkind("L'Ecuyer-CMRG")
args <- commandArgs(TRUE); reps <- as.integer(args[1]); nm <- args[3]
rate <- function(p) -log(1 - p)
law <- function(h, r) list(event = rate(c(h, h[11])), out = rate(r), shut = rate(entry))
when <- function(n, x) {
  total <- c(0, cumsum(x)); e <- rexp(n); t <- rep(Inf, n); ok <- e < total[13]
  i <- findInterval(e[ok], total, rightmost.closed = TRUE); t[ok] <- i - 1 + (e[ok] - total[i]) / x[i]; t
}
people <- function(n, l) {
  a <- when(n, l$event); b <- when(n, l$out); c <- when(n, l$shut)
  t <- pmin(a, b, c); s <- ifelse(a == t, 1, ifelse(b == t, 2, 0)); gone <- t >= 12; t[gone] <- 12; s[gone] <- 0
  list(time = t, status = s)
}
exact <- function(d) {
  star <- function(m) { cut <- function(x) 1 - exp(-rep(x, each = m) / m); k <- 12 * m
    a <- law(d$h1, d$r1); b <- law(d$h0, d$r0)
    truth(list(h1 = cut(a$event)[-k], h0 = cut(b$event)[-k], r1 = cut(a$out), r0 = cut(b$out)), (1:k) / m)["star"] }
  u <- star(300); v <- star(600); c(2 * v - u, v)
}
d <- designs[[nm]]; s <- exact(d); a <- law(d$h1, d$r1); b <- law(d$h0, d$r0); out <- NULL
set.seed(as.integer(args[2]))
for (n in c(85, 250, 1000)) {
  z <- do.call(rbind, mclapply(seq_len(reps), function(i) { p <- people(n, a); q <- people(n, b)
    unlist(lapply(c(1, 10, 30), function(w) {
      x <- try(arm(steps(p$time, p$status, w / 30, 12), seq_len(360 / w) * w / 30), TRUE)
      y <- try(arm(steps(q$time, q$status, w / 30, 12), seq_len(360 / w) * w / 30), TRUE)
      if (inherits(x, "try-error") || inherits(y, "try-error")) return(rep(NA, 6))
      e <- ends(x, y, s[1]); up <- guard(x, y, 1) > 0; p <- guard(x, y, s[1]) > 0 && first(x, y, top = s[1]) > s[1]; c(up || p, up || (e$lower > qnorm(.975) * e$se_lower && first(x, y, wide = 0, top = s[1]) > s[1]), e$lower, e$se_lower, p, exceeds(added(x, -1), added(y, 1), s[1])) })) }, mc.cores = 4))
  for (w in 1:3) { v <- z[, 6 * w - 5:0]
    out <- rbind(out, data.frame(design = nm, n, width = c(1, 10, 30)[w], reps, star = s[1], star_grid = s[2], failed = mean(is.na(v[, 1])),
      false = mean(v[, 1], na.rm = TRUE), single = mean(v[, 2], na.rm = TRUE), mean = mean(v[, 3], na.rm = TRUE), se = mean(v[, 4], na.rm = TRUE), sd = sd(v[, 3], na.rm = TRUE), first_only = mean(v[, 5], na.rm = TRUE), added = mean(v[, 6], na.rm = TRUE), row.names = NULL)) }
}
print(out, digits = 3); write.csv(out, args[4], row.names = FALSE)
