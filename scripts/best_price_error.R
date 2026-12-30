source("R/bounds.R"); source("R/designs.R"); set.seed(4)
size <- function(h1, h0, r1, r0, f, n = 1) {
  mk <- function(h, r) {
    x <- model(h, r, f); k <- length(f)
    y1 <- x$reach[-k] * (1 - r[-k]); x$vh <- h * (1 - h) / y1; x$vr <- r * (1 - r) / x$reach; x }
  a <- mk(h1, r1); b <- mk(h0, r0)
  Z <- matrix(rnorm(2e5 * (4 * length(f) - 2)), 2e5)
  grad <- function(z1, z0, q) { u <- support(a, -1, q, z1); v <- support(b, 1, q, z0)
    c(u$gh * sqrt(a$vh), u$gr * sqrt(a$vr), v$gh * sqrt(b$vh), v$gr * sqrt(b$vr)) }
  worst <- 0
  o <- order(-a$down); o <- o[a$d[o] > 0]; cum <- cumsum(a$d[o]) / sum(a$d)
  for (i in seq_len(length(o) - 1)) {
    q <- cum[i]; z <- a$down[o[i + 0:1]]
    G <- cbind(grad(z[1], NULL, q), grad(z[2], NULL, q))
    s <- sqrt(colSums(G^2)); T <- Z %*% G
    worst <- max(worst, mean(pmax(T[, 1], T[, 2]) > 1.959964 * ifelse(T[, 1] > T[, 2], s[1], s[2])))
  }
  worst
}
d <- kinkfit(1:12); own <- size(d$h1, d$h0, d$r1, d$r0, 1:12)
res <- replicate(150, { k <- 6; r <- function() ifelse(runif(k) < .5, 0, runif(k, 0, .5)); r1 <- r(); if (sum(r1 > 0) < 2) r1[c(1, 4)] <- c(.2, .4)
  size(runif(k - 1, .01, .3), runif(k - 1, .01, .3), r1, r(), 1:k) })
out <- data.frame(quantity = c("Kink design", "random laws, median", "random laws, largest"), error = c(own, median(res), max(res)))
print(out); write.csv(out, "results/kink.csv", row.names = FALSE)
