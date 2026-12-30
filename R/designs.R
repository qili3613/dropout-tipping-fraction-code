draw <- function(n, h, r, a) {
  k <- length(h) + 1
  e <- numeric(k - 1); w <- numeric(k); b <- numeric(k)
  left <- n
  for (j in 1:k) {
    w[j] <- rbinom(1, left, r[j]); left <- left - w[j]
    b[j] <- rbinom(1, left, a[j]); left <- left - b[j]
    if (j < k) { e[j] <- rbinom(1, left, h[j]); left <- left - e[j] }
  }
  list(e = e, w = w, a = b, n = n, k = k)
}
no <- rep(0, 12)
entry <- c(rep(0, 6), .1, .12, .14, .16, .19, .23)
make <- function(h1, h0, r1, r0) list(h1 = rep(h1, length.out = 11), h0 = rep(h0, length.out = 11), r1 = r1, r0 = r0)
flat <- function(x) c(0, rep(x, 11))
designs <- list(
  spread = make(.045, .055, flat(.025), flat(.025)),
  heavy = make(.05, .075, flat(.05), flat(.04)),
  early = make(.05, .07, c(.05, rep(.04, 5), rep(.005, 6)), c(.03, rep(.03, 5), rep(.005, 6))),
  crossing = make(c(rep(.06, 5), rep(.035, 6)), c(rep(.05, 5), rep(.09, 6)), flat(.045), flat(.015)),
  kink = make(.05, .0647, c(.10, rep(0, 7), .15, rep(0, 3)), c(.10, rep(0, 7), .15, rep(0, 3))))
kinkfit <- function(f, shift = 0) {
  g <- function(x) {
    d <- designs$kink; d$h0 <- rep(x, 11)
    a <- model(d$h1, d$r1, f); b <- model(d$h0, d$r0, f)
    ends(a, b, a$d[1] / sum(a$d) + shift)$lower
  }
  d <- designs$kink; d$h0 <- rep(uniroot(g, c(.05, .3), tol = 1e-13)$root, 11); d
}
truth <- function(d, f) {
  a <- model(d$h1, d$r1, f); b <- model(d$h0, d$r0, f)
  low <- function(q) ends(a, b, q)$lower
  star <- if (low(1) > 0) NA else uniroot(low, c(0, 1), tol = 1e-12)$root
  c(zero = low(0), at20 = low(.2), star = star, loss1 = sum(a$d), loss0 = sum(b$d))
}
