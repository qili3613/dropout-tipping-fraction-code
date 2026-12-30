source("R/bounds.R")
set.seed(1); slope <- c(sharp = 0, average = 0)
for (even in c(FALSE, TRUE)) for (i in 1:300) { k <- sample(3:9, 1); f <- rnorm(k); h <- runif(k - 1, .02, .5); r <- runif(k, .02, .4); rho <- runif(1); s <- sample(c(-1, 1), 1)
  g <- function(p) support(model(p[1:(k - 1)], p[k:(2 * k - 1)], f), s, rho, even = even)
  b <- g(c(h, r)); step <- 1e-6
  num <- vapply(1:(2 * k - 1), function(j) { u <- c(h, r); v <- u; u[j] <- u[j] + step; v[j] <- v[j] - step; (g(u)$value - g(v)$value) / 2 / step }, 0)
  slope[1 + even] <- max(slope[1 + even], abs(num - c(b$gh, b$gr))) }
extra <- 0; same_price <- 0
for (i in 1:300) { k <- sample(4:12, 1); f <- sort(runif(k)); y <- function() list(e = rpois(k - 1, 4), w = rpois(k, 3), a = rpois(k, 1))
  z <- lapply(1:2, function(v) { u <- y(); arm(c(u, list(n = sum(unlist(u)) + 5, k = k)), f) }); rho <- runif(1)
  for (s in c(-1, 1)) { x <- z[[1]]; b <- support(x, s, rho); one <- fixed(x, s, rho, near(x, s, rho, 0)); same_price <- max(same_price, abs(one$value - b$value), abs(one$var - b$var))
    extra <- max(extra, b$value - fixed(x, s, rho, which(x$d > 0))$value) }
  e <- ends(z[[1]], z[[2]], rho); same_price <- max(same_price, abs(guard(z[[1]], z[[2]], rho, wide = 0) - e$lower + qnorm(.975) * e$se_lower)) }
other <- 0
for (i in 1:200) { k <- sample(4:9, 1); f <- sort(runif(k)); h <- runif(k - 1, .02, .5); r <- runif(k, .02, .4); rho <- runif(1); s <- sample(c(-1, 1), 1); set <- seq_len(k - 1)
  g <- function(p) fixed(model(p[1:(k - 1)], p[k:(2 * k - 1)], f, rep(1, k - 1), rep(1, k)), s, rho, set); u <- c(h, r)
  num <- vapply(seq_along(u), function(j) { a <- b <- u; a[j] <- a[j] + 1e-6; b[j] <- b[j] - 1e-6; (g(a)$value - g(b)$value) / 2e-6 }, numeric(k - 1))
  other <- max(other, abs(rowSums(num^2) / g(u)$var - 1)) }
set.seed(3); pairs <- 0; whole <- 0; changed <- 0; below <- Inf; above <- 0
while (pairs < 1000) { k <- sample(2:8, 1); y <- function() { u <- list(e = rpois(k - 1, sample(12, 1)), w = rpois(k, sample(8, 1)), a = rpois(k, 1)); arm(c(u, list(n = sum(unlist(u)) + sample(5:60, 1), k = k)), 1:k) }
  z <- lapply(1:2, function(v) y()); b <- first(z[[1]], z[[2]]); if (b == 0) next
  whole <- whole + (v1 <- guard(z[[1]], z[[2]], 1) > 0); changed <- changed + (v1 && is.finite(b)); stopifnot(limit(z[[1]], z[[2]]) == if (v1) Inf else b)
  pairs <- pairs + 1; v <- function(q) guard(z[[1]], z[[2]], q); below <- min(below, vapply(seq(0, min(1, b - 1e-7), length.out = 600), v, 0))
  if (is.finite(b)) above <- max(above, min(vapply(pmin(1, b + c(0, 1e-9, 1e-8, 1e-7)), v, 0))) }
missed <- arm(list(k = 2, n = 85, w = c(3, 10), e = 0, a = c(0, 0)), 1:2); other_arm <- arm(list(k = 2, n = 85, w = c(0, 0), e = 13, a = c(0, 0)), 1:2)
stopifnot(below > 0, above < 1e-6, abs(first(missed, other_arm) - 0.45114043) < 1e-7, limit(missed, other_arm) == Inf)
out <- data.frame(check = c("derivative gap, worst choice", "derivative gap, average choice", "single price against best price", "amount by which any other price beats the best", "relative variance gap at other prices, against numerical derivatives", "smallest curve value below the limit found by the search", "largest curve value just above the limit", "pairs of samples in the search check", "pairs with a positive limit at 1", "pairs in which the test at 1 changes the limit"), largest = c(slope, same_price, extra, other, below, above, pairs, whole, changed))
print(out); write.csv(out, "results/check.csv", row.names = FALSE)
