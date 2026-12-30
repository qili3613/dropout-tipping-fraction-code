source("R/bounds.R"); set.seed(909); out <- NULL; gap <- 0
for (i in 1:300) {
  k <- sample(3:10, 1); f <- rnorm(k); h <- runif(k - 1, 0, .5); r <- runif(k, 0, .4) * (runif(k) < .7); a <- runif(k, 0, .3)
  e <- numeric(k - 1); w <- numeric(k); b <- numeric(k); left <- 1000
  for (j in 1:k) { w[j] <- left * r[j]; left <- left - w[j]; b[j] <- left * a[j]; left <- left - b[j]; if (j < k) { e[j] <- left * h[j]; left <- left - e[j] } }
  rho <- c(0, 1, runif(1))[sample(3, 1)]; s <- sample(c(-1, 1), 1)
  v <- support(arm(list(e = e, w = w, a = b, n = 1000, k = k), f), s, rho)$value
  gap <- max(gap, abs(v - support(model(h, r, f), s, rho)$value))
  pad <- function(x) paste(format(x, digits = 17, trim = TRUE), collapse = " ")
  out <- rbind(out, data.frame(k, rho = format(rho, digits = 17), s, value = format(v, digits = 17), f = pad(f), h = pad(h), r = pad(r)))
}
print(gap); write.csv(out, "results/laws.csv", row.names = FALSE)
