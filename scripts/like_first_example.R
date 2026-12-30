source("R/bounds.R"); source("R/designs.R"); share <- function(x, g) sum(x$d[g > 1e-9]) / sum(x$d); source("R/udca_data.R")
library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(313); reps <- 4000; width <- 30; block <- 3
law <- function(tau) lapply(1:0, function(g) {
  x <- steps(u$time[u$trt == g], u$status[u$trt == g], width, tau); k <- x$k; y2 <- numeric(k); y1 <- numeric(k); left <- x$n
  for (j in 1:k) { y2[j] <- left; left <- left - x$w[j]; y1[j] <- left; left <- left - x$a[j]; if (j < k) { b <- left; left <- left - x$e[j]; y1[j] <- y1[j]; attr(y1, "b") <- c(attr(y1, "b"), b) } }
  b <- attr(y1, "b"); part <- (seq_len(k) - 1) %/% block; pool <- function(a, b) { p <- part[seq_along(a)]; (tapply(a, p, sum) / tapply(b, p, sum))[as.character(p)] }
  list(h = unname(pool(x$e, b)), r = unname(pool(x$w, y2)), a = unname(pool(x$a, as.numeric(y1))), n = x$n, k = k)
})
out <- NULL
for (tau in c(720, 1440)) { base <- law(tau); f <- width * seq_len(base[[1]]$k); tip <- if (tau == 720) .456 else 1
  aim <- tip; usual <- mean(c(base[[1]]$h[1:6], base[[2]]$h[1:6]))
  for (times in c(0, .5, 1, 2)) { p <- base[[1]]; q <- base[[2]]; if (times > 0) p$h[1:6] <- usual * times else p$h[1:3] <- 0
    gap <- function(s, v = aim, keep = 1) ends(model(p$h, p$r * keep, f), model(pmin(.9, q$h * s), q$r * keep, f), v)$lower
    if (gap(.05) > 0 || gap(5) < 0) next
    h0 <- q$h * uniroot(gap, c(.05, 5), tol = 1e-12)$root; xx <- model(p$h, p$r, f); yy <- model(h0, q$r, f); tip <- if (aim < 1) aim else max(share(xx, xx$down), share(yy, yy$up)); null <- q$h * uniroot(function(s) gap(s, 0, 0), c(.05, 5), tol = 1e-12)$root
    z <- do.call(rbind, mclapply(seq_len(reps), function(i) {
      x <- try(arm(draw(p$n, p$h, p$r, p$a), f), TRUE); y <- try(arm(draw(q$n, h0, q$r, q$a), f), TRUE)
      s <- try(arm(draw(p$n, p$h, 0 * p$r, p$a), f), TRUE); t <- try(arm(draw(q$n, null, 0 * q$r, q$a), f), TRUE)
      if (inherits(x, "try-error") || inherits(y, "try-error") || inherits(s, "try-error") || inherits(t, "try-error")) return(rep(NA, 3))
      e <- ends(s, t, 0); c(exceeds(x, y, tip), passes(x, y, tip), e$lower > qnorm(.975) * e$se_lower) }, mc.cores = 4))
    m <- colMeans(z, na.rm = TRUE)
    out <- rbind(out, data.frame(horizon = tau, tip, times, early = 1 - prod(1 - p$h[1:6]), first90 = 1 - prod(1 - p$h[1:3]), failed = mean(is.na(z[, 1])), false = m[1], added = m[2], ordinary = m[3], row.names = NULL)) } }
print(out, digits = 3); write.csv(out, "results/like_example.csv", row.names = FALSE)
