source("R/bounds.R"); source("R/udca_data.R")
set.seed(9); tau <- 1460
go <- function(rho, lump, B = 400) {
  a <- fit(tau, 1, lump)
  draw <- function() { v <- sapply(1:0, function(g) { d <- u[u$trt == g, ]
    pool <- which(d$time < tau & (d$status == 2 | (lump & d$status == 0)))
    pick <- pool[sample.int(length(pool), floor(rho * length(pool) + runif(1)))]
    e <- d$status == 1; t <- d$time
    if (g == 1) { e[pick] <- TRUE; t[pick] <- t[pick] + 1 } else { e[pick] <- FALSE; t[pick] <- if (lump) 1e5 else as.numeric(close - d$entry.dt)[pick] }
    rm2(t, e, tau) }); v[1] - v[2] }
  z <- replicate(B, draw())
  c(rho = rho, lump = lump, sharp = ends(a[[1]], a[[2]], rho)$lower, even = ends(a[[1]], a[[2]], rho, TRUE)$lower, landmark_mean = mean(z), landmark_min = min(z), landmark_max = max(z))
}
tab <- as.data.frame(do.call(rbind, Map(go, c(0, .25, .5, 1, .25, .5, 1), c(F, F, F, F, T, T, T))))
print(round(tab, 1)); write.csv(tab, "results/landmark.csv", row.names = FALSE)
