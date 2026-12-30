source("R/bounds.R"); source("R/udca_data.R")
chosen <- function(x, s, rho) {
  k <- x$k; j <- which(x$d > 0)
  mass <- NULL; stake <- NULL
  for (i in j) { l <- i:k; h <- c(x$h, 1)[l]
    mass <- c(mass, x$d[i] * h * cumprod(c(1, 1 - h))[seq_along(h)])
    stake <- c(stake, if (s > 0) max(x$f[l]) - x$f[l] else x$f[l] - min(x$f[l])) }
  o <- order(-stake); b <- rho * sum(x$d)
  sum(pmin(mass[o], pmax(0, b - c(0, cumsum(mass[o])[-length(o)]))) * stake[o])
}
out <- do.call(rbind, lapply(list(c(730, 0), c(1460, 0), c(1460, 1)), function(v) { a <- fit(v[1], 1, v[2] == 1)
  do.call(rbind, lapply(c(.1, .25, .5, 1), function(q) data.frame(horizon = v[1], lump = v[2] == 1, rho = q, time = ends(a[[1]], a[[2]], q)$lower,
    prognosis = ends(a[[1]], a[[2]], 0)$lower - chosen(a[[1]], -1, q) - chosen(a[[2]], 1, q)))) }))
print(out, digits = 4); write.csv(out, "results/selected.csv", row.names = FALSE)
