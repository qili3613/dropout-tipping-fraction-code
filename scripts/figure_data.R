source("R/bounds.R"); source("R/udca_data.R")
set.seed(31); tau <- 1460; z <- qnorm(.975)
cur <- NULL; pts <- NULL
for (lump in c(FALSE, TRUE)) { a <- fit(tau, 1, lump); q <- seq(0, 1, .01); s <- ends(a[[1]], a[[2]], q); e <- ends(a[[1]], a[[2]], q, TRUE)
  cur <- rbind(cur, data.frame(lump, rho = q, sharp = s$lower, sharp_l = vapply(q, function(r) guard(a[[1]], a[[2]], r), 0), even = e$lower, even_l = e$lower - z * e$se_lower))
  for (rho in c(.25, .5, .75)) pts <- rbind(pts, data.frame(lump, rho, value = replicate(200, { v <- sapply(1:0, function(g) { d <- u[u$trt == g, ]
    pool <- which(d$time < tau & (d$status == 2 | (lump & d$status == 0))); pick <- pool[sample.int(length(pool), floor(rho * length(pool) + runif(1)))]
    e <- d$status == 1; t <- d$time; if (g == 1) { e[pick] <- TRUE; t[pick] <- t[pick] + 1 } else { e[pick] <- FALSE; t[pick] <- if (lump) 1e5 else as.numeric(close - d$entry.dt)[pick] }; rm2(t, e, tau) }); v[1] - v[2] }))) }
write.csv(cur, "results/curve.csv", row.names = FALSE); write.csv(pts, "results/draws.csv", row.names = FALSE)
print(aggregate(value ~ rho + lump, pts, function(v) round(c(mean(v), range(v)), 1)))
