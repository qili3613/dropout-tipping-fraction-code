source("R/bounds.R"); source("R/designs.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(505)
f <- 1:12; designs$kink <- kinkfit(f); out <- NULL
for (nm in names(designs)) for (n in c(250, 1000)) { d <- designs[[nm]]; s <- truth(d, f)["star"]
  z <- unlist(mclapply(1:2000, function(i) { x <- arm(draw(n, d$h1, d$r1, no), f); y <- arm(draw(n, d$h0, d$r0, no), f)
    tipping(x, y, even = TRUE)["limit"] > s }, mc.cores = 2))
  a <- model(d$h1, d$r1, f); b <- model(d$h0, d$r0, f)
  ev <- uniroot(function(q) ends(a, b, q, TRUE)$lower, c(0, 1), tol = 1e-10)$root
  out <- rbind(out, data.frame(design = nm, n, sharp = s, even = ev, false_even = mean(z), row.names = NULL)) }
print(out, digits = 3); write.csv(out, "results/average.csv", row.names = FALSE)
