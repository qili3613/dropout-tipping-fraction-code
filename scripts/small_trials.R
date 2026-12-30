source("R/bounds.R"); source("R/designs.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(606); f <- 1:12
out <- NULL
for (nm in c("spread", "heavy")) for (n in c(20, 40)) { d <- designs[[nm]]; s <- truth(d, f)["star"]
  z <- do.call(rbind, mclapply(1:20000, function(i) { x <- try(arm(draw(n, d$h1, d$r1, entry), f), TRUE); y <- try(arm(draw(n, d$h0, d$r0, entry), f), TRUE)
    if (inherits(x, "try-error") || inherits(y, "try-error")) return(c(NA, NA))
    c(exceeds(x, y, s), passes(x, y, s)) }, mc.cores = 4))
  out <- rbind(out, data.frame(design = nm, n, reps = 20000, failed = mean(is.na(z[, 1])), false_given_ok = mean(z[, 1], na.rm = TRUE), false_all = sum(z[, 1], na.rm = TRUE) / 20000, added_given_ok = mean(z[, 2], na.rm = TRUE), row.names = NULL)) }
print(out); write.csv(out, "results/small.csv", row.names = FALSE)
