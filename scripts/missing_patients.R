source("R/bounds.R"); source("R/udca_data.R"); library(parallel)
known <- code("event")[, c("trt", "time", "status")]
all180 <- rbind(known, data.frame(trt = rep(1:0, c(3, 7)), time = 1, status = 2))
one <- function(tau) {
  d <- all180; z <- qnorm(.975); early <- d$time < tau
  a <- fit(tau, 1, FALSE, d); e <- ends(a[[1]], a[[2]], c(0, 1)); g <- guarded(a[[1]], a[[2]]); p <- tipping(a[[1]], a[[2]])
  data.frame(horizon = tau, n1 = sum(d$trt == 1), n0 = sum(d$trt == 0), events1 = sum(d$status == 1 & d$trt == 1), events0 = sum(d$status == 1 & d$trt == 0),
    w1 = sum(early & d$trt == 1 & d$status == 2), w0 = sum(early & d$trt == 0 & d$status == 2), left1 = sum(!early & d$trt == 1), left0 = sum(!early & d$trt == 0),
    ref = e$lower[1], ref_lcl = e$lower[1] - z * e$se_lower[1], ref_ucl = e$lower[1] + z * e$se_lower[1], low100 = e$lower[2], lcl100 = e$lower[2] - z * e$se_lower[2],
    estimate = p[["estimate"]], limit = p[["limit"]], added = g$limit, added100 = g$at_one, added_step = g$step)
}
out <- do.call(rbind, mclapply(c(730, 1095, 1460), one, mc.cores = 3))
print(out, digits = 5); write.csv(out, "results/udca_missing.csv", row.names = FALSE)
