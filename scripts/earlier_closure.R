source("R/bounds.R"); source("R/udca_data.R"); library(parallel)
stop_at <- function(d, day) {
  end <- d$entry.dt + d$time
  late <- end > day | (end == day & d$status != 1)
  d$time[late] <- as.numeric(day - d$entry.dt[late])
  d$status[late] <- 0
  d
}
day <- as.Date("1992-05-31")
one <- function(rule, tau) {
  d <- stop_at(code(rule), day); z <- qnorm(.975); early <- d$time < tau
  a <- fit(tau, 1, FALSE, d); e <- ends(a[[1]], a[[2]], c(0, 1)); g <- guarded(a[[1]], a[[2]])
  data.frame(rule, horizon = tau, events1 = sum(d$status == 1 & d$trt == 1), events0 = sum(d$status == 1 & d$trt == 0),
    w1 = sum(early & d$trt == 1 & d$status == 2), w0 = sum(early & d$trt == 0 & d$status == 2), left1 = sum(!early & d$trt == 1), left0 = sum(!early & d$trt == 0),
    ref = e$lower[1], ref_lcl = e$lower[1] - z * e$se_lower[1], ref_ucl = e$lower[1] + z * e$se_lower[1], low100 = e$lower[2], lcl100 = e$lower[2] - z * e$se_lower[2],
    limit = limit(a[[1]], a[[2]]), added = g$limit, added100 = g$at_one, added_step = g$step)
}
j <- expand.grid(horizon = c(730, 1095, 1460), rule = c("event", "visit"), stringsAsFactors = FALSE)
out <- do.call(rbind, mclapply(seq_len(nrow(j)), function(v) one(j$rule[v], j$horizon[v]), mc.cores = 4, mc.preschedule = FALSE))
print(out, digits = 4); write.csv(out, "results/udca_closure.csv", row.names = FALSE)
first <- code("event"); late <- first$status == 1 & first$entry.dt + first$time > day
print(tapply(late, first$trt, sum)); print(table(first$trt, first$status))
by_day <- do.call(rbind, lapply(as.character(seq(as.Date("1992-04-30"), as.Date("1992-05-31"), 1)), function(s) {
  d <- stop_at(code("event"), as.Date(s)); a <- try(fit(1460, 1, FALSE, d), TRUE); ok <- !inherits(a, "try-error")
  e <- if (ok) ends(a[[1]], a[[2]], 1) else data.frame(lower = NA, se_lower = NA)
  data.frame(day = s, longest0 = max(d$time[d$trt == 0]), left1 = sum(d$time >= 1460 & d$trt == 1), left0 = sum(d$time >= 1460 & d$trt == 0), low100 = e$lower, lcl100 = e$lower - qnorm(.975) * e$se_lower)
}))
print(by_day, digits = 4); write.csv(by_day, "results/udca_closure_days.csv", row.names = FALSE)
