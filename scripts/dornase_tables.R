source("R/bounds.R")
v <- survival::rhDNase
p <- v[!duplicated(v$id), ]
new <- v[!is.na(v$ivstart) & v$ivstart > 0, ]
first <- tapply(new$ivstart, new$id, min)
p$event <- first[as.character(p$id)]
p$end <- as.numeric(p$end.dt - p$entry.dt)
p$time <- ifelse(is.na(p$event), p$end, p$event)
p$status <- ifelse(!is.na(p$event), 1, ifelse(p$end < 160, 2, 0))
stopifnot(all(p$time <= p$end))
busy <- unique(v$id[!is.na(v$ivstart) & v$ivstart <= 0])
fit <- function(d, tau) lapply(1:0, function(g) arm(steps(d$time[d$trt == g], d$status[d$trt == g], 1, tau), 1:tau))
row <- function(label, d, tau) {
  a <- fit(d, tau); e <- ends(a[[1]], a[[2]], c(0, .5, 1)); early <- d$time < tau & d$status == 2; z <- qnorm(.975)
  t <- tipping(a[[1]], a[[2]]); g <- guarded(a[[1]], a[[2]])
  data.frame(analysis = label, horizon = tau, n1 = sum(d$trt == 1), n0 = sum(d$trt == 0), event1 = sum(d$trt == 1 & d$status == 1 & d$time < tau),
    event0 = sum(d$trt == 0 & d$status == 1 & d$time < tau), w1 = sum(early & d$trt == 1), w0 = sum(early & d$trt == 0),
    ref = e$lower[1], ref_lcl = e$lower[1] - z * e$se_lower[1], ref_ucl = e$lower[1] + z * e$se_lower[1], low50 = e$lower[2], low100 = e$lower[3],
    lcl100 = e$lower[3] - z * e$se_lower[3], limit = t["limit"], added = g$limit, added100 = g$at_one, added_step = g$step, row.names = NULL)
}
all <- p; all$status[all$status == 0] <- 2
out <- rbind(row("Withdrawals", p, 160), row("Without 6 patients on antibiotics at entry", p[!p$id %in% busy, ], 160),
  row("Withdrawals", p, 120), row("All losses before 168 days", all, 168))
print(out, digits = 4); write.csv(out, "results/dnase.csv", row.names = FALSE)
