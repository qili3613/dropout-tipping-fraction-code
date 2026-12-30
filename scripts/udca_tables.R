source("R/bounds.R"); source("R/udca_data.R")
line <- function(tau, lump, d = u) {
  z <- qnorm(.975)
  a <- fit(tau, 1, lump, d); e <- ends(a[[1]], a[[2]], c(0, .1, .25, .5, 1)); tip <- tipping(a[[1]], a[[2]]); g <- guarded(a[[1]], a[[2]])
  early <- d$time < tau
  data.frame(horizon = tau, lump, w1 = sum(early & d$trt == 1 & d$status == 2), w0 = sum(early & d$trt == 0 & d$status == 2),
    c1 = sum(early & d$trt == 1 & d$status == 0), c0 = sum(early & d$trt == 0 & d$status == 0),
    left1 = sum(!early & d$trt == 1), left0 = sum(!early & d$trt == 0),
    D1 = sum(a[[1]]$d), D0 = sum(a[[2]]$d), ref = e$lower[1], ref_lcl = e$lower[1] - z * e$se_lower[1], ref_ucl = e$lower[1] + z * e$se_lower[1],
    low25 = e$lower[3], low50 = e$lower[4], low100 = e$lower[5], lcl100 = e$lower[5] - z * e$se_lower[5],
    up100 = e$upper[5], tip = tip[1], limit = tip[2], single = tip[3], crossing = first(a[[1]], a[[2]]), added = g$limit, added100 = g$at_one, added_step = g$step, row.names = NULL)
}
rows <- do.call(rbind, lapply(c(730, 1095, 1460), function(tau) rbind(line(tau, FALSE), line(tau, TRUE))))
print(rows, digits = 4); write.csv(rows, "results/udca.csv", row.names = FALSE)
rules <- do.call(rbind, lapply(c("event", "earlier", "visit"), function(r) { d <- code(r)
  cbind(rule = r, events1 = sum(d$status == 1 & d$trt == 1), events0 = sum(d$status == 1 & d$trt == 0), rbind(line(730, FALSE, d), line(1460, FALSE, d), line(1460, TRUE, d))) }))
print(rules, digits = 4); write.csv(rules, "results/udca_rules.csv", row.names = FALSE)
g <- do.call(rbind, lapply(c(1, 10, 30, 60, 90), function(w) { t <- 1440
  a <- fit(t, w); b <- fit(t, w, TRUE); x <- ends(a[[1]], a[[2]], c(0, 1)); y <- tipping(b[[1]], b[[2]])
  data.frame(width = w, ref = x$lower[1], low100 = x$lower[2], lcl100 = x$lower[2] - qnorm(.975) * x$se_lower[2], only = tipping(a[[1]], a[[2]])[2], lumped_limit = y[2], row.names = NULL) }))
print(g, digits = 4); write.csv(g, "results/udca_grid.csv", row.names = FALSE)
a <- fit(1460, 1); m <- sapply(c(.5, .8, 1.25, 1.5, 2, 3, 5, 10), function(r) c(r, needed(a[[1]], r), needed(a[[2]], r)))
print(round(t(m), 3)); write.csv(setNames(as.data.frame(t(m)), c("ratio", "active", "placebo")), "results/udca_ratio.csv", row.names = FALSE)
