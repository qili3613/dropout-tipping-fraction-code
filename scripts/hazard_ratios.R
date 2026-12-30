source("R/bounds.R"); source("R/udca_data.R")
a <- fit(730, 1); rho <- tipping(a[[1]], a[[2]])["limit"]
high <- uniroot(function(r) needed(a[[1]], r) - rho, c(1, 1 / max(a[[1]]$h)))$root
low <- uniroot(function(r) needed(a[[2]], r) - rho, c(.01, .999))$root
b <- fit(1460, 1, TRUE); e <- tipping(b[[1]], b[[2]], even = TRUE)["limit"]
v <- survival::rhDNase; v <- v[!duplicated(v$id), ]
out <- data.frame(quantity = c("limit at 2 years", "largest hazard ratio, active", "smallest hazard ratio, placebo", "limit from average choice, 4 years, all losses", "followed at least 160 days, second trial"),
  value = c(rho, high, low, e, mean(v$end.dt - v$entry.dt >= 160)))
print(out); write.csv(out, "results/ratios.csv", row.names = FALSE)
