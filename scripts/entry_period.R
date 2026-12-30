library(survival); source("R/bounds.R"); source("R/udca_data.R")
late <- as.numeric(u$entry.dt > median(u$entry.dt))
first <- min(u$time[u$status == 0])
go <- function(kind) { e <- u$status == kind & u$time <= 730; m <- summary(coxph(Surv(pmin(u$time, 730), e) ~ late + strata(u$trt)))
  n <- function(g, l) sum(e[u$trt == g & late == l])
  data.frame(what = c("event", "withdrawal")[kind], active_early = n(1, 0), active_late = n(1, 1), placebo_early = n(0, 0), placebo_late = n(0, 1),
    ratio = m$conf.int["late", 1], low = m$conf.int["late", 3], high = m$conf.int["late", 4], first_closure = first) }
out <- rbind(go(1), go(2)); print(table(u$trt, late)); print(out); write.csv(out, "results/drift.csv", row.names = FALSE)
