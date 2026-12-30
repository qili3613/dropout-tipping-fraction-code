u <- survival::udca
dates <- c("death.dt", "tx.dt", "hprogress.dt", "varices.dt", "ascites.dt", "enceph.dt", "double.dt", "worsen.dt")
event <- do.call(pmin, c(u[dates], na.rm = TRUE))
close <- as.Date("1993-06-30")
code <- function(rule) {
  known <- !is.na(event) & (rule != "visit" | event <= u$last.dt)
  u$status <- ifelse(known, 1, ifelse(u$last.dt < close, 2, 0))
  end <- if (rule == "event") event else pmin(event, u$last.dt)
  u$time <- as.numeric(as.Date(ifelse(known, end, u$last.dt)) - u$entry.dt)
  u
}
u <- code("event")
fit <- function(horizon, width, lump = FALSE, d = u) lapply(1:0, function(g) {
  d <- d[d$trt == g, ]
  s <- if (lump) ifelse(d$status == 0, 2, d$status) else d$status
  arm(steps(d$time, s, width, horizon), width * seq_len(horizon / width))
})
rm2 <- function(t, e, tau) { s <- summary(survival::survfit(survival::Surv(t, e) ~ 1), rmean = tau)$table; unname(s["rmean"]) }
