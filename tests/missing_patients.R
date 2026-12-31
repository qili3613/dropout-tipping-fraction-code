u <- survival::udca
first <- do.call(pmin, c(u[c("death.dt", "tx.dt", "hprogress.dt", "varices.dt", "ascites.dt", "enceph.dt", "double.dt", "worsen.dt")], na.rm = TRUE))
kind <- ifelse(!is.na(first), "event", ifelse(u$last.dt < as.Date("1993-06-30"), "left", "closed"))
days <- as.numeric(ifelse(is.na(first), u$last.dt, first)) - as.numeric(u$entry.dt)
trials <- list(
  active = data.frame(days = c(days[u$trt == 1], rep(1, 3)), kind = c(kind[u$trt == 1], rep("left", 3))),
  placebo = data.frame(days = c(days[u$trt == 0], rep(1, 7)), kind = c(kind[u$trt == 0], rep("left", 7))))
curve <- function(d, weight, tau) {
  at <- sort(unique(d$days[d$days < tau & d$kind != "closed"]))
  risk <- vapply(at, function(s) sum(weight[d$days >= s]), 0)
  failed <- vapply(at, function(s) sum(weight[d$days == s & d$kind == "event"]), 0)
  gone <- vapply(at, function(s) sum(weight[d$days == s & d$kind == "left"]), 0)
  alive <- cumprod(1 - failed / risk)
  after <- risk - failed
  leave <- ifelse(after > 0, gone / pmax(after, 1e-300), 0)
  here <- alive * cumprod(c(1, 1 - leave[-length(leave)]))
  area <- rev(cumsum(rev(alive * diff(c(at, tau)))))
  list(at = at, mean = at[1] + area[1], mass = here * leave, rest = at + area / alive)
}
parts <- function(d, weight, tau, active, order = NULL) {
  v <- curve(d, weight, tau)
  keep <- which(vapply(v$at, function(s) any(d$days == s & d$kind == "left"), TRUE))
  mass <- v$mass[keep]
  stake <- if (active) v$rest[keep] - (v$at[keep] + 1) else tau - v$rest[keep]
  if (is.null(order)) order <- order(-stake)
  mass <- mass[order]; stake <- stake[order]
  before <- c(0, cumsum(mass)[-length(mass)])
  spent <- c(0, cumsum(mass * stake)[-length(mass)])
  list(order = order, share = cumsum(mass) / sum(mass), mean = v$mean, fixed = spent - before * stake, slope = sum(mass) * stake)
}
slopes <- function(d, tau, active) {
  n <- nrow(d); one <- rep(1, n); base <- parts(d, one, tau, active); h <- 1e-5
  move <- lapply(seq_len(n), function(i) {
    w <- one; w[i] <- 1 + h; up <- parts(d, w, tau, active, base$order)
    w[i] <- 1 - h; down <- parts(d, w, tau, active, base$order)
    lapply(c("mean", "fixed", "slope"), function(k) (up[[k]] - down[[k]]) / (2 * h))
  })
  m <- sum(d$kind == "left" & d$days < tau)
  list(base = base, mean = vapply(move, function(x) x[[1]], 0), fixed = do.call(rbind, lapply(move, `[[`, 2)), slope = do.call(rbind, lapply(move, `[[`, 3)), room = log(max(m, 2)) / max(m, 2))
}
side <- function(s, rho, active, wide = 1) {
  b <- s$base; r <- wide * sqrt(rho * (1 - rho) * s$room)
  pick <- function(q) which(b$share >= min(max(q, 0), 1) - 1e-12)[1]
  set <- pick(rho - r):pick(rho + r); sign <- if (active) 1 else -1
  value <- sign * b$mean - b$fixed[set] - rho * b$slope[set]
  change <- sign * s$mean - s$fixed[, set, drop = FALSE] - rho * s$slope[, set, drop = FALSE]
  list(value = value, var = colSums(change^2))
}
lower <- function(s1, s0, rho) {
  a <- side(s1, rho, TRUE); b <- side(s0, rho, FALSE)
  min(outer(a$value, b$value, "+") - qnorm(.975) * sqrt(outer(a$var, b$var, "+")))
}
saved <- read.csv("results/udca_missing.csv")
for (tau in c(730, 1095, 1460)) {
  s1 <- slopes(trials$active, tau, TRUE); s0 <- slopes(trials$placebo, tau, FALSE)
  worst <- side(s1, 1, TRUE, 0)$value + side(s0, 1, FALSE, 0)$value
  lcl <- lower(s1, s0, 1)
  grid <- seq(0, 1, by = 1e-4)
  ell <- vapply(grid, function(q) lower(s1, s0, q), 0)
  found <- if (lcl > 0) Inf else grid[which(ell <= 0)[1]]
  r <- saved[saved$horizon == tau, ]
  cat(tau, "days: worst case", round(worst, 3), "against", round(r$low100, 3), "| lower limit", round(lcl, 3), "against", round(r$lcl100, 3), "| tipping limit", found, "against", round(r$limit, 5), "\n")
  stopifnot(abs(worst - r$low100) < 1e-6, abs(lcl - r$lcl100) < 1e-3, found >= r$limit - 1e-9, found - r$limit <= 1.01e-4)
}
