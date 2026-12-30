steps <- function(time, status, width, horizon) {
  k <- round(horizon / width)
  stopifnot(abs(k * width - horizon) < 1e-8, all(status %in% 0:2), all(time >= 0))
  eps <- 1e-9
  j <- ifelse(status == 1, pmax(1, ceiling(time / width - eps)), floor(time / width + eps))
  j <- pmin(j, k)
  e <- tabulate(j[status == 1 & j < k], k - 1)
  w <- tabulate(j[status == 2 & j < k] + 1, k)
  a <- tabulate(j[status == 0 & j < k] + 1, k)
  list(e = e, w = w, a = a, n = length(time), k = k)
}

arm <- function(x, f) {
  k <- x$k
  stopifnot(length(f) == k)
  left <- x$n
  y1 <- numeric(k - 1)
  y2 <- numeric(k)
  y2[1] <- left
  for (j in seq_len(k - 1)) {
    left <- left - x$w[j] - x$a[j]
    y1[j] <- left
    left <- left - x$e[j]
    y2[j + 1] <- left
  }
  if (any(y1 <= 0)) stop("a risk set is empty before the horizon")
  h <- x$e / y1
  r <- ifelse(y2 > 0, x$w / ifelse(y2 > 0, y2, 1), 0)
  c(model(h, r, f, h * (1 - h) / y1, ifelse(y2 > 0, r * (1 - r) / ifelse(y2 > 0, y2, 1), 0)), lost = sum(x$w), raw = list(x))
}

added <- function(x, s, j = 1) {
  u <- x$raw
  u$n <- u$n + 1
  if (s < 0) u$e[j] <- u$e[j] + 1
  arm(u, x$f)
}

spots <- function(x) {
  u <- x$raw
  i <- seq_len(u$k - 2)
  shrinks <- c(TRUE, u$e[i] + u$w[i + 1] + u$a[i + 1] > 0)
  c(which(shrinks), which(!shrinks))
}

model <- function(h, r, f, vh = 0 * h, vr = 0 * r) {
  k <- length(f)
  m <- numeric(k)
  m[k] <- f[k]
  for (i in rev(seq_len(k - 1))) m[i] <- h[i] * f[i] + (1 - h[i]) * m[i + 1]
  reach <- cumprod(c(1, (1 - r[-k]) * (1 - h)))
  best <- rev(cummax(rev(f)))
  worst <- rev(cummin(rev(f)))
  list(h = h, r = r, f = f, vh = vh, vr = vr, m = m, reach = reach,
       d = reach * r, up = best - m, down = m - worst, k = k)
}

support <- function(x, s, rho, z = NULL, even = FALSE) {
  k <- x$k
  g <- if (s > 0) x$up else x$down
  d <- x$d
  total <- sum(d)
  o <- order(-g)
  before <- c(0, cumsum(d[o])[-k])
  room <- rho * total - before
  take <- numeric(k)
  take[o] <- pmin(d[o], pmax(0, room))
  if (is.null(z)) {
    if (total == 0 || rho == 0) z <- max(g) else {
      last <- o[max(which(room > 1e-14 & d[o] > 0))]
      z <- if (rho == 1) 0 else g[last]
    }
  }
  part <- ifelse(d > 0, take / pmax(d, 1e-300), as.numeric(g > z))
  value <- s * x$m + pmax(g - z, 0) + rho * z
  if (even) {
    part <- rep(rho, k)
    value <- s * x$m + rho * g
  }
  after <- numeric(k)
  enter <- numeric(k)
  enter[k] <- s * x$f[k]
  for (j in k:1) {
    after[j] <- x$r[j] * value[j] + (1 - x$r[j]) * enter[j]
    if (j > 1) enter[j - 1] <- x$h[j - 1] * s * x$f[j - 1] + (1 - x$h[j - 1]) * after[j]
  }
  gr <- x$reach * (value - enter)
  gh <- numeric(k - 1)
  p <- s * d[1] * (1 - part[1])
  for (j in seq_len(k - 1)) {
    gh[j] <- x$reach[j] * (1 - x$r[j]) * (s * x$f[j] - after[j + 1]) + p * (x$f[j] - x$m[j + 1])
    p <- p * (1 - x$h[j]) + s * d[j + 1] * (1 - part[j + 1])
  }
  list(value = after[1], gh = gh, gr = gr, var = sum(gh^2 * x$vh) + sum(gr^2 * x$vr), price = z)
}

ends <- function(x, y, rho, even = FALSE) {
  out <- t(vapply(rho, function(q) {
    a <- support(x, -1, q, even = even); b <- support(y, 1, q, even = even)
    u <- support(x, 1, q, even = even); v <- support(y, -1, q, even = even)
    c(q, -a$value - b$value, sqrt(a$var + b$var), u$value + v$value, sqrt(u$var + v$var))
  }, numeric(5)))
  colnames(out) <- c("rho", "lower", "se_lower", "upper", "se_upper")
  as.data.frame(out)
}

shares <- function(x, s) {
  g <- if (s > 0) x$up else x$down
  o <- order(-g)
  o <- o[x$d[o] > 0]
  m <- max(x$lost, 2)
  list(o = o, share = if (length(o)) cumsum(x$d[o]) / sum(x$d) else numeric(0), c = log(m) / m)
}

near <- function(x, s, rho, wide = 1) {
  v <- shares(x, s)
  if (length(v$o) == 0) return(integer(0))
  room <- wide * sqrt(rho * (1 - rho) * v$c)
  at <- function(q) min(which(v$share >= min(max(q, 0), 1) - 1e-12))
  v$o[at(rho - room):at(rho + room)]
}

breaks <- function(x, s, wide = 1) {
  v <- shares(x, s)
  p <- v$share[-length(v$share)]
  a <- wide^2 * v$c
  root <- sqrt(pmax(0, (2 * p + a)^2 - 4 * (1 + a) * p^2))
  c((2 * p + a - root), (2 * p + a + root)) / 2 / (1 + a)
}

fixed <- function(x, s, rho, set) {
  if (length(set) == 0) {
    a <- support(x, s, rho)
    return(list(value = a$value, var = a$var))
  }
  k <- x$k
  g <- if (s > 0) x$up else x$down
  d <- x$d
  o <- order(-g)
  before <- numeric(k)
  before[o] <- c(0, cumsum(d[o])[-k])
  place <- numeric(k)
  place[o] <- seq_len(k)
  n <- length(set)
  z <- g[set]
  part <- outer(place, place[set], "<") * 1
  part[cbind(set, seq_len(n))] <- (rho * sum(d) - before[set]) / d[set]
  value <- s * x$m + pmax(outer(g, z, "-"), 0) + rep(rho * z, each = k)
  enter <- rep(s * x$f[k], n)
  after <- matrix(0, k, n)
  total <- numeric(n)
  for (j in k:1) {
    after[j, ] <- x$r[j] * value[j, ] + (1 - x$r[j]) * enter
    total <- total + (x$reach[j] * (value[j, ] - enter))^2 * x$vr[j]
    if (j > 1) enter <- x$h[j - 1] * s * x$f[j - 1] + (1 - x$h[j - 1]) * after[j, ]
  }
  p <- s * d[1] * (1 - part[1, ])
  for (j in seq_len(k - 1)) {
    if (x$vh[j] > 0) total <- total + (x$reach[j] * (1 - x$r[j]) * (s * x$f[j] - after[j + 1, ]) + p * (x$f[j] - x$m[j + 1]))^2 * x$vh[j]
    p <- p * (1 - x$h[j]) + s * d[j + 1] * (1 - part[j + 1, ])
  }
  list(value = after[1, ], var = total)
}

pair <- function(x, y, rho, set1, set0, level) {
  a <- fixed(x, -1, rho, set1)
  b <- fixed(y, 1, rho, set0)
  min(-outer(a$value, b$value, "+") - qnorm(level) * sqrt(outer(a$var, b$var, "+")))
}

guard <- function(x, y, rho, level = 0.975, wide = 1) pair(x, y, rho, near(x, -1, rho, wide), near(y, 1, rho, wide), level)

root <- function(v, low, high) {
  while (high - low > 1e-10) {
    mid <- (low + high) / 2
    if (v(mid) <= 0) high <- mid else low <- mid
  }
  low
}

first <- function(x, y, level = 0.975, wide = 1, top = 1) {
  if (guard(x, y, 0, level, wide) <= 0) return(0)
  b <- c(breaks(x, -1, wide), breaks(y, 1, wide))
  b <- sort(unique(c(0, b[b > 0 & b < 1], 1)))
  for (i in seq_len(length(b) - 1)) {
    if (b[i] > top) return(Inf)
    mid <- (b[i] + b[i + 1]) / 2
    set1 <- near(x, -1, mid, wide)
    set0 <- near(y, 1, mid, wide)
    v <- function(q) pair(x, y, q, set1, set0, level)
    if (v(b[i]) <= 0) return(b[i])
    if (v(b[i + 1]) <= 0) return(root(v, b[i], b[i + 1]))
  }
  if (guard(x, y, 1, level, wide) <= 0) 1 else Inf
}

limit <- function(x, y, level = 0.975, wide = 1, top = 1) {
  if (guard(x, y, 1, level, wide) > 0) Inf else first(x, y, level, wide, top)
}

exceeds <- function(x, y, q) guard(x, y, 1) > 0 || (guard(x, y, q) > 0 && first(x, y, top = q) > q)

slim <- function(x) {
  k <- x$k
  i <- sort(unique(c(1, which(x$r > 0), 1 + which(x$h > 0), k)))
  before <- i[-1] - 1
  out <- x[c("m", "reach", "d", "up", "down", "r", "vr")]
  out <- lapply(out, function(v) v[i])
  c(out, list(h = x$h[before], vh = x$vh[before], f = c(x$f[before], x$f[k]), k = length(i), lost = x$lost))
}

guarded <- function(x, y, level = 0.975) {
  y <- slim(added(y, 1))
  low <- Inf
  out <- vapply(spots(x), function(j) {
    z <- slim(added(x, -1, j))
    g <- guard(z, y, 1, level)
    v <- if (g > 0) Inf else first(z, y, level, top = min(low, 1))
    low <<- min(low, v)
    c(v, g, j)
  }, numeric(3))
  list(limit = low, at_one = min(out[2, ]), step = out[3, which.min(out[1, ])], step_one = out[3, which.min(out[2, ])])
}

passes <- function(x, y, q) {
  y <- added(y, 1)
  for (j in spots(x)) if (!exceeds(added(x, -1, j), y, q)) return(FALSE)
  TRUE
}

tipping <- function(x, y, level = 0.975, even = FALSE) {
  cross <- function(v) if (v(0) <= 0) 0 else if (v(1) <= 0) root(v, 0, 1) else Inf
  plain <- function(q) { a <- ends(x, y, q, TRUE); a$lower - qnorm(level) * a$se_lower }
  c(estimate = cross(function(q) ends(x, y, q, even)$lower),
    limit = if (even) cross(plain) else limit(x, y, level),
    single = if (even) NA else limit(x, y, level, 0))
}

needed <- function(x, ratio) {
  k <- x$k
  stopifnot(ratio >= 0, sum(x$d) > 0, x$h < 1, ratio * x$h <= 1)
  if (ratio >= 1) {
    keep <- (1 - ratio * x$h) / (1 - x$h)
    part <- 1 - rev(cumprod(rev(c(keep, 1))))
  } else {
    first <- vapply(seq_len(k), function(i) {
      v <- 1; best <- Inf
      for (j in i:k) {
        if (j == k) best <- min(best, v) else {
          if (x$h[j] > 0) best <- min(best, v * ratio)
          v <- v * (1 - ratio * x$h[j]) / (1 - x$h[j])
        }
      }
      best
    }, 0)
    part <- 1 - first
  }
  sum(x$d * part) / sum(x$d)
}
