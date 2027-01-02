# analysis/03_mark_model.R
# Where are aggravated assaults disproportionately domestic?
#   logit P(Y_i = 1) = x_i' gamma + delta_quarter + W(s_i)
# W: low-rank GP, exponential covariance. Polya-Gamma Gibbs sampler.
#
# Run from the project root:
#   Rscript analysis/03_mark_model.R [--quick] [--range=2] [--nogp] [--holdout] [--sim]

suppressPackageStartupMessages({
  library(sf)
  library(ggplot2)
  library(parallel)
  library(coda)
  library(BayesLogit)
})

args    <- commandArgs(trailingOnly = TRUE)
flag    <- function(f) f %in% args
quick   <- flag("--quick")
nogp    <- flag("--nogp")
holdout <- flag("--holdout")
sim     <- flag("--sim")
rng_arg <- grep("^--range=", args, value = TRUE)
eff_range <- if (length(rng_arg)) as.numeric(sub("--range=", "", rng_arg)) else 2  # km

n_iter <- if (quick) 600 else 6000
n_burn <- if (quick) 200 else 2000
thin   <- 4
chains <- 4
knot_spacing <- 0.8  # km
tag <- paste0("r", eff_range, if (nogp) "_nogp", if (holdout) "_holdout",
              if (sim) "_sim", if (quick) "_quick")
RNGkind("L'Ecuyer-CMRG")
set.seed(51225)

# ----- Geography (UTM 15N, in km) -----
utm <- "+proj=utm +zone=15 +datum=WGS84"
to_km <- function(g) {
  g <- st_geometry(st_transform(g, utm)) / 1000
  st_set_crs(g, NA)
}
city <- st_union(to_km(st_read(
  "data/Minneapolis_Neighborhoods/Minneapolis_Neighborhoods.shp", quiet = TRUE)))
water <- st_union(to_km(tigris::area_water("27", "053", progress_bar = FALSE)))
land <- st_difference(city, water)

# ----- Events and covariates -----
d <- read.csv("data/MPLS_crime.csv")
stopifnot(!anyDuplicated(d$Case_Number))
xy <- as.matrix(d[, c("x", "y")])

cache <- file.path("data", "osm_cache", c("osm_bars.rds", "osm_liquor.rds"))
if (!all(file.exists(cache))) stop("Run scripts/refresh_data.R first (OSM cache).")
alcohol <- do.call(rbind, lapply(cache, function(f) st_coordinates(readRDS(f))[, 1:2]))

cross_dist <- function(a, b) {
  sqrt(outer(a[, 1], b[, 1], "-")^2 + outer(a[, 2], b[, 2], "-")^2)
}
events_sf <- st_as_sf(d, coords = c("x", "y"))
hour <- as.numeric(substr(d$occurred_datetime, 12, 13)) +
  as.numeric(substr(d$occurred_datetime, 15, 16)) / 60

X <- data.frame(
  pct_pov    = d$pct_pov,
  pct_renter = d$pct_renter,
  res_share  = d$res_share,
  alc_dens   = log1p(rowSums(cross_dist(xy, alcohol) <= 0.5)),
  dist_water = as.numeric(st_distance(events_sf, water)),
  hour_sin   = sin(2 * pi * hour / 24),
  hour_cos   = cos(2 * pi * hour / 24),
  weekend    = as.numeric(format(as.Date(d$occurred_date), "%u") %in% c("6", "7"))
)
X[] <- lapply(X, function(v) { v[!is.finite(v)] <- median(v[is.finite(v)]); v })
X <- cbind(intercept = 1, scale(as.matrix(X)))
Q <- model.matrix(~ factor(period) - 1, d)  # quarter effects
y <- d$Y

# ----- Low-rank GP basis -----
knots <- st_make_grid(land, cellsize = knot_spacing, what = "centers")
knots <- st_coordinates(knots[lengths(st_is_within_distance(knots, land, 0.4)) > 0])
grid  <- st_make_grid(land, cellsize = 0.2, what = "centers")
grid  <- st_coordinates(grid[lengths(st_intersects(grid, land)) > 0])

phi  <- 3 / eff_range
corr <- function(a, b) exp(-phi * cross_dist(a, b))
R_kk <- chol(corr(knots, knots) + diag(1e-8, nrow(knots)))
basis <- function(s) corr(s, knots) %*% backsolve(R_kk, diag(nrow(knots)))
B  <- basis(xy)
Bg <- basis(grid)

# ----- Simulation: one planted hotspot, no covariate effects -----
hot <- colMeans(xy)
truth <- function(s) 0.8 * exp(-((s[, 1] - hot[1])^2 + (s[, 2] - hot[2])^2) / 2)
if (sim) y <- rbinom(nrow(d), 1, plogis(qlogis(0.4) + truth(xy)))

train <- if (holdout) d$period != "2022Q4" else rep(TRUE, nrow(d))

# ----- Sampler -----
# Priors: gamma ~ N(0, 2.5^2), delta ~ N(0, 0.5^2), sigma ~ half-normal(0, 1)
run_chain <- function(chain) {
  Xt <- X[train, ]; Qt <- Q[train, ]
  Bt <- if (nogp) matrix(0, sum(train), 0) else B[train, ]
  kappa <- y[train] - 0.5
  p <- ncol(Xt); q <- ncol(Qt); K <- ncol(Bt)
  fixed <- cbind(Xt, Qt)
  prior_prec <- c(rep(1 / 2.5^2, p), rep(1 / 0.5^2, q), rep(1, K))
  theta <- rnorm(p + q + K, 0, 0.1)
  sigma <- runif(1, 0.2, 1)
  keep <- seq(n_burn + thin, n_iter, by = thin)
  out <- matrix(NA_real_, length(keep), p + q + K + 1)
  row <- 0

  for (it in seq_len(n_iter)) {
    D <- cbind(fixed, sigma * Bt)
    omega <- rpg(nrow(D), 1, drop(D %*% theta))

    # Joint draw of coefficients and GP weights
    R <- chol(crossprod(D * sqrt(omega)) + diag(prior_prec))
    mu <- backsolve(R, forwardsolve(t(R), drop(crossprod(D, kappa))))
    theta <- mu + drop(backsolve(R, rnorm(length(mu))))

    if (K > 0) {
      z <- theta[p + q + seq_len(K)]
      f <- drop(Bt %*% z)
      rest <- drop(fixed %*% theta[seq_len(p + q)])
      # sigma, non-centered: truncated normal
      v <- sum(omega * f^2) + 1
      m <- sum(f * (kappa - omega * rest)) / v
      lo <- pnorm(0, m, 1 / sqrt(v))
      sigma <- qnorm(runif(1, lo, 1), m, 1 / sqrt(v))
      sigma <- max(sigma, 1e-4)
      # sigma, centered (interweaving): Metropolis on log sigma
      u <- sigma * z
      lp <- function(s) -(K - 1) * log(s) - sum(u^2) / (2 * s^2) - s^2 / 2
      prop <- sigma * exp(rnorm(1, 0, 0.1))
      if (log(runif(1)) < lp(prop) - lp(sigma)) sigma <- prop
      theta[p + q + seq_len(K)] <- u / sigma
    }

    if (it %in% keep) {
      row <- row + 1
      out[row, ] <- c(theta, if (K > 0) sigma else 0)
    }
    if (chain == 1 && it %% 100 == 0) message("iteration ", it, " of ", n_iter)
  }
  colnames(out) <- c(colnames(Xt), colnames(Qt), sprintf("z%d", seq_len(K)), "sigma")
  out
}

fits <- mclapply(seq_len(chains), run_chain, mc.cores = chains)
failed <- vapply(fits, inherits, logical(1), "try-error")
if (any(failed)) stop(fits[failed][[1]])
draws <- do.call(rbind, fits)

p <- ncol(X); q <- ncol(Q)
gamma <- draws[, seq_len(p)]
delta <- draws[, p + seq_len(q)]
K <- if (nogp) 0 else nrow(knots)
U <- if (nogp) NULL else draws[, p + q + seq_len(K)] * draws[, "sigma"]

# ----- Diagnostics -----
diagnose <- function(cols) {
  m <- mcmc.list(lapply(fits, function(f) mcmc(cols(f))))
  c(max_rhat = max(gelman.diag(m, multivariate = FALSE)$psrf[, 1]),
    min_ess  = min(effectiveSize(m)))
}
cat("\nCoefficients and variance\n")
print(round(diagnose(function(f) f[, c(seq_len(p), if (!nogp) ncol(f))]), 3))
print(round(t(apply(gamma, 2, quantile, c(0.025, 0.5, 0.975))), 3))

if (holdout) {
  test <- !train
  eta <- X[test, ] %*% t(gamma) + Q[test, ] %*% t(delta)
  if (!nogp) eta <- eta + B[test, ] %*% t(U)
  prob <- rowMeans(plogis(eta))
  cat("\nHoldout log score (higher is better):",
      mean(dbinom(y[test], 1, prob, log = TRUE)), "\n")
}

# ----- Spatial surface -----
surface <- NULL
if (!nogp) {
  # Centered on the average event location, so 0 means "as expected"
  centre <- colMeans(B %*% t(U))
  W <- sweep(Bg %*% t(U), 2, centre)
  sub <- seq(1, nrow(grid), by = 20)
  per_chain <- nrow(fits[[1]])
  W_chains <- mcmc.list(lapply(seq_len(chains), function(k) {
    idx <- (k - 1) * per_chain + seq_len(per_chain)
    mcmc(t(W[sub, idx]))
  }))
  cat("\nSurface\n")
  cat("max_rhat:", round(max(gelman.diag(W_chains, multivariate = FALSE)$psrf[, 1]), 3),
      " min_ess:", round(min(effectiveSize(W_chains))), "\n")

  surface <- data.frame(x = grid[, 1], y = grid[, 2],
                        odds = exp(apply(W, 1, median)),
                        pr = rowMeans(W > 0))
  cat("Share of city credibly higher:", round(mean(surface$pr > 0.95), 3),
      " lower:", round(mean(surface$pr < 0.05), 3), "\n")

  if (sim) {
    near <- truth(grid) > 0.6
    far  <- truth(grid) < 0.05
    cat("Planted hotspot flagged:", round(mean(surface$pr[near] > 0.95), 2),
        " false flags elsewhere:", round(mean(surface$pr[far] > 0.95), 3), "\n")
  }

  # ----- Maps (smoothed surfaces only, no incident points) -----
  dir.create("plots", showWarnings = FALSE)
  base_map <- function(fill) {
    ggplot(surface, aes(x, y)) +
      geom_tile(aes(fill = {{ fill }}), width = 0.2, height = 0.2) +
      geom_sf(data = city, fill = NA, inherit.aes = FALSE) +
      theme_void()
  }
  ggsave(paste0("plots/mark_odds_", tag, ".png"), width = 7, height = 9, bg = "white",
         plot = base_map(log(odds)) +
           scale_fill_gradient2(name = "Odds ratio", labels = function(v) round(exp(v), 2),
                                low = "#2166ac", high = "#b2182b") +
           labs(title = "Domestic odds relative to expected"))
  ggsave(paste0("plots/mark_certainty_", tag, ".png"), width = 7, height = 9, bg = "white",
         plot = base_map(pr) +
           scale_fill_gradient2(name = "Pr(higher)", midpoint = 0.5, limits = c(0, 1),
                                low = "#2166ac", high = "#b2182b") +
           labs(title = "Certainty that domestic odds are higher"))
}

dir.create("output", showWarnings = FALSE)
saveRDS(list(draws = draws, surface = surface, knots = knots, eff_range = eff_range),
        paste0("output/mark_", tag, ".rds"))
cat("\nSaved output/mark_", tag, ".rds\n", sep = "")
