# ---------------------------------------------------------------------------
# Session 7: slow analyses behind the slides, run once and saved.
#
#   Rscript R/s7_buffalo.R          (from the project folder, ~5 minutes)
#
# The analyses follow Björn Reineking's resource-selection module of the
# AniMove 2024 course (RSF with ctmm, SSF with amt), rewritten for our cleaned
# buffalo data. The habitat layers come from the same course: elevation, slope,
# distance to water and NDVI (mean and variance), 90 m cells, UTM 36S.
#
# Writes  data/kruger_habitat.tif   elevation, mean NDVI, distance to water
#         data/s7_buffalo.rds       a list of small results, one per slide
# ---------------------------------------------------------------------------
suppressMessages({
  library(terra); library(amt); library(ctmm); library(survival)
  library(dplyr); library(lubridate)
})
source("R/slide_helpers.R")
source("R/simulators.R")
out <- list()

env_file <- "../ContinuousTimeMovementModels2024/data/buffalo_env.rda"
stopifnot(file.exists(env_file))
e <- new.env(); load(env_file, e)
env <- rast(e$buffalo_env); crs(env) <- "EPSG:32736"

buf   <- read_buffalo()
cilla <- subset(buf, id == "Cilla")
box   <- ext(362000, 402000, 7211500, 7262000)          # Cilla's range and surroundings
hab   <- crop(env[[c("elev", "mean_NDVI", "water_dist")]], box)
names(hab) <- c("elev", "ndvi", "water")
writeRaster(hab, "data/kruger_habitat.tif", overwrite = TRUE,
            gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "ZLEVEL=9"))

# Effects are reported per 50 m of elevation and per 0.1 of NDVI
cov_all <- c(env[["elev"]] / 50, env[["mean_NDVI"]] / 0.1); names(cov_all) <- c("elev", "ndvi")

# Regular steps of `h` hours with `k` random control steps each. The first day
# is dropped (the collar's first fixes are unreliable, as in the AniMove script)
make_steps <- function(d, h = 3, k = 200, layers = cov_all, seed = 2, ...) {
  trk <- make_track(d, x, y, t, crs = 32736) |> filter(t_ > min(t_) + days(1)) |>
    track_resample(hours(h), tolerance = minutes(15)) |> filter_min_n_burst(3)
  set.seed(seed)
  s <- suppressWarnings(steps_by_burst(trk) |> random_steps(n_control = k, ...)) |>
    extract_covariates(layers, where = "both") |> filter(sl_ > 0, !is.na(ta_))
  s[complete.cases(as.data.frame(s)[, paste0(names(layers), "_end")]), ]
}
est <- function(m, term) {
  b <- coef(m)[[term]]; se <- sqrt(vcov(m)[term, term])
  data.frame(est = b, lo = b - 1.96 * se, hi = b + 1.96 * se)
}

# --- 1. RSF: fixes treated as independent, or weighted for autocorrelation -----
tel <- suppressMessages(as.telemetry(data.frame(
  timestamp = cilla$t, longitude = cilla$lon, latitude = cilla$lat,
  individual.local.identifier = "Cilla"), projection = "EPSG:32736"))
fit <- ctmm.select(tel, ctmm.guess(tel, CTMM = ctmm(isotropic = TRUE), interactive = FALSE))
iid <- ctmm.fit(tel, ctmm(isotropic = TRUE))
R    <- list(elev = raster::raster(cov_all[["elev"]]), ndvi = raster::raster(cov_all[["ndvi"]]))
grid <- raster::crop(R$elev, raster::extent(c(range(tel$x) + c(-12000, 12000),
                                              range(tel$y) + c(-12000, 12000))))
run <- function(model) rsf.fit(tel, akde(tel, model, grid = grid), R = R, integrator = "Riemann")
rsf <- list(independent = run(iid), weighted = run(fit))
tab <- do.call(rbind, lapply(names(rsf), function(n) {
  ci <- summary(rsf[[n]])$CI
  do.call(rbind, lapply(c("elev", "ndvi"), function(v) {
    r <- ci[grep(v, rownames(ci)), ]
    data.frame(method = n, term = v, est = r[["est"]], lo = r[["low"]], hi = r[["high"]])
  }))
}))
w <- rsf$weighted
out$rsf <- list(ci = tab, n_fix = nrow(tel), n_eff = summary(fit)$DOF[["area"]],
                beta = w$beta[c("elev", "ndvi")], mu = as.numeric(w$mu),
                sigma = as.matrix(w$sigma)[1, 1])                  # variance, m²

# How fast the memory of velocity fades (sets the shortest sensible step)
out$tau_v_min <- summary(fit, units = FALSE)$CI["τ[velocity] (seconds)", "est"] / 60

# --- 2. SSF for Cilla, and the same model at other step durations --------------
f_ssf <- case_ ~ elev_end + ndvi_end + sl_ + log(sl_) + cos(ta_) + strata(step_id_)
out$duration <- do.call(rbind, lapply(c(1, 2, 3, 4, 6, 8, 12), function(h) {
  s <- make_steps(cilla, h); m <- clogit(f_ssf, s)
  rbind(data.frame(h, term = "elev", n = sum(s$case_), est(m, "elev_end")),
        data.frame(h, term = "ndvi", n = sum(s$case_), est(m, "ndvi_end")))
}))

# --- 3. All six buffalo, with one shared proposal distribution -----------------
pool <- do.call(rbind, lapply(split(buf, buf$id), function(d)
  as.data.frame(make_steps(d, k = 1))[, c("case_", "sl_", "ta_")]))
pool <- pool[pool$case_, ]
sl <- fit_distr(pool$sl_, "gamma"); ta <- fit_distr(pool$ta_, "vonmises")
out$six <- do.call(rbind, lapply(split(buf, buf$id), function(d) {
  m <- clogit(f_ssf, make_steps(d, sl_distr = sl, ta_distr = ta))
  rbind(data.frame(id = d$id[1], term = "elev", est(m, "elev_end")),
        data.frame(id = d$id[1], term = "ndvi", est(m, "ndvi_end")))
}))

# --- 4. Time of day (local time, UTC + 2) ---------------------------------------
day_layers <- c(cov_all, env[["water_dist"]] / 1000); names(day_layers)[3] <- "water"
s <- make_steps(cilla, layers = day_layers)
s$hour <- (hour(s$t1_) + minute(s$t1_) / 60 + 2) %% 24
s$bin  <- floor(s$hour / 3) * 3
out$day <- do.call(rbind, lapply(sort(unique(s$bin)), function(b) {
  d <- s[s$bin == b, ]; used <- d$sl_[d$case_]
  m  <- clogit(case_ ~ elev_end + ndvi_end + sl_ + log(sl_) + cos(ta_) + strata(step_id_), d)
  mw <- clogit(case_ ~ water_end + ndvi_end + sl_ + log(sl_) + cos(ta_) + strata(step_id_), d)
  data.frame(bin = b, start = median(d$hour), n = length(used), step = median(used), est(m, "elev_end"),
             water = est(mw, "water_end"))
}))

# --- 5. Simulated buffalo: habitat only, + home range, + river -------------------
# Which bank of the river is a cell on? The river splits the box into two patches
land <- patches(hab[["water"]] > 100, zeroAsNA = TRUE)
size <- freq(land); bank <- ifel(land == size$value[which.max(size$count)], 1, 2)
bank <- focal(bank, 5, "modal", na.policy = "only", na.rm = TRUE)
home <- terra::extract(bank, cbind(cilla$x, cilla$y))[, 1]
home_bank <- as.numeric(names(which.max(table(home))))
mx <- mean(cilla$x); my <- mean(cilla$y)
X <- (init(hab[[1]], "x") - mx) / 1000; Y <- (init(hab[[1]], "y") - my) / 1000   # km from the centre
L <- c(hab[["elev"]] / 50, hab[["ndvi"]] / 0.1, X, Y, X^2 + Y^2)
names(L) <- c("elev", "ndvi", "kx", "ky", "r2")
s  <- make_steps(cilla, layers = c(L, setNames(bank, "bank")))
s$cross <- as.numeric(s$bank_end != s$bank_start)
out$river <- list(steps = sum(s$case_), crossed = sum(s$cross[s$case_], na.rm = TRUE),
                  controls = mean(s$cross[!s$case_], na.rm = TRUE),
                  other_bank_fixes = sum(home != home_bank, na.rm = TRUE))
m1 <- fit_clogit(s, f_ssf)
m2 <- fit_clogit(s, update(f_ssf, . ~ . + kx_end + ky_end + r2_end))
out$aic <- c(habitat = AIC(m1$model), home_range = AIC(m2$model))
# Each simulated step: draw 200 candidates from the fitted movement kernel, weight
# them by the fitted selection function, pick one. `river`: the far bank is closed
sim <- function(m, river = FALSE, n = out$river$steps, seed = 4) {
  set.seed(seed)
  b  <- coef(m$model); b <- b[grep("_end$", names(b))]
  g  <- update_gamma(sl_distr(s), beta_sl = coef(m$model)[["sl_"]], beta_log_sl = coef(m$model)[["log(sl_)"]])
  k  <- update_vonmises(ta_distr(s), beta_cos_ta = coef(m$model)[["cos(ta_)"]])$params$kappa
  lay <- L[[sub("_end$", "", names(b))]]
  p <- c(cilla$x[1], cilla$y[1]); h <- 0; path <- matrix(NA, n, 2)
  for (i in seq_len(n)) {
    hh <- h + rvm(200, 0, max(k, 1e-3)); r <- rgamma(200, g$params$shape, scale = g$params$scale)
    cand <- cbind(p[1] + r * cos(hh), p[2] + r * sin(hh))
    v <- as.matrix(terra::extract(lay, cand)); wt <- exp(as.numeric(v %*% b)); wt[is.na(wt)] <- 0
    if (river) wt[!(terra::extract(bank, cand)[, 1] %in% home_bank)] <- 0
    if (sum(wt) == 0) break                                       # walked off the map
    j <- sample.int(200, 1, prob = wt); p <- cand[j, ]; h <- hh[j]; path[i, ] <- p
  }
  path[!is.na(path[, 1]), , drop = FALSE]
}
out$sim <- list(habitat = sim(m1), home_range = sim(m2), river = sim(m2, river = TRUE))

# --- 6. How many control steps? A simulated animal with a known beta = 1.5 -------
hs <- simulate_habitat()
tr <- simulate_ssf(400, hs, beta = 1.5, n_candidates = 400, start = c(0, 0))
tr$t <- as.POSIXct("2026-01-01", tz = "UTC") + tr$step * 1200
st <- make_track(tr, x, y, t) |> steps()
out$controls <- do.call(rbind, lapply(c(1, 2, 5, 10, 20, 50, 100, 200), function(K)
  do.call(rbind, lapply(1:25, function(r) {
    set.seed(1000 * K + r)
    d <- suppressWarnings(random_steps(st, n_control = K)) |> extract_covariates(hs) |>
      filter(!is.na(ta_), !is.na(habitat))
    m <- clogit(case_ ~ habitat + sl_ + log(sl_) + cos(ta_) + strata(step_id_), d)
    data.frame(K, b = coef(m)[["habitat"]], se = sqrt(vcov(m)[1, 1]))
  }))))

# --- 7. Where would animals cross a road? 300 simulated animals, known beta = 1.5 ---
# The idea of Colchero et al. (2011, jaguars): simulate tracks, count crossings
set.seed(21)
n_an <- 300; n_st <- 300; n_cand <- 20; road_y <- 0
p <- cbind(runif(n_an, -9000, 9000), runif(n_an, -9000, 9000)); h <- runif(n_an, -pi, pi)
cross <- NULL; tracks <- array(NA, c(n_st, n_an, 2))
for (i in seq_len(n_st)) {
  turn <- matrix(rvm(n_an * n_cand, 0, 1), n_an); r <- matrix(rgamma(n_an * n_cand, 2, scale = 150), n_an)
  cx <- p[, 1] + r * cos(h + turn); cy <- p[, 2] + r * sin(h + turn)
  wt <- matrix(exp(1.5 * terra::extract(hs, cbind(c(cx), c(cy)))[, 1]), n_an); wt[is.na(wt)] <- 0
  j  <- apply(wt, 1, function(q) if (sum(q) > 0) sample.int(n_cand, 1, prob = q) else NA)
  ok <- !is.na(j); ij <- cbind(which(ok), j[ok]); q <- p
  q[ok, ] <- cbind(cx[ij], cy[ij]); h[ok] <- (h + turn[cbind(seq_len(n_an), ifelse(ok, j, 1))])[ok]
  k <- which((p[, 2] - road_y) * (q[, 2] - road_y) < 0)
  if (length(k)) cross <- c(cross, p[k, 1] + (q[k, 1] - p[k, 1]) * (road_y - p[k, 2]) / (q[k, 2] - p[k, 2]))
  p <- q; tracks[i, , ] <- p
}
out$road <- list(cross = cross / 1000, tracks = tracks[, 1:25, ], n = n_an)

saveRDS(out, "data/s7_buffalo.rds", compress = "xz")
cat("saved:", file.size("data/s7_buffalo.rds") / 1e3, "kB,",
    file.size("data/kruger_habitat.tif") / 1e6, "MB\n")
