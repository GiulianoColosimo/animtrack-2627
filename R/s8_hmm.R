# ---------------------------------------------------------------------------
# Session 8 slides: the slow hidden Markov model results, computed once.
# Material after Natasha Klappstein's HMM module (AniMove 2025, slides adapted
# from Theo Michelot); the analyses use the course buffalo data.
#
# Writes data/s8_hmm.rds. Run from the project root:  Rscript R/s8_hmm.R
# Takes about 10 minutes on 16 cores (the 3- and 4-state fits are the slow part).
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(momentuHMM); library(amt); library(dplyr); library(tidyr)
  library(lubridate); library(parallel); library(CircStats)
})
source("R/slide_helpers.R")
cores <- max(1, min(20, detectCores() - 2))
quiet <- function(expr) { out <- NULL; invisible(capture.output(out <- tryCatch(expr, error = function(e) NULL))); out }
D <- list(step = "gamma", angle = "vm")
P2 <- list(step = c(20, 400, 20, 400, 0.01, 0.001), angle = c(0.5, 2))   # the practical's starting values

# Hourly bursts for HMMs, exactly as in the practical (Task 1)
buf <- read_buffalo()
prep_for <- function(ids) {
  hourly <- make_track(buf, x, y, t, id = id, crs = 32736) |>
    filter(id %in% ids) |> nest(data = -id) |>
    mutate(data = lapply(data, \(d) d |> track_resample(rate = hours(1), tolerance = minutes(10)) |>
      filter_min_n_burst(min_n = 3))) |> unnest(cols = data)
  hmm_in <- hourly |>
    transmute(ID = paste(id, burst_, sep = "_"), x = x_, y = y_, t = t_,
              hour = as.numeric(format(t_, "%H", tz = "Africa/Johannesburg"))) |> as.data.frame()
  p <- prepData(hmm_in, type = "UTM", coordNames = c("x", "y"), covNames = "hour")
  p[!(p$ID %in% unique(p$ID[which(p$step > 5000)])), ]
}
prep <- prep_for(c("Cilla", "Toni"))
m2   <- quiet(fitHMM(prep, nbStates = 2, dist = D, Par0 = P2))
p0   <- getPar0(m2, formula = ~ cosinor(hour, period = 24))
m2d  <- quiet(fitHMM(prep, nbStates = 2, dist = D, Par0 = p0$Par, beta0 = p0$beta,
                     formula = ~ cosinor(hour, period = 24)))
step_par <- function(m) m$mle$step                       # mean, sd, zero-mass by state

# 1. One to four states: AIC keeps falling ----------------------------------
P <- list(`1` = list(step = c(300, 300, 0.01), angle = 0.5),
          `3` = list(step = c(15, 150, 600, 15, 150, 500, 0.01, 0.001, 0.001), angle = c(0.1, 0.5, 2)),
          `4` = list(step = c(10, 60, 250, 800, 10, 60, 200, 500, 0.01, 0.001, 0.001, 0.001),
                     angle = c(0.1, 0.3, 1, 3)))
fits <- mclapply(names(P), function(k) quiet(fitHMM(prep, nbStates = as.integer(k), dist = D,
                                                    Par0 = P[[k]], retryFits = 3)), mc.cores = 3)
names(fits) <- names(P); fits$`2` <- m2; fits <- fits[c("1", "2", "3", "4")]
nstates <- lapply(fits, function(m) list(
  aic = AIC(m), loglik = -m$mod$minimum, npar = length(m$mod$estimate),
  step = step_par(m), angle = m$mle$angle,
  share = if (ncol(m$mle$step) > 1) as.vector(table(factor(viterbi(m), seq_len(ncol(m$mle$step))))) / nrow(prep) else 1,
  dwell = if (ncol(m$mle$step) > 1) 1 / (1 - diag(m$mle$gamma)) else NA))

# 2. Forty random starting values for the 2-state model ---------------------
set.seed(8)
starts <- lapply(1:40, function(i) list(
  step  = c(sort(exp(runif(2, log(5), log(2000)))), exp(runif(2, log(5), log(1500))), 0.01, 0.001),
  angle = exp(runif(2, log(0.05), log(5)))))
runs <- mclapply(starts, function(s) {
  m <- quiet(fitHMM(prep, nbStates = 2, dist = D, Par0 = s))
  if (is.null(m) || !is.finite(m$mod$minimum) || m$mod$minimum > 1e300) return(NULL)
  o <- order(m$mle$step["mean", ])
  data.frame(loglik = -m$mod$minimum, mean1 = m$mle$step["mean", o[1]], mean2 = m$mle$step["mean", o[2]],
             conc2 = m$mle$angle["concentration", o[2]])
}, mc.cores = cores)
starts_out <- list(n = length(starts), runs = do.call(rbind, runs))

# 3. Scale dependence: one simulated animal, sampled every 10 to 120 minutes --
set.seed(4); n <- 30000
G   <- matrix(c(0.95, 0.05, 0.08, 0.92), 2, byrow = TRUE)   # every 10 min: bouts of 200 and 125 min
s   <- integer(n); s[1] <- 1
for (i in 2:n) s[i] <- sample(1:2, 1, prob = G[s[i - 1], ])
mu  <- c(5, 100); sdv <- c(4, 60); kap <- c(0.2, 3)            # metres per 10 min; von Mises concentration
sl  <- rgamma(n, shape = (mu / sdv)[s]^2, scale = (sdv^2 / mu)[s])
hd  <- cumsum(sapply(s, function(k) rvm(1, 0, kap[k])))
X   <- cumsum(sl * cos(hd)); Y <- cumsum(sl * sin(hd))
scale_out <- do.call(rbind, mclapply(c(1, 2, 3, 6, 12), function(k) {
  idx <- seq(1, n, by = k)
  p <- prepData(data.frame(ID = 1, x = X[idx], y = Y[idx]), type = "UTM")
  m <- quiet(fitHMM(p, nbStates = 2, dist = D, retryFits = 2,
                    Par0 = list(step = c(5 * sqrt(k), 100 * k^0.8, 4 * sqrt(k), 60 * k^0.8), angle = c(0.2, 2))))
  o <- order(m$mle$step["mean", ])
  data.frame(minutes = 10 * k, mean_rest = m$mle$step["mean", o[1]], mean_move = m$mle$step["mean", o[2]],
             dwell_rest_h = k / 6 / (1 - m$mle$gamma[o[1], o[1]]), dwell_move_h = k / 6 / (1 - m$mle$gamma[o[2], o[2]]),
             kappa_move = m$mle$angle["concentration", o[2]])
}, mc.cores = 5))
scale_truth <- list(dwell_h = 1 / 6 / (1 - diag(G)), mean = mu, kappa = kap)

# 4. Simulate from the fitted models and compare with the data --------------
# A small simulator, so the code shows exactly what the model assumes:
# a Markov chain of states, then a zero-inflated gamma step for each state.
sim_steps <- function(m, hours) {                  # hours: the hour of each row, for a diel model
  st <- m$mle$step; T <- length(hours); z <- integer(T)
  gam <- if (length(all.vars(m$conditions$formula)) == 0) {
    array(m$mle$gamma, c(2, 2, T))
  } else {
    b <- m$mle$beta; Xh <- cbind(1, cos(2 * pi * hours / 24), sin(2 * pi * hours / 24))
    e12 <- plogis(Xh %*% b[, 1]); e21 <- plogis(Xh %*% b[, 2])
    aperm(array(c(1 - e12, e21, e12, 1 - e21), c(T, 2, 2)), c(2, 3, 1))
  }
  z[1] <- sample(1:2, 1, prob = m$mle$delta[1, ])
  for (t in 2:T) z[t] <- sample(1:2, 1, prob = gam[z[t - 1], , t])
  shape <- (st["mean", ] / st["sd", ])^2; scale <- st["sd", ]^2 / st["mean", ]
  ifelse(runif(T) < st["zeromass", z], 0, rgamma(T, shape = shape[z], scale = scale[z]))
}
check_stats <- function(step, hour, id) {
  ok <- is.finite(step)
  lag1 <- do.call(rbind, lapply(split(seq_along(step), id), function(i) {
    if (length(i) < 2) return(NULL)
    cbind(step[head(i, -1)], step[i[-1]]) }))      # each step with the next one, within a burst
  lag1 <- lag1[stats::complete.cases(lag1), ]
  c(mean = mean(step[ok]), q95 = unname(quantile(step[ok], 0.95)),
    acf1 = cor(lag1[, 1], lag1[, 2]),
    diel = mean(step[ok & hour %in% 15:17]) / mean(step[ok & hour %in% 3:5]))
}
ids <- as.character(prep$ID)
observed <- check_stats(prep$step, prep$hour, ids)
simulate_set <- function(m, seed) {
  set.seed(seed)
  step <- unlist(lapply(split(seq_len(nrow(prep)), factor(ids, unique(ids))), function(i) sim_steps(m, prep$hour[i])))
  step[is.na(prep$step)] <- NA                    # same missing rows as the data
  check_stats(step, prep$hour, ids)
}
sims_m2  <- do.call(rbind, mclapply(1:200, function(r) simulate_set(m2, r), mc.cores = cores))
sims_m2d <- do.call(rbind, mclapply(1:200, function(r) simulate_set(m2d, 1000 + r), mc.cores = cores))

# 5. Six buffalo, one 2-state model each ------------------------------------
six <- do.call(rbind, mclapply(sort(unique(buf$id)), function(a) {
  p <- prep_for(a)
  m <- quiet(fitHMM(p, nbStates = 2, dist = D, Par0 = P2, retryFits = 3))
  ci <- CIreal(m); o <- order(m$mle$step["mean", ])
  dw <- function(g) 1 / (1 - g)
  data.frame(id = a, n = nrow(p), mean_rest = m$mle$step["mean", o[1]], mean_move = m$mle$step["mean", o[2]],
             dwell_move = dw(m$mle$gamma[o[2], o[2]]), dwell_move_lo = dw(ci$gamma$lower[o[2], o[2]]),
             dwell_move_hi = dw(ci$gamma$upper[o[2], o[2]]),
             dwell_rest = dw(m$mle$gamma[o[1], o[1]]), dwell_rest_lo = dw(ci$gamma$lower[o[1], o[1]]),
             dwell_rest_hi = dw(ci$gamma$upper[o[1], o[1]]),
             p_move = stationary(m, covs = data.frame(hour = 0))[[1]][o[2]])
}, mc.cores = 6))

# 6. The diel model: transition probabilities by hour, with 95% bands -------
est <- m2d$mod$estimate; Sig <- m2d$mod$Sigma
bi  <- 9:14                                        # working parameters 9-14 are the beta coefficients
stopifnot(isTRUE(all.equal(unname(est[bi]), as.vector(m2d$mle$beta))))
hrs <- seq(0, 24, by = 0.25); Xh <- cbind(1, cos(2 * pi * hrs / 24), sin(2 * pi * hrs / 24))
draws <- MASS::mvrnorm(2000, est[bi], Sig[bi, bi])
curves <- function(b) {
  g12 <- plogis(Xh %*% b[1:3]); g21 <- plogis(Xh %*% b[4:6])
  cbind(g12, g21, g12 / (g12 + g21))                # last column: stationary P(moving)
}
cv <- array(apply(draws, 1, curves), c(length(hrs), 3, nrow(draws)))
diel <- data.frame(hour = hrs, curves(est[bi]),
                   apply(cv, 1:2, quantile, 0.025), apply(cv, 1:2, quantile, 0.975))
names(diel) <- c("hour", "g12", "g21", "p_move", "g12_lo", "g21_lo", "p_move_lo", "g12_hi", "g21_hi", "p_move_hi")

saveRDS(list(nstates = nstates, starts = starts_out, scale = scale_out, scale_truth = scale_truth,
             scale_track = data.frame(x = X[1:600], y = Y[1:600], s = s[1:600]),
             check = list(observed = observed, m2 = sims_m2, m2d = sims_m2d),
             six = six, diel = diel, aic = c(m2 = AIC(m2), m2d = AIC(m2d))),
        "data/s8_hmm.rds")
cat("Wrote data/s8_hmm.rds\n")
