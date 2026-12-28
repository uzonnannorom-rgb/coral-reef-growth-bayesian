# 01 - Fit three growth curves to coral reef recovery data
# Which curve fits best? Logistic, Gompertz or Richards
# Open coral-reef-growth-bayesian.Rproj first, then run this script.

library(cmdstanr)
library(posterior)
library(bayesplot)

dir.create("figures", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

# ---- Step 1: load the data ----
data <- read.csv("data/coralreef.csv")   # columns: t, hard.coral.cover

data_P <- list(
  nT = nrow(data),                 # number of observations
  ts = data$t,                     # observed time points
  P  = data$hard.coral.cover       # observed coral cover
)

# ---- Step 2: settings used for every model ----
# Same data, chains and tuning for all three models,
# so any difference comes from the growth curve itself.
run_model <- function(stan_file, inits) {
  mod <- cmdstan_model(stan_file)
  set.seed(42)                                   # same starting values every run
  init_list <- replicate(4, inits(), simplify = FALSE)  # one start per chain
  mod$sample(
    data            = data_P,
    init            = init_list,
    chains          = 4,       # 4 independent chains to check convergence
    parallel_chains = 4,
    iter_warmup     = 2000,    # burn-in (not used for results)
    iter_sampling   = 2000,    # draws kept for results
    save_warmup     = TRUE,    # kept for trace plots
    adapt_delta     = 0.99,    # more stable sampling for nonlinear curves
    refresh         = 250,
    seed            = 42
  )
}

# Starting values (not priors): positive values for all parameters
inits_3par <- function() list(
  r = rexp(1, 500), K = rexp(1, 0.01), C0 = rexp(1, 1), phi_inv = rexp(1, 1)
)
inits_rich <- function() list(
  r = rexp(1, 500), K = rexp(1, 0.01), C0 = rexp(1, 1), beta = rexp(1, 1), phi_inv = rexp(1, 1)
)

# ---- Step 3: fit the three models ----
fit_logistic <- run_model("stan/logistic_growth.stan", inits_3par)
fit_gomp     <- run_model("stan/gompertz_growth.stan", inits_3par)
fit_rich     <- run_model("stan/richards_growth.stan", inits_rich)

# ---- Step 4: convergence check and parameter summaries ----
# Rhat close to 1 means the chains agree; no divergent transitions is good.
fit_logistic$diagnostic_summary()
fit_logistic$summary(variables = c("r", "K", "C0", "phi_inv"))

fit_gomp$diagnostic_summary()
fit_gomp$summary(variables = c("r", "K", "C0", "phi_inv"))

fit_rich$diagnostic_summary()
fit_rich$summary(variables = c("r", "K", "C0", "beta", "phi_inv"))

# ---- Step 5: fitted curves ----
fitted_draws <- function(fit) {
  as.data.frame(as_draws_matrix(fit$draws(variables = paste0("y[", 1:nrow(data), ",1]"))))
}
samp_logistic <- fitted_draws(fit_logistic)
samp_gomp     <- fitted_draws(fit_gomp)
samp_rich     <- fitted_draws(fit_rich)

fitted_logistic <- apply(samp_logistic, 2, mean)
fitted_gomp     <- apply(samp_gomp, 2, mean)
fitted_rich     <- apply(samp_rich, 2, mean)

# Draw on screen and save a copy in figures/
save_plot <- function(file, draw, width = 900, height = 700) {
  draw()
  png(file.path("figures", file), width = width, height = height, res = 120)
  draw()
  invisible(dev.off())
}

plot_fit <- function(samp, fitted, title, line_col) {
  function() {
    plot(data$t, data$hard.coral.cover, pch = 16, col = "black",
         xlab = "Time", ylab = "Hard coral cover", main = title)
    lines(data$t, fitted, col = line_col, lwd = 2)                                    # mean curve
    lines(data$t, apply(samp, 2, quantile, probs = 0.025), col = "blue", lty = 2)    # 95% band
    lines(data$t, apply(samp, 2, quantile, probs = 0.975), col = "blue", lty = 2)
  }
}

save_plot("01_logistic_fit.png", plot_fit(samp_logistic, fitted_logistic, "Logistic model fit", "red"))
save_plot("02_gompertz_fit.png", plot_fit(samp_gomp, fitted_gomp, "Gompertz model fit", "red"))
save_plot("03_richards_fit.png", plot_fit(samp_rich, fitted_rich, "Richards model fit", "purple"))

save_plot("04_all_models.png", function() {
  plot(data$t, data$hard.coral.cover, pch = 16, col = "black",
       xlab = "Time", ylab = "Hard coral cover", main = "Logistic vs Gompertz vs Richards")
  lines(data$t, fitted_logistic, col = "red", lwd = 2)
  lines(data$t, fitted_gomp, col = "green3", lwd = 2)
  lines(data$t, fitted_rich, col = "purple", lwd = 2)
  legend("bottomright", legend = c("Data", "Logistic", "Gompertz", "Richards"),
         col = c("black", "red", "green3", "purple"),
         pch = c(16, NA, NA, NA), lwd = c(NA, 2, 2, 2), bty = "n")
})

# ---- Step 6: error between fitted curve and data (sum of squared errors) ----
y_obs <- data$hard.coral.cover
sse <- c(
  Logistic = sum((y_obs - fitted_logistic)^2),
  Gompertz = sum((y_obs - fitted_gomp)^2),
  Richards = sum((y_obs - fitted_rich)^2)
)
round(sse, 2)

# ---- Step 7: Richards posterior checks ----
pars_rich <- c("r", "K", "C0", "beta", "phi_inv")

p_hist  <- mcmc_hist(fit_rich$draws(), pars = pars_rich)
p_trace <- mcmc_trace(fit_rich$draws(inc_warmup = TRUE), pars = pars_rich, n_warmup = 2000)
print(p_hist)
print(p_trace)
ggplot2::ggsave("figures/05_richards_posteriors.png", p_hist, width = 9, height = 6, dpi = 120, bg = "white")
ggplot2::ggsave("figures/06_richards_trace.png", p_trace, width = 10, height = 6, dpi = 120, bg = "white")

png("figures/07_richards_pairs.png", width = 1400, height = 1400, res = 120)
print(mcmc_pairs(fit_rich$draws(), pars = pars_rich))
invisible(dev.off())

# ---- Step 8: save the fits for script 02 ----
fit_logistic$save_object("output/fit_logistic.rds")
fit_gomp$save_object("output/fit_gompertz.rds")
fit_rich$save_object("output/fit_richards.rds")
