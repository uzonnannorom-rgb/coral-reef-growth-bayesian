# 02 - Bayesian model validation
# Which model actually explains the data?
# We compare how well each model predicts the data, not the parameter values:
#   - LOO (leave-one-out) for predictive performance
#   - Posterior predictive check: does data simulated from the model look like the real data?
# Run 01_fit_growth_models.R first.

library(cmdstanr)
library(posterior)
library(loo)

data <- read.csv("data/coralreef.csv")

fit_logistic <- readRDS("output/fit_logistic.rds")
fit_gomp     <- readRDS("output/fit_gompertz.rds")
fit_rich     <- readRDS("output/fit_richards.rds")

# ---- Step 1: LOO comparison ----
# Uses log_lik from the Stan models = how well the model explains each data point
loo_logistic <- fit_logistic$loo(variables = "log_lik")
loo_gomp     <- fit_gomp$loo(variables = "log_lik")
loo_rich     <- fit_rich$loo(variables = "log_lik")

# Top row = best model. elpd_diff = how much worse than the best; se_diff = its uncertainty.
loo_compare(list(Logistic = loo_logistic, Gompertz = loo_gomp, Richards = loo_rich))

# ---- Step 2: posterior predictive check ----
ppc_vars <- paste0("P_rep[", 1:nrow(data), "]")
ppc_mean <- function(fit) {
  apply(fit$draws(variables = ppc_vars, format = "matrix"), 2, mean)
}

ppc_log_mean  <- ppc_mean(fit_logistic)
ppc_gomp_mean <- ppc_mean(fit_gomp)
ppc_rich_mean <- ppc_mean(fit_rich)

draw_ppc <- function() {
  plot(data$t, data$hard.coral.cover, pch = 16, col = "black",
       xlab = "Time", ylab = "Hard coral cover", main = "Posterior Predictive Comparison")
  lines(data$t, ppc_log_mean,  col = "red",    lwd = 2)
  lines(data$t, ppc_gomp_mean, col = "green3", lwd = 2)
  lines(data$t, ppc_rich_mean, col = "purple", lwd = 2)
  legend("bottomright", legend = c("Data", "Logistic", "Gompertz", "Richards"),
         col = c("black", "red", "green3", "purple"),
         pch = c(16, NA, NA, NA), lwd = c(NA, 2, 2, 2), bty = "n")
}

draw_ppc()
png("figures/08_posterior_predictive.png", width = 900, height = 700, res = 120)
draw_ppc()
invisible(dev.off())
