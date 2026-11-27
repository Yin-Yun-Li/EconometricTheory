### Question 3
#### Data generation for Questions 3.1--3.4

library(data.table)
library(fixest)
library(ggplot2)

set.seed(20261021)

n <- 2000
Z <- rbinom(n, 1, 0.5)          # randomized encouragement
A <- rnorm(n)                    # unobserved motivation
v <- rnorm(n)
u <- rnorm(n)
D <- 0.8 * Z + 0.8 * A + v      # training intensity
Y <- 1 + 0.70 * D + 0.9 * A + u # earnings outcome
D_weak <- 0.05 * Z + 0.8 * A + v
Y_weak <- 1 + 0.70 * D_weak + 0.9 * A + u
Y_direct <- Y + 0.5 * Z  # encouragement also directly raises earnings

ivdat <- data.table(Y, D, Z, D_weak, Y_weak, Y_direct)

#### 3.1 Estimate the competing models

ols <- feols(Y ~ D, data = ivdat, vcov = "hetero")
fs <- feols(D ~ Z, data = ivdat, vcov = "hetero")
rf <- feols(Y ~ Z, data = ivdat, vcov = "hetero")
tsls <- feols(Y ~ 1 | D ~ Z, data = ivdat, vcov = "hetero")

etable(
  ols, fs, rf, tsls,
  headers = c("OLS", "First stage", "Reduced form", "2SLS")
)

#### 3.2 Verify the reduced-form/first-stage ratio

coef(rf)[["Z"]] / coef(fs)[["Z"]]
coef(tsls)[["fit_D"]]

#### 3.3 Evaluate instrument relevance

fs$coeftable["Z", "Estimate"]
fs$coeftable["Z", "t value"]
fs$coeftable["Z", "t value"]^2

#### 3.4 Compare the baseline and alternative designs

tsls_weak <- feols(Y_weak ~ 1 | D_weak ~ Z, data = ivdat, vcov = "hetero")
tsls_direct <- feols(Y_direct ~ 1 | D ~ Z, data = ivdat, vcov = "hetero")

fitstat(tsls_weak, "ivwald", vcov = "hetero")
fitstat(tsls_direct, "ivwald", vcov = "hetero")

etable(
  tsls, tsls_weak, tsls_direct,
  headers = c("Baseline", "Weak relevance", "Direct effect")
)


### Question 5
#### 5.1 Generate the sample

DGP <- function(N, theta, x1_mean, x1_sd, x2_lambda,
                error_mean, error_sd) {
  dt <- data.table(
    x1 = rnorm(N, x1_mean, x1_sd),
    x2 = rpois(N, x2_lambda),
    epsilon = rnorm(N, error_mean, error_sd)
  )

  dt[, y := drop(
    cbind(1, as.matrix(.SD)) %*% theta + epsilon
  ), .SDcols = c("x1", "x2")]

  dt[, .(y, x1, x2)]
}

set.seed(12345678)

dt1 <- DGP(
  N = 100,
  theta = matrix(c(1, 1, -2), ncol = 1),
  x1_mean = 2,
  x1_sd = 1,
  x2_lambda = 4,
  error_mean = 0,
  error_sd = 1
)

#### 5.2 Estimate theta and its covariance matrix

reg1 <- feols(y ~ x1 + x2, data = dt1)
theta_hat_old <- coef(reg1)
V_theta_hat_old <- vcov(reg1)

theta_hat_old
V_theta_hat_old

#### 5.3 Change the variance of x1 from 1 to 36

set.seed(12345678)

dt2 <- DGP(
  N = 100,
  theta = matrix(c(1, 1, -2), ncol = 1),
  x1_mean = 2,
  x1_sd = 6,
  x2_lambda = 4,
  error_mean = 0,
  error_sd = 1
)

reg2 <- feols(y ~ x1 + x2, data = dt2)
theta_hat_new <- coef(reg2)
V_theta_hat_new <- vcov(reg2)

theta_hat_new
V_theta_hat_new

variance_comparison <- data.table(
  parameter = c("beta1", "beta2"),
  `Var(x1) = 1` = diag(V_theta_hat_old)[c("x1", "x2")],
  `Var(x1) = 36` = diag(V_theta_hat_new)[c("x1", "x2")]
)

variance_comparison

#### 5.4 Repeat the simulation 1,000 times

set.seed(12345678)

n_rep <- 1000
theta_hat_sim <- matrix(
  NA_real_,
  nrow = n_rep,
  ncol = 3,
  dimnames = list(NULL, c("alpha", "beta1", "beta2"))
)

for (r in seq_len(n_rep)) {
  dt_r <- DGP(
    N = 100,
    theta = matrix(c(1, 1, -2), ncol = 1),
    x1_mean = 2,
    x1_sd = 1,
    x2_lambda = 4,
    error_mean = 0,
    error_sd = 1
  )

  reg_r <- feols(y ~ x1 + x2, data = dt_r)
  theta_hat_sim[r, ] <- coef(reg_r)
}

theta_hat_dt <- as.data.table(theta_hat_sim)
theta_hat_long <- melt(
  theta_hat_dt,
  measure.vars = names(theta_hat_dt),
  variable.name = "parameter",
  value.name = "estimate"
)

theta_true <- c(alpha = 1, beta1 = 1, beta2 = -2)
Q <- matrix(
  c(
    1, 2, 4,
    2, 5, 8,
    4, 8, 20
  ),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(names(theta_true), names(theta_true))
)
limiting_variance <- diag(solve(Q)) / 100

simulation_summary <- theta_hat_long[, .(
  empirical_mean = mean(estimate),
  empirical_variance = var(estimate),
  limiting_mean = theta_true[parameter[1]],
  limiting_variance = limiting_variance[parameter[1]]
), by = parameter]

simulation_summary

limiting_density <- simulation_summary[, {
  grid <- seq(
    limiting_mean - 4 * sqrt(limiting_variance),
    limiting_mean + 4 * sqrt(limiting_variance),
    length.out = 400
  )
  .(
    estimate = grid,
    density = dnorm(grid, limiting_mean, sqrt(limiting_variance))
  )
}, by = parameter]

q5_sampling_plot <- ggplot(theta_hat_long, aes(x = estimate)) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 30,
    fill = "#6BAED6",
    colour = "white",
    alpha = 0.85
  ) +
  geom_line(
    data = limiting_density,
    aes(x = estimate, y = density),
    inherit.aes = FALSE,
    colour = "darkred",
    linewidth = 1.1
  ) +
  geom_vline(
    data = simulation_summary,
    aes(xintercept = limiting_mean),
    colour = "darkred",
    linetype = "dashed"
  ) +
  facet_wrap(~parameter, scales = "free", nrow = 1) +
  labs(
    title = "Sampling Distributions of the OLS Estimators",
    subtitle = "1,000 replications; limiting normal densities in dark red",
    x = "Estimate",
    y = "Density"
  ) +
  theme_minimal(base_size = 12)

q5_sampling_plot
dir.create("figure", showWarnings = FALSE, recursive = TRUE)
ggsave(
  "figure/q5_sampling_distributions.pdf",
  plot = q5_sampling_plot,
  width = 9,
  height = 3.6
)
