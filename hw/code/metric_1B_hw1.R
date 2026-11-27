### Metric 1B HW1: CLT, moment conditions, and IV/GMM Monte Carlo

rm(list = ls()); gc()
library(data.table)
library(ggplot2)
library(fixest)
library(gmm)
set.seed(20261120)

R <- 2000
n <- c(10, 30, 100, 500)
dir.create("figure", showWarnings = FALSE, recursive = TRUE)
dir.create("hw/code/result", showWarnings = FALSE, recursive = TRUE)


### shared helpers
moment_stats <- function(x) {
  centered <- x - mean(x)
  m2 <- mean(centered^2)
  list(
    mean = mean(x),
    variance = var(x),
    skewness = mean(centered^3) / m2^(3 / 2),
    kurtosis = mean(centered^4) / m2^2
  )
}

density_hist <- function(...) {
  geom_histogram(
    aes(y = after_stat(density)),
    fill = "#6BAED6", colour = "white", alpha = 0.85, ...
  )
}

qq_layers <- function(size = 0.9) {
  list(
    stat_qq(colour = "#2C7FB8", alpha = 0.6, size = size),
    stat_qq_line(colour = "#D95F5F", linetype = "dashed", linewidth = 0.9)
  )
}

save_figure <- function(plot, name, height = 5.5) {
  ggsave(file.path("figure", paste0(name, ".pdf")), plot, width = 10, height = height)
}


### Experiment A: CLT for four distributions
# Cauchy has no finite mean or variance, so its raw sample mean is shown instead.
distribution_a <- list(
  exponential = list(label = "Exponential(1)", mu = 1, sigma = 1,
                     draw = function(m) rexp(m, rate = 1)),
  t5 = list(label = "Student t(5)", mu = 0, sigma = sqrt(5 / 3),
            draw = function(m) rt(m, df = 5)),
  bernoulli = list(label = "Bernoulli(0.1)", mu = 0.1, sigma = sqrt(0.1 * 0.9),
                   draw = function(m) rbinom(m, size = 1, prob = 0.1)),
  cauchy = list(label = "Cauchy", mu = NA_real_, sigma = NA_real_,
                draw = function(m) rcauchy(m))
)

summary_a <- list()

for (d in names(distribution_a)) {
  spec <- distribution_a[[d]]
  finite <- is.finite(spec$mu)

  # Each row of the R x n matrix is one Monte Carlo replication.
  simulation <- rbindlist(lapply(n, function(n_i) {
    sample_mean <- rowMeans(matrix(spec$draw(R * n_i), nrow = R))
    data.table(
      distribution = spec$label,
      n = n_i,
      statistic = if (finite) sqrt(n_i) * (sample_mean - spec$mu) / spec$sigma else sample_mean
    )
  }))
  summary_a[[d]] <- simulation[, moment_stats(statistic), by = .(distribution, n)]

  histogram <- ggplot(
    if (finite) simulation else simulation[between(statistic, -6, 6)],
    aes(x = statistic)
  ) +
    density_hist(binwidth = 0.25, boundary = 0) +
    stat_function(fun = dnorm, xlim = c(-6, 6), colour = "darkred", linewidth = 1) +
    facet_wrap(~n, nrow = 1) +
    labs(
      title = paste("Histogram:", spec$label),
      subtitle = if (finite) {
        "The standard normal density is shown in dark red"
      } else {
        "Cauchy sample means; normal density shown only as a comparison"
      },
      x = if (finite) expression(sqrt(n) * (bar(X) - mu) / sigma) else expression(bar(X)),
      y = "Density"
    ) +
    theme_minimal(base_size = 12) +
    if (!finite) coord_cartesian(xlim = c(-6, 6))

  qq_plot <- ggplot(simulation, aes(sample = statistic)) +
    qq_layers(size = 1) +
    facet_wrap(~n, nrow = 1) +
    labs(
      title = paste("Normal Q--Q Plot:", spec$label),
      x = "Theoretical normal quantiles",
      y = "Sample quantiles"
    ) +
    theme_minimal(base_size = 12) +
    if (!finite) coord_cartesian(ylim = c(-10, 10))

  save_figure(histogram, paste0("experiment_a_", d, "_histogram"), height = 3.4)
  save_figure(qq_plot, paste0("experiment_a_", d, "_qq"), height = 3.4)
}

experiment_a_summary <- rbindlist(summary_a)
print(experiment_a_summary)


### Experiment B: CLT for the moment conditions
draw_b <- function(m) {
  dt <- data.table(
    z1 = rnorm(m, mean = 1, sd = 1),
    z2 = rnorm(m, mean = 1, sd = 1),
    epsilon = (rchisq(m, df = 1) - 1) / sqrt(2)
  )
  dt[, e := sqrt((1 + z1^2) / 2) * epsilon]
}


### B.i true covariance matrix, approximated with one large sample
set.seed(20261121)
large_b <- draw_b(1e6)
Z_b <- as.matrix(large_b[, .(z1, z2)])

# crossprod(Z, e^2 * Z) is the sum of e_i^2 Z_i Z_i'.
Omega <- crossprod(Z_b, large_b$e^2 * Z_b) / nrow(Z_b)
# Covariance matrix under the false homoskedasticity assumption.
Omega_homoskedastic <- mean(large_b$e^2) * crossprod(Z_b) / nrow(Z_b)
dimnames(Omega) <- dimnames(Omega_homoskedastic) <- list(c("S1", "S2"), c("S1", "S2"))

rm(large_b, Z_b); gc()


### B.ii S_n = sqrt(n) * gbar_n and its quadratic forms
set.seed(20261122)
experiment_b_moments <- rbindlist(lapply(n, function(n_i) {
  dt <- draw_b(n_i * R)
  dt[, replication := rep(seq_len(R), each = n_i)]
  dt[, .(
    n = n_i,
    S1 = sqrt(n_i) * mean(z1 * e),
    S2 = sqrt(n_i) * mean(z2 * e)
  ), by = replication]
}))

S <- as.matrix(experiment_b_moments[, .(S1, S2)])
experiment_b_moments[, `:=`(
  chi2_correct = rowSums((S %*% solve(Omega)) * S),
  chi2_homoskedastic = rowSums((S %*% solve(Omega_homoskedastic)) * S)
)]

sd_S <- sqrt(diag(Omega))
moment_long <- melt(
  experiment_b_moments,
  id.vars = c("n", "replication"),
  measure.vars = c("S1", "S2"),
  variable.name = "component",
  value.name = "statistic"
)
moment_long[, standardized_statistic := statistic / sd_S[as.character(component)]]
experiment_b_summary <- moment_long[, moment_stats(statistic), by = .(component, n)]

normal_density_b <- rbindlist(lapply(names(sd_S), function(k) {
  x_grid <- seq(-4 * sd_S[[k]], 4 * sd_S[[k]], length.out = 400)
  data.table(component = k, statistic = x_grid, density = dnorm(x_grid, sd = sd_S[[k]]))
}))

angles <- seq(0, 2 * pi, length.out = 400)
ellipse_b <- as.data.table(
  sqrt(qchisq(0.95, df = 2)) * cbind(cos(angles), sin(angles)) %*% chol(Omega)
)

component_histogram <- ggplot(moment_long, aes(x = statistic)) +
  density_hist(binwidth = 0.4, boundary = 0) +
  geom_line(data = normal_density_b, aes(y = density), colour = "darkred", linewidth = 1) +
  facet_grid(component ~ n) +
  labs(
    title = "CLT for the Moment Conditions",
    subtitle = "Asymptotic marginal normal densities are shown in dark red",
    x = expression("Component of " * S[n]),
    y = "Density"
  ) +
  theme_minimal(base_size = 12)

component_qq_plot <- ggplot(moment_long, aes(sample = standardized_statistic)) +
  qq_layers() +
  facet_grid(component ~ n) +
  labs(
    title = "Normal Q--Q Plots for the Moment Conditions",
    subtitle = "Each component is standardized using its asymptotic standard deviation",
    x = "Theoretical normal quantiles",
    y = "Sample quantiles"
  ) +
  theme_minimal(base_size = 12)

moment_scatter_plot <- ggplot(experiment_b_moments, aes(x = S1, y = S2)) +
  geom_point(colour = "#2C7FB8", alpha = 0.25, size = 0.7) +
  geom_path(data = ellipse_b, colour = "darkred", linewidth = 1.1) +
  facet_wrap(~n, nrow = 1) +
  coord_equal(xlim = c(-12, 12), ylim = c(-10, 10)) +
  labs(
    title = "Joint Distribution of the Moment Conditions",
    subtitle = "The dark-red curve is the 95% ellipse of N(0, Omega)",
    x = "S1",
    y = "S2"
  ) +
  theme_minimal(base_size = 12)

chi_square_histogram <- ggplot(experiment_b_moments, aes(x = chi2_correct)) +
  density_hist(binwidth = 0.5, boundary = 0) +
  stat_function(fun = dchisq, args = list(df = 2), xlim = c(0, 15),
                colour = "darkred", linewidth = 1) +
  facet_wrap(~n, nrow = 1) +
  coord_cartesian(xlim = c(0, 15)) +
  labs(
    title = "Chi-Square Approximation of the Quadratic Form",
    subtitle = expression("The dark-red curve is the " * chi[2]^2 * " density"),
    x = expression(Q[n]),
    y = "Density"
  ) +
  theme_minimal(base_size = 12)


### B.iii correct versus homoskedastic standardization
quadratic_long <- melt(
  experiment_b_moments,
  id.vars = c("n", "replication"),
  measure.vars = c("chi2_correct", "chi2_homoskedastic"),
  variable.name = "standardization",
  value.name = "statistic"
)
quadratic_long[, standardization := fifelse(
  standardization == "chi2_correct", "Correct Omega", "Homoskedastic covariance"
)]

quadratic_summary <- quadratic_long[, .(
  mean = mean(statistic),
  variance = var(statistic),
  rejection_rate = mean(statistic > qchisq(0.95, df = 2))
), by = .(standardization, n)]

chi_square_qq_plot <- ggplot(quadratic_long, aes(sample = statistic)) +
  stat_qq(distribution = qchisq, dparams = list(df = 2),
          colour = "#2C7FB8", alpha = 0.6, size = 0.9) +
  geom_abline(intercept = 0, slope = 1, colour = "#D95F5F",
              linetype = "dashed", linewidth = 0.9) +
  facet_grid(standardization ~ n, scales = "free_y") +
  labs(
    title = expression(chi[2]^2 * " Q--Q Plots"),
    subtitle = "Correct and incorrectly homoskedastic covariance matrices",
    x = expression("Theoretical " * chi[2]^2 * " quantiles"),
    y = "Sample quantiles"
  ) +
  theme_minimal(base_size = 12)

save_figure(component_histogram, "experiment_b_component_histograms")
save_figure(component_qq_plot, "experiment_b_component_qq")
save_figure(moment_scatter_plot, "experiment_b_scatter", height = 3.4)
save_figure(chi_square_histogram, "experiment_b_chisq_histogram", height = 3.4)
save_figure(chi_square_qq_plot, "experiment_b_chisq_qq")

print(Omega)
print(Omega_homoskedastic)
print(experiment_b_summary)
print(quadratic_summary)


### Experiment C: data-generating process
draw_c <- function(m, rho = 0.5) {
  dt <- data.table(
    x1 = rnorm(m, mean = 1, sd = 1),
    v0 = rnorm(m, mean = 0.5, sd = 1),
    eta1 = rnorm(m),
    eta2 = rnorm(m),
    v = rnorm(m),
    a = rnorm(m),
    xi3 = rnorm(m)
  )
  # Planned investment x2_0 and its two noisy measures z1, z2. The demand
  # shock v enters both investment and the outcome innovation u.
  dt[, x2_0 := 0.5 * x1 + v0]
  dt[, `:=`(z1 = x2_0 + eta1, z2 = x2_0 + eta2, x2 = x2_0 + v)]
  # Extreme advance-order signals imply more dispersed output shocks.
  dt[, e := sqrt(0.25 * (1 + z1^2)) * (rho * v + sqrt(1 - rho^2) * a)]
  # z3 is invalid because it is directly correlated with the structural error.
  dt[, `:=`(z3 = xi3 + 0.5 * e, y = 1 + 2 * x1 + 2 * x2 + e)]
  dt[]
}

set.seed(20261122)
experiment_c_data <- rbindlist(lapply(n, function(n_i) {
  dt <- draw_c(n_i * R)
  dt[, `:=`(n = n_i, replication = rep(seq_len(R), each = n_i))]
}))


### C.i 2SLS and two-step efficient GMM, with and without the invalid z3
estimate_c <- function(dt, instruments) {
  tsls_fit <- feols(
    as.formula(paste("y ~ x1 | x2 ~", instruments)),
    data = dt, vcov = "hetero", ssc = ssc(K.adj = FALSE), notes = FALSE
  )
  gmm_fit <- gmm(
    y ~ x1 + x2, as.formula(paste("~ x1 +", instruments)),
    data = dt, type = "twoStep", vcov = "MDS"
  )

  # Manual J statistic, checked against gmm::specTest().
  g_bar <- colMeans(gmm_fit$gt)
  j_manual <- nrow(gmm_fit$gt) * drop(crossprod(g_bar, solve(gmm_fit$w0) %*% g_bar))
  j_package <- as.numeric(specTest(gmm_fit)$test[1, "J-test"])

  data.table(
    method = c("tsls", "efficient_gmm"),
    beta2 = c(coef(tsls_fit)[["fit_x2"]], coef(gmm_fit)[["x2"]]),
    se_beta2 = c(se(tsls_fit)[["fit_x2"]], sqrt(vcov(gmm_fit)["x2", "x2"])),
    j_manual = c(NA_real_, j_manual),
    j_package = c(NA_real_, j_package)
  )
}

instrument_sets <- c(valid = "z1 + z2", invalid_z3 = "z1 + z2 + z3")
experiment_c_estimates <- rbindlist(lapply(instrument_sets, function(z) {
  experiment_c_data[, estimate_c(.SD, z), by = .(n, replication)]
}), idcol = "instrument_set")
experiment_c_estimates[, method := factor(method, levels = c("tsls", "efficient_gmm"))]

for (set in names(instrument_sets)) {
  estimate_wide <- dcast(
    experiment_c_estimates[instrument_set == set],
    n + replication ~ method,
    value.var = c("beta2", "se_beta2")
  )
  setcolorder(estimate_wide, c(
    "n", "replication",
    "beta2_tsls", "se_beta2_tsls", "beta2_efficient_gmm", "se_beta2_efficient_gmm"
  ))
  file_tag <- if (set == "valid") "estimates" else "invalid_estimates"
  fwrite(estimate_wide, paste0("hw/code/result/experiment_c_", file_tag, ".csv"))
}


### C.ii asymptotic variances and pseudo-true values from one large sample
asymptotic_v22 <- function(Z, X, e) {
  N <- nrow(Z)
  Q_ZX <- crossprod(Z, X) / N
  W <- solve(crossprod(Z) / N)
  Omega_c <- crossprod(Z * e) / N
  bread <- solve(crossprod(Q_ZX, W %*% Q_ZX))
  V_tsls <- bread %*% crossprod(Q_ZX, W %*% Omega_c %*% W %*% Q_ZX) %*% bread
  V_efficient <- solve(crossprod(Q_ZX, solve(Omega_c, Q_ZX)))
  data.table(
    method = c("tsls", "efficient_gmm"),
    V22 = c(V_tsls["x2", "x2"], V_efficient["x2", "x2"])
  )
}

set.seed(20261123)
large_c <- draw_c(1e6)
X_large <- cbind(intercept = 1, x1 = large_c$x1, x2 = large_c$x2)
Z_large <- cbind(intercept = 1, x1 = large_c$x1, z1 = large_c$z1, z2 = large_c$z2)
Z3_large <- cbind(Z_large, z3 = large_c$z3)

# For the invalid set this is only a nominal benchmark that treats z3 as valid.
variance_c <- rbindlist(list(
  valid = asymptotic_v22(Z_large, X_large, large_c$e),
  invalid_z3 = asymptotic_v22(Z3_large, X_large, large_c$e)
), idcol = "instrument_set")

# Pseudo-true values are the probability limits with the invalid z3 included.
# Two-step GMM uses the centered covariance of the first-step (2SLS) moments,
# matching gmm(..., centeredVcov = TRUE).
Q_ZX3 <- crossprod(Z3_large, X_large) / nrow(Z3_large)
m_ZY3 <- crossprod(Z3_large, large_c$y) / nrow(Z3_large)
gmm_plim <- function(W) {
  drop(solve(crossprod(Q_ZX3, W %*% Q_ZX3), crossprod(Q_ZX3, W %*% m_ZY3)))
}

beta_star_tsls <- gmm_plim(solve(crossprod(Z3_large) / nrow(Z3_large)))
g_star <- Z3_large * drop(large_c$y - X_large %*% beta_star_tsls)
g_star <- sweep(g_star, 2, colMeans(g_star))
beta_star_gmm <- gmm_plim(solve(crossprod(g_star) / nrow(g_star)))

pseudo_true <- data.table(
  method = c("tsls", "efficient_gmm"),
  beta_star = c(beta_star_tsls[[3]], beta_star_gmm[[3]])
)

experiment_c_distribution <- experiment_c_estimates[, .(instrument_set, n, replication, method, beta2, se_beta2)]
experiment_c_distribution[variance_c, V22 := i.V22, on = .(instrument_set, method)]
experiment_c_distribution[, `:=`(
  sd_beta2 = sqrt(V22 / n),
  covered_95 = abs(beta2 - 2) <= qnorm(0.975) * se_beta2
)]
experiment_c_distribution[, standardized_beta2 := (beta2 - 2) / sd_beta2]
setorder(experiment_c_distribution, method)  # report all 2SLS rows first

experiment_c_part_ii_summary <- experiment_c_distribution[instrument_set == "valid", c(
  moment_stats(beta2),
  list(
    theoretical_mean = 2,
    theoretical_variance = first(V22) / first(n),
    coverage_rate = mean(covered_95)
  )
), by = .(n, method)]
setnames(experiment_c_part_ii_summary, c("mean", "variance"), c("simulated_mean", "simulated_variance"))

experiment_c_invalid_summary <- experiment_c_distribution[instrument_set == "invalid_z3", .(
  simulated_mean = mean(beta2),
  simulated_variance = var(beta2),
  nominal_mean = 2,
  nominal_variance = first(V22) / first(n),
  coverage_rate = mean(covered_95)
), by = .(n, method)]
experiment_c_invalid_summary[pseudo_true, pseudo_true := i.beta_star, on = "method"]
setcolorder(experiment_c_invalid_summary, "pseudo_true", after = "simulated_mean")

fwrite(experiment_c_part_ii_summary, "hw/code/result/experiment_c_part_ii_summary.csv")
fwrite(experiment_c_invalid_summary, "hw/code/result/experiment_c_invalid_summary.csv")

normal_density_c <- variance_c[, .(n = n), by = .(instrument_set, method, V22)][, {
  sd_i <- sqrt(V22 / n)
  width <- if (instrument_set == "valid") 5 else 4
  x_grid <- seq(2 - width * sd_i, 2 + width * sd_i, length.out = 400)
  .(beta2 = x_grid, density = dnorm(x_grid, mean = 2, sd = sd_i))
}, by = .(instrument_set, method, n)]
normal_density_c[, method := factor(method, levels = levels(experiment_c_estimates$method))]

label_ii <- labeller(method = c(tsls = "2SLS", efficient_gmm = "Two-step efficient GMM"))

experiment_c_histogram <- ggplot(
  experiment_c_distribution[instrument_set == "valid" & abs(standardized_beta2) <= 5],
  aes(x = beta2)
) +
  density_hist(bins = 35) +
  geom_line(data = normal_density_c[instrument_set == "valid"], aes(y = density),
            colour = "darkred", linewidth = 1) +
  facet_wrap(vars(method, n), nrow = 2, scales = "free", labeller = label_ii) +
  labs(x = expression(hat(beta)[2]), y = "Density") +
  theme_minimal(base_size = 12)

experiment_c_qq <- ggplot(
  experiment_c_distribution[instrument_set == "valid"],
  aes(sample = standardized_beta2)
) +
  qq_layers() +
  facet_grid(method ~ n, labeller = label_ii) +
  labs(x = "Theoretical normal quantiles", y = "Sample quantiles") +
  theme_minimal(base_size = 12)

save_figure(experiment_c_histogram, "experiment_c_beta2_histogram")
save_figure(experiment_c_qq, "experiment_c_beta2_qq")


### C.iii invalid instrument: sampling distribution of beta2
theme_experiment_c <- theme_minimal(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.9, "lines"),
    legend.position = "bottom",
    legend.title = element_blank()
  )

invalid_distribution <- experiment_c_distribution[instrument_set == "invalid_z3"]
invalid_distribution[, keep_plot := between(
  beta2, quantile(beta2, 0.005), quantile(beta2, 0.995)
), by = .(n, method)]

reference_lines <- rbind(
  data.table(method = c("tsls", "efficient_gmm"), value = 2, reference = "True value 2"),
  pseudo_true[, .(method, value = beta_star, reference = "Pseudo-true value")]
)
reference_lines[, `:=`(
  method = factor(method, levels = levels(experiment_c_estimates$method)),
  reference = factor(reference, levels = c("True value 2", "Pseudo-true value"))
)]

experiment_c_invalid_histogram <- ggplot(invalid_distribution[keep_plot == TRUE], aes(x = beta2)) +
  density_hist(bins = 35) +
  geom_line(
    data = normal_density_c[instrument_set == "invalid_z3"],
    aes(y = density, colour = "Nominal N(2, V/n)"),
    linewidth = 0.9
  ) +
  geom_vline(data = reference_lines, aes(xintercept = value, linetype = reference),
             colour = "grey15", linewidth = 0.6) +
  scale_colour_manual(values = c("Nominal N(2, V/n)" = "darkred")) +
  scale_linetype_manual(values = c("True value 2" = "dashed", "Pseudo-true value" = "solid")) +
  facet_wrap(
    vars(method, n), nrow = 2, scales = "free",
    labeller = labeller(
      method = c(tsls = "2SLS", efficient_gmm = "Efficient GMM"),
      n = function(x) paste0("n = ", x),
      .multi_line = FALSE
    )
  ) +
  labs(x = expression(hat(beta)[2]), y = "Density") +
  theme_experiment_c

save_figure(experiment_c_invalid_histogram, "experiment_c_invalid_beta2_histogram")


### C.iii J-test with valid and invalid instrument sets
experiment_c_j <- experiment_c_estimates[method == "efficient_gmm", .(
  n, replication, instrument_set,
  degrees_of_freedom = fifelse(instrument_set == "valid", 1L, 2L),
  j_manual, j_package
)]
experiment_c_j[, critical_value := qchisq(0.95, degrees_of_freedom)]
experiment_c_j[, `:=`(
  rejected_5 = j_manual > critical_value,
  package_difference = abs(j_manual - j_package)
)]

experiment_c_j_summary <- experiment_c_j[, .(
  mean_j = mean(j_manual),
  mean_j_package = mean(j_package),
  median_j = median(j_manual),
  mean_j_over_n = mean(j_manual) / first(n),
  rejection_rate = mean(rejected_5),
  size_error = if (first(instrument_set) == "valid") mean(rejected_5) - 0.05 else NA_real_,
  maximum_package_difference = max(package_difference)
), by = .(n, instrument_set, degrees_of_freedom)]

fwrite(experiment_c_j, "hw/code/result/experiment_c_j_statistics.csv")
fwrite(experiment_c_j_summary, "hw/code/result/experiment_c_j_summary.csv")

instrument_label <- c(valid = "Valid instruments", invalid_z3 = "Including invalid Z3")
panel_levels <- paste0(rep(instrument_label, each = length(n)), ", n = ", n)
experiment_c_j[, panel_label := factor(
  paste0(instrument_label[instrument_set], ", n = ", n),
  levels = panel_levels
)]

# Each panel has its own axes: the invalid-instrument J statistics live on a
# much larger scale than the chi-square(1) benchmark.
j_panels <- experiment_c_j[, .(
  j_min = if (first(instrument_set) == "valid") 0 else quantile(j_manual, 0.005),
  j_max = max(qchisq(0.99, first(degrees_of_freedom)), quantile(j_manual, 0.995)),
  critical_value = first(critical_value),
  label = sprintf("Reject: %.1f%%", 100 * mean(rejected_5))
), by = .(panel_label, degrees_of_freedom)]

j_plot_data <- experiment_c_j[j_panels, on = .(panel_label)][between(j_manual, j_min, j_max)]

chi_square_density_c <- j_panels[, {
  x_grid <- seq(if (degrees_of_freedom == 1L) 0.03 else 0,
                qchisq(0.995, degrees_of_freedom), length.out = 400)
  .(j_manual = x_grid, density = dchisq(x_grid, df = degrees_of_freedom))
}, by = panel_label]

experiment_c_j_plot <- ggplot(j_plot_data, aes(x = j_manual)) +
  density_hist(bins = 30, boundary = 0) +
  geom_line(data = chi_square_density_c, aes(y = density), colour = "darkred", linewidth = 0.9) +
  geom_vline(data = j_panels, aes(xintercept = critical_value),
             colour = "#D95F5F", linetype = "dashed", linewidth = 0.7) +
  geom_text(data = j_panels, aes(x = Inf, y = Inf, label = label),
            hjust = 1.05, vjust = 1.4, size = 3.2) +
  facet_wrap(vars(panel_label), nrow = 2, scales = "free") +
  coord_cartesian(clip = "off") +
  labs(x = expression(J[n]), y = "Density") +
  theme_experiment_c

# chi-square Q-Q plots of J (df = 1 and df = 2). The top 0.1% of each panel is
# dropped from the plot only.
j_qq_data <- experiment_c_j[, .(
  theoretical = qchisq(ppoints(.N), df = first(degrees_of_freedom)),
  sample = sort(j_manual),
  q999 = qchisq(0.999, df = first(degrees_of_freedom))
), by = panel_label][theoretical <= q999]

experiment_c_j_qq <- ggplot(j_qq_data, aes(x = theoretical, y = sample)) +
  geom_abline(intercept = 0, slope = 1, colour = "darkred", linewidth = 0.8) +
  geom_hline(data = j_panels, aes(yintercept = critical_value),
             colour = "#D95F5F", linetype = "dashed", linewidth = 0.6) +
  geom_point(colour = "#2C7FB8", alpha = 0.6, size = 0.9) +
  facet_wrap(vars(panel_label), nrow = 2, scales = "free") +
  labs(
    x = expression(paste("Theoretical ", chi[l - k]^2, " quantiles")),
    y = expression(paste("Sample quantiles of ", J[n]))
  ) +
  theme_experiment_c

save_figure(experiment_c_j_plot, "experiment_c_j_histogram")
save_figure(experiment_c_j_qq, "experiment_c_j_qq")
