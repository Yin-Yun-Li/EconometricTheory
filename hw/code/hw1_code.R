### Question 4
rm(list = ls()); gc()
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(fixest)

set.seed(20260921)
dir.create("figure", showWarnings = FALSE, recursive = TRUE)

##### 4.1 WLLN
# Generate random samples from a Chi-squared(5) distribution
X <- rchisq(100, 5)
Y <- rchisq(10000, 5)
mean(X)
mean(Y)

##### 4.2 CLT
# Each column is one random sample
set.seed(20261011)
rv_sample <- matrix(
  rchisq(1000 * 1000, df = 5),
  nrow = 1000,
  ncol = 1000
) |>
  as.data.table()

# Plot the first random sample with the theoretical Chi-squared(5) density
q4_chisq_plot <- ggplot(rv_sample, aes(x = V1)) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 30,
    fill = "#6BAED6",
    colour = "white",
    alpha = 0.85
  ) +
  stat_function(
    fun = dchisq,
    args = list(df = 5),
    colour = "darkred",
    linewidth = 1.2
  ) +
  labs(
    title = "Random Sample from Chi-squared(5)",
    subtitle = "Histogram with theoretical density",
    x = "Value",
    y = "Density"
  ) +
  theme_minimal(base_size = 13)

q4_chisq_plot
ggsave(
  "figure/q4_chisq_sample.pdf",
  plot = q4_chisq_plot,
  width = 7,
  height = 4.5
)

##### 4.2 CLT
# Z is the sample mean from each random sample
zbar_vec <- colMeans(rv_sample) |> as.vector()

mean(zbar_vec)
var(zbar_vec)

# Compare the empirical distribution with the CLT approximation
q4_clt_plot <- ggplot(
  data.table(Z = zbar_vec),
  aes(x = Z)
) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 30,
    fill = "#6BAED6",
    colour = "white",
    alpha = 0.85
  ) +
  stat_function(
    fun = dnorm,
    args = list(mean = 5, sd = sqrt(10 / nrow(rv_sample))),
    colour = "darkred",
    linewidth = 1.2
  ) +
  labs(
    title = "Central Limit Theorem for Sample Means",
    subtitle = "Empirical sample means with the CLT normal approximation",
    x = "Z",
    y = "Density"
  ) +
  theme_minimal(base_size = 13)

q4_clt_plot
ggsave(
  "figure/q4_clt_sample_means.pdf",
  plot = q4_clt_plot,
  width = 7,
  height = 4.5
)



### Question 5
#### 5.2
dt <- fread("hw/code/data/MROZ.csv", select = c(
  "lwage", "educ", "exper", "expersq", "motheduc", "fatheduc", "inlf"
))

setDT(dt)

e1 <- feols(lwage ~ educ, dt)
e2 <- feols(lwage ~ educ + exper + expersq, dt)


etable(e1, e2, tex = T)
etable(e1, e2, coefstat = "pvalue")

#### 5.3
beta_educ <- coef(e2)[["educ"]]
100 * beta_educ
100 * (exp(beta_educ) - 1)

#### 5.4
X <- model.matrix(e2)
e <- resid(e2)
dim(X)
length(e)
t(X)%*%e

dt_fwl <- dt[complete.cases(lwage, educ, exper, expersq)]
s1 <- feols(lwage~exper+expersq, dt_fwl)
s2 <- feols(educ~exper+expersq, dt_fwl)
resid_dt <- data.table(lwage_resid = s1$residual,
   educ_resid = s2$residual)
fwl_double_resid <- feols(lwage_resid ~ educ_resid, data = resid_dt)
etable(fwl_double_resid)

#### 5.5
dt[ ,educ_months := 12*educ]
e3 <- feols(lwage ~ educ_months + exper + expersq, dt)
etable(e2, e3, tex = T)
etable(e2, e3, coefstat = "pvalue")


educ_e2 <- coeftable(e2)["educ", ]
educ_e3 <- coeftable(e3)["educ_months", ]
fitted_e2 <- fitted(e2)
fitted_e3 <- fitted(e3)

rescaling_check <- data.table(
  statistic = c(
    "Education coefficient",
    "Standard error",
    "t-statistic",
    "p-value",
    "Fitted-value range",
    "R-squared"
  ),
  `e2: educ` = c(
    sprintf("%.6f", educ_e2["Estimate"]),
    sprintf("%.6f", educ_e2["Std. Error"]),
    sprintf("%.6f", educ_e2["t value"]),
    sprintf("%.4e", educ_e2["Pr(>|t|)"]),
    sprintf("[%.6f, %.6f]", min(fitted_e2), max(fitted_e2)),
    sprintf("%.6f", r2(e2, "r2"))
  ),
  `e3: educ_months` = c(
    sprintf("%.6f", educ_e3["Estimate"]),
    sprintf("%.6f", educ_e3["Std. Error"]),
    sprintf("%.6f", educ_e3["t value"]),
    sprintf("%.4e", educ_e3["Pr(>|t|)"]),
    sprintf("[%.6f, %.6f]", min(fitted_e3), max(fitted_e3)),
    sprintf("%.6f", r2(e3, "r2"))
  ),
  numerical_check = c(
    sprintf("e2/e3 = %.6f", educ_e2["Estimate"] / educ_e3["Estimate"]),
    sprintf("e2/e3 = %.6f", educ_e2["Std. Error"] / educ_e3["Std. Error"]),
    sprintf("absolute difference = %.2e", abs(educ_e2["t value"] - educ_e3["t value"])),
    sprintf("absolute difference = %.2e", abs(educ_e2["Pr(>|t|)"] - educ_e3["Pr(>|t|)"])),
    sprintf("maximum absolute difference = %.2e", max(abs(fitted_e2 - fitted_e3))),
    sprintf("absolute difference = %.2e", abs(r2(e2, "r2") - r2(e3, "r2")))
  )
)

rescaling_check

