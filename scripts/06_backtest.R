# Expanding-window, one-step-ahead backtest of the Monarch forecasts from
# 05_dlm_climate.R: does the climate-covariate Kalman filter actually predict
# next year's index better than simpler baselines, or was it just fitting
# in-sample noise?
#
# For each site, and for each test year t (after an initial training window),
# refit every method using only years before t, forecast year t, and compare
# to what was actually observed:
#
#   naive       - forecast = last observed log-index (random walk, no model)
#   climatology - forecast = mean of all prior years' log-index
#   kf_level    - local-level Kalman filter only (02/03's model), no climate
#   kf_climate  - level + regression on spring temp/precip anomaly (05's
#                 model), using the REALIZED climate anomaly for year t. This
#                 is a fair one-step forecast, not a leak: spring (Mar-May)
#                 weather is fully known well before a Pollard-walk season's
#                 later visits are tallied into that year's index.
#
# kf_level and kf_climate also get a forecast SD, so we can check whether
# their 95% intervals are well-calibrated (should contain ~95% of actuals).

library(dplyr)
library(readr)
library(dlm)
library(ggplot2)
library(tidyr)

annual_files <- list(
  "IL/RBZY - Monarch" = list(file = "output/trends/RBZY_Danaus_plexippus.csv", region = "IL"),
  "IL/CERX - Monarch" = list(file = "output/trends/CERX_Danaus_plexippus.csv", region = "IL"),
  "OH/GU:OH-37 - Monarch" = list(file = "output/trends/GU_OH_37_Danaus_plexippus.csv", region = "OH")
)
climate <- read_csv("output/spring_climate_covariates.csv", show_col_types = FALSE)
MIN_TRAIN <- 10

forecast_kf_level <- function(y_hist) {
  build <- function(par) dlmModPoly(order = 1, dV = exp(par[1]), dW = exp(par[2]))
  fit <- tryCatch(dlmMLE(y_hist, parm = c(0, 0), build = build, control = list(maxit = 500)),
                   error = function(e) NULL)
  if (is.null(fit)) return(list(mean = NA_real_, sd = NA_real_))

  mod <- build(fit$par)
  filt <- dlmFilter(y_hist, mod)
  TT <- length(y_hist)
  mT <- filt$m[TT + 1]
  CT <- as.numeric(dlmSvd2var(filt$U.C[[TT + 1]], filt$D.C[TT + 1, ]))
  fvar <- CT + as.numeric(mod$W) + as.numeric(mod$V)
  list(mean = mT, sd = sqrt(fvar))
}

forecast_kf_climate <- function(y_hist, X_hist, x_new) {
  build <- function(par) {
    level <- dlmModPoly(order = 1, dV = exp(par[1]), dW = exp(par[2]))
    reg <- dlmModReg(X_hist, addInt = FALSE, dV = 0, dW = c(0, 0))
    level + reg
  }
  fit <- tryCatch(dlmMLE(y_hist, parm = c(-1, -1), build = build, control = list(maxit = 500)),
                   error = function(e) NULL)
  if (is.null(fit)) return(list(mean = NA_real_, sd = NA_real_))

  mod <- build(fit$par)
  filt <- dlmFilter(y_hist, mod)
  TT <- length(y_hist)
  mT <- filt$m[TT + 1, ]
  CT <- dlmSvd2var(filt$U.C[[TT + 1]], filt$D.C[TT + 1, ])
  Fh <- c(1, x_new[1], x_new[2])
  Rh <- CT + mod$W
  fmean <- as.numeric(Fh %*% mT)
  fvar <- as.numeric(Fh %*% Rh %*% Fh) + as.numeric(mod$V)
  list(mean = fmean, sd = sqrt(fvar))
}

run_backtest <- function(label, spec) {
  annual <- read_csv(spec$file, show_col_types = FALSE)
  climate_site <- climate %>% filter(region == spec$region) %>% select(-region)
  df <- annual %>% select(year, log_index) %>% inner_join(climate_site, by = "year") %>% arrange(year)

  n <- nrow(df)
  out <- vector("list", n - MIN_TRAIN)

  for (i in seq(MIN_TRAIN + 1, n)) {
    hist <- df[seq_len(i - 1), ]
    actual <- df$log_index[i]
    x_new <- c(df$temp_anom[i], df$precip_anom[i])

    naive <- tail(hist$log_index, 1)
    climatology <- mean(hist$log_index)
    kfl <- forecast_kf_level(hist$log_index)
    kfc <- forecast_kf_climate(hist$log_index, as.matrix(hist[, c("temp_anom", "precip_anom")]), x_new)

    out[[i - MIN_TRAIN]] <- tibble(
      combo = label, year = df$year[i], actual = actual,
      method = c("naive", "climatology", "kf_level", "kf_climate"),
      forecast = c(naive, climatology, kfl$mean, kfc$mean),
      sd = c(NA, NA, kfl$sd, kfc$sd)
    )
  }
  bind_rows(out)
}

backtest <- bind_rows(lapply(names(annual_files), function(l) run_backtest(l, annual_files[[l]])))
backtest <- backtest %>%
  mutate(
    error = actual - forecast,
    abs_error = abs(error),
    sq_error = error^2,
    in_ci95 = ifelse(!is.na(sd), abs_error <= 1.96 * sd, NA)
  )

write_csv(backtest, "output/backtest_results.csv")

summary_tbl <- backtest %>%
  group_by(combo, method) %>%
  summarise(
    n_folds = n(),
    mae = mean(abs_error),
    rmse = sqrt(mean(sq_error)),
    coverage_95 = mean(in_ci95, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(summary_tbl, "output/backtest_summary.csv")

overall <- backtest %>%
  group_by(method) %>%
  summarise(
    n_folds = n(),
    mae = mean(abs_error),
    rmse = sqrt(mean(sq_error)),
    coverage_95 = mean(in_ci95, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(rmse)
write_csv(overall, "output/backtest_overall.csv")

cat("== per-site backtest summary ==\n")
print(summary_tbl, n = 30)
cat("\n== pooled across all 3 sites ==\n")
print(overall)

## ---- plot: RMSE by method, per site and pooled ----------------------------
method_levels <- c("naive", "climatology", "kf_level", "kf_climate")
method_colors <- c(
  naive = "#2a78d6", climatology = "#eb6834",
  kf_level = "#1baf7a", kf_climate = "#eda100"
)

plot_tbl <- summary_tbl %>%
  mutate(method = factor(method, levels = method_levels)) %>%
  bind_rows(overall %>% mutate(combo = "All sites (pooled)", method = factor(method, levels = method_levels)))

p <- ggplot(plot_tbl, aes(x = method, y = rmse, fill = method)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%.2f", rmse)), vjust = -0.4, size = 3, color = "#0b0b0b") +
  facet_wrap(~factor(combo, levels = c(names(annual_files), "All sites (pooled)")), nrow = 1) +
  scale_fill_manual(values = method_colors) +
  labs(
    title = "Backtest: one-step-ahead forecast error by method",
    subtitle = "Lower is better. Climate covariates do not clearly beat simpler baselines out-of-sample.",
    x = NULL, y = "RMSE (log-index scale)", fill = "Method"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom"
  )

ggsave("output/backtest_rmse.png", p, width = 11, height = 4.5, dpi = 150)
cat("Saved output/backtest_rmse.png\n")
