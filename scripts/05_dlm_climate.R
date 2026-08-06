# Extends the local-level Kalman filter from 02/03 with climate covariates:
# a dynamic linear model of the form
#
#   log(1 + flight_index_t) = mu_t + beta_temp * temp_anom_t + beta_precip * precip_anom_t + v_t
#   mu_t = mu_{t-1} + w_t
#
# fit separately per Monarch site (IL/RBZY, IL/CERX, OH/GU:OH-37), so beta_temp
# and beta_precip are estimated per site and can be compared directly: does a
# warm/dry spring help or hurt the flight-period index, and does that differ
# by region? Regression coefficients are allowed a small amount of drift
# (dW > 0) rather than forced fully static, so the fit can show whether
# beta_temp/beta_precip are fit as STATIC coefficients (dW fixed at 0), not
# time-varying. Allowing them to drift was tried first and is not
# identifiable with only 18-21 yearly points per site: MLE landed on wildly
# different, unstable dW values depending on the site (0 for RBZY, ~0.4-0.8
# for CERX) despite RBZY and CERX sharing identical climate covariates - a
# sign of an over-parameterized fit, not a real difference in climate
# sensitivity. A static coefficient (one number per site) is the version of
# this model that's actually identifiable at this sample size, and is the
# standard structural-time-series formulation (level + fixed regressors).
#
# Caveat: 18-21 yearly points per site is still a small sample - treat the
# fitted coefficients as illustrative and directionally interesting (e.g.
# "wetter spring correlates with higher index at both IL sites"), not as a
# rigorously powered climate-sensitivity estimate.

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

fit_climate_dlm <- function(annual, climate_site) {
  df <- annual %>%
    select(year, log_index) %>%
    inner_join(climate_site, by = "year") %>%
    arrange(year)

  X <- as.matrix(df[, c("temp_anom", "precip_anom")])
  y <- df$log_index

  build_mod <- function(par) {
    level <- dlmModPoly(order = 1, dV = exp(par[1]), dW = exp(par[2]))
    reg <- dlmModReg(X, addInt = FALSE, dV = 0, dW = c(0, 0))
    level + reg
  }

  fit <- dlmMLE(y, parm = c(-1, -1), build = build_mod,
                control = list(maxit = 500))
  mod <- build_mod(fit$par)
  filt <- dlmFilter(y, mod)
  smooth <- dlmSmooth(filt)

  state <- dropFirst(smooth$s)  # columns: level, beta_temp, beta_precip
  df$level <- state[, 1]
  df$beta_temp <- state[, 2]
  df$beta_precip <- state[, 3]
  df$fitted <- df$level + df$beta_temp * df$temp_anom + df$beta_precip * df$precip_anom

  list(
    df = df, mod = mod, filt = filt, fit = fit,
    dV = exp(fit$par[1]), dW_level = exp(fit$par[2])
  )
}

#' One-step-ahead forecast of log(1+index) under a given spring
#' temp/precip-anomaly scenario. `dlmForecast` doesn't support this model
#' (it requires a time-invariant FF/GG/V/W, and ours has covariate-driven
#' FF), but the recursion is simple to write by hand here because both state
#' blocks (level, fixed regression coefficients) evolve with G = I: the
#' one-step-ahead state mean is just the last filtered mean, and its
#' variance grows by exactly W.
forecast_scenario <- function(res, temp_anom, precip_anom) {
  filt <- res$filt
  TT <- nrow(filt$m) - 1
  mT <- filt$m[TT + 1, ]
  CT <- dlmSvd2var(filt$U.C[[TT + 1]], filt$D.C[TT + 1, ])

  Fh <- c(1, temp_anom, precip_anom)
  Rh <- CT + res$mod$W
  fmean <- as.numeric(Fh %*% mT)
  fvar <- as.numeric(Fh %*% Rh %*% Fh) + as.numeric(res$mod$V)
  se <- sqrt(fvar)

  tibble(
    log_index_forecast = fmean,
    lower = as.numeric(fmean - 1.96 * se),
    upper = as.numeric(fmean + 1.96 * se),
    index_forecast = expm1(fmean)
  )
}

## +-1 SD spring temp/precip anomaly scenarios, illustrating a forecast
## conditional on next year's weather rather than a plain trend extrapolation.
scenarios <- tribble(
  ~scenario,   ~temp_anom, ~precip_anom,
  "typical",    0,          0,
  "warm & dry", 1,         -1,
  "cool & wet", -1,         1
)

results <- list()
coef_summary <- list()
forecasts <- list()

for (label in names(annual_files)) {
  spec <- annual_files[[label]]
  annual <- read_csv(spec$file, show_col_types = FALSE)
  climate_site <- climate %>% filter(region == spec$region) %>% select(-region)

  res <- fit_climate_dlm(annual, climate_site)
  results[[label]] <- res$df %>% mutate(combo = label)

  last <- tail(res$df, 1)
  coef_summary[[label]] <- tibble(
    combo = label,
    beta_temp = last$beta_temp,
    beta_precip = last$beta_precip,
    dV = res$dV,
    dW_level = res$dW_level
  )

  cat(sprintf(
    "%-25s beta_temp=%+.3f  beta_precip=%+.3f  (dV=%.3f dW_level=%.4f)\n",
    label, last$beta_temp, last$beta_precip, res$dV, res$dW_level
  ))

  fc <- bind_rows(lapply(seq_len(nrow(scenarios)), function(i) {
    bind_cols(
      scenario = scenarios$scenario[i],
      forecast_scenario(res, scenarios$temp_anom[i], scenarios$precip_anom[i])
    )
  })) %>% mutate(combo = label, forecast_year = max(annual$year) + 1, .before = 1)
  forecasts[[label]] <- fc

  cat("  next-year (", fc$forecast_year[1], ") forecast index by scenario:\n", sep = "")
  for (i in seq_len(nrow(fc))) {
    cat(sprintf(
      "    %-10s index~%.1f  (95%% CI %.1f - %.1f)\n",
      fc$scenario[i], fc$index_forecast[i], expm1(fc$lower[i]), expm1(fc$upper[i])
    ))
  }
}

coef_summary <- bind_rows(coef_summary)
write_csv(coef_summary, "output/climate_coefficients.csv")

forecasts <- bind_rows(forecasts)
write_csv(forecasts, "output/climate_scenario_forecasts.csv")

all_df <- bind_rows(results)
write_csv(all_df, "output/climate_dlm_fitted.csv")

## ---- plot: observed vs level-only vs level+climate fitted -----------------
plot_df <- all_df %>%
  select(combo, year, log_index, level, fitted) %>%
  pivot_longer(c(level, fitted), names_to = "component", values_to = "value") %>%
  mutate(component = recode(component,
    level = "level only (no climate)",
    fitted = "level + climate covariates"
  ))

p <- ggplot(plot_df, aes(x = year)) +
  geom_point(aes(y = log_index), color = "black", size = 1) +
  geom_line(aes(y = value, color = component), linewidth = 0.9) +
  facet_wrap(~combo, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c(
    "level only (no climate)" = "grey60",
    "level + climate covariates" = "steelblue"
  )) +
  labs(
    title = "Monarch flight-period index: climate-adjusted state-space fit",
    subtitle = "Points: observed log index. Grey: latent level alone. Blue: level + spring temp/precip effect",
    x = "Year", y = "log(1 + flight-period index)", color = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")

ggsave("output/climate_dlm_fit.png", p, width = 8, height = 8, dpi = 150)
cat("Saved output/climate_dlm_fit.png\n")
