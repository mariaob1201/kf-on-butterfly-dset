# Two-stage abundance trend estimate for Monarchs (Danaus plexippus) at
# Illinois BMN site RBZY, 2001-2020:
#
#  Stage 1 (within a season): collapse each year's ~9 transect visits into a
#  single seasonal abundance index via trapezoidal integration of counts over
#  day-of-year (the standard Pollard-walk "flight period index" - it turns
#  unevenly-spaced repeat counts into one number per year).
#
#  Stage 2 (across years): treat that 20-point annual index series as noisy
#  observations of a slowly-evolving latent population level, and recover the
#  latent trend with a Kalman filter/smoother. This is the same logic the UK
#  Butterfly Monitoring Scheme's collated index uses a Kalman filter for: a
#  local-level model handles observation noise AND missing years (a year with
#  zero or one visit shows up as high-variance, not as a broken series) far
#  better than plotting the raw annual totals.

library(dplyr)
library(dlm)
library(ggplot2)

visits <- read.csv("output/rbzy_danaus_visits.csv")

## ---- Stage 1: trapezoidal flight-period index per year -------------------
flight_index <- function(doy, count) {
  o <- order(doy)
  doy <- doy[o]; count <- count[o]
  if (length(doy) < 2) return(NA_real_)
  sum(diff(doy) * (head(count, -1) + tail(count, -1)) / 2)
}

annual <- visits %>%
  group_by(year) %>%
  summarise(
    n_visits = n(),
    index = flight_index(doy, count),
    .groups = "drop"
  ) %>%
  arrange(year)

# fill any year with too few visits to integrate as NA -> the Kalman filter
# below handles missing observations natively.
full_years <- data.frame(year = min(annual$year):max(annual$year))
annual <- full_years %>% left_join(annual, by = "year")

y <- log1p(annual$index)  # log scale: counts are non-negative & right-skewed

## ---- Stage 2: local-level Kalman filter across years ----------------------
build_mod <- function(par) {
  dlmModPoly(order = 1, dV = exp(par[1]), dW = exp(par[2]))
}

fit <- dlmMLE(y, parm = c(0, 0), build = build_mod)
mod <- build_mod(fit$par)

filt <- dlmFilter(y, mod)
smooth <- dlmSmooth(filt)

smooth_var <- dropFirst(unlist(dlmSvd2var(smooth$U.S, smooth$D.S)))
smooth_mean <- dropFirst(smooth$s)

annual$log_index <- y
annual$kf_smooth <- smooth_mean
annual$kf_lower <- smooth_mean - 1.96 * sqrt(smooth_var)
annual$kf_upper <- smooth_mean + 1.96 * sqrt(smooth_var)

cat("Estimated observation variance (dV):", exp(fit$par[1]), "\n")
cat("Estimated state (trend) variance (dW):", exp(fit$par[2]), "\n")
write.csv(annual, "output/rbzy_danaus_annual_trend.csv", row.names = FALSE)

## ---- plot ------------------------------------------------------------------
p <- ggplot(annual, aes(x = year)) +
  geom_ribbon(aes(ymin = kf_lower, ymax = kf_upper), fill = "steelblue", alpha = 0.2) +
  geom_line(aes(y = kf_smooth), color = "steelblue", linewidth = 1) +
  geom_point(aes(y = log_index), color = "black", na.rm = TRUE) +
  labs(
    title = "Monarch (Danaus plexippus) abundance trend, IL BMN site RBZY",
    subtitle = "Points: log flight-period index per year. Line/band: Kalman smoother (local-level model, 95% CI)",
    x = "Year", y = "log(1 + flight-period index)"
  ) +
  theme_minimal()

ggsave("output/monarch_rbzy_trend.png", p, width = 8, height = 5, dpi = 150)
cat("Saved plot to output/monarch_rbzy_trend.png\n")
