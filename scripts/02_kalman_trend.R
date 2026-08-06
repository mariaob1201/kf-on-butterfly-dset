# Single-example entry point: fits the local-level Kalman filter/smoother to
# the RBZY/Monarch annual index and plots it. See scripts/lib_kf_pipeline.R
# for the shared logic, or scripts/03_run_all_combos.R for several
# species/sites at once with a combined comparison plot.

library(ggplot2)
source("scripts/lib_kf_pipeline.R")

visits <- read.csv("output/rbzy_danaus_visits.csv")
annual <- annual_index(visits)
fit <- kalman_smooth(annual)
annual <- fit$annual

cat("Estimated observation variance (dV):", fit$dV, "\n")
cat("Estimated state (trend) variance (dW):", fit$dW, "\n")
write.csv(annual, "output/rbzy_danaus_annual_trend.csv", row.names = FALSE)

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
