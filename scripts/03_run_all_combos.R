# Runs the survey-calendar zero-fill + flight-index + Kalman-smoother
# pipeline (scripts/lib_kf_pipeline.R) across several species/site combos
# and produces both per-combo output and a combined comparison plot.
#
# Combos were picked (by inspecting visit density per site/species in
# complete-share.csv) for a mix of:
#  - the same species (Monarch) across three sites/programs/states, to see
#    whether the trend is site-specific or regional
#  - different species at the same site, to see whether the trend is
#    species-specific or reflects shared site conditions (weather, habitat)
#  - two different monitoring networks (Illinois BMN, OhioLeps), since they
#    run the same Pollard-walk protocol family but are otherwise independent

library(dplyr)
library(readr)
library(ggplot2)
source("scripts/lib_kf_pipeline.R")

data_path <- "data/butterfly-data-paper-slim/butterfly-data-paper-slim/4_res/complete-share.csv"

combos <- tribble(
  ~site,       ~species,                ~label,
  "RBZY",      "Danaus plexippus",      "IL/RBZY - Monarch",
  "RBZY",      "Pieris rapae",          "IL/RBZY - Cabbage White",
  "CERX",      "Danaus plexippus",      "IL/CERX - Monarch",
  "GU:OH-37",  "Danaus plexippus",      "OH/GU:OH-37 - Monarch",
  "GU:OH-37",  "Epargyreus clarus",     "OH/GU:OH-37 - Silver-spotted Skipper",
  "ZYCA",      "Speyeria cybele",       "IL/ZYCA - Great Spangled Fritillary"
)

d <- read_csv(data_path, show_col_types = FALSE)

# survey calendar only depends on site, not species - compute once per site
calendars <- lapply(unique(combos$site), function(s) survey_calendar(d, s))
names(calendars) <- unique(combos$site)

dir.create("output/trends", showWarnings = FALSE, recursive = TRUE)

results <- vector("list", nrow(combos))
for (i in seq_len(nrow(combos))) {
  site <- combos$site[i]; species <- combos$species[i]; label <- combos$label[i]
  res <- run_combo(d, site, species, calendar = calendars[[site]])

  cat(sprintf(
    "%-40s %2d years, dV=%.3f dW=%.3f\n",
    label, nrow(res$annual), res$dV, res$dW
  ))

  out_name <- gsub("[^A-Za-z0-9]+", "_", paste(site, species))
  write_csv(res$annual, sprintf("output/trends/%s.csv", out_name))

  results[[i]] <- res$annual %>% mutate(combo = label)
}

all_annual <- bind_rows(results)
write_csv(all_annual, "output/all_combos_annual_trend.csv")

p <- ggplot(all_annual, aes(x = year)) +
  geom_ribbon(aes(ymin = kf_lower, ymax = kf_upper), fill = "steelblue", alpha = 0.2) +
  geom_line(aes(y = kf_smooth), color = "steelblue", linewidth = 1) +
  geom_point(aes(y = log_index), color = "black", size = 0.8, na.rm = TRUE) +
  facet_wrap(~combo, ncol = 2) +
  labs(
    title = "Kalman-smoothed abundance trends across species/sites",
    subtitle = "Points: log flight-period index per year. Line/band: local-level Kalman smoother (95% CI)",
    x = "Year", y = "log(1 + flight-period index)"
  ) +
  theme_minimal(base_size = 10)

ggsave("output/combined_trends.png", p, width = 10, height = 7, dpi = 150)
cat("Saved combined plot to output/combined_trends.png\n")
