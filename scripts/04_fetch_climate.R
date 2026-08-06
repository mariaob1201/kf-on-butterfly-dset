# Fetches daily historical weather (Open-Meteo archive API, ERA5 reanalysis -
# free, no API key) for the anonymized/actual coordinates of the sites used in
# 03_run_all_combos.R, then aggregates to yearly spring covariates.
#
# CERX and RBZY (Illinois BMN) are both anonymized to the same 1-degree cell
# in complete-share.csv (42, -88), so they get identical climate covariates -
# a real limitation of anonymized coordinates worth being upfront about.
# GU:OH-37 (OhioLeps) has "Actual" precision (39.7, -84.4).

library(dplyr)
library(readr)
library(jsonlite)

sites <- tribble(
  ~region, ~lat, ~lon,
  "IL",    42,   -88,
  "OH",    39.7, -84.4
)

dir.create("data/climate", showWarnings = FALSE, recursive = TRUE)

fetch_daily <- function(lat, lon, start = "2000-01-01", end = "2020-12-31") {
  url <- sprintf(
    "https://archive-api.open-meteo.com/v1/archive?latitude=%s&longitude=%s&start_date=%s&end_date=%s&daily=temperature_2m_mean,precipitation_sum&timezone=UTC",
    lat, lon, start, end
  )
  raw <- fromJSON(url)
  tibble(
    date = as.Date(raw$daily$time),
    temp_mean = raw$daily$temperature_2m_mean,
    precip = raw$daily$precipitation_sum
  )
}

daily_all <- list()
for (i in seq_len(nrow(sites))) {
  region <- sites$region[i]
  cache_path <- sprintf("data/climate/%s_daily.csv", region)
  if (!file.exists(cache_path)) {
    cat("Fetching climate for", region, "...\n")
    daily <- fetch_daily(sites$lat[i], sites$lon[i])
    write_csv(daily, cache_path)
  } else {
    daily <- read_csv(cache_path, show_col_types = FALSE)
  }
  daily_all[[region]] <- daily %>% mutate(region = region)
}
daily_all <- bind_rows(daily_all)

## ---- aggregate to yearly spring (Mar-May) covariates ----------------------
# Spring is the relevant window for Midwest Monarch phenology: overwintering
# migrants arrive and lay eggs in March-May, so spring conditions should
# affect how big the first-generation flight-period index is that season.
spring <- daily_all %>%
  mutate(year = as.integer(format(date, "%Y")), month = as.integer(format(date, "%m"))) %>%
  filter(month %in% 3:5) %>%
  group_by(region, year) %>%
  summarise(
    spring_temp = mean(temp_mean, na.rm = TRUE),
    spring_precip = sum(precip, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(region) %>%
  mutate(
    # poor-man's SPI: standardized anomaly of spring precip vs this site's
    # own 2000-2020 climatology, since a real SPI/PDSI needs a specialized
    # long-term reference dataset this free API doesn't provide
    precip_anom = as.numeric(scale(spring_precip)),
    temp_anom = as.numeric(scale(spring_temp))
  ) %>%
  ungroup()

write_csv(spring, "output/spring_climate_covariates.csv")
cat("Saved output/spring_climate_covariates.csv\n")
print(spring)
