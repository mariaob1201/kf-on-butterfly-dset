# Shared functions for the survey-calendar zero-fill + flight-index +
# Kalman-smoother pipeline, used by both the single-example scripts
# (01/02) and the multi-combo runner (03).

library(dplyr)
library(dlm)

#' Every visit made at a site, regardless of species, reconstructed from the
#' union of all species records there (complete-share.csv only lists rows
#' where something was seen, so this is the only way to recover true zeros).
survey_calendar <- function(d, site_code) {
  d %>%
    filter(site == site_code) %>%
    distinct(year, date, doy, event.id) %>%
    arrange(year, doy)
}

#' Zero-fill one species' counts onto a site's survey calendar.
species_visits <- function(d, site_code, target_species, calendar = NULL) {
  if (is.null(calendar)) calendar <- survey_calendar(d, site_code)

  species_counts <- d %>%
    filter(site == site_code, `Reported species name` == target_species) %>%
    select(event.id, count)

  calendar %>%
    left_join(species_counts, by = "event.id") %>%
    mutate(count = ifelse(is.na(count), 0, count)) %>%
    arrange(year, doy)
}

#' Trapezoidal "flight period index": area under the counts-vs-day-of-year
#' curve for one season, from unevenly spaced repeat visits.
flight_index <- function(doy, count) {
  o <- order(doy)
  doy <- doy[o]; count <- count[o]
  if (length(doy) < 2) return(NA_real_)
  sum(diff(doy) * (head(count, -1) + tail(count, -1)) / 2)
}

#' Collapse visit-level zero-filled counts into one flight-period index per
#' year, filling any year with zero visits as an explicit NA row so the
#' Kalman filter sees it as missing rather than the series just skipping it.
annual_index <- function(visits) {
  annual <- visits %>%
    group_by(year) %>%
    summarise(n_visits = n(), index = flight_index(doy, count), .groups = "drop")

  full_years <- data.frame(year = min(annual$year):max(annual$year))
  full_years %>% left_join(annual, by = "year") %>% arrange(year)
}

#' Fit a local-level (random walk + noise) Kalman filter/smoother across an
#' annual index series (log1p scale). Returns `annual` with smoothed mean +
#' 95% CI columns added, plus the MLE-fit noise variances.
kalman_smooth <- function(annual) {
  y <- log1p(annual$index)

  build_mod <- function(par) dlmModPoly(order = 1, dV = exp(par[1]), dW = exp(par[2]))
  fit <- dlmMLE(y, parm = c(0, 0), build = build_mod)
  mod <- build_mod(fit$par)

  smooth <- dlmSmooth(dlmFilter(y, mod))
  smooth_var <- dropFirst(unlist(dlmSvd2var(smooth$U.S, smooth$D.S)))
  smooth_mean <- dropFirst(smooth$s)

  annual$log_index <- y
  annual$kf_smooth <- smooth_mean
  annual$kf_lower <- smooth_mean - 1.96 * sqrt(smooth_var)
  annual$kf_upper <- smooth_mean + 1.96 * sqrt(smooth_var)

  list(annual = annual, dV = exp(fit$par[1]), dW = exp(fit$par[2]))
}

#' Run the full pipeline for one site/species combo.
run_combo <- function(d, site_code, target_species, calendar = NULL) {
  visits <- species_visits(d, site_code, target_species, calendar)
  annual <- annual_index(visits)
  fit <- kalman_smooth(annual)
  list(visits = visits, annual = fit$annual, dV = fit$dV, dW = fit$dW)
}
