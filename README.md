# butterfly-kf

Worked example: fitting a Kalman filter to a public butterfly monitoring dataset.

Data from Henry et al. 2025, *Twenty years (2000-2020) of butterfly monitoring
data in the contiguous United States*, Scientific Data.
https://www.nature.com/articles/s41597-025-05513-8
(FigShare record: https://doi.org/10.6084/m9.figshare.27934602)

## What this is

The dataset is ~1.2M butterfly count records from 65,000 repeated transect
walks / circle counts across 19 US monitoring programs (2000-2020) - not
movement-tracking data, but it has the shape classic Kalman-filter based
abundance-index methods (e.g. the UK Butterfly Monitoring Scheme's collated
index, Rothery & Roy 2001) are built for: repeated noisy counts of the same
species at the same site over time, with uneven visit spacing and missing
years.

This repo builds a worked example for one species/site: Monarch (*Danaus
plexippus*) at Illinois Butterfly Monitoring Network transect `RBZY`,
2001-2020.

- `scripts/00_download_data.sh` - downloads and unpacks the dataset into `data/`
  (gitignored - ~230MB, run this first).
- `scripts/01_prepare_series.R` - reconstructs the true survey calendar (every
  visit made, from all species records at the site) and zero-fills the target
  species' counts on it, since `complete-share.csv` only lists positive counts.
- `scripts/02_kalman_trend.R` - two stages:
  1. within each year, collapses the season's visits into one abundance index
     via trapezoidal integration over day-of-year (the standard Pollard-walk
     "flight period index");
  2. fits a local-level Kalman filter/smoother (`dlm` package) across the
     20-year index series to recover the latent population trend, with MLE-fit
     observation/process noise and a 95% CI band. Missing or thin years are
     handled natively by the filter rather than breaking the series.

Run in order: `./scripts/00_download_data.sh`, then the two R scripts. Output
lands in `output/` (annual trend CSV + `monarch_rbzy_trend.png`).

To adapt to a different species or site, change `site_code` /
`target_species` at the top of `scripts/01_prepare_series.R`.
