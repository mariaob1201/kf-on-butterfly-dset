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

The core worked example is one species/site: Monarch (*Danaus plexippus*) at
Illinois Butterfly Monitoring Network transect `RBZY`, 2001-2020. It's then
extended to five more species/site combos to check whether trends are
site-specific, species-specific, or just sampling noise.

- `scripts/00_download_data.sh` - downloads and unpacks the dataset into `data/`
  (gitignored - ~230MB, run this first).
- `scripts/lib_kf_pipeline.R` - shared pipeline functions, used by every script
  below:
  1. `survey_calendar()` / `species_visits()` - reconstruct the true survey
     calendar (every visit made, from all species records at the site) and
     zero-fill the target species' counts onto it, since `complete-share.csv`
     only lists positive counts.
  2. `annual_index()` - within each year, collapse the season's visits into one
     abundance index via trapezoidal integration over day-of-year (the
     standard Pollard-walk "flight period index").
  3. `kalman_smooth()` - fit a local-level Kalman filter/smoother (`dlm`
     package) across the yearly index series to recover the latent population
     trend, with MLE-fit observation/process noise and a 95% CI band. Missing
     or thin years are handled natively by the filter rather than breaking the
     series.
- `scripts/01_prepare_series.R` / `scripts/02_kalman_trend.R` - the single
  RBZY/Monarch example, run step by step. Output: `output/rbzy_danaus_visits.csv`,
  `output/rbzy_danaus_annual_trend.csv`, `output/monarch_rbzy_trend.png`.
- `scripts/03_run_all_combos.R` - runs the same pipeline over 6 combos: Monarch
  at 3 sites/networks (IL/RBZY, IL/CERX, OH/GU:OH-37) to compare the same
  species across regions, plus 3 other species to compare different species at
  the same site. Output: `output/trends/<site>_<species>.csv` per combo,
  `output/all_combos_annual_trend.csv` combined, `output/combined_trends.png`
  faceted comparison plot.

Run in order: `./scripts/00_download_data.sh`, then either
`01_prepare_series.R` + `02_kalman_trend.R` (single example) or
`03_run_all_combos.R` (multi-combo).

To adapt to a different species/site, either edit `site_code` /
`target_species` in `01_prepare_series.R`, or add a row to the `combos` table
in `03_run_all_combos.R`.

### What the multi-combo run shows

The MLE-estimated process variance (`dW`, the model's belief in real
year-to-year change vs. pure observation noise) comes out near zero for very
abundant, easy-to-detect species - Cabbage White at RBZY and Silver-spotted
Skipper at OH/GU:OH-37 - so the filter (correctly) smooths them to a flat
line: the swings are sampling noise, not a real trend. Monarch has clearly
positive `dW` at all three sites, and the recovered trend differs by region:
rising at both Illinois sites, declining at the Ohio site.

## Adding climate covariates

`scripts/04_fetch_climate.R` and `scripts/05_dlm_climate.R` extend the
Monarch trend model with spring weather, to see whether the Illinois-rising /
Ohio-declining pattern above is explained by regional climate rather than
being an unexplained trend:

    log(1 + flight_index_t) = level_t + beta_temp * temp_anom_t + beta_precip * precip_anom_t + noise
    level_t = level_{t-1} + noise

- `04_fetch_climate.R` pulls daily temperature/precipitation from the
  [Open-Meteo historical archive API](https://open-meteo.com/en/docs/historical-weather-api)
  (ERA5 reanalysis, free, no API key) for each site's coordinates, and
  aggregates to a spring (Mar-May) mean temperature and total precipitation
  per year, standardized to a site-specific anomaly (z-score). Raw daily data
  is cached in `data/climate/` (gitignored); the yearly covariates land in
  `output/spring_climate_covariates.csv`. There's no free, no-auth source for
  a proper drought index (PDSI/SPEI need a specialized reference dataset), so
  the standardized precipitation anomaly is used as a lightweight proxy.
- `05_dlm_climate.R` fits the model above per site, using `dlm`'s `+` operator
  to combine a local-level component with a regression component
  (`dlmModReg`). `beta_temp`/`beta_precip` are fit as **static** coefficients
  (not time-varying) - letting them drift was tried first and turned out not
  to be identifiable with only 18-21 yearly points per site (MLE landed on
  wildly different, unstable process-noise values for two sites that share
  identical climate covariates). A static coefficient is the version of this
  model that's actually estimable at this sample size.

Because `dlmForecast` only supports time-invariant models (ours has
covariate-driven observations), the one-step-ahead forecast is computed by
hand from the last filtered state - straightforward here since both state
components (level, fixed coefficients) evolve with `G = I`. The script
forecasts next year's index under three spring-weather scenarios (typical,
warm & dry, cool & wet), landing in `output/climate_scenario_forecasts.csv`.

**Result**: precipitation is the consistent signal. Both Illinois sites show
a positive `beta_precip` (wetter spring -> higher index) despite being fit
independently, and once spring climate is in the model the Illinois sites'
residual trend variance (`dW_level`) drops to ~0 - their year-to-year swings
are explained by spring precipitation, not an unexplained trend. Ohio's
`beta_precip` is much weaker and `dW_level` stays positive: its decline
persists even after controlling for local spring weather, suggesting
something other than spring conditions at that site (e.g. habitat, migration
route, wintering grounds) is driving it. Sample-size caveat: 18-21 points per
site is small for this kind of coefficient estimate - treat the direction as
more trustworthy than the exact magnitude. Also note CERX and RBZY share
identical anonymized coordinates (`lat-lon precision` = "Nearest 1", both
(42, -88)), so they get identical climate covariates - the model still fits
each site's response to that shared covariate independently, which is why
their `beta` estimates aren't forced to match.
