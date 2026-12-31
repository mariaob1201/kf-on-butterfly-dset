# Butterfly Forecasting Model

Data from Henry et al. 2025, *Twenty years (2000-2020) of butterfly monitoring
data in the contiguous United States*, Scientific Data.
https://www.nature.com/articles/s41597-025-05513-8
(FigShare record: https://doi.org/10.6084/m9.figshare.27934602)

**New here? Start with the story: [blog.md](blog.md).**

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

## Backtesting the forecasts

The climate result above is an **in-sample** fit - the model has seen every
year's actual index when it estimates `beta_temp`/`beta_precip`, which is
exactly the setup where a small-sample model can look like it's explaining
real structure while it's actually just fitting noise. `scripts/06_backtest.R`
checks this with an expanding-window, one-step-ahead backtest: for each test
year, every method is refit using only *prior* years' data, forecasts that
one year, and is scored against what was actually observed - a genuine
out-of-sample test (spring temperature/precipitation counts as "known" input
for that year's forecast since the season's later transect visits happen
after spring weather is over, not before).

Four methods per site (first 10 years used as the initial training window,
so ~8-11 held-out folds per site):

| method | what it forecasts |
|---|---|
| `naive` | last observed log-index (random walk, no model) |
| `climatology` | mean of all prior years' log-index |
| `kf_level` | the plain local-level Kalman filter (no climate) |
| `kf_climate` | level + realized spring temp/precip anomaly (the climate model) |

**Result** (`output/backtest_rmse.png`, `output/backtest_summary.csv`):
`kf_climate` does **not** clearly beat the simple baselines out-of-sample -
pooled across all 3 sites, `naive` (RMSE 1.29) and `climatology` (1.26) are
about as good as or better than `kf_level` (1.32) and `kf_climate` (1.35).
`kf_climate` only wins at RBZY; at CERX and OH-37 it's the worst of the four.
This is the honest correction to the in-sample story above: the climate
covariates make a plausible, direction-consistent narrative, but 18-21 yearly
points per site isn't enough data for them to earn their keep as an actual
forecasting improvement. The 95% interval coverage for `kf_climate` (0.97
pooled) is still reasonably well-calibrated, though - the model isn't
overconfident, it's just not more *accurate* than guessing "about the same as
last year" or "about the historical average."

## Panel forecasting with TabPFN

Three sites is too little data to tell forecasting methods apart, so
`scripts/07_build_panel.py` pools every suitable site into one task:

> On 1 June of year *t*, forecast `log(1 + flight-period index)` for Monarchs
> at each site, using all earlier seasons and weather up to 31 May.

- **Panel**: 2,167 site-years from 397 sites. A row needs at least 4 survey
  dates in year *t*, at least 3 earlier such years, and a Monarch seen in one
  of them. MASSBfly and NFJ are excluded because they are not repeated
  transect surveys.
- **Features**: the site's own history, all-species abundance, how last season
  went in the state and overall, and spring temperature, precipitation and
  drought (PDSI) for the state and for Texas, where the spring generation
  breeds. Weather is NOAA nClimDiv, which is free and needs no key.
- **Backtest**: `scripts/08_tabpfn_forecast.py` uses an expanding window over
  2011-2020 (1,250 forecasts) and scores point error, quantile (pinball) loss
  and interval coverage.

```bash
python scripts/07_build_panel.py

# TabPFN-4: API only, uploads the feature table, uses credits
export TABPFN_TOKEN=...   # platform.priorlabs.ai/account/api-keys
uv run --no-project --python 3.12 --with tabpfn-client==0.11.6 --with scipy \
  python scripts/08_tabpfn_forecast.py --engine client --estimate   # quote first
uv run --no-project --python 3.12 --with tabpfn-client==0.11.6 --with scipy \
  python scripts/08_tabpfn_forecast.py --engine client

# older open weights, runs locally, uploads nothing
python scripts/08_tabpfn_forecast.py --engine local --version v2
```

**Result with local TabPFN v2** (TabPFN-4 has not been run yet):

| method | RMSE | MAE | pinball | 80% coverage |
|---|---|---|---|---|
| `kf_pooled` | 1.416 | 1.072 | 0.301 | 0.80 |
| `site_mean` | 1.457 | 1.105 | | |
| `tabpfn_climate` | 1.465 | 1.093 | 0.302 | 0.78 |
| `tabpfn_history` | 1.497 | 1.101 | 0.315 | 0.82 |
| `hgb` | 1.498 | 1.144 | | |
| `naive` | 1.604 | 1.160 | | |

`kf_pooled` is a local-level Kalman filter whose variances are shared across
sites. TabPFN v2 does not beat it, and with only 10 test years none of the
TabPFN comparisons is conclusive (every 95% interval includes zero).

Notebooks: `notebooks/01_forecasting_task.ipynb` walks through the task and
`notebooks/02_tabpfn_demo.ipynb` makes forecasts with intervals, tries spring
weather scenarios and shows the backtest.

## The same task with TimesFM

`scripts/09_timesfm_forecast.py` runs Google's
[TimesFM 3.0](https://github.com/google-research/timesfm) on the same 1,250
forecasts. It is zero-shot: it continues one site's yearly series and never
trains on the other sites. It runs locally on Apple silicon, and the weights
are for **non-commercial use only**.

```bash
uv run --no-project --python 3.12 --with "timesfm[mlx]==3.0.2" --with pandas \
  --with scipy --with scikit-learn python scripts/09_timesfm_forecast.py
```

| method | RMSE, all | 3-5 earlier seasons | 6-10 | 11-20 | 80% coverage |
|---|---|---|---|---|---|
| `kf_pooled` | 1.42 | 1.48 | 1.36 | 1.40 | 0.80 |
| `tabpfn_climate` (v2) | 1.46 | 1.54 | 1.41 | 1.43 | 0.78 |
| `timesfm_history` | 1.59 | 1.87 | 1.44 | 1.38 | 0.70 |
| `timesfm_climate` | 1.73 | 2.03 | 1.52 | 1.57 | 0.59 |

Overall TimesFM is clearly worse than `kf_pooled` (the 95% interval excludes
zero). The gap is mostly at sites with a short history; with 11-20 earlier
seasons it is level with the best methods. Adding weather makes it worse, and
its 80% intervals are too narrow. See `notebooks/03_timesfm_demo.ipynb`.

`notebooks/04_model_predictions.ipynb` plots every model's saved predictions
against the observed index, for any site.

## Do butterflies fly earlier in warm springs?

`scripts/10_phenology.py` and `scripts/11_phenology_mixed.R` ask whether flight
timing follows spring temperature, using Ohio's near-weekly April-October
surveys (2000-2017, 582 well-covered seasons at 106 sites). Illinois is not used
because its surveys usually start in June.

The 10 species were chosen by one rule, a single short flight season, because an
extra-large late brood would otherwise look like a delay. Timing is the day by
which half of a season's butterflies have flown.

| Ohio | days per deg C of spring warming | days per decade |
|---|---|---|
| Separate slopes, averaged over species | -3.8 (-5.1 to -2.0) | +1.7 (-3.4 to 6.3) |
| Random effects model | -4.5 (-6.4 to -2.5) | -0.4 (-2.8 to 1.9)* |

\* after accounting for temperature; -1.8 (-5.8 to 2.3) without it.

- **Warm springs are early, but two years carry much of the evidence.** The result
  survives dropping any one year or species. Without both of the warmest years,
  2010 and 2012, it is -2.7 (-6.5 to 1.1): same direction, no longer conclusive.
  Using March-May for every species gives a smaller -2.8 (-4.1 to -1.6),
  so the size depends on how "spring" is defined.
- **No clear shift over the 18 years.** The interval is wide, so a real drift of
  a few days per decade could be missed.
- **Not an artifact of survey timing.** On simulated counts at the real survey
  dates the method finds no shift when there is none and recovers a planted one
  (`python scripts/10_phenology.py --check`).
- **California** (5 sites, 4 species) also shows earlier flight in warm years, but
  is too small to give a reliable size.

This is an association for ten Ohio species, not proof of cause. See
`notebooks/05_phenology.ipynb`.

## Which species are winning and losing? What happened in 2013 and 2016?

`scripts/12_species_trends.py` builds a yearly index for every well-recorded
species in Ohio (74) and Illinois (54), corrected for which sites were surveyed
and when. Species trends are pooled with a random effects model.

| | average species, % per year | clearly losing | clearly winning |
|---|---|---|---|
| Ohio, 2000-2017 | -2.0 (-4.1 to 0.3) | 5 | 0 |
| Illinois, 2000-2020 | -2.5 (-4.6 to -0.4) | 9 | 0 |

- **Losing in both states**: European Skipper (-7.0 Ohio, -8.3 Illinois), Common
  Wood-Nymph (-4.0, -9.5) and Cabbage White (-4.5, -5.5). Using only sites
  surveyed for 10+ years, all hold except the Wood-Nymph in Ohio, which becomes
  inconclusive.
- **Monarch**: no clear trend in either state (-2.5 and -0.7, wide intervals).
- **2013 was bad for most species**: the worst year of the period
  in both states, after the 2012 heat and drought. Monarchs were the second worst hit of
  the 48 species found in both states.
- **2016 was not**: the typical species was above its trend, while Monarchs were
  again second worst. That points away from local weather and towards the migration or
  winter grounds, though this data cannot test it.
- **Checks**: on simulated data with known trends the 95% intervals held the truth
  90-99% of the time (`--check`, about 90 seconds). Species share good and bad
  years; ignoring that made an earlier version call most stable species losers.
- **Caution for Illinois**: vague records such as "Papilioninae sp." became more
  common, which could exaggerate declines in swallowtails and sulphurs.

See `notebooks/06_winners_and_losers.ipynb`.

Figures for `blog.md` come from `scripts/13_blog_figures.py`.
