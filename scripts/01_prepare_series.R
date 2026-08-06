# Single-example entry point: builds a zero-filled visit-level count series
# for one species at one site. See scripts/lib_kf_pipeline.R for the shared
# logic, or scripts/03_run_all_combos.R to run several species/sites at once.

library(readr)
source("scripts/lib_kf_pipeline.R")

data_path <- "data/butterfly-data-paper-slim/butterfly-data-paper-slim/4_res/complete-share.csv"
site_code <- "RBZY"                     # Illinois Butterfly Monitoring Network transect
target_species <- "Danaus plexippus"    # Monarch butterfly

d <- read_csv(data_path, show_col_types = FALSE)
visits <- species_visits(d, site_code, target_species)

n_years <- length(unique(visits$year))
cat(sprintf(
  "%s at site %s: %d visits across %d years (%d-%d)\n",
  target_species, site_code, nrow(visits), n_years,
  min(visits$year), max(visits$year)
))

dir.create("output", showWarnings = FALSE)
write_csv(visits, "output/rbzy_danaus_visits.csv")
