# Build a zero-filled visit-level count series for one species at one site.
#
# complete-share.csv only lists rows where a species was actually recorded, so a
# "survey calendar" (every date a transect walk happened, regardless of species)
# has to be reconstructed from the union of all species records at the site,
# then the target species' counts are left-joined onto it. Any date on the
# calendar the species isn't recorded is a true zero, not a missing value.

library(dplyr)
library(readr)

data_path <- "data/butterfly-data-paper-slim/butterfly-data-paper-slim/4_res/complete-share.csv"
site_code <- "RBZY"                     # Illinois Butterfly Monitoring Network transect
target_species <- "Danaus plexippus"    # Monarch butterfly

d <- read_csv(data_path, show_col_types = FALSE)

site_data <- d %>% filter(site == site_code)

survey_calendar <- site_data %>%
  distinct(year, date, doy, event.id) %>%
  arrange(year, doy)

species_counts <- site_data %>%
  filter(`Reported species name` == target_species) %>%
  select(event.id, count)

visits <- survey_calendar %>%
  left_join(species_counts, by = "event.id") %>%
  mutate(count = ifelse(is.na(count), 0, count)) %>%
  arrange(year, doy)

n_years <- length(unique(visits$year))
cat(sprintf(
  "%s at site %s: %d visits across %d years (%d-%d)\n",
  target_species, site_code, nrow(visits), n_years,
  min(visits$year), max(visits$year)
))

dir.create("output", showWarnings = FALSE)
write_csv(visits, "output/rbzy_danaus_visits.csv")
