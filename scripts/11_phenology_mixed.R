# Random effects version of the Ohio phenology analysis in 10_phenology.py.
#
#   d50 = (a + a_s) + (b + b_s) * temp_year + w * temp_within + (c + c_s) * decade
#         + site-within-species + year + year-within-species + noise
#
# b is the average response to a warm spring; b_s is how far species s departs
# from it. The b_s share one distribution, so a species with little data is pulled
# towards the average instead of dominating it (partial pooling).
#
# Year effects are needed because sites in one year share the weather: without
# them, 1,887 rows would be mistaken for 1,887 independent observations.
#
# Temperature is split in two because each species has its own three-month window:
#   temp_year    how warm the year's springs were, averaged over all species
#   temp_within  how much warmer a species' own window was than that average
# "Are warm years early?" is temp_year. With one combined term, the year effects
# soak up much of the between-year signal and the two answers are blended. That
# was found after a first fit with a combined term, kept below as "not split".
#
# California is left out: 4 species and 5 sites cannot support these variances.

library(dplyr)
library(readr)
library(lme4)
library(lmerTest)  # Satterthwaite degrees of freedom

spring <- read_csv("output/phenology_spring.csv", show_col_types = FALSE) %>%
  filter(region == "Ohio") %>%
  group_by(species) %>%
  mutate(temp = spring_degC - mean(spring_degC), mam = mam_degC - mean(mam_degC)) %>%
  group_by(year) %>%
  mutate(temp_year = mean(temp), temp_within = temp - temp_year) %>%
  ungroup()
d <- read_csv("output/phenology_timing.csv", show_col_types = FALSE) %>%
  filter(region == "Ohio") %>%
  select(species, site, year, d50) %>%
  left_join(spring, by = c("species", "year")) %>%
  mutate(decade = (year - 2008.5) / 10, yr = factor(year),
         sp_site = interaction(species, site, drop = TRUE),
         sp_year = interaction(species, yr, drop = TRUE))

grouping <- "(1 | sp_site) + (1 | yr) + (1 | sp_year)"
fit <- function(fixed, slopes, data = d) {
  lmer(as.formula(paste("d50 ~", fixed, "+", slopes, "+", grouping)), data = data,
       control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5)))
}
split_fit <- function(data = d) {
  fit("temp_year + temp_within + decade", "(1 + temp_year + decade || species)", data)
}
main <- split_fit()
all_models <- list(
  "main" = main,
  "year trend only" = fit("decade", "(1 + decade || species)"),
  "outliers dropped" = split_fit(d[abs(resid(main, scaled = TRUE)) < 3, ]),
  "without 2012" = split_fit(filter(d, year != 2012)),
  "without 2010 and 2012" = split_fit(filter(d, !year %in% c(2010, 2012))),  # the two warmest
  "without E. icelus" = split_fit(filter(d, species != "Erynnis icelus")),
  "March-May for all species" = fit("mam + decade", "(1 + mam + decade || species)"),
  "not split" = fit("temp + decade", "(1 + temp + decade || species)")
)

fixed_effects <- function(m, label) {
  s <- coef(summary(m))
  s <- s[rownames(s) != "(Intercept)", , drop = FALSE]
  half <- qt(0.975, s[, "df"]) * s[, "Std. Error"]
  tibble(model = label, term = rownames(s), estimate = s[, "Estimate"],
         lo95 = s[, "Estimate"] - half, hi95 = s[, "Estimate"] + half,
         df = s[, "df"], p = s[, "Pr(>|t|)"])
}
effects <- bind_rows(Map(fixed_effects, all_models, names(all_models)))
write_csv(effects, "output/phenology_mixed_effects.csv")

# Species slopes. The interval combines uncertainty in the average and in the
# departure, treating them as independent, which makes it slightly approximate.
re <- as.data.frame(ranef(main, condVar = TRUE)) %>% filter(grpvar == "species", term != "(Intercept)")
b <- fixef(main); v <- diag(as.matrix(vcov(main)))
species <- re %>%
  mutate(species = as.character(grp), term = as.character(term),
         estimate = b[term] + condval, se = sqrt(v[term] + condsd^2),
         lo95 = estimate - 1.96 * se, hi95 = estimate + 1.96 * se) %>%
  left_join(count(d, species, name = "seasons"), by = "species") %>%
  select(species, seasons, term, estimate, lo95, hi95)
write_csv(species, "output/phenology_mixed_species.csv")

for (n in names(all_models)) {
  msg <- all_models[[n]]@optinfo$conv$lme4$messages
  if (!is.null(msg)) cat("note,", n, ":", msg, "\n")
}
cat("singular fits:", names(all_models)[sapply(all_models, isSingular)], "\n\n")
print(as.data.frame(mutate(effects, across(where(is.numeric), ~ round(.x, 3)))))
cat("\nVariance components, SD in days:\n"); print(VarCorr(main), comp = "Std.Dev.")
cat("\nSpecies slopes:\n")
print(as.data.frame(mutate(species, across(where(is.numeric), ~ round(.x, 2)))))
cat("\nDo species really differ in their temperature response?\n")
no_slope <- fit("temp_year + temp_within + decade", "(1 + decade || species)")
print(anova(no_slope, main, refit = FALSE))
cat("scaled residual quantiles:", round(quantile(resid(main, scaled = TRUE), c(0, .01, .5, .99, 1)), 1), "\n")
