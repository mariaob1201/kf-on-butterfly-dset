"""Do butterflies fly earlier in warm springs, and has their timing moved over the years?

DATA     OhioLeps, 2000-2017: roughly weekly surveys from April to October.
         The five Shapiro sites in California (2000-2020) are a small second look.
SEASONS  Kept only if surveys span a fixed window with no gap over 28 days. All
         seasons are cut to that same window, so longer survey seasons in later
         years cannot shift the result.
SPECIES  One short flight season (the middle 80% of butterflies within 62 days) that
         sits inside the window. With several broods, a big late brood would look
         like a delay. This rule uses season length only, never the trend.
TIMING   Per species, site and year: counts are joined by straight lines, and we take
         the day by which 10%, 50% and 90% of the season's butterflies have flown.
SPRING   Mean state temperature over the three calendar months before the month in
         which the species typically peaks (NOAA nClimDiv, in deg C).
MODEL    timing ~ site + temperature, and timing ~ site + year. Sites in one year share
         the weather, so intervals resample whole years, not rows.

  python scripts/10_phenology.py            # analysis
  python scripts/10_phenology.py --check    # same pipeline on simulated data
"""
import argparse
import importlib

import numpy as np
import pandas as pd

build = importlib.import_module("07_build_panel")

REGIONS = {  # window start and end, latest allowed first survey, earliest allowed last survey
    "Ohio": dict(program="OhioLeps", state="Ohio", lo=100, hi=275, first=110, last=270),
    "California": dict(program="Shapiro", state="California", lo=20, hi=340, first=25, last=335),
}
MAX_GAP, MAX_WIDTH, EDGE = 28, 62, 10
MIN_COUNT, MIN_DATES = 5, 2            # per species, site and year
MIN_SEASONS, MIN_YEARS = 30, 15        # per species
METRICS = ["d10", "d50", "d90"]
N_BOOT = 2000


def load_surveys(cfg):
    """Zero-filled counts for well-covered seasons: a surveys table and a surveys x species matrix."""
    raw = pd.read_csv(build.RAW, low_memory=False,
                      usecols=["program", "site", "year", "doy", "Reported species name", "count"])
    raw = raw[raw["program"] == cfg["program"]].rename(columns={"Reported species name": "species"})
    counts = raw.pivot_table(index=["site", "year", "doy"], columns="species", values="count",
                             aggfunc="sum", fill_value=0)
    surveys = counts.index.to_frame(index=False)
    cover = surveys.groupby(["site", "year"])["doy"].agg(
        first="min", last="max", gap=lambda s: s.diff().max())
    ok = cover[(cover["first"] <= cfg["first"]) & (cover["last"] >= cfg["last"]) & (cover["gap"] <= MAX_GAP)]
    keep = pd.MultiIndex.from_frame(surveys[["site", "year"]]).isin(ok.index)
    return surveys[keep].reset_index(drop=True), counts[keep].reset_index(drop=True)


def season_timing(surveys, counts, cfg):
    """Long table: species, site, year, d10, d50, d90."""
    grid = np.arange(cfg["lo"], cfg["hi"] + 1)
    inside = surveys["doy"].between(cfg["lo"], cfg["hi"]).to_numpy()
    C, out = counts.to_numpy(float), []
    for (site, year), idx in surveys.groupby(["site", "year"]).indices.items():
        doy, c, win = surveys["doy"].to_numpy()[idx], C[idx], inside[idx]
        enough = (c[win].sum(0) >= MIN_COUNT) & ((c[win] > 0).sum(0) >= MIN_DATES)
        for j in np.flatnonzero(enough):
            cum = np.cumsum(np.interp(grid, doy, c[:, j]))
            d = np.interp(np.array([0.1, 0.5, 0.9]) * cum[-1], cum, grid)
            out.append((counts.columns[j], site, year, *d))
    return pd.DataFrame(out, columns=["species", "site", "year", *METRICS])


def pick_species(timing, surveys, counts, cfg):
    """Species with one short season, judged from the pooled share of butterflies by date."""
    picked = {}
    for sp, g in timing.groupby("species"):
        if len(g) < MIN_SEASONS or g["year"].nunique() < MIN_YEARS or sp == "None Seen This Day":
            continue
        s = surveys.assign(c=counts[sp]).merge(g[["site", "year"]])
        s = s[s["doy"].between(cfg["lo"], cfg["hi"]) & (s["c"] > 0)].sort_values("doy")
        w = s["c"] / s.groupby(["site", "year"])["c"].transform("sum")
        cum = (w.cumsum() / w.sum()).to_numpy()
        q05, q10, q50, q90, q95 = (s["doy"].iloc[np.searchsorted(cum, q)] for q in (.05, .1, .5, .9, .95))
        if q90 - q10 <= MAX_WIDTH and q05 >= cfg["lo"] + EDGE and q95 <= cfg["hi"] - EDGE:
            picked[sp] = q50
    return picked


def spring_temperature(state, median_day):
    """deg C, mean of the three calendar months before the month of `median_day`."""
    month = (pd.Timestamp("2001-01-01") + pd.Timedelta(days=int(median_day) - 1)).month
    monthly = build.load_climdiv("tmpc").loc[state].stack()  # indexed by (year, month), in order
    before = monthly.rolling(3).mean().shift()               # crosses into the previous year if needed
    return (before.xs(month, level=1) - 32) * 5 / 9


def within_slope(y, x, site, w):
    """Slope of y on x after removing site means, with row weights."""
    n = np.bincount(site, w)
    n[n == 0] = 1
    xd = x - (np.bincount(site, w * x) / n)[site]
    yd = y - (np.bincount(site, w * y) / n)[site]
    return (w * xd * yd).sum() / (w * xd * xd).sum()


def estimate(timing, species, state, n_boot=N_BOOT, seed=0):
    """Slopes per species and averaged over species, with intervals from resampled years."""
    years = np.sort(timing["year"].unique())
    rng = np.random.default_rng(seed)
    weights = np.vstack([np.ones(len(years)),
                         rng.multinomial(len(years), np.full(len(years), 1 / len(years)), n_boot)])
    rows, draws = [], {}
    for sp, median_day in species.items():
        g = timing[timing["species"] == sp]
        site, yi = pd.factorize(g["site"])[0], np.searchsorted(years, g["year"])
        temp = spring_temperature(state, median_day).reindex(g["year"]).to_numpy()
        for driver, x in (("per_degC", temp), ("per_decade", g["year"].to_numpy() / 10)):
            for m in METRICS:
                b = np.array([within_slope(g[m].to_numpy(), x, site, w[yi]) for w in weights])
                draws.setdefault((driver, m), []).append(b)
                rows.append((sp, median_day, len(g), driver, m, b[0], *np.nanpercentile(b[1:], [2.5, 97.5])))
    for (driver, m), b in draws.items():
        b = np.mean(b, axis=0)  # every species weighs the same
        rows.append(("ALL SPECIES", np.nan, len(timing), driver, m, b[0], *np.nanpercentile(b[1:], [2.5, 97.5])))
    return pd.DataFrame(rows, columns=["species", "median_day", "seasons", "driver", "metric",
                                       "slope_days", "lo95", "hi95"])


def robustness(timing, species, state, n_perm=2000):
    """Does the average over species hang on one year, one species, or chance?"""
    def slopes(t, sp):
        e = estimate(t, sp, state, n_boot=1)
        return e[(e["species"] == "ALL SPECIES") & (e["metric"] == "d50")].set_index("driver")["slope_days"]

    rows = [("all data", slopes(timing, species))]
    rows += [(f"without {y}", slopes(timing[timing["year"] != y], species)) for y in sorted(timing["year"].unique())]
    rows += [(f"without {sp}", slopes(timing, {k: v for k, v in species.items() if k != sp})) for sp in species]
    table = pd.DataFrame([dict(case=c, **r) for c, r in rows])

    # Shuffle which year had which spring: how often does chance give a slope this large?
    years, rng = np.sort(timing["year"].unique()), np.random.default_rng(0)
    groups = []
    for sp, median_day in species.items():
        g = timing[timing["species"] == sp]
        groups.append((g["d50"].to_numpy(), spring_temperature(state, median_day).loc[years].to_numpy(),
                       np.searchsorted(years, g["year"]), pd.factorize(g["site"])[0], np.ones(len(g))))
    def average(order):
        return np.mean([within_slope(y, t[order][yi], site, w) for y, t, yi, site, w in groups])
    real = average(np.arange(len(years)))
    null = np.array([average(rng.permutation(len(years))) for _ in range(n_perm)])
    return table, (1 + (np.abs(null) >= abs(real)).sum()) / (n_perm + 1)


def simulate(surveys, counts, timing, species, state, cfg, shift, rng):
    """Counts drawn from each species' average season, on the real survey dates and at the real
    abundance, moved by `shift` days per deg C. Any other apparent shift is an artifact."""
    fake = pd.DataFrame(0.0, index=counts.index, columns=list(species))
    for sp, median_day in species.items():
        g = timing[timing["species"] == sp]
        s = surveys.reset_index().merge(g[["site", "year"]])
        c = counts[sp].to_numpy()[s["index"]]
        total = pd.Series(c).groupby([s["site"], s["year"]]).transform("sum").to_numpy()
        # Average seasonal curve: share of the season's count by day, smoothed.
        days = np.arange(1, 367)
        kernel = np.exp(-0.5 * ((days[:, None] - s["doy"].to_numpy()) / 5) ** 2)
        curve = (kernel @ (c / total)) / kernel.sum(1).clip(1e-9)
        temp = spring_temperature(state, median_day)
        move = shift * (s["year"].map(temp) - temp.loc[2000:2020].mean()).to_numpy()
        mu = np.interp(s["doy"] - move, days, curve)
        # Real counts are clumpier than Poisson, hence the gamma multiplier.
        fake.loc[s["index"], sp] = rng.poisson(total * mu * rng.gamma(1.0, 1.0, len(s)))
    return fake


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    check = ap.parse_args().check
    results, timings, yearly, robust = [], [], [], []
    for region, cfg in REGIONS.items():
        surveys, counts = load_surveys(cfg)
        timing = season_timing(surveys, counts, cfg)
        species = pick_species(timing, surveys, counts, cfg)
        timing = timing[timing["species"].isin(species)]
        if check:
            for shift in (0, -3):
                est = []
                for seed in range(10):
                    fake = simulate(surveys, counts, timing, species, cfg["state"], cfg, shift,
                                    np.random.default_rng(seed))
                    t = season_timing(surveys, fake, cfg)
                    e = estimate(t, species, cfg["state"], n_boot=1)
                    est.append(e[(e["species"] == "ALL SPECIES")].set_index(["driver", "metric"])["slope_days"])
                est = pd.concat(est, axis=1)
                print(f"\n{region}, true shift {shift} days per deg C: mean estimate (SD over 10 runs)")
                print(pd.DataFrame({"mean": est.mean(1), "sd": est.std(1)}).round(2).to_string(), flush=True)
            continue
        n_seasons = surveys.groupby(["site", "year"]).ngroups
        print(f"\n== {region}: {n_seasons} site seasons, {surveys['site'].nunique()} sites, {len(species)} species ==")
        res = estimate(timing, species, cfg["state"])
        print(res[res["metric"] == "d50"].pivot(index="species", columns="driver", values=["slope_days", "lo95", "hi95"])
              .round(2).to_string())
        print(res[res["species"] == "ALL SPECIES"].round(2).to_string(index=False))
        table, p = robustness(timing, species, cfg["state"])
        print(f"\nchance of a temperature slope this large if springs are shuffled: p = {p:.4f}")
        print(table.round(2).to_string(index=False), flush=True)
        robust.append(table.assign(region=region, p_shuffled=p))
        results.append(res.assign(region=region))
        timings.append(timing.assign(region=region))
        for sp, median_day in species.items():
            temp = spring_temperature(cfg["state"], median_day).loc[timing["year"].min(): timing["year"].max()]
            # mam_degC: March-May for every species, used as a sensitivity check in 11.
            mam = spring_temperature(cfg["state"], 166).loc[temp.index]
            yearly.append(pd.DataFrame({"region": region, "species": sp, "year": temp.index,
                                        "spring_degC": temp.values, "mam_degC": mam.values}))
    if not check:
        pd.concat(results).to_csv("output/phenology_slopes.csv", index=False)
        pd.concat(robust).to_csv("output/phenology_robustness.csv", index=False)
        pd.concat(yearly).to_csv("output/phenology_spring.csv", index=False)
        pd.concat(timings).merge(pd.concat(yearly), on=["region", "species", "year"]).to_csv(
            "output/phenology_timing.csv", index=False)


if __name__ == "__main__":
    main()
