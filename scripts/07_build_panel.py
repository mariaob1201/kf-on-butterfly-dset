"""Build the multi-site Monarch forecasting panel used by 08_tabpfn_forecast.py.

TASK
  Unit       one site-year (Pollard-walk style programs only)
  Origin     1 June of year t
  Target     y = log(1 + flight-period index) for year t, the same index as
             lib_kf_pipeline.R (checked below against output/trends/)
  Known      every season before t, plus weather through 31 May of year t
  Not known  anything from year t's surveys, including how many visits were made

A row is kept when year t has >= MIN_VISITS survey dates, and the site has
>= MIN_HISTORY earlier such years with a Monarch seen in at least one of them.
Both history conditions use only the past, so they could be applied live.

Usage: python scripts/07_build_panel.py
"""
from pathlib import Path
import re
import urllib.request

import numpy as np
import pandas as pd

RAW = Path("data/butterfly-data-paper-slim/butterfly-data-paper-slim/4_res/complete-share.csv")
CLIMATE_DIR = Path("data/climdiv")
CLIMDIV = "https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/"
SPECIES = "Danaus plexippus"
MIN_VISITS = 4
MIN_HISTORY = 3
# Opportunistic checklists / once-a-year counts: no seasonal curve to integrate.
EXCLUDE_PROGRAMS = ["MASSBfly", "NFJ"]
SITE = ["program", "site"]  # a few site codes are reused across programs

# nClimDiv numbers the contiguous states alphabetically, 001-048.
STATES = """Alabama,Arizona,Arkansas,California,Colorado,Connecticut,Delaware,Florida,Georgia,Idaho,
Illinois,Indiana,Iowa,Kansas,Kentucky,Louisiana,Maine,Maryland,Massachusetts,Michigan,Minnesota,
Mississippi,Missouri,Montana,Nebraska,Nevada,New Hampshire,New Jersey,New Mexico,New York,
North Carolina,North Dakota,Ohio,Oklahoma,Oregon,Pennsylvania,Rhode Island,South Carolina,
South Dakota,Tennessee,Texas,Utah,Vermont,Virginia,Washington,West Virginia,Wisconsin,Wyoming"""
STATE_CODE = {i + 1: s.strip() for i, s in enumerate(STATES.split(","))}


def flight_index(g):
    x, c = g["doy"].to_numpy(), g["count"].to_numpy()
    area = np.sum(np.diff(x) * (c[1:] + c[:-1]) / 2) if len(x) > 1 else np.nan
    return pd.Series({"index": area, "n_dates": g["doy"].nunique()})


def annual_table(raw):
    """Zero-filled annual Monarch index plus all-species abundance per site-year."""
    calendar = raw.drop_duplicates(SITE + ["year", "doy", "event.id"])
    monarch = raw.loc[raw["species"] == SPECIES, SITE + ["event.id", "count"]]
    visits = (
        calendar.drop(columns=["count", "species"])
        .merge(monarch, on=SITE + ["event.id"], how="left")
        .fillna({"count": 0})
        .sort_values(SITE + ["year", "doy"], kind="stable")
    )
    keys = SITE + ["year"]
    annual = visits.groupby(keys)[["doy", "count"]].apply(flight_index).reset_index()
    annual["state"] = visits.groupby(keys)["state"].first().to_numpy()
    others = raw[raw["species"] != SPECIES].groupby(keys)["count"].sum().rename("others")
    annual = annual.merge(others.reset_index(), on=keys, how="left")
    annual["log_others"] = np.log1p(annual["others"].fillna(0) / annual["n_dates"])
    annual["y"] = np.log1p(annual["index"])
    return annual


def check_against_r(annual):
    for site, stem in [("RBZY", "RBZY"), ("CERX", "CERX"), ("GU:OH-37", "GU_OH_37")]:
        r = pd.read_csv(f"output/trends/{stem}_Danaus_plexippus.csv")
        m = r.merge(annual[annual["site"] == site], on="year")
        assert len(m) == len(r) and np.allclose(m["log_index"], m["y"]), f"{site} != R pipeline"
    print("index matches the R pipeline at RBZY, CERX and GU:OH-37")


def load_climdiv(element):
    """Monthly statewide nClimDiv values as state/year rows with columns 1..12."""
    CLIMATE_DIR.mkdir(parents=True, exist_ok=True)
    cached = sorted(CLIMATE_DIR.glob(f"climdiv-{element}st-*"))
    if not cached:
        listing = urllib.request.urlopen(CLIMDIV, timeout=60).read().decode()
        name = re.search(rf"climdiv-{element}st-v[\d.]+-\d{{8}}", listing).group(0)
        text = urllib.request.urlopen(CLIMDIV + name, timeout=120).read()
        cached = [CLIMATE_DIR / name]
        cached[0].write_bytes(text)
    rows = []
    for line in cached[-1].read_text().splitlines():
        state = STATE_CODE.get(int(line[:3]))
        if state:
            rows.append([state, int(line[6:10]), *map(float, line[10:].split())])
    df = pd.DataFrame(rows, columns=["state", "year", *range(1, 13)]).set_index(["state", "year"])
    return df.mask(df <= -9.99) if element != "tmpc" else df.mask(df <= -99)


def spring_climate():
    """Spring weather, all of it observable by 31 May. Anomalies are against
    1971-2000, a fixed reference that never sees the years being forecast after 2000."""
    temp, precip, pdsi = (load_climdiv(e) for e in ("tmpc", "pcpn", "pdsi"))

    def anomaly(s):
        ref = s[s.index.get_level_values("year").isin(range(1971, 2001))].groupby("state")
        return (s - ref.mean()) / ref.std()

    local = pd.DataFrame({
        "spring_temp_anom": anomaly(temp[[3, 4, 5]].mean(axis=1)),
        "spring_precip_anom": anomaly(precip[[3, 4, 5]].sum(axis=1, min_count=3)),
        "may_pdsi": pdsi[5],
    }).reset_index()
    # Monarchs that reach the Midwest are mostly the offspring of a spring
    # generation raised in Texas, so Texas weather is a second lever.
    texas = pd.DataFrame({
        "tx_temp_anom": anomaly(temp[[3, 4]].mean(axis=1)),
        "tx_precip_anom": anomaly(precip[[3, 4]].sum(axis=1, min_count=2)),
        "tx_pdsi": pdsi[4],
    }).loc["Texas"].reset_index()
    return local.merge(texas, on="year")


def add_history(annual):
    """Features for year t computed only from seasons strictly before t."""
    rows = []
    for _, g in annual.groupby(SITE):
        g = g.sort_values("year")
        years, y, others = (g[c].to_numpy() for c in ("year", "y", "log_others"))
        for i in range(MIN_HISTORY, len(g)):
            past = y[:i]
            if past.max() == 0:
                continue
            rows.append({
                **g.iloc[i][SITE + ["state", "year", "y", "n_dates"]].to_dict(),
                "lag1": past[-1], "lag2": past[-2], "lag3": past[-3],
                "years_since_lag1": years[i] - years[i - 1],
                "hist_mean": past.mean(), "hist_mean3": past[-3:].mean(),
                "hist_sd": past.std(ddof=1), "hist_max": past.max(),
                "hist_zero_share": (past == 0).mean(), "n_hist": i,
                "others_lag1": others[i - 1], "others_hist_mean": others[:i].mean(),
            })
    panel = pd.DataFrame(rows)

    # How last season went elsewhere: each site's departure from its own earlier mean.
    a = annual.sort_values(SITE + ["year"]).copy()
    a["dep"] = a["y"] - a.groupby(SITE)["y"].transform(lambda s: s.expanding().mean().shift())
    everywhere = a.groupby("year")["dep"].mean().rename("all_dep_lag1").reset_index()
    by_state = a.groupby(["state", "year"])["dep"].mean().rename("state_dep_lag1").reset_index()
    for table, on in ((everywhere, ["year"]), (by_state, ["state", "year"])):
        table["year"] += 1
        panel = panel.merge(table, on=on, how="left")
    return panel


def main():
    raw = pd.read_csv(
        RAW, low_memory=False,
        usecols=["program", "state", "site", "year", "doy", "event.id", "Reported species name", "count"],
    ).rename(columns={"Reported species name": "species"})
    raw = raw[~raw["program"].isin(EXCLUDE_PROGRAMS)]
    annual = annual_table(raw)
    check_against_r(annual)
    annual = annual[annual["n_dates"] >= MIN_VISITS]

    panel = add_history(annual).merge(spring_climate(), on=["state", "year"], how="left")
    panel = panel.sort_values(["year"] + SITE).reset_index(drop=True)
    panel.to_csv("output/monarch_panel.csv", index=False)
    # The pooled Kalman filter baseline needs the full series, warm-up years included.
    annual[SITE + ["year", "y"]].to_csv("output/monarch_panel_series.csv", index=False)

    print(f"{len(panel)} site-years, {panel.groupby(SITE).ngroups} sites, "
          f"{panel['year'].min()}-{panel['year'].max()}")
    print(panel.groupby("program").size().to_string())
    print("missing values:", panel.isna().sum().loc[lambda s: s > 0].to_dict())


if __name__ == "__main__":
    main()
