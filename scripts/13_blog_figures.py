"""Figures for blog.md, saved in output/blog/. Run after scripts 07 to 12.

The state outlines are downloaded once to data/basemap/.
"""
import importlib
import json
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.colors import BoundaryNorm, ListedColormap

build = importlib.import_module("07_build_panel")
OUT = Path("output/blog")
BASEMAP = Path("data/basemap/us_states.geojson")
BASEMAP_URL = "https://raw.githubusercontent.com/PublicaMundi/MappingAPI/master/data/geojson/us-states.json"
BLUE, ORANGE, INK, MUTED, GRID, GRAY = "#257de0", "#f47230", "#191919", "#666666", "#e7e7e7", "#9c9c9c"
MONARCH = "Danaus plexippus"
plt.rcParams.update({
    "figure.dpi": 150, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c2c2c2",
    "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID,
    "axes.axisbelow": True, "axes.titlelocation": "left", "text.color": INK, "legend.frameon": False})


def save(fig, name):
    fig.savefig(OUT / f"{name}.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def albers(lon, lat):
    """Equal-area projection usually used for maps of the contiguous United States."""
    lon, lat = np.radians(lon), np.radians(lat)
    p1, p2, p0, l0 = np.radians([29.5, 45.5, 37.5, -96])
    n = (np.sin(p1) + np.sin(p2)) / 2
    c = np.cos(p1) ** 2 + 2 * n * np.sin(p1)
    rho, rho0 = np.sqrt(c - 2 * n * np.sin(lat)) / n, np.sqrt(c - 2 * n * np.sin(p0)) / n
    return rho * np.sin(n * (lon - l0)), rho0 - rho * np.cos(n * (lon - l0))


def site_map():
    if not BASEMAP.exists():
        BASEMAP.parent.mkdir(parents=True, exist_ok=True)
        BASEMAP.write_bytes(urllib.request.urlopen(BASEMAP_URL, timeout=60).read())
    raw = pd.read_csv(build.RAW, low_memory=False,
                      usecols=["program", "state", "site", "year", "doy", "event.id", "lat", "lon"])
    per_state = raw.drop_duplicates(["program", "site", "year", "doy", "event.id"]).groupby("state").size()
    sites = raw.dropna(subset=["lat"]).drop_duplicates(["program", "site"]).groupby(["lat", "lon"]).size().reset_index(name="n")

    edges = [1, 100, 1000, 5000, 20000, 60000]
    ramp = ListedColormap(["#e6f1fe", "#cce3fd", "#9dc8f7", "#6aabf1", "#257de0"])
    norm = BoundaryNorm(edges, ramp.N)
    fig, ax = plt.subplots(figsize=(9, 6))
    for f in json.loads(BASEMAP.read_text())["features"]:
        name = f["properties"]["name"]
        if name in ("Alaska", "Hawaii", "Puerto Rico"):
            continue
        g = f["geometry"]
        parts = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        shapes = [np.column_stack(albers(*np.array(p[0]).T)) for p in parts]
        n = per_state.get(name, 0)
        ax.add_collection(PolyCollection(shapes, facecolor=ramp(norm(n)) if n else "#f4f4f4", edgecolor="white", lw=0.8))
    x, y = albers(sites["lon"].to_numpy(), sites["lat"].to_numpy())
    ax.scatter(x, y, s=8 + 3.5 * sites["n"], color=ORANGE, alpha=0.75, edgecolor="white", lw=0.5, zorder=3)
    ax.set(aspect="equal", title="Where the butterflies were counted, 2000-2020")
    ax.autoscale_view()
    ax.axis("off")
    for n in (1, 10, 50):
        ax.scatter([], [], s=8 + 3.5 * n, color=ORANGE, alpha=0.75, edgecolor="white", label=f"{n} site{'s' * (n > 1)}")
    ax.legend(loc="lower left", fontsize=8, title="Mapped sites", title_fontsize=8, labelspacing=1.1)
    bar = fig.colorbar(plt.cm.ScalarMappable(norm, ramp), ax=ax, orientation="horizontal", shrink=0.45, pad=0.01, aspect=30)
    bar.set_label("Surveys in the state")
    bar.set_ticks(edges, labels=["1", "100", "1,000", "5,000", "20,000", "60,000"])
    bar.outline.set_visible(False)
    save(fig, "map")
    print("mapped sites:", int(sites["n"].sum()), "| top states:", per_state.nlargest(5).to_dict())


def one_season():
    v = pd.read_csv("output/rbzy_danaus_visits.csv").query("year == 2012").sort_values("doy")
    fig, ax = plt.subplots(figsize=(7, 2.8))
    date = pd.Timestamp("2012-01-01") + pd.to_timedelta(v["doy"] - 1, "D")
    ax.fill_between(date, v["count"], color=BLUE, alpha=0.15, lw=0)
    ax.plot(date, v["count"], color=BLUE, lw=2, marker="o", ms=6)
    ax.set(title="One site, one summer: Monarchs seen on each visit", ylabel="Monarchs counted", ylim=(0, None))
    ax.xaxis.set_major_formatter(plt.matplotlib.dates.DateFormatter("%b %-d"))
    save(fig, "one_season")


def losers():
    names = {"Thymelicus lineola": "European Skipper", "Cercyonis pegala": "Common Wood-Nymph",
             "Pieris rapae": "Cabbage White", MONARCH: "Monarch"}
    t = pd.read_csv("output/species_trends.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={"width_ratios": [1.1, 1]})
    for region, color, marker, dy in (("Ohio", BLUE, "o", 0.13), ("Illinois", ORANGE, "s", -0.13)):
        g = t[t["region"] == region].set_index("species").loc[list(names)[::-1]]
        y = np.arange(len(g)) + dy
        axes[0].hlines(y, g["lo95"], g["hi95"], color=color, lw=2)
        axes[0].plot(g["pct"], y, marker, color=color, ms=7, mec="white", label=region)
        i = pd.read_csv("output/species_year_index.csv").query("region == @region and species == 'Pieris rapae'").set_index("year")
        level = 100 * np.exp(i["log_index"] - i["log_index"].iloc[:5].mean())
        axes[1].plot(level, color=color, lw=2, marker=marker, ms=5, mec="white")
    axes[0].axvline(0, color=MUTED, lw=1)
    axes[0].set(title="Three clear losers, and the Monarch", xlabel="Percent change per year", yticks=range(len(names)),
                yticklabels=list(names.values())[::-1])
    axes[1].set(title="Cabbage White (2000-2004 = 100)", ylim=(0, None), xticks=range(2000, 2021, 5))
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.1))
    fig.tight_layout()
    save(fig, "losers")


def bad_years():
    i = pd.read_csv("output/species_year_index.csv")
    both = i[i["year"].isin([2013, 2016])].pivot_table(index="species", columns=["year", "region"], values="anomaly").dropna()
    fig, ax = plt.subplots(figsize=(8, 3))
    for y, year in enumerate((2016, 2013)):
        m = both[year].mean(axis=1)
        jitter = np.random.default_rng(0).uniform(-0.12, 0.12, len(m))
        others = (m.index != MONARCH)
        ax.scatter(m[others], y + jitter[others], s=45, color=BLUE, alpha=0.6, edgecolor="white")
        ax.scatter(m[MONARCH], y, s=90, color=ORANGE, edgecolor="white", zorder=3)
        ax.annotate("Monarch", (m[MONARCH], y), xytext=(0, 11), textcoords="offset points", ha="center")
        ax.text(1.3, y, f"{(m < 0).mean():.0%} of species\nbelow normal", va="center", color=MUTED)
        print(year, f"{(m < 0).mean():.0%} below; Monarch rank {int(m.rank()[MONARCH])} of {len(m)}; "
              f"Monarch {100 * np.expm1(m[MONARCH]):.0f}% against trend; worst {m.nsmallest(5).round(2).to_dict()}")
    ax.axvline(0, color=MUTED, lw=1)
    ax.set(title="Two bad Monarch years, two different stories", yticks=[0, 1], yticklabels=["2016", "2013"], ylim=(-0.5, 1.5),
           xlim=(-2, 2.1), xticks=np.log([0.25, 0.5, 1, 2]), xticklabels=["quarter", "half", "normal", "double"],
           xlabel="Butterflies compared with the species' own trend")
    save(fig, "bad_years")


def warm_springs():
    t = pd.read_csv("output/phenology_timing.csv").query("region == 'Ohio'")
    s = pd.read_csv("output/phenology_spring.csv").query("region == 'Ohio'")
    t = t.assign(shift=t["d50"] - t.groupby(["species", "site"])["d50"].transform("mean"))
    s = s.assign(anom=s["spring_degC"] - s.groupby("species")["spring_degC"].transform("mean"))
    shift = t.groupby(["year", "species"])["shift"].mean().groupby("year").mean()
    warmth = s.groupby("year")["anom"].mean()
    fig, ax = plt.subplots(figsize=(6, 3.6))
    ax.scatter(warmth, shift, s=60, color=BLUE, edgecolor="white", zorder=3)
    for y in (2010, 2012):
        ax.annotate(y, (warmth[y], shift[y]), xytext=(-34, -4), textcoords="offset points")
    ax.axhline(0, color=MUTED, lw=1)
    ax.set(title="Warm springs bring early butterflies (Ohio)", xlabel="Spring warmer than usual (deg C)", ylabel="Days later than usual")
    save(fig, "warm_springs")


def forecasts():
    names = {"kf_pooled": "Kalman filter", "site_mean": "Site's own average", "tabpfn_climate": "TabPFN v2 + weather",
             "tabpfn_history": "TabPFN v2", "hgb": "Boosted trees", "timesfm_history": "TimesFM", "naive": "Same as last year",
             "timesfm_climate": "TimesFM + weather"}
    rmse = pd.read_csv("output/timesfm_summary.csv", index_col="method")["rmse"].loc[list(names)[::-1]]
    p = pd.concat([pd.read_csv("output/tabpfn_predictions_local_v2.csv"), pd.read_csv("output/timesfm_predictions.csv")])
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8))
    axes[0].scatter(rmse, range(len(rmse)), s=70, color=[BLUE if m == "kf_pooled" else GRAY for m in rmse.index], zorder=3)
    for y, v in enumerate(rmse):
        axes[0].annotate(f"{v:.2f}", (v, y), xytext=(8, 0), textcoords="offset points", va="center")
    axes[0].set(title="Average miss: lower is better", yticks=range(len(rmse)), yticklabels=[names[m] for m in rmse.index],
                xlabel="Forecast error (RMSE, log scale)")
    axes[0].margins(x=0.14)
    axes[1].plot(p[p["method"] == "naive"].groupby("year")["y"].mean(), color=INK, lw=2.5, marker="D", ms=6, label="What happened")
    for m, color, marker in (("kf_pooled", BLUE, "o"), ("tabpfn_climate", ORANGE, "s"), ("timesfm_history", "#00b894", "^")):
        axes[1].plot(p[p["method"] == m].groupby("year")["mean"].mean(), color=color, lw=2, marker=marker, ms=6, mec="white", label=names[m])
    axes[1].set(title="Average Monarch index, all sites", ylabel="log(1 + index)", xticks=range(2011, 2021, 3))
    axes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=9)
    fig.tight_layout()
    save(fig, "forecasts")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for draw in (site_map, one_season, losers, bad_years, warm_springs, forecasts):
        draw()
