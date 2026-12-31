"""Which species are winning and losing, and which years were bad for everyone?

DATA    Ohio (OhioLeps, 2000-2017) and Illinois (2000-2020), analysed separately.
INDEX   For each species, expected count = site level x year level x effort.
        Effort adds up, over a site's surveys that year, how much of the species'
        season each date catches. So neither a change in which sites are surveyed
        nor in when they are surveyed can pass for a change in butterflies.
        Counts are weighted as overdispersed, so one huge count cannot dominate.
TREND   Straight line through the log yearly index, in percent per year.
        The error combines year-to-year scatter with resampling of sites.
POOLING Species trends are pulled towards the state's average according to how
        uncertain they are (a random effects model), which guards against picking
        out lucky extremes from dozens of species. Species share good and bad years,
        so that common scatter is kept as uncertainty no matter how many species there are.
YEARS   A year's anomaly is the log index minus the species' own trend line,
        fitted without the years being examined (2013 and 2016).

  python scripts/12_species_trends.py            # analysis
  python scripts/12_species_trends.py --check    # recover known trends from simulated data
"""
import argparse
import importlib

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import t as student

build = importlib.import_module("07_build_panel")

REGIONS = {  # survey window, fewest survey dates for a usable site-year
    "Ohio": dict(program="OhioLeps", lo=95, hi=290, dates=10),
    "Illinois": dict(program="Illinois Butterfly Monitoring Network", lo=145, hi=235, dates=4),
}
FOCUS = [2013, 2016]
MIN_SITES, MIN_POSITIVE = 10, 60    # sites with the species, site-years with it seen
MIN_SITE_YEARS = 3                  # years a site needs to say anything about change
N_BOOT = 200


def clean_name(name):
    """Merge 'X | X' into 'X'; return None for anything not identified to species."""
    if not isinstance(name, str):
        return None
    parts = {p.strip() for p in name.split("|")}
    name = parts.pop() if len(parts) == 1 else name
    vague = ("|", "/", " sp.", "Unidentified", "None Seen")
    return None if any(v in name for v in vague) else name


def load(cfg):
    """Surveys (one row per site and date, with number of walks) and a surveys x species matrix."""
    raw = pd.read_csv(build.RAW, low_memory=False, usecols=[
        "program", "site", "year", "doy", "event.id", "Reported species name", "count"])
    raw = raw[(raw["program"] == cfg["program"]) & raw["doy"].between(cfg["lo"], cfg["hi"])]
    key = ["site", "year", "doy"]
    walks = raw.groupby(key)["event.id"].nunique()
    names = {n: clean_name(n) for n in raw["Reported species name"].unique()}
    raw = raw.assign(species=raw["Reported species name"].map(names)).dropna(subset=["species"])
    counts = raw.pivot_table(index=key, columns="species", values="count", aggfunc="sum", fill_value=0)
    counts = counts.reindex(walks.index, fill_value=0)
    s = walks.rename("walks").reset_index()
    s["dates"] = s.groupby(["site", "year"])["doy"].transform("size")
    ok = s["dates"] >= cfg["dates"]
    ok &= s[ok].groupby("site")["year"].transform("nunique").reindex(s.index, fill_value=0) >= MIN_SITE_YEARS
    return s[ok.to_numpy()].reset_index(drop=True), counts[ok.to_numpy()].reset_index(drop=True)


def seasonal_curve(s, c, cfg):
    """Average share of the season's butterflies per walk by day, smoothed over about 10 days."""
    total = pd.Series(c).groupby([s["site"], s["year"]]).transform("sum").to_numpy()
    seen = total > 0
    days = np.arange(cfg["lo"], cfg["hi"] + 1)
    k = np.exp(-0.5 * ((days[:, None] - s["doy"].to_numpy()[seen]) / 5) ** 2)
    curve = (k @ (c[seen] / total[seen])) / (k @ s["walks"].to_numpy()[seen]).clip(1e-9)
    return curve / curve.max()


def site_year_tables(s, c, cfg):
    """Total counts Y and effort E, as sites x years arrays, for sites where the species occurs."""
    effort = s["walks"] * seasonal_curve(s, c, cfg)[s["doy"] - cfg["lo"]]
    t = pd.DataFrame({"site": s["site"], "year": s["year"], "y": c, "e": effort})
    t = t.groupby(["site", "year"]).sum().unstack(fill_value=0)
    Y, E = t["y"].to_numpy(float), t["e"].to_numpy(float)
    here = Y.sum(1) > 0
    return Y[here], E[here], t["y"].columns.to_numpy()


def year_index(Y, E, W=None, steps=60):
    """log year effects from Y ~ site x year x effort. W holds bootstrap site weights (draws x sites)."""
    W = np.ones((1, len(Y))) if W is None else W
    a = np.repeat((Y.sum(1) / E.sum(1).clip(1e-9))[None], len(W), 0)
    b = np.ones((len(W), Y.shape[1]))
    for _ in range(steps):
        mu = a[:, :, None] * b[:, None, :] * E
        v = W[:, :, None] / (1 + mu)  # negative binomial weights with dispersion 1
        # Half a butterfly seen and half expected are added to every year. Without this, a
        # year with none seen has a log index of minus infinity.
        b = (np.einsum("rst,st->rt", v, Y) + 0.5) / (np.einsum("rst,rs,st->rt", v, a, E) + 0.5)
        b /= np.exp(np.log(b).mean(1, keepdims=True))
        v = 1 / (1 + a[:, :, None] * b[:, None, :] * E)
        a = np.einsum("rst,st->rs", v, Y) / np.einsum("rst,rt,st->rs", v, b, E).clip(1e-9)
    return np.log(b)


def line(years, z):
    """Slope per year for each row of z, and the slope's standard error for the first row."""
    x = years - years.mean()
    slope = (z @ x) / (x @ x)
    r = z[0] - z[0].mean() - slope[0] * x
    return slope, np.sqrt((r @ r) / (len(x) - 2) / (x @ x))


def trends(s, counts, cfg, n_boot=N_BOOT, seed=0):
    rng, rows, index = np.random.default_rng(seed), [], []
    for sp in counts.columns:
        c = counts[sp].to_numpy(float)
        if c.sum() == 0:
            continue
        Y, E, years = site_year_tables(s, c, cfg)
        if len(Y) < MIN_SITES or (Y > 0).sum() < MIN_POSITIVE or (Y.sum(0) > 0).sum() < len(years) - 2:
            continue
        W = np.vstack([np.ones(len(Y)), rng.multinomial(len(Y), np.full(len(Y), 1 / len(Y)), n_boot)])
        z = year_index(Y, E, W)
        slope, se_year = line(years, z)
        se = np.hypot(se_year, slope[1:].std() if n_boot else 0)
        normal = ~np.isin(years, FOCUS)
        fit = np.polyfit(years[normal] - 2010, z[0][normal], 1)
        rows.append((sp, len(Y), int((Y > 0).sum()), int(Y.sum()), len(years), slope[0], se))
        index.append(pd.DataFrame({"species": sp, "year": years, "log_index": z[0],
                                   "anomaly": z[0] - np.polyval(fit, years - 2010)}))
    return (pd.DataFrame(rows, columns=["species", "sites", "site_years_seen", "butterflies",
                                        "years", "slope", "se"]), pd.concat(index))


def pool(t, index):
    """Random effects pooling (REML): shrink each slope towards the average by its uncertainty.

    Each slope is average + species departure + error, and the error has a part shared by
    all species (good and bad years) and a part of its own. The shared part does not
    average out over species, so it is added back to every interval."""
    years = np.sort(index["year"].unique())
    common = index.groupby("year")["log_index"].mean().to_numpy()
    shared = line(years, common[None])[1] ** 2
    b, v = t["slope"].to_numpy(), t["se"].to_numpy() ** 2
    own = np.maximum(v - shared, 0.1 * v)
    def loss(tau2):
        w = 1 / (own + tau2)
        m = (w @ b) / w.sum()
        return 0.5 * (np.log(own + tau2).sum() + np.log(w.sum()) + w @ (b - m) ** 2)
    tau2 = minimize_scalar(loss, bounds=(0, 0.1), method="bounded", options={"xatol": 1e-8}).x
    w = 1 / (own + tau2)
    mean, share = (w @ b) / w.sum(), tau2 / (tau2 + own)
    est = mean + share * (b - mean)
    se = np.sqrt(share * own + (1 - share) ** 2 / w.sum() + shared)
    q = student.ppf(0.975, len(years) - 2)
    pct = lambda x: 100 * np.expm1(x)
    out = t.assign(raw_pct=pct(b), pct=pct(est), lo95=pct(est - q * se), hi95=pct(est + q * se))
    out["verdict"] = np.where(out["hi95"] < 0, "losing", np.where(out["lo95"] > 0, "winning", "unclear"))
    # Compared with the average species, shared years cancel out, so this is sharper.
    rel, rel_se = share * (b - mean), np.sqrt(share * own + share**2 / w.sum())
    out["vs_average"] = np.where(rel + q * rel_se < 0, "worse", np.where(rel - q * rel_se > 0, "better", "similar"))
    half = q * np.sqrt(1 / w.sum() + shared)
    return out, dict(mean=pct(mean), lo95=pct(mean - half), hi95=pct(mean + half), sd_species=100 * np.sqrt(tau2))


def simulate(s, counts, cfg, picked, rng, trend, spread=0.0):
    """Real sites, dates and seasonal curves; invented year effects with a known trend."""
    fake, years = pd.DataFrame(0, index=counts.index, columns=picked), np.sort(s["year"].unique())
    slopes = trend + rng.normal(0, spread, len(picked)) if spread else np.full(len(picked), trend)
    shared = rng.normal(0, 0.25, len(years))  # good and bad years common to all species
    for sp, slope in zip(picked, slopes):
        c = counts[sp].to_numpy(float)
        curve = seasonal_curve(s, c, cfg)[s["doy"] - cfg["lo"]] * s["walks"]
        level = pd.Series(c).groupby(s["site"]).transform("sum") / curve.groupby(s["site"]).transform("sum")
        z = slope * (years - years.mean()) + shared + rng.normal(0, 0.25, len(years))
        mu = level * curve * np.exp(z[np.searchsorted(years, s["year"])])
        fake[sp] = rng.poisson(mu.fillna(0) * rng.gamma(1, 1, len(s)))
    return fake, pd.Series(100 * np.expm1(slopes), index=picked)


def one_check(region, picked, seed, trend, spread):
    cfg = REGIONS[region]
    s, counts = load(cfg)
    fake, truth = simulate(s, counts, cfg, picked, np.random.default_rng(seed), trend, spread)
    got, m = pool(*trends(s, fake, cfg, n_boot=40, seed=seed))
    return got.assign(truth=got["species"].map(truth), seed=seed,
                      mean_ok=m["lo95"] <= 100 * np.expm1(trend) <= m["hi95"])


def run_checks(n=20):
    from joblib import Parallel, delayed
    for region, cfg in REGIONS.items():
        picked = list(trends(*load(cfg), cfg, n_boot=0)[0]["species"])
        for label, trend, spread in (("no trends", 0, 0), ("all falling 5%", -0.05, 0),
                                     ("mixed, average -2%", -0.02, 0.03)):
            g = pd.concat(Parallel(n_jobs=6)(delayed(one_check)(region, picked, k, trend, spread) for k in range(n)))
            wrong = ((g["verdict"] == "losing") & (g["truth"] >= 0)) | ((g["verdict"] == "winning") & (g["truth"] <= 0))
            print(f"{region}, {label}: average error {(g['pct'] - g['truth']).mean():+.2f} %/yr, "
                  f"interval holds the truth {((g['lo95'] <= g['truth']) & (g['truth'] <= g['hi95'])).mean():.0%} "
                  f"(for the average species {g.groupby('seed')['mean_ok'].first().mean():.0%}), "
                  f"wrong-direction calls {wrong.mean():.1%}, given a verdict {(g['verdict'] != 'unclear').mean():.0%}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    if ap.parse_args().check:
        run_checks()
        return
    all_t, all_i, all_m = [], [], []
    for region, cfg in REGIONS.items():
        s, counts = load(cfg)
        t, idx = trends(s, counts, cfg)
        t, m = pool(t, idx)
        print(f"\n== {region}: {s['site'].nunique()} sites, {len(s):,} survey dates, {len(t)} species ==")
        print("average species: {mean:+.1f}%/yr ({lo95:+.1f} to {hi95:+.1f}), spread between species SD {sd_species:.1f}".format(**m))
        print(t["verdict"].value_counts().to_dict(), "| against the average:", t["vs_average"].value_counts().to_dict())
        show = ["species", "sites", "butterflies", "raw_pct", "pct", "lo95", "hi95", "vs_average"]
        clear = (t["verdict"] != "unclear") | (t["vs_average"] != "similar")
        print(t[clear].sort_values("pct")[show + ["verdict"]].round(1).to_string(index=False))
        a = idx.groupby("year")["anomaly"].agg(median="median", share_below=lambda x: (x < 0).mean())
        a["monarch"] = idx[idx["species"] == "Danaus plexippus"].set_index("year")["anomaly"]
        a["monarch_rank"] = idx.groupby("year").apply(
            lambda g: int(g.set_index("species")["anomaly"].rank()["Danaus plexippus"]), include_groups=False)
        print("\nanomaly by year (log scale; rank 1 = worst species that year)\n" + a.round(2).to_string(), flush=True)
        all_t.append(t.assign(region=region)); all_i.append(idx.assign(region=region)); all_m.append({"region": region, **m})
    pd.concat(all_t).drop(columns=["slope", "se"]).to_csv("output/species_trends.csv", index=False)
    pd.concat(all_i).to_csv("output/species_year_index.csv", index=False)
    pd.DataFrame(all_m).to_csv("output/species_trends_average.csv", index=False)
    both = pd.concat(all_t).pivot(index="species", columns="region", values=["pct", "verdict"]).dropna()
    same = both[both[("verdict", "Ohio")] == both[("verdict", "Illinois")]]
    print("\n== same clear verdict in both states ==\n" + same[same[("verdict", "Ohio")] != "unclear"].to_string())
    x = both["pct"].astype(float)
    print(f"species in both: {len(both)}, correlation of trends {x['Ohio'].corr(x['Illinois']):.2f}")


if __name__ == "__main__":
    main()
