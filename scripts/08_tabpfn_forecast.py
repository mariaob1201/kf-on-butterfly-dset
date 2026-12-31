"""Expanding-window backtest of TabPFN on the Monarch panel from 07_build_panel.py.

For each test year t in 2011-2020, every method sees only years < t and
forecasts all eligible sites for year t.

  naive          last observed value at the site
  site_mean      mean of the site's earlier years
  kf_pooled      local-level Kalman filter per site, with noise variances and
                 the starting prior shared across all sites
  hgb            gradient-boosted trees, same features as tabpfn_climate
  tabpfn_history TabPFN on site history and last year's regional signal
  tabpfn_climate the same plus spring weather

Engines
  --engine client   TabPFN-4 through the Prior Labs API. Needs TABPFN_TOKEN and
                    UPLOADS the feature table (no site codes) to their servers.
  --engine local    local weights via the `tabpfn` package; nothing is uploaded.
                    TabPFN-4 weights are not downloadable, so this is an older model.

  python scripts/08_tabpfn_forecast.py --engine client --estimate   # quote only
  python scripts/08_tabpfn_forecast.py --engine client
  python scripts/08_tabpfn_forecast.py --engine local --version v2
"""
import argparse
import os

os.environ.setdefault("SCIPY_ARRAY_API", "1")  # tabpfn needs this set before sklearn loads

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm
from sklearn.ensemble import HistGradientBoostingRegressor

SITE = ["program", "site"]
TEST_YEARS = range(2011, 2021)
QUANTILES = [0.025, 0.1, 0.25, 0.5, 0.75, 0.9, 0.975]
QCOLS = [f"q{q}" for q in QUANTILES]
HISTORY = [
    "program", "state", "year", "lag1", "lag2", "lag3", "years_since_lag1", "hist_mean",
    "hist_mean3", "hist_sd", "hist_max", "hist_zero_share", "n_hist", "others_lag1",
    "others_hist_mean", "all_dep_lag1", "state_dep_lag1",
]
CLIMATE = [
    "spring_temp_anom", "spring_precip_anom", "may_pdsi",
    "tx_temp_anom", "tx_precip_anom", "tx_pdsi",
]


# ---- pooled Kalman filter ---------------------------------------------------
def kf_run(Y, par):
    """Filter every site at once. Y is sites x years with NaN for missing.
    Returns the log-likelihood and the one-step-ahead forecast after the last column."""
    mu0, V, W, P0 = par[0], *np.exp(par[1:])
    m, P, ll = np.full(len(Y), mu0), np.full(len(Y), P0), 0.0
    for y in Y.T:
        seen = ~np.isnan(y)
        S = P + V
        err = np.where(seen, y - m, 0.0)
        ll -= 0.5 * np.sum((np.log(2 * np.pi * S) + err**2 / S)[seen])
        K = np.where(seen, P / S, 0.0)
        m, P = m + K * err, P * (1 - K) + W
    return ll, m, np.sqrt(P + V)


def kf_forecast(series, test, year):
    past = series[series["year"] < year]
    wide = past.pivot(index=SITE, columns="year", values="y")
    wide = wide.reindex(columns=range(past["year"].min(), year))
    Y = wide.to_numpy()
    fit = minimize(lambda p: -kf_run(Y, p)[0], [np.nanmean(Y), 0.0, -1.0, 1.0], method="Nelder-Mead",
                   options={"maxiter": 2000})
    _, mean, sd = kf_run(Y, fit.x)
    out = pd.DataFrame({"mean": mean, "sd": sd}, index=wide.index).loc[
        pd.MultiIndex.from_frame(test[SITE])]
    q = out["mean"].to_numpy()[:, None] + out["sd"].to_numpy()[:, None] * norm.ppf(QUANTILES)
    return out["mean"].to_numpy(), np.maximum(q, 0)  # log1p(index) cannot be negative


# ---- machine-learning methods -----------------------------------------------
def hgb_forecast(train, test, cols):
    both = pd.concat([train[cols], test[cols]])
    for c in ("program", "state"):
        both[c] = both[c].astype("category")
    Xtr, Xte = both.iloc[: len(train)], both.iloc[len(train):]
    model = HistGradientBoostingRegressor(
        categorical_features="from_dtype", learning_rate=0.05, max_iter=150,
        min_samples_leaf=20, l2_regularization=1.0, random_state=0)
    return model.fit(Xtr, train["y"]).predict(Xte)


def make_tabpfn(engine, version):
    if engine == "client":
        from tabpfn_client import TabPFNRegressor
        return TabPFNRegressor(model_path=f"{version}_default", random_state=0)
    from tabpfn import TabPFNRegressor
    from tabpfn.constants import ModelVersion
    return TabPFNRegressor.create_default_for_version(ModelVersion(version), random_state=0)


def tabpfn_forecast(train, test, cols, engine, version):
    model = make_tabpfn(engine, version)
    model.fit(train[cols], train["y"])
    out = model.predict(test[cols], output_type="main", quantiles=QUANTILES)
    q = np.column_stack([np.asarray(v) for v in out["quantiles"]])
    assert q.shape == (len(test), len(QUANTILES)), f"unexpected quantile shape {q.shape}"
    return np.asarray(out["mean"]), np.maximum(np.sort(q, axis=1), 0)


# ---- scoring ----------------------------------------------------------------
def score(g):
    e = g["y"] - g["mean"]
    out = {"n": len(g), "rmse": np.sqrt((e**2).mean()),
           "mae": (g["y"] - g["q0.5"].fillna(g["mean"])).abs().mean()}
    if g["q0.5"].notna().all():
        d = g["y"].to_numpy()[:, None] - g[QCOLS].to_numpy()
        t = np.array(QUANTILES)
        out["pinball"] = np.maximum(t * d, (t - 1) * d).mean()
        out["cover80"] = g["y"].between(g["q0.1"], g["q0.9"]).mean()
        out["cover95"] = g["y"].between(g["q0.025"], g["q0.975"]).mean()
    return pd.Series(out)


def paired_by_year(pred, a, b, n_boot=5000):
    """MSE of a minus b, resampling whole years: sites in one year share weather
    and migration, so they are not independent evidence."""
    w = pred.assign(se=(pred["y"] - pred["mean"]) ** 2).pivot(
        index=SITE + ["year"], columns="method", values="se")
    g = (w[a] - w[b]).groupby("year")
    total, n = g.sum().to_numpy(), g.size().to_numpy()
    idx = np.random.default_rng(0).integers(0, len(n), (n_boot, len(n)))
    lo, hi = np.percentile(total[idx].sum(1) / n[idx].sum(1), [2.5, 97.5])
    return {"a": a, "b": b, "mse_diff": total.sum() / n.sum(), "lo95": lo, "hi95": hi,
            "years_a_better": int((total < 0).sum()), "years": len(n)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", choices=["client", "local"], required=True)
    ap.add_argument("--version", help="default: v4 for client, v2 for local")
    ap.add_argument("--estimate", action="store_true", help="client only: print the quote and stop")
    args = ap.parse_args()
    version = args.version or {"client": "v4", "local": "v2"}[args.engine]
    if args.engine == "client" and not os.environ.get("TABPFN_TOKEN"):
        ap.error("set TABPFN_TOKEN first (https://platform.priorlabs.ai/account/api-keys)")

    panel = pd.read_csv("output/monarch_panel.csv")
    series = pd.read_csv("output/monarch_panel_series.csv")
    feature_sets = {"tabpfn_history": HISTORY, "tabpfn_climate": HISTORY + CLIMATE}

    if args.estimate:
        if args.engine != "client":
            ap.error("--estimate only applies to --engine client")
        from tabpfn_client.cost import estimate_cost
        total = 0
        for year in TEST_YEARS:
            train, test = panel[panel["year"] < year], panel[panel["year"] == year]
            for cols in feature_sets.values():
                total += estimate_cost(train[cols], test[cols], model_version=version).estimated_cost
        print(f"estimated cost of the full backtest: {total:,.0f}")
        return

    rows = []
    for year in TEST_YEARS:
        train, test = panel[panel["year"] < year], panel[panel["year"] == year]
        forecasts = {
            "naive": (test["lag1"], None),
            "site_mean": (test["hist_mean"], None),
            "kf_pooled": kf_forecast(series, test, year),
            "hgb": (hgb_forecast(train, test, HISTORY + CLIMATE), None),
        }
        for name, cols in feature_sets.items():
            forecasts[name] = tabpfn_forecast(train, test, cols, args.engine, version)
        for name, (mean, q) in forecasts.items():
            r = test[SITE + ["year", "y"]].assign(method=name, mean=np.asarray(mean))
            r[QCOLS] = np.nan if q is None else q
            rows.append(r)
        print(f"{year}: train {len(train)}, test {len(test)}", flush=True)

    pred = pd.concat(rows, ignore_index=True)
    tag = f"{args.engine}_{version}"
    summary = pd.DataFrame({m: score(g) for m, g in pred.groupby("method")}).T.sort_values("rmse")
    paired = pd.DataFrame(
        [paired_by_year(pred, "tabpfn_climate", b) for b in
         ("naive", "site_mean", "kf_pooled", "hgb", "tabpfn_history")]
        + [paired_by_year(pred, "tabpfn_history", "kf_pooled")])

    pred.to_csv(f"output/tabpfn_predictions_{tag}.csv", index=False)
    summary.rename_axis("method").to_csv(f"output/tabpfn_summary_{tag}.csv")
    paired.to_csv(f"output/tabpfn_paired_{tag}.csv", index=False)

    print(f"\n== {tag}: pooled over {TEST_YEARS[0]}-{TEST_YEARS[-1]} ==")
    print(summary.round(3).to_string())
    print("\n== MSE difference a - b (negative: a better), 95% CI resampling years ==")
    print(paired.round(3).to_string(index=False))

    # Same site-years as 06_backtest.R, so the per-site Kalman filters are comparable.
    old = pd.read_csv("output/backtest_results.csv")
    old["site"] = old["combo"].str.extract(r"/(\S+) - ")[0]
    old = old.rename(columns={"actual": "y", "forecast": "mean"})[["site", "year", "y", "method", "mean"]]
    keys = old[["site", "year"]].drop_duplicates()
    new = pred.merge(keys, on=["site", "year"])
    old = old[old["method"].str.startswith("kf_")].merge(new[["site", "year"]].drop_duplicates())
    both = pd.concat([new, old])
    rmse = both.assign(se=(both["y"] - both["mean"]) ** 2).groupby("method")["se"].agg(["size", "mean"])
    rmse["rmse"] = np.sqrt(rmse.pop("mean"))
    print("\n== the three sites from 06_backtest.R ==")
    print(rmse.sort_values("rmse").round(3).to_string())


if __name__ == "__main__":
    main()
