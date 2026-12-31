"""Backtest TimesFM 3.0 on the Monarch task, against the methods in 08.

Same site-years, target and information as 08_tabpfn_forecast.py. TimesFM is
zero-shot: it is never fitted to the panel. It sees one site's yearly series at a
time and continues it, so unlike TabPFN it cannot learn from the other sites.

  timesfm_history  the site's yearly series alone
  timesfm_climate  the same plus spring weather, including the forecast year's

Runs locally on Apple silicon (MLX); nothing is uploaded. The first run downloads
about 1.3 GB of weights, which are licensed for NON-COMMERCIAL use only.
Run 07 and 08 first.

  uv run --no-project --python 3.12 --with "timesfm[mlx]==3.0.2" --with pandas \
    --with scipy --with scikit-learn python scripts/09_timesfm_forecast.py
"""
import importlib

import numpy as np
import pandas as pd

build = importlib.import_module("07_build_panel")
fc = importlib.import_module("08_tabpfn_forecast")

CHECKPOINT = "google/timesfm-3.0-pytorch"
REVISION = "297aa8f81ab7e152fa70c00de64e2da596d50572"  # pinned so results can be reproduced
SITE = fc.SITE
DECILES = [f"q{i / 10:.1f}" for i in range(1, 10)]
SHARED = {"q0.1": 0.1, "q0.5": 0.5, "q0.9": 0.9}  # quantiles every probabilistic method reports


def load_model():
    from timesfm3.mlx import TimesFM3Forecaster
    return TimesFM3Forecaster.from_pretrained(CHECKPOINT, revision=REVISION)


def load_series():
    """{(program, site): yearly y, indexed by year} for seasons that were surveyed well enough."""
    s = pd.read_csv("output/monarch_panel_series.csv")
    return {k: g.set_index("year")["y"].sort_index() for k, g in s.groupby(SITE)}


def load_weather():
    """{state: weather by year}. All of it is observable by 31 May."""
    w = build.spring_climate().dropna()
    return {k: g.set_index("year")[fc.CLIMATE] for k, g in w.groupby("state")}


def timesfm_forecast(model, test, series, weather=None):
    """Forecast each row of `test` (program, site, state, year) from earlier years only.
    `weather` is an optional list with one years x variables frame per row, or None."""
    contexts, covariates, steps = [], [], []
    for i, row in enumerate(test.itertuples()):
        past = series[(row.program, row.site)].loc[: row.year - 1]
        years = range(past.index[0], past.index[-1] + 1)
        # Years with too few visits are filled by straight lines between known years.
        contexts.append(past.reindex(years).interpolate().to_numpy(np.float32))
        # If the last known season is k years back, forecast k steps and keep the last.
        steps.append(row.year - past.index[-1])
        w = weather[i] if weather is not None else None
        covariates.append(None if w is None else
                          w.loc[past.index[0]: row.year].to_numpy(np.float32).T)
    steps, q = np.array(steps), np.empty((len(test), 9))
    for h in np.unique(steps):
        idx = np.flatnonzero(steps == h)
        for has_cov in (False, True):
            pick = [i for i in idx if (covariates[i] is not None) == has_cov]
            if not pick:
                continue
            out = model.predict_batch(
                [contexts[i] for i in pick], horizon=int(h), return_quantiles=True,
                past_future_covariates=[covariates[i] for i in pick] if has_cov else None)
            for i, o in zip(pick, out):
                q[i] = o.quantiles[-1]
    q = np.maximum(q, 0)  # log1p(index) cannot be negative
    assert np.isfinite(q).all()
    return pd.DataFrame(q, columns=DECILES, index=test.index)


def score(g):
    """RMSE uses the mean, MAE the median. TimesFM only reports deciles, so its
    mean is approximated by their average."""
    out = {"n": len(g), "rmse": np.sqrt(((g["y"] - g["mean"]) ** 2).mean()),
           "mae": (g["y"] - g["q0.5"].fillna(g["mean"])).abs().mean()}
    if g["q0.5"].notna().all():
        d = g["y"].to_numpy()[:, None] - g[list(SHARED)].to_numpy()
        t = np.array(list(SHARED.values()))
        out["pinball_10_50_90"] = np.maximum(t * d, (t - 1) * d).mean()
        out["cover80"] = g["y"].between(g["q0.1"], g["q0.9"]).mean()
    return pd.Series(out)


def main():
    panel = pd.read_csv("output/monarch_panel.csv")
    test = panel[panel["year"].isin(fc.TEST_YEARS)].reset_index(drop=True)
    model, series, weather = load_model(), load_series(), load_weather()

    rows = []
    for name, w in (("timesfm_history", None),
                    ("timesfm_climate", [weather.get(s) for s in test["state"]])):
        q = timesfm_forecast(model, test, series, w)
        rows.append(pd.concat([test[SITE + ["year", "y"]], q], axis=1)
                    .assign(method=name, mean=q.mean(axis=1)))
        print(f"{name}: {len(q)} forecasts", flush=True)
    pred = pd.concat(rows, ignore_index=True)

    both = pd.concat([pred, pd.read_csv("output/tabpfn_predictions_local_v2.csv")])
    assert (both.groupby("method").size() == len(test)).all()
    assert (both.groupby(SITE + ["year"])["y"].agg(np.ptp) < 1e-9).all()
    summary = pd.DataFrame({m: score(g) for m, g in both.groupby("method")}).T.sort_values("rmse")
    paired = pd.DataFrame(
        [fc.paired_by_year(both, "timesfm_history", b)
         for b in ("kf_pooled", "site_mean", "naive", "tabpfn_history")]
        + [fc.paired_by_year(both, "timesfm_climate", b)
           for b in ("timesfm_history", "kf_pooled", "tabpfn_climate")])

    pred.to_csv("output/timesfm_predictions.csv", index=False)
    summary.rename_axis("method").to_csv("output/timesfm_summary.csv")
    paired.to_csv("output/timesfm_paired.csv", index=False)
    print(f"\n== pooled over {fc.TEST_YEARS[0]}-{fc.TEST_YEARS[-1]} ==")
    print(summary.round(3).to_string())
    print("\n== MSE difference a - b (negative: a better), 95% CI resampling years ==")
    print(paired.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
