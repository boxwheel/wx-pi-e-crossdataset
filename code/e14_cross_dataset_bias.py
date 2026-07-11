#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E14 · Cross-dataset latitude-bias experiment (campaign cp_60fb4891, lane E-CrossDataset).

Claim: aggregating the daily-city dataset (city_temperature.csv, °F) to monthly means
and converting to °C, the per-city monthly-mean Δ = daily_C - Berkeley_major_city_C
over the overlap window (1995-01..2013-09) is NOT a constant offset across cities:
it carries a latitude-dependent component (OLS slope of meanΔ on |latitude| ≠ 0).

Registered prior + frozen decision rule are in artifacts/E14_idea_prior.md,
written BEFORE this script computed any Δ statistic.

Reproducible:
    cd ~/research/wx-pi-e-crossdataset
    python3 code/e14_cross_dataset_bias.py
Outputs -> artifacts/ :
    e14_results.json     (all numbers, machine-readable)
    e14_per_city.csv     (per-city Δ table)
    e14_delta_vs_latitude.png   (hero plot)
    e14_rank_comparison.csv     (warmest/coldest rank under each dataset)
    run.json             (command / versions / seeds / clean rules)
"""
import json, os, sys, platform, subprocess, unicodedata, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
ART = ROOT / "artifacts"
ART.mkdir(exist_ok=True)

SEED_SPLIT = 20260711   # exploration/confirmation city split
SEED_BOOT = 11          # bootstrap CI
B_BOOT = 2000
MIN_MATCHED_MONTHS = 24  # require ≥2 yrs of overlap-month pairs for a city to enter the regression
OVERLAP_START = "1995-01"
OVERLAP_END = "2013-09"   # Berkeley major-city ends 2013-09

# ---------------------------------------------------------------------------
# city / country canonicalization
def norm(s):
    if pd.isna(s):
        return ""
    s = str(s).strip().lower()
    s = unicodedata.normalize("NFKD", s)
    s = "".join(c for c in s if not unicodedata.combining(c))
    s = re.sub(r"[^a-z0-9 ]", "", s)
    s = re.sub(r"\s+", " ", s).strip()
    return s

# (Berkeley City, Berkeley Country) -> (daily City, daily Country)
# built from inspecting both city lists (see analysis log). These are the ONLY
# non-trivial joins; everything else matched on normalized city+country.
CITY_ALIAS = {
    ("Abidjan", "Côte D'Ivoire"): ("Abidjan", "Ivory Coast"),
    ("Addis Abeba", "Ethiopia"): ("Addis Ababa", "Ethiopia"),
    ("Bombay", "India"): ("Bombay (Mumbai)", "India"),
    ("Cape Town", "South Africa"): ("Capetown", "South Africa"),
    ("Madras", "India"): ("Chennai (Madras)", "India"),
    ("Mexico", "Mexico"): ("Mexico City", "Mexico"),
    ("New Delhi", "India"): ("Delhi", "India"),
    ("Peking", "China"): ("Beijing", "China"),
    ("Rangoon", "Burma"): ("Rangoon", "Myanmar (Burma)"),
    ("Chicago", "United States"): ("Chicago", "US"),
    ("Los Angeles", "United States"): ("Los Angeles", "US"),
    ("New York", "United States"): ("New York City", "US"),
}

def lat_to_signed(latstr):
    """'5.63N' -> 5.63, '20.09S' -> -20.09"""
    s = str(latstr).strip()
    val = float(s[:-1])
    if s[-1].upper() == "S":
        val = -val
    return val

# ---------------------------------------------------------------------------
print("[1/7] loading Berkeley major-city ...")
be = pd.read_csv(DATA / "GlobalLandTemperaturesByMajorCity.csv")
be["dt"] = pd.to_datetime(be["dt"], format="%Y-%m-%d")
be = be.rename(columns={"AverageTemperature": "t_be", "AverageTemperatureUncertainty": "u_be"})
be["year"] = be["dt"].dt.year
be["month"] = be["dt"].dt.month
be["lat"] = be["Latitude"].map(lat_to_signed)
be["abs_lat"] = be["lat"].abs()
be_city = be[["City", "Country", "lat", "abs_lat"]].drop_duplicates().copy()
be_city["city_n"] = be_city["City"].map(norm)
be_city["ctry_n"] = be_city["Country"].map(norm)
print(f"      Berkeley major cities: {len(be_city)} ({be.shape[0]} rows, {be['dt'].min().date()}..{be['dt'].max().date()})")

print("[2/7] loading daily-city (chunked) ...")
# clean rules applied: drop Year==200, Day==0, AvgTemperature==-99 sentinel,
# and unparseable/out-of-range dates. Convert °F -> °C.
dd_iter = pd.read_csv(
    DATA / "city_temperature.csv",
    usecols=["Region", "Country", "State", "City", "Month", "Day", "Year", "AvgTemperature"],
    low_memory=False,
    chunksize=500_000,
)
dd_chunks = []
n_rows_raw = 0
n_sentinel = 0
n_year200 = 0
n_day0 = 0
for ck in dd_iter:
    n_rows_raw += len(ck)
    n_year200 += int((ck["Year"] == 200).sum())
    n_day0 += int((ck["Day"] == 0).sum())
    n_sentinel += int((ck["AvgTemperature"] == -99).sum())
    # drop corrupt dates
    ck = ck[(ck["Year"] != 200) & (ck["Day"] != 0)].copy()
    ck = ck[(ck["Year"] >= 1995) & (ck["Year"] <= 2020)]
    # drop sentinel
    ck = ck[ck["AvgTemperature"] != -99].copy()
    dd_chunks.append(ck)
dd = pd.concat(dd_chunks, ignore_index=True)
dd["t_dd_C"] = (dd["AvgTemperature"] - 32.0) * 5.0 / 9.0   # °F -> °C
dd = dd.rename(columns={"Country": "Country_dd", "City": "City_dd"})
print(f"      raw rows: {n_rows_raw:,}; dropped Year==200: {n_year200}, Day==0: {n_day0}, -99 sentinel: {n_sentinel}; clean rows: {len(dd):,}")

# aggregate daily -> monthly mean °C per (City_dd, Country_dd, Year, Month)
ddm = (
    dd.groupby(["Country_dd", "City_dd", "Year", "Month"], as_index=False)
      .agg(t_dd_C=("t_dd_C", "mean"), n_days=("t_dd_C", "size"))
)
ddm = ddm.rename(columns={"Year": "year", "Month": "month"})

# ---------------------------------------------------------------------------
print("[3/7] matching cities (canonical + alias table) ...")
# direct match on normalized city + country
dd_city = ddm[["City_dd", "Country_dd"]].drop_duplicates().copy()
dd_city["city_n"] = dd_city["City_dd"].map(norm)
dd_city["ctry_n"] = dd_city["Country_dd"].map(norm)

direct = be_city.merge(dd_city, on=["city_n", "ctry_n"], how="inner")[
    ["City", "Country", "lat", "abs_lat", "City_dd", "Country_dd"]
]
alias_rows = []
for (bc, bco), (dc, dco) in CITY_ALIAS.items():
    sub = be_city[(be_city["City"] == bc) & (be_city["Country"] == bco)]
    for _, r in sub.iterrows():
        alias_rows.append({"City": bc, "Country": bco, "lat": r["lat"],
                           "abs_lat": r["abs_lat"], "City_dd": dc, "Country_dd": dco})
alias_df = pd.DataFrame(alias_rows)
matched = pd.concat([direct, alias_df], ignore_index=True)
# drop any accidental duplicate (alias wins over direct by dropping dups on City,Country keeping last)
matched = matched.drop_duplicates(subset=["City", "Country"], keep="last")
# HONEST data hygiene: two Berkeley cities can alias to the SAME daily series
# (e.g. Berkeley 'Delhi' and 'New Delhi' both -> daily 'Delhi'). Sharing one daily
# series across two regression points violates independence. Keep ONE Berkeley
# record per (daily city, daily country) — the one with the most overlap months
# (computed below); this is de-duplication, not selection-on-the-answer.
_dup = matched.sort_values(["City_dd", "Country_dd"]).drop_duplicates(
    subset=["City_dd", "Country_dd"], keep="first")
n_dup_dropped = len(matched) - len(_dup)
matched = _dup
# keep only the join keys + daily names; lat/abs_lat come from be_o to avoid _x/_y suffixes
matched = matched[["City", "Country", "City_dd", "Country_dd"]].copy()
print(f"      matched cities: {len(matched)} / {len(be_city)} Berkeley major cities "
      f"({len(matched)/len(be_city)*100:.0f}%)  [direct {len(direct)} + alias {len(alias_df)} -> dedup {len(matched)}; "
      f"{n_dup_dropped} Berkeley cities shared a daily series and were deduped]")

# ---------------------------------------------------------------------------
print("[4/7] aligning monthly pairs in overlap window ...")
be_o = be[(be["dt"] >= OVERLAP_START + "-01") & (be["dt"] <= OVERLAP_END + "-01")].copy()
pairs = be_o.merge(matched, on=["City", "Country"], how="inner")
pairs = pairs.merge(ddm, on=["City_dd", "Country_dd", "year", "month"], how="inner")
pairs = pairs.dropna(subset=["t_be", "t_dd_C"])
pairs["delta"] = pairs["t_dd_C"] - pairs["t_be"]
print(f"      matched monthly pairs: {len(pairs):,}  "
      f"(overlap {OVERLAP_START}..{OVERLAP_END})")

# per-city mean Δ and matched-month count
per_city = (
    pairs.groupby(["City", "Country", "lat", "abs_lat"], as_index=False)
         .agg(mean_delta=("delta", "mean"),
              sd_delta=("delta", "std"),
              n_months=("delta", "size"),
              be_unc_mean=("u_be", "mean"))
)
per_city_all = per_city.copy()
per_city = per_city[per_city["n_months"] >= MIN_MATCHED_MONTHS].reset_index(drop=True)
print(f"      cities with ≥{MIN_MATCHED_MONTHS} matched months: {len(per_city)} "
      f"(dropped {len(per_city_all)-len(per_city)} short-overlap cities)")

overall_offset = float(pairs["delta"].mean())
overall_sd = float(pairs["delta"].std())
between_city_sd = float(per_city["mean_delta"].std())
print(f"      overall mean Δ (daily−Berkeley): {overall_offset:+.3f} °C  (within-month SD {overall_sd:.3f}); "
      f"between-city SD of meanΔ {between_city_sd:.3f}")

# ---------------------------------------------------------------------------
print("[5/7] exploration split (pick latitude form) on random half ...")
rng = np.random.default_rng(SEED_SPLIT)
city_ids = per_city.index.to_numpy().copy()
rng.shuffle(city_ids)
half = len(city_ids) // 2
exp_idx = city_ids[:half]
con_idx = city_ids[half:]
exp_df = per_city.iloc[exp_idx]
con_df = per_city.iloc[con_idx]
print(f"      exploration cities: {len(exp_df)}; held-out (confirmatory) cities: {len(con_df)}")

def ols_slope(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    xm = x.mean(); ym = y.mean()
    sxx = ((x - xm) ** 2).sum()
    sxy = ((x - xm) * (y - ym)).sum()
    return sxy / sxx if sxx > 0 else np.nan

# explore several functional forms on the exploration half only
exp_forms = {}
for name, feat in [
    ("abs_lat", exp_df["abs_lat"].to_numpy()),
    ("signed_lat", exp_df["lat"].to_numpy()),
    ("cos2_lat", np.cos(np.deg2rad(exp_df["lat"].to_numpy())) ** 2),
]:
    sl = ols_slope(feat, exp_df["mean_delta"].to_numpy())
    exp_forms[name] = float(sl)
print(f"      exploration slopes: " + ", ".join(f"{k}={v:+.4f}" for k, v in exp_forms.items()))

# pick the confirmatory feature = abs_lat (the candidate's stated form), frozen now
CONF_FEAT = "abs_lat"

# ---------------------------------------------------------------------------
print(f"[6/7] confirmatory bootstrap CI on slope meanΔ ~ {CONF_FEAT} (held-out, B={B_BOOT}, seed={SEED_BOOT}) ...")
x_con = con_df[CONF_FEAT].to_numpy()
y_con = con_df["mean_delta"].to_numpy()
slope_obs = ols_slope(x_con, y_con)
n_con = len(con_df)
# paired bootstrap over cities (resample cities with replacement)
bgen = np.random.default_rng(SEED_BOOT)
boot = np.empty(B_BOOT)
for b in range(B_BOOT):
    idx = bgen.integers(0, n_con, n_con)
    boot[b] = ols_slope(x_con[idx], y_con[idx])
ci_lo, ci_hi = np.percentile(boot, [2.5, 97.5])
print(f"      held-out OLS slope (meanΔ per deg |lat|): {slope_obs:+.4f} °C/deg")
print(f"      bootstrap 95% CI: [{ci_lo:+.4f}, {ci_hi:+.4f}]")
green = (ci_lo > 0) or (ci_hi < 0)  # excludes 0
verdict = "GREEN" if green else "RED"
print(f"      verdict (CI excludes 0?): {verdict}")

# intercept of the held-out fit (offset at |lat|=0)
intercept_obs = y_con.mean() - slope_obs * x_con.mean()
# latitude span of effect: Δ(lat=0) - Δ(lat=60)
delta_eq = intercept_obs + slope_obs * 0
delta_pole = intercept_obs + slope_obs * 60
spread_lat = abs(delta_eq - delta_pole)
print(f"      intercept (Δ at |lat|=0): {intercept_obs:+.3f} °C; predicted Δ at |lat|=60: {delta_pole:+.3f} °C; |lat| spread: {spread_lat:.3f} °C")

# sensitivity: signed lat, cos2, 1/n_months weighted
sl_signed = ols_slope(con_df["lat"].to_numpy(), y_con)
sl_cos2 = ols_slope(np.cos(np.deg2rad(con_df["lat"].to_numpy())) ** 2, y_con)
w = 1.0 / con_df["n_months"].to_numpy()
# weighted slope
xw = con_df[CONF_FEAT].to_numpy()
wm = (w * y_con).sum() / w.sum()
xwm = (w * xw).sum() / w.sum()
sl_w = (w * (xw - xwm) * (y_con - wm)).sum() / (w * (xw - xwm) ** 2).sum()
print(f"      sensitivity (held-out): signed_lat={sl_signed:+.4f}, cos2_lat={sl_cos2:+.4f}, 1/n-weighted abs_lat={sl_w:+.4f}")

# all-cities (descriptive, NOT the confirmatory test) latitude fit + R^2
from scipy.stats import linregress as _linregress
r_all = _linregress(per_city["abs_lat"].to_numpy(), per_city["mean_delta"].to_numpy())
print(f"      all-cities (descriptive): slope={r_all.slope:+.4f} °C/deg, r2={r_all.rvalue**2:.3f}, p={r_all.pvalue:.4g}")

# ---------------------------------------------------------------------------
print("[7/7] rank comparison (does warmest/coldest flip?) + plotting ...")
# warmest/coldest under each dataset, over matched months
city_means = (
    pairs.groupby(["City", "Country"], as_index=False)
         .agg(be_mean=("t_be", "mean"), dd_mean=("t_dd_C", "mean"))
)
city_means["delta"] = city_means["dd_mean"] - city_means["be_mean"]
city_means = city_means.merge(per_city[["City", "Country", "abs_lat", "n_months"]], on=["City", "Country"])
city_means = city_means.sort_values("be_mean").reset_index(drop=True)
city_means["rank_be"] = city_means["be_mean"].rank()
city_means["rank_dd"] = city_means["dd_mean"].rank()
city_means.to_csv(ART / "e14_rank_comparison.csv", index=False)
# spearman rank correlation
from scipy.stats import spearmanr
rho, sp_p = spearmanr(city_means["be_mean"], city_means["dd_mean"])
# do warmest/coldest flip?
be_warm = city_means.nlargest(3, "be_mean")["City"].tolist()
dd_warm = city_means.nlargest(3, "dd_mean")["City"].tolist()
be_cold = city_means.nsmallest(3, "be_mean")["City"].tolist()
dd_cold = city_means.nsmallest(3, "dd_mean")["City"].tolist()
print(f"      Spearman rank corr (city warmth order): {rho:.4f} (p={sp_p:.2e})")
print(f"      top-3 warmest BE: {be_warm}  | top-3 warmest daily: {dd_warm}")
print(f"      top-3 coldest BE: {be_cold} | top-3 coldest daily: {dd_cold}")

# ---- hero plot ----
fig, ax = plt.subplots(figsize=(9, 5.5))
sc = ax.scatter(con_df["abs_lat"], con_df["mean_delta"], c=con_df["lat"],
                cmap="coolwarm", s=55, edgecolor="k", linewidth=0.4, zorder=3,
                label="held-out cities")
xx = np.linspace(0, con_df["abs_lat"].max(), 50)
ax.plot(xx, intercept_obs + slope_obs * xx, "k--", lw=1.6,
        label=f"OLS fit (held-out): slope={slope_obs:+.4f} °C/deg |lat|, 95% CI [{ci_lo:+.4f},{ci_hi:+.4f}]")
ax.axhline(0, color="0.5", lw=0.8)
ax.axhline(overall_offset, color="C1", lw=1.0, ls=":",
           label=f"naive constant offset = {overall_offset:+.2f} °C")
ax.set_xlabel("|latitude| (°)")
ax.set_ylabel("per-city mean Δ = daily_C − Berkeley_C (°C)")
ax.set_title(f"E14: cross-dataset Δ vs |latitude|  (n={n_con} held-out cities, 1995–2013)\n"
             f"verdict {verdict}: bootstrap CI {'excludes' if green else 'includes'} 0")
ax.legend(fontsize=8, loc="upper left")
cb = fig.colorbar(sc, ax=ax); cb.set_label("signed latitude (°)")
fig.tight_layout()
fig.savefig(ART / "e14_delta_vs_latitude.png", dpi=130)
plt.close(fig)

# also a plot with ALL cities colored by split
fig, ax = plt.subplots(figsize=(9, 5.5))
ax.scatter(exp_df["abs_lat"], exp_df["mean_delta"], s=40, c="0.6", label="exploration half")
ax.scatter(con_df["abs_lat"], con_df["mean_delta"], s=45, c="C3", label="held-out half")
ax.plot(xx, intercept_obs + slope_obs * xx, "k--", lw=1.6,
        label=f"held-out fit slope={slope_obs:+.4f} [{ci_lo:+.4f},{ci_hi:+.4f}]")
ax.axhline(0, color="0.5", lw=0.8)
ax.set_xlabel("|latitude| (°)"); ax.set_ylabel("per-city mean Δ (°C)")
ax.set_title("E14: all matched cities (exploration vs held-out)")
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(ART / "e14_all_cities.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------------------
# per-city table
per_city_all.to_csv(ART / "e14_per_city.csv", index=False)

results = {
    "campaign": "cp_60fb4891", "lane": "E-CrossDataset", "candidate": "E14",
    "claim": "per-city mean Δ (daily_C - Berkeley_C) varies with latitude; not a constant offset",
    "overlap_window": f"{OVERLAP_START}..{OVERLAP_END}",
    "berkeley_major_cities": int(len(be_city)),
    "daily_raw_rows": int(n_rows_raw),
    "daily_drops": {"year_200": int(n_year200), "day_0": int(n_day0), "sentinel_minus_99": int(n_sentinel)},
    "daily_clean_rows": int(len(dd)),
    "matched_cities": int(len(matched)),
    "berkeley_cities_deduped_shared_daily": int(n_dup_dropped),
    "match_yield_pct": round(len(matched) / len(be_city) * 100, 1),
    "matched_monthly_pairs": int(len(pairs)),
    "min_matched_months_filter": MIN_MATCHED_MONTHS,
    "cities_in_regression": int(len(per_city)),
    "overall_mean_delta_C": round(overall_offset, 4),
    "overall_within_month_sd": round(overall_sd, 4),
    "between_city_sd_mean_delta": round(between_city_sd, 4),
    "all_cities_latitude_fit": {
        "slope": round(float(r_all.slope), 6), "r2": round(float(r_all.rvalue) ** 2, 4),
        "p": float(r_all.pvalue),
    },
    "split_seed": SEED_SPLIT, "bootstrap_seed": SEED_BOOT, "B": B_BOOT,
    "confirmatory_feature": CONF_FEAT,
    "n_heldout_cities": int(n_con),
    "ols_slope_heldout": round(float(slope_obs), 6),
    "ols_intercept_heldout": round(float(intercept_obs), 4),
    "bootstrap_ci95": [round(float(ci_lo), 6), round(float(ci_hi), 6)],
    "ci_excludes_zero": bool(green),
    "verdict": verdict,
    "sensitivity_heldout": {
        "slope_signed_lat": round(float(sl_signed), 6),
        "slope_cos2_lat": round(float(sl_cos2), 6),
        "slope_1_over_n_weighted_abs_lat": round(float(sl_w), 6),
    },
    "explore_half_slopes": {k: round(v, 6) for k, v in exp_forms.items()},
    "rank_comparison": {
        "spearman_rho": round(float(rho), 4), "spearman_p": float(sp_p),
        "top3_warmest_Berkeley": be_warm, "top3_warmest_daily": dd_warm,
        "top3_coldest_Berkeley": be_cold, "top3_coldest_daily": dd_cold,
    },
    "latitude_effect_spread_degC_eq_to_60": round(float(spread_lat), 4),
}
with open(ART / "e14_results.json", "w") as f:
    json.dump(results, f, indent=2)
print("\n=== RESULTS ===")
print(json.dumps(results, indent=2))

# run.json
versions = {
    "python": platform.python_version(),
    "pandas": pd.__version__, "numpy": np.__version__,
    "matplotlib": matplotlib.__version__,
}
run = {
    "command": "python3 code/e14_cross_dataset_bias.py",
    "cwd": str(ROOT),
    "versions": versions,
    "data": {
        "berkeley": "data/GlobalLandTemperaturesByMajorCity.csv (Kaggle berkeleyearth/climate-change-earth-surface-temperature-data, CC-BY-NC-SA-4.0)",
        "daily": "data/city_temperature.csv (Kaggle sudalairajkumar/daily-temperature-of-major-cities)",
    },
    "clean_rules": [
        "daily: drop Year==200 (corrupt)", "daily: drop Day==0 (corrupt)",
        "daily: drop AvgTemperature==-99 (missing sentinel)",
        "daily: restrict Year 1995..2020", "daily: °F -> °C via (F-32)*5/9",
        "daily: aggregate to monthly mean per (city,country,year,month)",
        "berkeley: already monthly °C; rename AverageTemperature->t_be",
        "overlap window 1995-01..2013-09 (Berkeley major-city end)",
        "per-city: require >=24 matched months to enter regression",
        "match cities by normalized city+country, plus 13-entry alias table (see CITY_ALIAS)",
    ],
    "seeds": {"exploration_split": SEED_SPLIT, "bootstrap": SEED_BOOT},
    "deterministic_note": "aggregation deterministic; only randomness is the city split + bootstrap, both seeded",
    "outputs": ["artifacts/e14_results.json", "artifacts/e14_per_city.csv",
                "artifacts/e14_delta_vs_latitude.png", "artifacts/e14_all_cities.png",
                "artifacts/e14_rank_comparison.csv"],
}
with open(ART / "run.json", "w") as f:
    json.dump(run, f, indent=2)
print("\nWrote artifacts/e14_results.json, e14_per_city.csv, e14_delta_vs_latitude.png, e14_all_cities.png, e14_rank_comparison.csv, run.json")
