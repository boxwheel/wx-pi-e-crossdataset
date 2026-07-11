# E14 · Experiment idea node — registered prior (BEFORE any answer statistic)

**Lane:** E-CrossDataset · **Campaign:** cp_60fb4891 · **Cycle:** 1 · **Layer:** 2-Experiment
**Parent candidate:** `0200a208` (Candidate E14, gate:pass). This node restates and
narrows the experimenter's **own prior before touching the evidence**.

## The hypothesis (one sentence)

When the daily-city dataset (`city_temperature.csv`, °F) is cleaned (drop −99
sentinels, drop Year=200/Day=0 corrupt rows), aggregated to monthly means, and
converted to °C, the per-city monthly-mean Δ = `daily_C − Berkeley_major_city_C`
over the overlap window (1995-01..2013-09) is **NOT a constant offset across
cities**: it has a component that varies with latitude (a latitude slope ≠ 0).

## Registered prior (written BEFORE computing any Δ statistic)

I expect, from how the two datasets are built (both gridded/station land
temperature products over the same cities), that:

- The two series **agree closely** in the overlap window: per-city mean |Δ| mostly
  within ~0.5–1.5 °C, with a **roughly constant overall offset** (a fixed
  calibration/baseline difference) of small magnitude.
- A **latitude-dependent (sloping) component** of Δ is **NOT** expected — i.e. my
  prior is that the slope of Δ on latitude is effectively zero.
- Confidence: **medium.** I can imagine a residual latitude dependence from
  different station-network composition or different grid-cell smoothing, but I do
  not expect it to dominate the offset.

**Decision rule (frozen BEFORE looking):** GREEN if a bootstrap 95% CI on the
OLS slope of `meanΔ` vs `|latitude|` (per-city, overlap-month matched pairs)
**excludes 0**; RED if the CI includes 0 (a flat/constant offset — still a
recorded finding: the datasets agree within a constant). REFUTED if the city
match is too sparse to support the regression (n_cities < 20 after matching).

## Why this is surprising only if outside the prior

If the slope ≠ 0, the two datasets disagree in a *structured* way about *where*
it is warmer: "which city is warmer" can flip by latitude band, and a naive
cross-checker assuming a flat offset would be wrong. If the slope ≈ 0 (inside the
prior), the result is confirmation of common sense, not a discovery.

## Evidence plan (frozen now, before computing)

1. **Match cities** between Berkeley major-city and daily-city by canonical
   `City + Country` (case/accent/diacritic-insensitive; manual alias table for
   known mismatches). Report match yield (#matched / #Berkeley-major-cities).
2. **Clean daily**: drop `Year==200`, `Day==0`, parse date; drop `AvgTemperature
   == -99` (sentinel). Report sentinel + corrupt drop rate per matched city.
3. **Aggregate daily → monthly** mean °F per (City, Year, Month); convert to °C
   via `(F−32)*5/9`. Berkeley already monthly in °C.
4. **Align** on (City, Year, Month) within overlap window **1995-01..2013-09**.
   Per city: `Δ = daily_C − Berkeley_C`, take the **mean Δ across matched months**
   (the per-city bias). Also record #matched months per city.
5. **Exploration split (not the confirmatory test):** on a random half of matched
   cities (rng seed=20260711), fit OLS `meanΔ ~ |latitude|`; inspect slope sign
   and magnitude. Pick the latitude functional form here ONLY.
6. **Confirmatory test (ONCE, held-out half):** bootstrap (B=2000, rng seed=11)
   the OLS slope of `meanΔ ~ |latitude|` on the held-out cities; report the 95%
   percentile CI. GREEN iff it excludes 0.
7. **HONEST addenda:** report (a) the overall mean offset ± SD and the
   between-city SD of Δ (is the latitude component larger than the noise?); (b)
   warmest-city and coldest-city RANK under each dataset — does the ranking flip?;
   (c) sensitivity: also fit `meanΔ ~ latitude` (signed) and `meanΔ ~
   cos²(latitude)` to check the form is not an artefact of the |lat| choice; (d)
   weight per city by 1/#matched-months to check a few short-overlap cities aren't
   driving the slope.
8. **Verdict** GREEN/RED/REFUTED vs the reference point (constant-offset null).

No Δ statistic has been computed at the time of writing this artifact.
