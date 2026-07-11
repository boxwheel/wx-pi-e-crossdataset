# E14 · Investigation result — cross-dataset Δ vs latitude (1995–2013)

**Campaign:** cp_60fb4891 · **Lane:** E-CrossDataset · **Candidate:** E14
**Verdict: RED** on the candidate's latitude-slope claim (frozen rule: GREEN only if
held-out bootstrap 95% CI on the OLS slope of `meanΔ ~ |latitude|` excludes 0).
**But the companion "not a constant offset" half of the claim is TRUE** — and that
is the genuinely surprising part.

## Headline numbers (reproducible from `artifacts/e14_results.json`)

| quantity | value |
|---|---|
| Berkeley major cities | 100 |
| Matched cities (normalized name + country + 13-entry alias table) | **50** (1 deduped: Berkeley "Delhi" & "New Delhi" share daily "Delhi") |
| Match yield | 50% of Berkeley major cities |
| Matched monthly pairs, overlap 1995-01..2013-09 | **10,923** |
| Clean rules applied | drop Year==200 (89), Day==0 (8), −99 sentinel (79,672); °F→°C; aggregate daily→monthly |
| Overall mean Δ = daily_C − Berkeley_C | **+0.367 °C** (daily warmer) |
| Within-month SD of Δ | 2.086 °C |
| **Between-city SD of meanΔ** | **1.882 °C** |
| Held-out cities (confirmatory) | 25 (split seed 20260711) |
| **Held-out OLS slope, meanΔ per deg \|lat\|** | **+0.0483 °C/deg** |
| **Bootstrap 95% CI (B=2000, seed=11)** | **[−0.0068, +0.1282]** → **includes 0 → RED** |
| All-cities descriptive fit (NOT confirmatory) | slope +0.0333, r² = **0.068**, p = 0.068 |
| Sensitivity (held-out): signed lat / cos²lat / 1/n-weighted | +0.0131 / −3.246 / +0.0479 (same sign, none sig.) |
| Warmth-rank Spearman ρ (Berkeley vs daily) | **0.958** (p ≈ 1.2e-27) — ranking preserved |
| Top-3 warmest (BE / daily) | Madras,Bangkok,Rangoon / Bangkok,Jakarta,Madras |
| Top-3 coldest (BE / daily) | Moscow,Montreal,Toronto / Moscow,Montreal,Shenyang |

## What the evidence shows (prior vs observed)

**Registered prior (written before computing):** agree within ~0.5–1.5 °C with a
**roughly constant** overall offset and **no** latitude-sloping component. Confidence: medium.

- **Overall offset +0.37 °C** → INSIDE the prior (small constant offset). Confirms prior.
- **Between-city SD of meanΔ = 1.88 °C** (≈5× the overall offset; city extremes from
  **−7.33 °C** (Bogotá) to **+6.07 °C** (Chengdu)) → **OUTSIDE the prior**. The prior
  expected a "roughly constant offset"; the data show the bias is emphatically *not*
  constant across cities. This is the SURPRISING part.
- **Latitude slope +0.048 °C/deg, CI includes 0** (all-cities r²≈7%, p=0.07) →
  INSIDE the prior (no significant latitude slope). The candidate's specific mechanism
  (latitude-structured bias) is **NOT supported** — latitude explains only ~7% of the
  between-city variation in Δ, and that is non-significant on the held-out test.

## Interpretation

1. **The candidate's latitude-slope hypothesis is refuted at the frozen 95% threshold.**
   The held-out bootstrap CI straddles 0; all sensitivity forms (signed latitude,
   cos²latitude, 1/n-weighted) are weak and non-significant; the all-cities fit explains
   only ~7% of between-city variance (p=0.07).
2. **But the two datasets do NOT agree by a constant offset** — the per-city bias
   varies with a between-city SD (1.88 °C) far larger than the mean offset (0.37 °C),
   with city-specific discrepancies as large as ±7 °C (Bogotá −7.3, Chengdu +6.1,
   Melbourne +4.2, Sydney −3.3). This is a real cross-dataset consistency problem
   driven by station-composition / city-definition differences, not by latitude.
3. **Warmth ranking is preserved.** Despite the city-specific magnitude offsets, the
   two datasets agree on which cities are warmer (Spearman ρ=0.96, p≈10⁻²⁷); the
   top-3 warmest and coldest lists are nearly identical. "Which city is warmer" does
   NOT flip — so a reader using either dataset for *relative* warmth is fine; a reader
   pooling the two for *absolute* magnitudes is not.

## HONEST caveats (the analyses that weaken the headline)

- **Match yield is 50%.** Only 50 of 100 Berkeley major cities appear in the daily
  dataset; the unmatched half (Aleppo, Baghdad, Alexandria, Berlin, Changchun,
  Santiago, …) is excluded. The 50 matched cities skew toward well-instrumented
  NH/subtropical metros, so the between-city SD estimate is for this subset only.
- **Latitude and the city sample are confounded by coverage.** The matched cities
  cluster at |lat| 5–55° with sparse deep-tropics and polar coverage; a latitude
  slope is hard to detect against a city-specific noise of SD 1.88 °C with n=25–50.
  The CI includes 0 partly because of this low power — so RED means "not established,"
  not "definitively zero."
- **A few extreme cities dominate the between-city SD** (Bogotá, Chengdu, Melbourne).
  These are likely station-composition artefacts (e.g. high-altitude Bogotá; Berkeley
  gridded cell vs daily airport station) rather than a latitude signal.
- **No selection-on-the answer.** The latitude functional form was *chosen* on the
  exploration half only; the confirmatory test ran ONCE on the held-out half with the
  frozen rule. The all-cities fit is reported as descriptive only, not as the verdict.
- **Uncertainty.** Berkeley Earth's own 95% CI half-width (mean ≈0.3–0.4 °C over this
  window) is small relative to the 1.88 °C between-city SD, so the cross-dataset
  discrepancies are real measurement-system differences, not Berkeley-internal noise.

## Reproducibility
`python3 code/e14_cross_dataset_bias.py` → `artifacts/e14_results.json`,
`e14_per_city.csv`, `e14_delta_vs_latitude.png`, `e14_all_cities.png`,
`e14_rank_comparison.csv`, `run.json`. Python 3.12.3, pandas 3.0.3, numpy 2.5.1,
matplotlib 3.11.0, scipy 1.18.0. Seeds: split=20260711, bootstrap=11. Deterministic
aggregation. Repo: https://github.com/boxwheel/wx-pi-e-crossdataset
