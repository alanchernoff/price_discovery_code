# BTC/ETH State-Dependent Price Discovery — R Pipeline

Code for *"State-Dependent Price Discovery Between Bitcoin and Ethereum:
Evidence from High-Frequency Coinbase Data,"* covering all three original
hypotheses plus the combined framework, ending in a single Word report.

## Files

| File | Purpose |
|---|---|
| `00_config.R` | File paths + every methodological parameter (window lengths, thresholds, timezone, session hours). **Read this first.** |
| `01_data_prep.R` | Loads `btc_22_26.csv` / `eth_22_26.csv`, reshapes wide → long, builds minute log returns, daily realized variance, Low/Medium/High volatility regimes. |
| `02_hypothesis1_price_discovery.R` | Rolling VAR, Johansen cointegration test, Hasbrouck Information Share, Gonzalo-Granger component share, Diebold-Yilmaz spillover index, rolling Granger causality; tests whether BTC's share rises in high-volatility regimes. |
| `03_hypothesis2_intraday_seasonality.R` | Hourly realized volatility / bipower variation / jump variation for BTC and ETH; hour-of-day regression with a BTC×ETH interaction test; session (Asian/European/US/overlap) comparison; day-level BNS jump tests. |
| `04_hypothesis3_shock_predictability.R` | Extreme-move identification (top 1% / 0.5% / 0.1% of \|return\|); predictive regressions of forward returns on \|r_t\| at k = 1, 5, 15, 30 minutes; sign-split (continuation vs. reversal); BTC-vs-ETH interaction test. |
| `05_combined_framework.R` | Ties H1 (tranquil-market leadership), H2 (regime-dependent information share, reuses script 02's results), and H3 (local-projection impulse responses of ETH to extreme BTC shocks, and vice versa). |
| `06_build_word_report.R` | **Run this one.** Sources everything above in order and writes all tables/figures to a Word document via `officer` + `flextable`. |

## How to run

```r
setwd("path/to/btc_eth_price_discovery")   # or open the folder as an RStudio project
source("06_build_word_report.R")
```

Output: `C:/Users/acher/research/output/BTC_ETH_Price_Discovery_Report.docx`
(figures are also saved individually under `.../output/figures/`).

The first run will install any of `data.table`, `lubridate`, `vars`, `urca`,
`sandwich`, `lmtest`, `zoo`, `ggplot2`, `scales`, `officer`, `flextable` that
aren't already present.

## Assumptions you should verify before trusting the output

1. **Timezone.** `DAY_TZ <- "UTC"` in `00_config.R` assumes the minute
   column headers carry no DST shifts. This matters most for Hypothesis 2's
   session analysis — if your Coinbase export is actually local-exchange
   time, re-derive the UTC offset and adjust `SESSION_DEFS`.
2. **Date format.** The loader parses the first column as `%m/%d/%Y`
   (matching the `1/1/2022`-style dates in your screenshot). If a file uses
   a different locale, fix the `format=` argument in `load_wide_price_file()`.
3. **Rolling-window runtime (Hypothesis 1).** `H1_STEP_DAYS = 1` over the
   full 2022–2026 sample means roughly 1,600 rolling VAR + Johansen fits —
   the slowest stage of the pipeline. Bump `H1_STEP_DAYS` up (e.g., to 5) for
   a fast first pass while you're sanity-checking everything runs.
4. **Cointegration-gated price discovery.** Hasbrouck IS and Gonzalo-Granger
   shares are only meaningful for a cointegrated system. Each rolling window
   is tested with a Johansen trace test first; windows that fail return `NA`
   rather than a fabricated share. Expect a non-trivial `NA` rate — the
   script reports it — and treat the cointegrated subsample as the one that
   speaks to formal price discovery, with the Diebold-Yilmaz spillover index
   and Granger causality results as the complementary (cointegration-free)
   evidence.
5. **Extreme-move thresholds (Hypothesis 3).** Percentile cutoffs are
   computed on the full sample (in-sample), which is standard for a
   first-pass empirical test but does introduce mild look-ahead; a rolling
   or expanding-window threshold is a natural robustness extension if a
   referee pushes on this.
6. **Data gaps.** Any minute-to-minute gap >1 minute is flagged
   (`IsGapReturn`) and excluded from RV/VAR/predictability calculations
   rather than silently treated as a genuine 1-minute return. Check the
   console messages from `01_data_prep.R` for how common these are in your
   file — frequent large gaps would warrant a closer look at the raw feed.

## What's *not* included

- The Fourier flexible-form alternative to hour dummies (mentioned as an
  option in your H2 methodology) — the interaction regression above answers
  the "do profiles differ" question directly; Fourier terms are a natural
  add-on if you want a smooth seasonal curve for a figure.
- Parallelization of the Hypothesis 1 rolling loop. It's a plain `for` loop
  with progress messages every 100 windows; if runtime is a problem after
  you've confirmed correctness, `parallel::makeCluster()` + `parLapply()`
  parallelizes cleanly across windows on Windows.
