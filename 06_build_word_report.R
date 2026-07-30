# =============================================================================
# 06_build_word_report.R
#
# Runs the full pipeline end to end and writes every table and figure to a
# single Word document via `officer` + `flextable` (no rmarkdown/pandoc
# dependency). This is the only script you need to `source()` -- it sources
# 00-05 itself, in order.
#
#   source("06_build_word_report.R")
#
# Output: <DATA_DIR>/output/BTC_ETH_Price_Discovery_Report.docx
#         (plus the individual figure PNGs under <DATA_DIR>/output/figures/)
# =============================================================================

script_dir <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) getwd())
if (!nzchar(script_dir) || is.na(script_dir)) script_dir <- getwd()

message(">>> [1/6] Loading configuration...");             source(file.path(script_dir, "00_config.R"))
message(">>> [2/6] Preparing data...");                     source(file.path(script_dir, "01_data_prep.R"))
message(">>> [3/6] Hypothesis 1: price discovery...");      source(file.path(script_dir, "02_hypothesis1_price_discovery.R"))
message(">>> [4/6] Hypothesis 2: intraday seasonality...");  source(file.path(script_dir, "03_hypothesis2_intraday_seasonality.R"))
message(">>> [5/6] Hypothesis 3: shock predictability...");  source(file.path(script_dir, "04_hypothesis3_shock_predictability.R"))
message(">>> [6/6] Combined framework...");                  source(file.path(script_dir, "05_combined_framework.R"))

## ---- helper functions for assembling the Word document ---------------------
## All helpers take `doc` and return the updated `doc` -- always reassign at
## the call site (doc <- add_xxx(doc, ...)), which is the documented/safe way
## to chain officer's body_add_* functions.

coeftest_to_df <- function(ct, digits = 4) {
  df <- as.data.frame(unclass(ct))
  df <- cbind(Term = rownames(df), df)
  rownames(df) <- NULL
  names(df) <- c("Term", "Estimate", "Std. Error", "t/z stat", "p-value")
  df[-1] <- lapply(df[-1], round, digits = digits)
  df
}

add_heading <- function(doc, text, level = 1) officer::body_add_par(doc, text, style = paste0("heading ", level))
add_par     <- function(doc, text)          officer::body_add_par(doc, text, style = "Normal")

add_table <- function(doc, df, caption = NULL) {
  if (!is.null(caption)) doc <- add_par(doc, caption)
  ft <- flextable::flextable(as.data.frame(df))
  ft <- flextable::autofit(ft)
  ft <- flextable::theme_booktabs(ft)
  ft <- flextable::fontsize(ft, size = 9, part = "all")
  doc <- flextable::body_add_flextable(doc, ft)
  officer::body_add_par(doc, "")
}

add_plot <- function(doc, gg, filename, width = 6.5, height = 4, caption = NULL) {
  path <- file.path(FIG_DIR, filename)
  ggplot2::ggsave(path, gg, width = width, height = height, dpi = 200)
  doc <- officer::body_add_img(doc, src = path, width = width, height = height)
  if (!is.null(caption)) doc <- add_par(doc, caption)
  officer::body_add_par(doc, "")
}

fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

## ---- build the document -------------------------------------------------------
doc <- officer::read_docx()

## Title
doc <- officer::body_add_par(doc, "State-Dependent Price Discovery Between Bitcoin and Ethereum", style = "heading 1")
doc <- officer::body_add_par(doc, "Evidence from High-Frequency Coinbase Data", style = "heading 2")
doc <- officer::body_add_par(doc, sprintf(
  "Sample: %s to %s (%s minute observations). Report generated %s.",
  format(min(panel$Date)), format(max(panel$Date)), format(nrow(panel), big.mark = ","), Sys.Date()
), style = "Normal")
doc <- officer::body_add_break(doc)

## ---- Methodology / assumptions section -----------------------------------------
doc <- add_heading(doc, "1. Data and Methodology Notes", 1)
doc <- add_par(doc, paste(
  "Minute prices are read from wide-format files (one row per calendar day,",
  "one column per minute), reshaped to a long minute panel, log-differenced,",
  "and inner-joined on BTC/ETH timestamps. Timestamps are treated as UTC",
  "(DAY_TZ in 00_config.R) with no DST adjustment; if the source feed is in",
  "a different reference clock, adjust DAY_TZ and the session boundaries",
  "before re-running."
))
doc <- add_par(doc, paste(
  "Volatility regimes (Low/Medium/High) are assigned day by day from the",
  "trailing", H1_VOL_LOOKBACK_DAYS, "-day empirical tercile of a standardized",
  "BTC/ETH realized-variance average, so regime cutoffs adapt over time and do",
  "not use future information."
))
doc <- add_par(doc, paste(
  "Price-discovery shares (Hasbrouck Information Share, Gonzalo-Granger",
  "component share) are computed only for rolling windows in which the",
  "Johansen trace test finds BTC and ETH log prices cointegrated at the 5%",
  "level; windows that fail this test report NA rather than a share, since",
  "the classic price-discovery decomposition is not identified without a",
  "common long-run trend."
))

## ================================================================================
doc <- add_heading(doc, "2. Hypothesis 1: Asymmetric Information Leadership Across Volatility Regimes", 1)
doc <- add_par(doc, sprintf(
  "Rolling %d-day VAR/VECM windows (stepped every %d day(s)); %d of %d windows were cointegrated and yield a price-discovery share.",
  H1_WINDOW_DAYS, H1_STEP_DAYS, sum(!is.na(h1_panel$IS_BTC)), nrow(h1_panel)
))
doc <- add_table(doc, h1_valid[, .(MeanIS_BTC = mean(IS_BTC), MeanIS_ETH = mean(IS_ETH), N = .N), by = VolRegime][order(VolRegime)],
                  "Table 1a. Mean BTC/ETH information share by volatility regime.")
doc <- add_table(doc, coeftest_to_df(h1_reg_IS_hac),
                  "Table 1b. IS_BTC ~ VolRegime (Newey-West HAC SEs). Reference level = Low.")
doc <- add_par(doc, sprintf(
  "One-sided test, High vs Low regime: mean IS_BTC(High) - IS_BTC(Low) = %.4f, t = %.2f, p = %s.",
  mean(h1_valid[VolRegime == "High", IS_BTC]) - mean(h1_valid[VolRegime == "Low", IS_BTC]),
  h1_ttest_IS$statistic, fmt_p(h1_ttest_IS$p.value)
))
doc <- add_plot(doc, h1_plot_is_box, "h1_is_box.png", caption = "Figure 1a. BTC information share by volatility regime.")
doc <- add_plot(doc, h1_plot_is_time, "h1_is_time.png", caption = "Figure 1b. Rolling BTC information share over time.")
doc <- add_table(doc, coeftest_to_df(h1_reg_DY_hac),
                  "Table 1c. Net directional spillover (BTC->ETH) ~ VolRegime (Newey-West HAC SEs).")
doc <- add_plot(doc, h1_plot_net_dy_box, "h1_net_dy_box.png", caption = "Figure 1c. Net spillover from BTC to ETH by regime.")
doc <- add_plot(doc, h1_plot_dy_time, "h1_dy_time.png", caption = "Figure 1d. Total Diebold-Yilmaz spillover index over time.")
doc <- add_plot(doc, h1_plot_granger_time, "h1_granger_time.png", caption = "Figure 1e. Rolling Granger causality F-statistics.")
doc <- add_par(doc, sprintf(
  "Granger causality (BTC->ETH), High vs Low regime: mean F(High) - F(Low) = %.3f, p = %s.",
  mean(h1_panel[VolRegime == "High", Granger_BTCtoETH_F], na.rm = TRUE) -
    mean(h1_panel[VolRegime == "Low", Granger_BTCtoETH_F], na.rm = TRUE),
  fmt_p(h1_ttest_granger$p.value)
))

## ================================================================================
doc <- add_heading(doc, "3. Hypothesis 2: Intraday Volatility Regimes", 1)
doc <- add_table(doc, h2_hourly_avg, "Table 2a. Mean hourly RV / BPV / jump variation, BTC vs ETH (UTC).")
doc <- add_plot(doc, h2_plot_rv_hour, "h2_rv_hour.png", caption = "Figure 2a. Average hourly realized volatility.")
doc <- add_plot(doc, h2_plot_jump_hour, "h2_jump_hour.png", caption = "Figure 2b. Average hourly jump variation.")
doc <- add_par(doc, sprintf(
  "Wald test (cluster-robust by day) of H0: BTC and ETH have identical hour-of-day RV profiles (all Hour x Asset interactions = 0): F = %.2f, p = %s.",
  h2_wald_interaction[2, 3], fmt_p(h2_wald_interaction[2, 4])
))
doc <- add_par(doc, sprintf(
  "Same test on the jump-variation component: F = %.2f, p = %s.",
  h2_wald_J_interaction[2, 3], fmt_p(h2_wald_J_interaction[2, 4])
))
doc <- add_table(doc, h2_session_tests, "Table 2b. RV by trading session (paired t-test, ETH minus BTC).")
doc <- add_plot(doc, h2_plot_jump_timing, "h2_jump_timing.png", caption = "Figure 2c. Hour of day of the largest move on significant BNS jump days.")

## ================================================================================
doc <- add_heading(doc, "4. Hypothesis 3: Return Predictability After Extreme Moves", 1)
doc <- add_table(doc, h3_results[Spec == "Continuous |r_t|", .(Asset, Horizon, Estimate, SE, t_stat, p_value = fmt_p(p_value))],
                  "Table 3a. r[t+k] ~ |r_t| + RV_t: coefficient on |r_t|, by asset and horizon.")
doc <- add_plot(doc, h3_plot_continuous, "h3_continuous.png", caption = "Figure 3a. Predictability coefficient by horizon, BTC vs ETH.")
doc <- add_table(doc, h3_pooled_interaction[, .(Horizon, Estimate, SE, p_value = fmt_p(p_value))],
                  "Table 3b. BTC-vs-ETH interaction test (|r_t| x Asset==ETH). Negative = ETH absorbs shocks more efficiently than BTC at that horizon.")
doc <- add_table(doc, h3_sign_results[Threshold == "p99", .(Asset, Horizon, ShockSign, N, MeanFwdReturn, p_value = fmt_p(p_value))],
                  "Table 3c. Mean forward return after top-1% shocks, by sign (continuation if same-signed, reversal if opposite-signed).")
doc <- add_plot(doc, h3_plot_sign, "h3_sign.png", caption = "Figure 3b. Mean post-shock drift after top-1% positive vs negative moves.")

## ================================================================================
doc <- add_heading(doc, "5. Combined Framework: State-Dependent Price Discovery", 1)
doc <- add_par(doc, "Combined-H1: BTC leads ETH price discovery during tranquil (Low-volatility) markets.")
doc <- add_par(doc, sprintf(
  "Mean BTC information share in Low-volatility windows = %.3f (n = %d); one-sample test vs. 0.5: t = %.2f, p = %s.",
  mean(cf_h1_tranquil$IS_BTC), nrow(cf_h1_tranquil), cf_h1_ttest$statistic, fmt_p(cf_h1_ttest$p.value)
))
doc <- add_par(doc, "Combined-H2: BTC's information share rises significantly in high-realized-volatility regimes (see Table 1a/1b above).")
doc <- add_par(doc, "Combined-H3: following extreme BTC shocks, does ETH show delayed rather than instantaneous adjustment? Local projections of ETH's (and, symmetrically, BTC's) forward cumulative return on an extreme-shock dummy, by horizon:")
doc <- add_table(doc, cf_lp_results[, .(Direction, Horizon, Estimate, SE, p_value = fmt_p(p_value))],
                  "Table 4. Local-projection coefficients on the extreme-shock dummy.")
doc <- add_plot(doc, cf_plot_lp, "cf_lp.png", width = 6.5, height = 4.5,
                  caption = "Figure 4. Local-projection response paths with 95% Newey-West confidence bands.")

## ---- save ------------------------------------------------------------------
print(doc, target = REPORT_PATH)
message("Report written to: ", REPORT_PATH)
