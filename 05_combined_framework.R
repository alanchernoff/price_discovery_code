# =============================================================================
# 05_combined_framework.R
#
# "State-Dependent Price Discovery Between Bitcoin and Ethereum: Evidence
#  from High-Frequency Coinbase Data"
#
# Combined-H1: BTC leads ETH price discovery during tranquil (Low-vol) markets.
# Combined-H2: BTC's information share increases significantly in high-RV
#              regimes (reuses the h1_panel / h1_reg_IS_hac results).
# Combined-H3: following extreme BTC shocks, ETH shows delayed (not
#              instantaneous) price adjustment -- estimated via local
#              projections (Jorda, 2005) of ETH's forward cumulative return
#              on an extreme-BTC-shock indicator, horizon by horizon.
#
# Requires 00_config.R, 01_data_prep.R, and 02_hypothesis1_price_discovery.R
# to have been run (needs `panel` and `h1_valid`).
# =============================================================================

## ---- Combined-H1: BTC leadership in tranquil markets ------------------------
cf_h1_tranquil <- h1_valid[VolRegime == "Low"]
cf_h1_ttest <- t.test(cf_h1_tranquil$IS_BTC, mu = 0.5, alternative = "greater")
message(sprintf(
  "Combined-H1: mean BTC information share in Low-volatility windows = %.3f (n = %d), one-sample t-test vs 0.5: t = %.2f, p = %.4f.",
  mean(cf_h1_tranquil$IS_BTC), nrow(cf_h1_tranquil), cf_h1_ttest$statistic, cf_h1_ttest$p.value
))

## ---- Combined-H2: reuse the regime-comparison regression from script 02 ----
# h1_reg_IS_hac and h1_ttest_IS (High vs Low BTC information share) directly
# answer this; no re-estimation needed. See 06_build_word_report.R for how
# these are reported.

## ---- Combined-H3: local projections -----------------------------------------
forward_cum_return <- function(ret, k) {
  n <- length(ret)
  csum <- c(0, cumsum(ret))
  out <- rep(NA_real_, n)
  valid <- seq_len(n - k)
  out[valid] <- csum[valid + k + 1] - csum[valid + 1]
  out
}
trailing_rv <- function(ret, window) {
  as.numeric(zoo::rollapply(ret^2, width = window, FUN = sum, align = "right", fill = NA))
}

clean <- panel[!(IsGapReturn)]
data.table::setorder(clean, Timestamp)

run_local_projections <- function(shock_ret, response_ret, control_ret, pctile, horizons, label) {
  thresh <- stats::quantile(abs(shock_ret), probs = pctile, na.rm = TRUE)
  extreme <- as.integer(abs(shock_ret) >= thresh)
  rv_ctrl <- trailing_rv(control_ret, 30)

  out <- list()
  for (h in horizons) {
    fwd <- forward_cum_return(response_ret, h)
    dat <- data.table::data.table(fwd, extreme, rv_ctrl)
    dat <- dat[!is.na(fwd) & !is.na(rv_ctrl)]
    m <- lm(fwd ~ extreme + rv_ctrl, data = dat)
    ct <- lmtest::coeftest(m, vcov. = sandwich::NeweyWest(m, lag = max(h, 1), prewhite = FALSE))
    out[[as.character(h)]] <- data.table::data.table(
      Direction = label, Horizon = h,
      Estimate = ct["extreme", "Estimate"], SE = ct["extreme", "Std. Error"],
      p_value = ct["extreme", grep("^Pr", colnames(ct))]
    )
  }
  data.table::rbindlist(out)
}

cf_lp_btc_to_eth <- run_local_projections(
  shock_ret = clean$BTC_ret, response_ret = clean$ETH_ret, control_ret = clean$BTC_ret,
  pctile = LP_PCTILE, horizons = LP_HORIZONS, label = "Extreme BTC shock -> ETH response"
)
cf_lp_eth_to_btc <- run_local_projections(
  shock_ret = clean$ETH_ret, response_ret = clean$BTC_ret, control_ret = clean$ETH_ret,
  pctile = LP_PCTILE, horizons = LP_HORIZONS, label = "Extreme ETH shock -> BTC response"
)
cf_lp_results <- data.table::rbindlist(list(cf_lp_btc_to_eth, cf_lp_eth_to_btc))
cf_lp_results[, `:=`(CI_low = Estimate - 1.96 * SE, CI_high = Estimate + 1.96 * SE)]

## ---- plot: local-projection "impulse response" with confidence band --------
cf_plot_lp <- ggplot2::ggplot(cf_lp_results, ggplot2::aes(x = Horizon, y = Estimate, color = Direction, fill = Direction)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = CI_low, ymax = CI_high), alpha = 0.15, color = NA) +
  ggplot2::geom_line() + ggplot2::geom_point() +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  ggplot2::facet_wrap(~Direction, scales = "free_y") +
  ggplot2::labs(title = sprintf("Local-Projection Response to a Top-%.1f%% Shock", 100 * (1 - LP_PCTILE)),
                subtitle = "Coefficient on the extreme-shock dummy, by horizon, with 95% CI (Newey-West)",
                x = "Horizon (minutes ahead)", y = "Cumulative forward-return response") +
  ggplot2::theme_minimal() + ggplot2::theme(legend.position = "none")

message("Combined framework analysis complete: cf_h1_ttest, cf_lp_results, cf_plot_lp.")
