# =============================================================================
# 04_hypothesis3_shock_predictability.R
#
# H3: "Large Price Movements Increase Short-Term Return Predictability."
# For k = 1, 5, 15, 30 minutes ahead, estimate
#     r_{t+1..t+k} = alpha + beta * |r_t| + gamma * RV_t + eps
# plus extreme-move dummy specifications at the top 1% / 0.5% / 0.1% of
# |return|, split by sign, and a pooled BTC-vs-ETH interaction test.
#
# Requires 00_config.R and 01_data_prep.R to have been run (needs `panel`).
# Produces: h3_results (tidy table of all specs), h3_sign_results,
# h3_pooled_interaction, plus ggplot objects (h3_plot_*).
# =============================================================================

clean <- panel[!(IsGapReturn)]
data.table::setorder(clean, Timestamp)

## ---- 1. forward cumulative return and trailing RV helpers ------------------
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

build_h3_panel <- function(dt, ret_col) {
  ret <- dt[[ret_col]]
  out <- data.table::data.table(
    Timestamp = dt$Timestamp,
    ret = ret,
    abs_ret = abs(ret),
    RV_trail = trailing_rv(ret, H3_RV_WINDOW_MIN)
  )
  for (k in H3_HORIZONS) out[[paste0("fwd_", k)]] <- forward_cum_return(ret, k)
  out
}

h3_btc <- build_h3_panel(clean, "BTC_ret")
h3_eth <- build_h3_panel(clean, "ETH_ret")

h3_thresh_btc <- stats::quantile(h3_btc$abs_ret, probs = H3_PCTILES, na.rm = TRUE)
h3_thresh_eth <- stats::quantile(h3_eth$abs_ret, probs = H3_PCTILES, na.rm = TRUE)
names(h3_thresh_btc) <- names(H3_PCTILES)
names(h3_thresh_eth) <- names(H3_PCTILES)

## ---- 2. tidy-extraction helper ----------------------------------------------
tidy_row <- function(ct, term, k, asset, spec) {
  if (!(term %in% rownames(ct))) return(NULL)
  data.table::data.table(
    Asset = asset, Spec = spec, Horizon = k, Term = term,
    Estimate = ct[term, "Estimate"], SE = ct[term, "Std. Error"],
    t_stat = ct[term, grep("^t value|^z value", colnames(ct))],
    p_value = ct[term, grep("^Pr", colnames(ct))]
  )
}

## ---- 3. continuous and extreme-dummy predictive regressions ----------------
run_h3_regressions <- function(h3_dt, thresh_vec, asset_label) {
  out <- list()
  for (k in H3_HORIZONS) {
    yk <- paste0("fwd_", k)
    dat <- h3_dt[!is.na(get(yk)) & !is.na(abs_ret) & !is.na(RV_trail)]

    # (a) continuous specification: r_{t+k} = a + b|r_t| + g*RV_t + e
    m <- lm(stats::as.formula(paste(yk, "~ abs_ret + RV_trail")), data = dat)
    ct <- lmtest::coeftest(m, vcov. = sandwich::NeweyWest(m, lag = max(k, 1), prewhite = FALSE))
    out[[length(out) + 1]] <- tidy_row(ct, "abs_ret", k, asset_label, "Continuous |r_t|")

    # (b) extreme-move dummy specifications
    for (pname in names(thresh_vec)) {
      dat[, extreme := as.integer(abs_ret >= thresh_vec[pname])]
      m2 <- lm(stats::as.formula(paste(yk, "~ extreme + RV_trail")), data = dat)
      ct2 <- lmtest::coeftest(m2, vcov. = sandwich::NeweyWest(m2, lag = max(k, 1), prewhite = FALSE))
      out[[length(out) + 1]] <- tidy_row(ct2, "extreme", k, asset_label, paste0("Extreme dummy (", pname, ")"))
    }
  }
  data.table::rbindlist(out, fill = TRUE)
}

h3_results_btc <- run_h3_regressions(h3_btc, h3_thresh_btc, "BTC")
h3_results_eth <- run_h3_regressions(h3_eth, h3_thresh_eth, "ETH")
h3_results <- data.table::rbindlist(list(h3_results_btc, h3_results_eth))

## ---- 4. sign split: mean post-shock drift for positive vs negative extremes -
run_h3_sign_split <- function(h3_dt, thresh_vec, asset_label) {
  out <- list()
  for (k in H3_HORIZONS) {
    yk <- paste0("fwd_", k)
    for (pname in names(thresh_vec)) {
      dat <- h3_dt[!is.na(get(yk)) & abs_ret >= thresh_vec[pname]]
      for (sgn in c("Positive", "Negative")) {
        sub <- if (sgn == "Positive") dat[ret > 0] else dat[ret < 0]
        if (nrow(sub) < 15) next
        m <- lm(sub[[yk]] ~ 1)
        ct <- tryCatch(
          lmtest::coeftest(m, vcov. = sandwich::NeweyWest(m, lag = max(k, 1), prewhite = FALSE)),
          error = function(e) NULL
        )
        if (is.null(ct)) next
        out[[length(out) + 1]] <- data.table::data.table(
          Asset = asset_label, Horizon = k, Threshold = pname, ShockSign = sgn, N = nrow(sub),
          MeanFwdReturn = ct["(Intercept)", "Estimate"], SE = ct["(Intercept)", "Std. Error"],
          t_stat = ct["(Intercept)", grep("^t value|^z value", colnames(ct))],
          p_value = ct["(Intercept)", grep("^Pr", colnames(ct))]
        )
      }
    }
  }
  data.table::rbindlist(out, fill = TRUE)
}

h3_sign_results <- data.table::rbindlist(list(
  run_h3_sign_split(h3_btc, h3_thresh_btc, "BTC"),
  run_h3_sign_split(h3_eth, h3_thresh_eth, "ETH")
))
# MeanFwdReturn > 0 after a Positive shock (or < 0 after a Negative shock) =
# continuation; the opposite sign = reversal.

## ---- 5. pooled BTC-vs-ETH interaction test (does beta differ by asset?) ----
h3_pooled_interaction <- list()
for (k in H3_HORIZONS) {
  pooled_k <- data.table::rbindlist(list(
    h3_btc[, .(Timestamp, abs_ret, RV_trail, fwd = get(paste0("fwd_", k)), Asset = "BTC")],
    h3_eth[, .(Timestamp, abs_ret, RV_trail, fwd = get(paste0("fwd_", k)), Asset = "ETH")]
  ))
  pooled_k <- pooled_k[!is.na(fwd) & !is.na(abs_ret) & !is.na(RV_trail)]
  pooled_k[, Asset := factor(Asset, levels = c("BTC", "ETH"))]
  pooled_k[, Date := as.Date(Timestamp)]
  m <- lm(fwd ~ abs_ret * Asset + RV_trail, data = pooled_k)
  vc <- sandwich::vcovCL(m, cluster = pooled_k$Date)
  ct <- lmtest::coeftest(m, vcov. = vc)
  h3_pooled_interaction[[as.character(k)]] <- tidy_row(ct, "abs_ret:AssetETH", k, "BTC vs ETH", "Interaction test")
}
h3_pooled_interaction <- data.table::rbindlist(h3_pooled_interaction, fill = TRUE)
# A significant, negative abs_ret:AssetETH coefficient means ETH's
# predictability slope is smaller (more efficient absorption) than BTC's at
# that horizon, and vice versa.

## ---- 6. plots -----------------------------------------------------------------
h3_plot_continuous <- ggplot2::ggplot(
  h3_results[Spec == "Continuous |r_t|"],
  ggplot2::aes(x = Horizon, y = Estimate, color = Asset)
) +
  ggplot2::geom_line() + ggplot2::geom_point() +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = Estimate - 1.96 * SE, ymax = Estimate + 1.96 * SE), width = 0.5) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  ggplot2::labs(title = expression(paste("Predictability of ", r[t+k], " from ", "|", r[t], "|")),
                x = "Horizon k (minutes)", y = expression(beta~"(coefficient on |r"[t]*"|)")) +
  ggplot2::theme_minimal()

h3_plot_sign <- ggplot2::ggplot(
  h3_sign_results[Threshold == "p99"],
  ggplot2::aes(x = Horizon, y = MeanFwdReturn, color = ShockSign, linetype = Asset)
) +
  ggplot2::geom_line() + ggplot2::geom_point() +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  ggplot2::labs(title = "Mean Post-Shock Forward Return After Top-1% Moves",
                x = "Horizon k (minutes)", y = "Mean forward cumulative return", color = "Shock sign") +
  ggplot2::theme_minimal()
