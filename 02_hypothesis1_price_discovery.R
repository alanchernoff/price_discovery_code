# =============================================================================
# 02_hypothesis1_price_discovery.R
#
# H1: "Information Leadership Between BTC and ETH Is Asymmetric During High
#      Volatility" -- does BTC's share of price discovery rise in high-RV
#      regimes?
#
# Methods: rolling VAR on minute returns; Hasbrouck Information Share and
# Gonzalo-Granger component share (computed on log price levels via a
# rolling Johansen/VECM); Diebold-Yilmaz generalized spillover index;
# rolling (time-varying) Granger causality. All are computed on the same
# rolling windows so a single loop produces the full h1_panel.
#
# Requires 00_config.R and 01_data_prep.R to have been run (needs `panel`).
# Produces: h1_panel (data.table, one row per rolling window), plus fitted
# regime-comparison models and ggplot objects (h1_plot_*).
# =============================================================================

## ---- 1. Diebold-Yilmaz generalized spillover (Pesaran-Shin GFEVD) ----------
# theta_ij(H) = sigma_jj^-1 * sum_{h=0}^{H-1} (e_i' Phi_h Sigma e_j)^2
#               / sum_{h=0}^{H-1} (e_i' Phi_h Sigma Phi_h' e_i)
# Rows are then normalized to sum to 1 (Diebold & Yilmaz, 2012).
# Variable order is always (BTC_ret, ETH_ret); results are indexed
# positionally (1 = BTC, 2 = ETH) rather than by name, to be robust to
# whatever dimnames a given `vars` version attaches.
compute_gfevd <- function(var_fit, horizon) {
  K <- var_fit$K
  Sigma <- summary(var_fit)$covres
  Phi <- vars::Phi(var_fit, nstep = horizon - 1)  # [K,K,horizon]; Phi[,,1] = I

  theta <- matrix(0, K, K)
  for (i in 1:K) {
    denom <- 0
    for (h in 1:horizon) denom <- denom + (Phi[i, , h] %*% Sigma %*% Phi[i, , h])
    for (j in 1:K) {
      sjj_inv <- 1 / Sigma[j, j]
      num <- 0
      for (h in 1:horizon) {
        ej <- Sigma[, j]
        num <- num + sjj_inv * (Phi[i, , h] %*% ej)^2
      }
      theta[i, j] <- num / denom
    }
  }
  theta / rowSums(theta)
}

diebold_yilmaz_index <- function(theta_tilde) {
  K <- nrow(theta_tilde)
  off_diag_sum <- sum(theta_tilde) - sum(diag(theta_tilde))
  total <- 100 * off_diag_sum / K
  to_others   <- 100 * (colSums(theta_tilde) - diag(theta_tilde)) / K
  from_others <- 100 * (rowSums(theta_tilde) - diag(theta_tilde)) / K
  list(total = total, to = to_others, from = from_others, net = to_others - from_others,
       theta = theta_tilde)
}

## ---- 2. Cointegration test + Gonzalo-Granger + Hasbrouck IS ----------------
# `log_p`: matrix/data.frame with exactly two columns, in the fixed order
# (BTC, ETH). Returns cointegration flag, GG component shares, and averaged
# (both-orderings) Hasbrouck information shares.
compute_price_discovery_shares <- function(log_p) {
  na_out <- list(cointegrated = NA, GG = c(BTC = NA_real_, ETH = NA_real_),
                 IS = c(BTC = NA_real_, ETH = NA_real_))
  x <- as.matrix(log_p)
  colnames(x) <- c("BTC", "ETH")

  jt <- tryCatch(
    urca::ca.jo(x, type = "trace", ecdet = "const", K = 2, spec = "transitory"),
    error = function(e) NULL
  )
  if (is.null(jt)) return(na_out)

  teststat <- jt@teststat[length(jt@teststat)]  # H0: r = 0
  crit95   <- jt@cval[nrow(jt@cval), "5pct"]
  cointegrated <- isTRUE(teststat > crit95)
  if (!cointegrated) return(list(cointegrated = FALSE, GG = na_out$GG, IS = na_out$IS))

  out <- tryCatch({
    vecm <- urca::cajorls(jt, r = 1)
    coef_mat <- vecm$rlm$coefficients
    ect_row <- grep("ect", rownames(coef_mat), ignore.case = TRUE, value = TRUE)[1]
    if (is.na(ect_row)) stop("Could not locate the error-correction row in cajorls() coefficients.")
    alpha <- as.numeric(coef_mat[ect_row, ])  # 2x1 adjustment vector, order = (BTC, ETH)

    # alpha_perp: orthogonal complement of alpha (rotate 90 degrees), then
    # normalize to sum to 1 -> Gonzalo-Granger (1995) component shares.
    alpha_perp <- c(-alpha[2], alpha[1])
    if (sum(alpha_perp) == 0 || sign(alpha_perp[1]) != sign(alpha_perp[2])) {
      # Not well identified as a share (opposite-signed weights) for this window.
      GG <- c(BTC = NA_real_, ETH = NA_real_)
    } else {
      GG <- alpha_perp / sum(alpha_perp)
      names(GG) <- c("BTC", "ETH")
    }

    if (anyNA(GG)) {
      IS <- c(BTC = NA_real_, ETH = NA_real_)
    } else {
      resid_mat <- residuals(vecm$rlm)
      colnames(resid_mat) <- c("BTC", "ETH")
      Sigma <- stats::cov(resid_mat)

      is_for_ordering <- function(ord) {
        S <- Sigma[ord, ord]
        L <- t(chol(S))  # S = L %*% t(L)
        g <- GG[ord]
        contrib <- as.numeric(g %*% L)^2
        names(contrib) <- ord
        contrib / sum(contrib)
      }
      is_btc_first <- is_for_ordering(c("BTC", "ETH"))
      is_eth_first <- is_for_ordering(c("ETH", "BTC"))
      IS <- c(
        BTC = mean(c(is_btc_first["BTC"], is_eth_first["BTC"])),
        ETH = mean(c(is_btc_first["ETH"], is_eth_first["ETH"]))
      )
    }
    list(cointegrated = TRUE, GG = GG, IS = IS)
  }, error = function(e) na_out)

  out
}

## ---- 3. rolling estimation loop --------------------------------------------
trading_days <- sort(unique(panel$Date))
window_starts <- seq(1, length(trading_days) - H1_WINDOW_DAYS + 1, by = H1_STEP_DAYS)
message(sprintf("Hypothesis 1: %d rolling windows to estimate (window = %d days, step = %d days).",
                 length(window_starts), H1_WINDOW_DAYS, H1_STEP_DAYS))

h1_results <- vector("list", length(window_starts))

for (w in seq_along(window_starts)) {
  d_idx   <- window_starts[w]
  d_start <- trading_days[d_idx]
  d_end   <- trading_days[d_idx + H1_WINDOW_DAYS - 1]
  win <- panel[Date >= d_start & Date <= d_end]
  keep <- !win$IsGapReturn
  win_clean <- win[keep]
  if (nrow(win_clean) < 200) next

  ret_mat <- as.matrix(win_clean[, .(BTC_ret, ETH_ret)])
  p_order <- min(H1_VAR_MAXLAG, max(1, floor(nrow(ret_mat) / 100)))
  var_fit <- tryCatch(vars::VAR(ret_mat, p = p_order, type = "const"), error = function(e) NULL)

  dy <- NULL
  gr_btc_to_eth <- gr_eth_to_btc <- NULL
  if (!is.null(var_fit)) {
    dy <- tryCatch(diebold_yilmaz_index(compute_gfevd(var_fit, H1_DY_HORIZON)), error = function(e) NULL)
    gr_btc_to_eth <- tryCatch(vars::causality(var_fit, cause = "BTC_ret")$Granger, error = function(e) NULL)
    gr_eth_to_btc <- tryCatch(vars::causality(var_fit, cause = "ETH_ret")$Granger, error = function(e) NULL)
  }

  log_p <- log(as.matrix(win_clean[, .(BTC, ETH)]))
  pd <- tryCatch(compute_price_discovery_shares(log_p), error = function(e) NULL)
  if (is.null(pd)) pd <- list(cointegrated = NA, GG = c(BTC = NA_real_, ETH = NA_real_), IS = c(BTC = NA_real_, ETH = NA_real_))

  h1_results[[w]] <- data.table::data.table(
    WindowEnd    = d_end,
    VolRegime    = win_clean$VolRegime[nrow(win_clean)],
    Cointegrated = pd$cointegrated,
    GG_BTC = pd$GG["BTC"], GG_ETH = pd$GG["ETH"],
    IS_BTC = pd$IS["BTC"], IS_ETH = pd$IS["ETH"],
    DY_Total   = if (!is.null(dy)) dy$total else NA_real_,
    DY_Net_BTC = if (!is.null(dy)) dy$net[1] else NA_real_,   # position 1 = BTC_ret
    DY_Net_ETH = if (!is.null(dy)) dy$net[2] else NA_real_,
    Granger_BTCtoETH_F = if (!is.null(gr_btc_to_eth)) as.numeric(gr_btc_to_eth$statistic) else NA_real_,
    Granger_BTCtoETH_p = if (!is.null(gr_btc_to_eth)) as.numeric(gr_btc_to_eth$p.value)   else NA_real_,
    Granger_ETHtoBTC_F = if (!is.null(gr_eth_to_btc)) as.numeric(gr_eth_to_btc$statistic) else NA_real_,
    Granger_ETHtoBTC_p = if (!is.null(gr_eth_to_btc)) as.numeric(gr_eth_to_btc$p.value)   else NA_real_
  )

  if (w %% 100 == 0) message(sprintf("  window %d / %d (ending %s)", w, length(window_starts), d_end))
}

h1_panel <- data.table::rbindlist(h1_results, use.names = TRUE, fill = TRUE)
n_na_pd <- sum(is.na(h1_panel$IS_BTC))
message(sprintf(
  "Hypothesis 1 rolling estimation complete: %d windows. %d (%.1f%%) have NA price-discovery shares (window not cointegrated at 5%%, or a numerical failure -- both are expected to occur for some windows and are reported as such rather than imputed).",
  nrow(h1_panel), n_na_pd, 100 * n_na_pd / nrow(h1_panel)
))

## ---- 4. does BTC's information share rise with volatility? -----------------
h1_valid <- h1_panel[!is.na(IS_BTC) & !is.na(VolRegime)]
h1_valid[, VolRegime := factor(VolRegime, levels = c("Low", "Medium", "High"))]

nw_lag <- ceiling(H1_WINDOW_DAYS / H1_STEP_DAYS) * 2  # overlapping-window autocorrelation
h1_reg_IS <- lm(IS_BTC ~ VolRegime, data = h1_valid)
h1_reg_IS_hac <- lmtest::coeftest(h1_reg_IS, vcov. = sandwich::NeweyWest(h1_reg_IS, lag = nw_lag, prewhite = FALSE))

h1_ttest_IS <- t.test(
  h1_valid[VolRegime == "High", IS_BTC],
  h1_valid[VolRegime == "Low",  IS_BTC],
  alternative = "greater"
)

h1_reg_DY <- lm(DY_Net_BTC ~ VolRegime, data = h1_panel[!is.na(DY_Net_BTC) & !is.na(VolRegime)])
h1_reg_DY_hac <- lmtest::coeftest(h1_reg_DY, vcov. = sandwich::NeweyWest(h1_reg_DY, lag = nw_lag, prewhite = FALSE))

h1_ttest_granger <- t.test(
  h1_panel[VolRegime == "High", Granger_BTCtoETH_F],
  h1_panel[VolRegime == "Low",  Granger_BTCtoETH_F],
  alternative = "greater"
)

message("H1 regime-comparison models fit: h1_reg_IS_hac, h1_ttest_IS, h1_reg_DY_hac, h1_ttest_granger.")

## ---- 5. plots ----------------------------------------------------------------
h1_plot_is_time <- ggplot2::ggplot(h1_valid, ggplot2::aes(x = WindowEnd, y = IS_BTC, color = VolRegime)) +
  ggplot2::geom_point(alpha = 0.5, size = 0.8) +
  ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
  ggplot2::labs(title = "Rolling BTC Hasbrouck Information Share",
                subtitle = sprintf("%d-day rolling windows, stepped every %d day(s)", H1_WINDOW_DAYS, H1_STEP_DAYS),
                x = NULL, y = "BTC Information Share", color = "Volatility\nregime") +
  ggplot2::theme_minimal()

h1_plot_is_box <- ggplot2::ggplot(h1_valid, ggplot2::aes(x = VolRegime, y = IS_BTC, fill = VolRegime)) +
  ggplot2::geom_boxplot(outlier.alpha = 0.3) +
  ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
  ggplot2::labs(title = "BTC Information Share by Volatility Regime", x = NULL, y = "BTC Information Share") +
  ggplot2::theme_minimal() + ggplot2::theme(legend.position = "none")

h1_plot_dy_time <- ggplot2::ggplot(h1_panel[!is.na(DY_Total)], ggplot2::aes(x = WindowEnd, y = DY_Total)) +
  ggplot2::geom_line(color = "steelblue") +
  ggplot2::labs(title = "Diebold-Yilmaz Total Spillover Index (BTC-ETH)",
                x = NULL, y = "Total spillover (%)") +
  ggplot2::theme_minimal()

h1_plot_net_dy_box <- ggplot2::ggplot(h1_panel[!is.na(DY_Net_BTC) & !is.na(VolRegime)],
                                       ggplot2::aes(x = VolRegime, y = DY_Net_BTC, fill = VolRegime)) +
  ggplot2::geom_boxplot(outlier.alpha = 0.3) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  ggplot2::labs(title = "Net Directional Spillover FROM BTC TO ETH, by Regime",
                x = NULL, y = "Net spillover (pp)") +
  ggplot2::theme_minimal() + ggplot2::theme(legend.position = "none")

h1_granger_long <- data.table::melt(
  h1_panel[, .(WindowEnd, VolRegime, Granger_BTCtoETH_F, Granger_ETHtoBTC_F)],
  id.vars = c("WindowEnd", "VolRegime"), variable.name = "Direction", value.name = "F_stat"
)
h1_granger_long[, Direction := ifelse(Direction == "Granger_BTCtoETH_F", "BTC to ETH", "ETH to BTC")]
h1_plot_granger_time <- ggplot2::ggplot(h1_granger_long[!is.na(F_stat)],
                                         ggplot2::aes(x = WindowEnd, y = F_stat, color = Direction)) +
  ggplot2::geom_line(alpha = 0.7) +
  ggplot2::labs(title = "Rolling Granger Causality F-statistics", x = NULL, y = "F-statistic", color = NULL) +
  ggplot2::theme_minimal()
