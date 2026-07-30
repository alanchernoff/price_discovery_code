# =============================================================================
# 03_hypothesis2_intraday_seasonality.R
#
# H2: "Cryptocurrency Markets Exhibit Intraday Volatility Regimes That Differ
#      Between BTC and ETH." Realized volatility, bipower variation, and
#      jump variation by hour of day; hour-of-day regression with an
#      Asset interaction; session (Asian/European/US/overlap) comparison;
#      day-level BNS jump tests to locate *when* significant jump days occur.
#
# Requires 00_config.R and 01_data_prep.R to have been run (needs `panel`).
# Produces: h2_hourly_avg, h2_reg_panel, h2_wald_interaction, h2_session_tests,
# h2_jump_days, plus ggplot objects (h2_plot_*).
# =============================================================================

## ---- 1. Barndorff-Nielsen & Shephard (2004/2006) day-level jump test -------
bns_jump_test <- function(returns) {
  r <- returns[!is.na(returns)]
  n <- length(r)
  if (n < 100) return(list(RV = NA, BPV = NA, J = NA, z = NA, p = NA))
  RV  <- sum(r^2)
  BPV <- (pi / 2) * sum(abs(r[-1]) * abs(r[-n]))
  mu43 <- 2^(2/3) * gamma(7/6) / gamma(1/2)
  TQ <- n * mu43^(-3) * sum(abs(r[3:n])^(4/3) * abs(r[2:(n - 1)])^(4/3) * abs(r[1:(n - 2)])^(4/3))
  ratio_stat <- (RV - BPV) / RV
  denom <- sqrt(((pi / 2)^2 + pi - 5) * (1 / n) * max(1, TQ / BPV^2))
  z <- ratio_stat / denom
  list(RV = RV, BPV = BPV, J = max(RV - BPV, 0), z = z, p = 1 - pnorm(z))
}

## ---- 2. hourly RV / BPV / jump decomposition (descriptive) -----------------
# Computed within each (Date, Hour) block using only consecutive minutes
# inside that hour (a handful of cross-hour-boundary pairs are dropped from
# the BPV sum -- immaterial with ~60 obs/hour).
clean <- panel[!(IsGapReturn)]

hourly_stats <- clean[, {
  n <- .N
  list(
    RV_BTC  = sum(BTC_ret^2),
    BPV_BTC = if (n > 2) (pi / 2) * sum(abs(BTC_ret[-1]) * abs(BTC_ret[-n])) else NA_real_,
    RV_ETH  = sum(ETH_ret^2),
    BPV_ETH = if (n > 2) (pi / 2) * sum(abs(ETH_ret[-1]) * abs(ETH_ret[-n])) else NA_real_,
    n_min = n
  )
}, by = .(Date, Hour)]
hourly_stats[, `:=`(
  J_BTC = pmax(RV_BTC - BPV_BTC, 0),
  J_ETH = pmax(RV_ETH - BPV_ETH, 0)
)]

h2_hourly_avg <- hourly_stats[, .(
  RV_BTC = mean(RV_BTC), BPV_BTC = mean(BPV_BTC, na.rm = TRUE), J_BTC = mean(J_BTC, na.rm = TRUE),
  RV_ETH = mean(RV_ETH), BPV_ETH = mean(BPV_ETH, na.rm = TRUE), J_ETH = mean(J_ETH, na.rm = TRUE)
), by = Hour][order(Hour)]

## ---- 3. hour-of-day regression: RV_h = alpha + sum(beta_h * Hour_h) + eps ---
h2_reg_panel <- data.table::rbindlist(list(
  hourly_stats[, .(Date, Hour, RV = RV_BTC, Asset = "BTC")],
  hourly_stats[, .(Date, Hour, RV = RV_ETH, Asset = "ETH")]
))
h2_reg_panel <- h2_reg_panel[!is.na(RV)]
h2_reg_panel[, Hour := factor(Hour, levels = 0:23)]
h2_reg_panel[, Asset := factor(Asset, levels = c("BTC", "ETH"))]

h2_model_additive    <- lm(RV ~ Hour + Asset,        data = h2_reg_panel)
h2_model_interaction <- lm(RV ~ Hour * Asset,        data = h2_reg_panel)

# Cluster-robust (by Date) Wald test of H0: all Hour:Asset interaction terms
# are jointly zero, i.e., BTC and ETH have identical intraday RV profiles.
# Rejecting H0 supports H1 (profiles differ significantly by asset).
h2_vcov_interaction <- sandwich::vcovCL(h2_model_interaction, cluster = h2_reg_panel$Date)
h2_wald_interaction <- lmtest::waldtest(h2_model_additive, h2_model_interaction,
                                         vcov = h2_vcov_interaction, test = "F")

h2_coeftest_interaction <- lmtest::coeftest(h2_model_interaction, vcov. = h2_vcov_interaction)

# Same regression run on the jump component, for the "do jumps vs continuous
# volatility follow different intraday patterns?" extension.
h2_reg_panel_J <- data.table::rbindlist(list(
  hourly_stats[, .(Date, Hour, J = J_BTC, Asset = "BTC")],
  hourly_stats[, .(Date, Hour, J = J_ETH, Asset = "ETH")]
))
h2_reg_panel_J <- h2_reg_panel_J[!is.na(J)]
h2_reg_panel_J[, Hour := factor(Hour, levels = 0:23)]
h2_reg_panel_J[, Asset := factor(Asset, levels = c("BTC", "ETH"))]
h2_model_J_additive    <- lm(J ~ Hour + Asset, data = h2_reg_panel_J)
h2_model_J_interaction <- lm(J ~ Hour * Asset, data = h2_reg_panel_J)
h2_vcov_J_interaction  <- sandwich::vcovCL(h2_model_J_interaction, cluster = h2_reg_panel_J$Date)
h2_wald_J_interaction  <- lmtest::waldtest(h2_model_J_additive, h2_model_J_interaction,
                                            vcov = h2_vcov_J_interaction, test = "F")

## ---- 4. session comparison ---------------------------------------------------
hour_to_sessions <- function(h) {
  vapply(names(SESSION_DEFS), function(s) h %in% SESSION_DEFS[[s]], logical(1))
}
session_membership <- t(sapply(0:23, hour_to_sessions))
rownames(session_membership) <- 0:23

session_day_avg <- function(session_name) {
  hrs <- SESSION_DEFS[[session_name]]
  hourly_stats[Hour %in% hrs, .(RV_BTC = mean(RV_BTC), RV_ETH = mean(RV_ETH)), by = Date]
}

h2_session_tests <- data.table::rbindlist(lapply(names(SESSION_DEFS), function(s) {
  d <- session_day_avg(s)
  tt <- t.test(d$RV_BTC, d$RV_ETH, paired = TRUE)
  data.table::data.table(
    Session = s,
    Mean_RV_BTC = mean(d$RV_BTC), Mean_RV_ETH = mean(d$RV_ETH),
    Diff = mean(d$RV_ETH - d$RV_BTC),
    t_stat = as.numeric(tt$statistic), p_value = tt$p.value
  )
}))

## ---- 5. day-level jump tests + timing of significant jumps -----------------
h2_jump_btc <- clean[, { r <- bns_jump_test(BTC_ret); list(RV = r$RV, BPV = r$BPV, J = r$J, z = r$z, p = r$p) }, by = Date]
h2_jump_eth <- clean[, { r <- bns_jump_test(ETH_ret); list(RV = r$RV, BPV = r$BPV, J = r$J, z = r$z, p = r$p) }, by = Date]
h2_jump_btc[, Asset := "BTC"]; h2_jump_eth[, Asset := "ETH"]
h2_jump_days <- data.table::rbindlist(list(h2_jump_btc, h2_jump_eth))
h2_jump_days[, Significant := !is.na(p) & p < 0.001]

# Hour-of-day at which the largest |return| occurred, on significant jump days.
find_jump_hour <- function(asset_col, sig_dates) {
  clean[Date %in% sig_dates, .SD[which.max(abs(get(asset_col)))], by = Date][, Hour]
}
h2_jump_hours_btc <- find_jump_hour("BTC_ret", h2_jump_days[Asset == "BTC" & Significant, Date])
h2_jump_hours_eth <- find_jump_hour("ETH_ret", h2_jump_days[Asset == "ETH" & Significant, Date])
h2_jump_hour_dist <- data.table::rbindlist(list(
  data.table::data.table(Hour = h2_jump_hours_btc, Asset = "BTC"),
  data.table::data.table(Hour = h2_jump_hours_eth, Asset = "ETH")
))

message(sprintf(
  "Hypothesis 2: %d/%d days flagged as significant BTC jump days, %d/%d for ETH (p < 0.001).",
  sum(h2_jump_days$Asset == "BTC" & h2_jump_days$Significant), nrow(h2_jump_btc),
  sum(h2_jump_days$Asset == "ETH" & h2_jump_days$Significant), nrow(h2_jump_eth)
))

## ---- 6. plots ------------------------------------------------------------------
h2_avg_long <- data.table::rbindlist(list(
  h2_hourly_avg[, .(Hour, RV = RV_BTC, BPV = BPV_BTC, J = J_BTC, Asset = "BTC")],
  h2_hourly_avg[, .(Hour, RV = RV_ETH, BPV = BPV_ETH, J = J_ETH, Asset = "ETH")]
))

h2_plot_rv_hour <- ggplot2::ggplot(h2_avg_long, ggplot2::aes(x = Hour, y = RV, color = Asset)) +
  ggplot2::geom_line(linewidth = 1) + ggplot2::geom_point() +
  ggplot2::scale_x_continuous(breaks = seq(0, 23, 2)) +
  ggplot2::labs(title = "Average Hourly Realized Volatility, BTC vs ETH (UTC)",
                x = "Hour of day (UTC)", y = "Mean realized variance") +
  ggplot2::theme_minimal()

h2_plot_jump_hour <- ggplot2::ggplot(h2_avg_long, ggplot2::aes(x = Hour, y = J, color = Asset)) +
  ggplot2::geom_line(linewidth = 1) + ggplot2::geom_point() +
  ggplot2::scale_x_continuous(breaks = seq(0, 23, 2)) +
  ggplot2::labs(title = "Average Hourly Jump Variation, BTC vs ETH (UTC)",
                x = "Hour of day (UTC)", y = "Mean jump variation") +
  ggplot2::theme_minimal()

h2_plot_jump_timing <- ggplot2::ggplot(h2_jump_hour_dist, ggplot2::aes(x = Hour, fill = Asset)) +
  ggplot2::geom_histogram(binwidth = 1, position = "dodge", boundary = 0) +
  ggplot2::scale_x_continuous(breaks = seq(0, 23, 2)) +
  ggplot2::labs(title = "Time-of-Day of Largest Intraday Move on Significant Jump Days",
                x = "Hour of day (UTC)", y = "Count of jump days") +
  ggplot2::theme_minimal()
