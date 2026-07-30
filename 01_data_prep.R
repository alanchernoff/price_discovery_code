# =============================================================================
# 01_data_prep.R
# Loads the wide-format minute price files (one row per day, one column per
# minute), reshapes to a long minute panel, builds minute log returns, daily
# realized variance, and Low/Med/High volatility regime tags used throughout
# the rest of the pipeline.
#
# Requires 00_config.R to have been sourced first.
# Produces: `panel` (minute-level data.table) and `daily_rv` (day-level).
# =============================================================================

## ---- helper: minute-of-day parser ------------------------------------------
.time_to_minute_of_day <- function(time_str) {
  # Handles "H:MM:SS" / "HH:MM:SS", possibly unpadded hours.
  parts <- strsplit(time_str, ":", fixed = TRUE)
  vapply(parts, function(p) as.integer(p[1]) * 60L + as.integer(p[2]), numeric(1))
}

## ---- helper: load one wide CSV into a long minute panel ---------------------
load_wide_price_file <- function(path, price_col_name) {
  stopifnot(file.exists(path))
  dt <- data.table::fread(path, colClasses = list(character = 1))
  data.table::setnames(dt, 1, "Date")
  dt[, Date := as.Date(Date, format = "%m/%d/%Y")]
  if (anyNA(dt$Date)) {
    stop("Some Date values in ", path, " failed to parse as m/d/Y. ",
         "Check the raw date format and adjust load_wide_price_file() if needed.")
  }

  time_cols <- setdiff(names(dt), "Date")
  long <- data.table::melt(
    dt, id.vars = "Date", measure.vars = time_cols,
    variable.name = "TimeStr", value.name = price_col_name,
    variable.factor = FALSE
  )
  long[, MinuteOfDay := .time_to_minute_of_day(TimeStr)]
  long[, Timestamp := as.POSIXct(Date, tz = DAY_TZ) + MinuteOfDay * 60]
  long[, c("TimeStr", "MinuteOfDay") := NULL]
  long <- long[!is.na(get(price_col_name))]
  data.table::setorder(long, Timestamp)
  long[]
}

## ---- 1. load + merge BTC and ETH -------------------------------------------
message("Loading BTC minute prices...")
btc_long <- load_wide_price_file(BTC_FILE, "BTC")
message("Loading ETH minute prices...")
eth_long <- load_wide_price_file(ETH_FILE, "ETH")

message("Merging BTC and ETH on Timestamp (inner join)...")
panel <- merge(
  btc_long[, .(Timestamp, Date, BTC)],
  eth_long[, .(Timestamp, ETH)],
  by = "Timestamp"
)
data.table::setorder(panel, Timestamp)

dropped_btc <- nrow(btc_long) - nrow(panel)
dropped_eth <- nrow(eth_long) - nrow(panel)
if (dropped_btc > 0 || dropped_eth > 0) {
  message(sprintf(
    "Note: %d BTC and %d ETH minute-timestamps had no counterpart in the other series and were dropped by the inner join.",
    dropped_btc, dropped_eth
  ))
}
rm(btc_long, eth_long); gc(verbose = FALSE)

## ---- 2. minute log returns ---------------------------------------------------
panel[, `:=`(
  BTC_ret = c(NA_real_, diff(log(BTC))),
  ETH_ret = c(NA_real_, diff(log(ETH)))
)]

# Flag (rather than silently drop) returns that span a gap larger than 1
# minute -- e.g. a feed outage -- since these are not genuine 1-minute
# returns and can distort RV / jump / predictability measures if left in.
panel[, GapMinutes := c(NA_real_, as.numeric(diff(Timestamp), units = "mins"))]
panel[, IsGapReturn := !is.na(GapMinutes) & GapMinutes > 1]
n_gaps <- sum(panel$IsGapReturn, na.rm = TRUE)
if (n_gaps > 0) {
  message(sprintf(
    paste0("Note: %d minute-to-minute observations follow a data gap of >1 minute ",
           "(max gap = %.1f minutes). Rows are kept but flagged in IsGapReturn; ",
           "downstream scripts exclude them from RV/jump/VAR calculations by default."),
    n_gaps, max(panel$GapMinutes, na.rm = TRUE)
  ))
}

panel[, Hour := lubridate::hour(Timestamp)]
panel <- panel[!is.na(BTC_ret) & !is.na(ETH_ret)]

## ---- 3. daily realized variance and volatility regimes ----------------------
daily_rv <- panel[!(IsGapReturn), .(
  RV_BTC = sum(BTC_ret^2, na.rm = TRUE),
  RV_ETH = sum(ETH_ret^2, na.rm = TRUE),
  n_min  = .N
), by = Date]

# Market-wide RV proxy used to define volatility regimes for Hypothesis 1:
# the average of standardized BTC and ETH daily RV. Standardizing first
# prevents the (typically higher-vol) asset from mechanically dominating the
# regime classification.
daily_rv[, `:=`(
  RV_BTC_z = as.numeric(scale(RV_BTC)),
  RV_ETH_z = as.numeric(scale(RV_ETH))
)]
daily_rv[, RV_market := (RV_BTC_z + RV_ETH_z) / 2]
data.table::setorder(daily_rv, Date)

# Trailing-window terciles (NOT full-sample) to avoid look-ahead bias: the
# regime label for day t uses only the distribution of RV_market over the
# preceding H1_VOL_LOOKBACK_DAYS days.
assign_regime <- function(rv_market, lookback) {
  n <- length(rv_market)
  regime <- rep(NA_character_, n)
  for (i in seq_len(n)) {
    lo <- max(1, i - lookback)
    if (i - lo < 20) next  # require minimal burn-in history
    window_vals <- rv_market[lo:(i - 1)]
    cuts <- stats::quantile(window_vals, probs = c(1/3, 2/3), na.rm = TRUE)
    regime[i] <- if (rv_market[i] <= cuts[1]) "Low" else
      if (rv_market[i] <= cuts[2]) "Medium" else "High"
  }
  factor(regime, levels = c("Low", "Medium", "High"))
}
daily_rv[, VolRegime := assign_regime(RV_market, H1_VOL_LOOKBACK_DAYS)]

panel <- merge(panel, daily_rv[, .(Date, RV_market, VolRegime)], by = "Date", all.x = TRUE)
data.table::setorder(panel, Timestamp)

message(sprintf(
  "Data prep complete: %s minute observations from %s to %s.",
  format(nrow(panel), big.mark = ","), format(min(panel$Date)), format(max(panel$Date))
))
print(table(daily_rv$VolRegime, useNA = "ifany"))
