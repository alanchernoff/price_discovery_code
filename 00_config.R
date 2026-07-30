# =============================================================================
# 00_config.R
# "State-Dependent Price Discovery Between Bitcoin and Ethereum:
#  Evidence from High-Frequency Coinbase Data"
#
# Source this file first (or just run 06_build_word_report.R, which sources
# everything in order). It sets file paths and every methodological
# "judgment call" parameter (timezone, window lengths, thresholds, session
# boundaries) in one place, and installs/loads required packages.
# =============================================================================

## ---- 1. Required packages -------------------------------------------------
required_pkgs <- c(
  "data.table",   # fast I/O + reshape for ~2.3M-row minute panels
  "lubridate",    # date/time handling
  "vars",         # VAR estimation, Granger causality, MA (Phi) representation
  "urca",         # Johansen cointegration test (ca.jo), VECM (cajorls)
  "sandwich",     # Newey-West / HAC and clustered covariance
  "lmtest",       # coeftest, waldtest
  "zoo",          # rolling functions
  "ggplot2",      # plots
  "scales",       # plot formatting
  "officer",      # Word document assembly
  "flextable"     # Word-ready tables
)

missing_pkgs <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  message("Installing missing packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}
invisible(lapply(required_pkgs, library, character.only = TRUE))

set.seed(20260721)

## ---- 2. File paths ----------------------------------------------------------
DATA_DIR   <- "C:/Users/acher/research/"
BTC_FILE   <- file.path(DATA_DIR, "btc_22_26.csv")
ETH_FILE   <- file.path(DATA_DIR, "eth_22_26.csv")

OUTPUT_DIR <- file.path(DATA_DIR, "output")
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)
FIG_DIR    <- file.path(OUTPUT_DIR, "figures")
if (!dir.exists(FIG_DIR)) dir.create(FIG_DIR, recursive = TRUE)

REPORT_PATH <- file.path(OUTPUT_DIR, "BTC_ETH_Price_Discovery_Report.docx")

## ---- 3. Timezone assumption --------------------------------------------------
# ASSUMPTION: the minute-of-day column headers ("0:00:00", "0:01:00", ...) are
# on a fixed reference clock with NO daylight-saving shifts (typical for
# exchange-exported data, usually UTC). Every timestamp below is built and
# manipulated with tz = "UTC" so DST transitions never create duplicate or
# missing minutes. If your raw data is actually stamped in US/Eastern local
# exchange time, you will want to re-express DAY_TZ and the session
# boundaries in section 5 below.
DAY_TZ <- "UTC"

## ---- 4. Hypothesis 1: rolling price-discovery window -----------------------
H1_WINDOW_DAYS       <- 5    # trading days of 1-minute data per rolling VAR/VECM fit
H1_STEP_DAYS         <- 1    # step size between windows (1 = daily rolling)
H1_VAR_MAXLAG        <- 5    # max VAR lag order (minutes)
H1_DY_HORIZON        <- 10   # forecast horizon (minutes) for the Diebold-Yilmaz GFEVD
H1_VOL_LOOKBACK_DAYS <- 180  # trailing window used to set Low/Med/High RV tercile cutoffs
# NOTE ON RUNTIME: H1_STEP_DAYS = 1 over ~1,600+ calendar days (2022-2026)
# means ~1,600 rolling VAR + Johansen fits -- the slowest stage of the
# pipeline. Increase H1_STEP_DAYS (e.g., to 5) for a much faster first pass
# while you're checking that everything runs end to end.

## ---- 5. Hypothesis 2: trading-session definitions (UTC hours) --------------
# Conventional FX/crypto session windows in UTC (half-open [h, h+1) buckets).
# Sessions intentionally overlap (e.g., US_Europe_Overlap sits inside both
# European and US) and are analyzed as separate, non-exclusive tags.
SESSION_DEFS <- list(
  Asian              = 0:7,
  European           = 7:15,
  US                 = 12:19,
  US_Europe_Overlap  = 12:15
)

## ---- 6. Hypothesis 3: extreme-move thresholds and horizons -----------------
H3_PCTILES       <- c(`p99` = 0.99, `p995` = 0.995, `p999` = 0.999)
H3_HORIZONS      <- c(1, 5, 15, 30)   # minutes ahead, cumulative return
H3_RV_WINDOW_MIN <- 30                # trailing window (minutes) for the RV control

## ---- 7. Combined framework: local projections -------------------------------
LP_HORIZONS <- c(1, 2, 5, 10, 15, 30, 60)  # minutes ahead
LP_PCTILE   <- 0.99                        # "extreme shock" cutoff for the headline LP

cat("Config loaded. Data expected at:\n  ", BTC_FILE, "\n  ", ETH_FILE,
    "\nOutputs will be written to:\n  ", OUTPUT_DIR, "\n")
