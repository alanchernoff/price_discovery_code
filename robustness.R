## =============================================================================
## JRFM-4511093 -- Regenerate Table 8 (predictability) and the FDR-adjustment
## table only. Small, focused re-run to check against the version already in
## the manuscript/robustness report.
##
## Fix included: the version of this code embedded in the full robustness
## pipeline stripped NA returns (which mark >1-minute data gaps) BEFORE
## computing the k-step-ahead forward return and the 30-minute trailing RV.
## That collapses the time axis across gaps, so a forward-sum or trailing-RV
## window can silently splice together two returns that are not actually
## adjacent in time. This version keeps gaps in place and lets NA propagate
## through the window sums (no na.rm), so any window touching a gap is
## correctly dropped instead of silently contaminated. Given how few gaps are
## in this dataset, this should move the numbers only slightly -- if your
## figures still don't match a prior table, the remaining gap is more likely
## a HAC-kernel/prewhitening or rounding difference from whatever produced
## that prior table, not this mechanism.
## =============================================================================

setwd("C:/Users/acher/research/")
BTC_FILE <- "btc_22_26.csv"
ETH_FILE <- "eth_22_26.csv"
OUT_DOCX <- "Table8_and_FDR_Recheck.docx"

suppressMessages({
  library(sandwich)
  library(lmtest)
  library(officer)
  library(flextable)
})
set_flextable_defaults(font.size = 9, theme_fun = theme_vanilla)

## ---- Load and merge (same reader as the full pipeline) -------------------
read_wide_price_file <- function(path) {
  df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  dates <- as.Date(df[[1]], format = "%m/%d/%Y")  # positional: robust to a blank header cell
  if (length(dates) == 0 || any(is.na(dates))) {
    dates2 <- as.Date(df[[1]], format = "%Y-%m-%d")
    if (length(dates) == 0) dates <- dates2 else dates[is.na(dates)] <- dates2[is.na(dates)]
  }
  if (any(is.na(dates))) stop("Could not parse all dates in ", path)
  time_cols <- colnames(df)[-1]
  sec_of_day <- sapply(strsplit(time_cols, ":"), function(p) { p <- as.integer(p); p[1]*3600 + p[2]*60 + ifelse(length(p) >= 3, p[3], 0) })
  ord <- order(sec_of_day)
  price_mat <- as.matrix(df[, -1, drop = FALSE])[, ord, drop = FALSE]
  storage.mode(price_mat) <- "double"
  n_days <- nrow(df); n_t <- length(time_cols)
  ts_vec <- as.POSIXct(rep(dates, each = n_t), tz = "UTC") + rep(sec_of_day[ord], times = n_days)
  out <- data.frame(timestamp = ts_vec, price = as.vector(t(price_mat)))
  out <- out[order(out$timestamp), ]
  out <- out[!is.na(out$price), ]
  rownames(out) <- NULL
  out
}

cat("Reading and merging price files...\n")
btc <- read_wide_price_file(BTC_FILE)
eth <- read_wide_price_file(ETH_FILE)
m <- merge(btc, eth, by = "timestamp", suffixes = c("_BTC", "_ETH"))
m <- m[order(m$timestamp), ]
m$logP_BTC <- log(m$price_BTC); m$logP_ETH <- log(m$price_ETH)
dt <- as.numeric(diff(m$timestamp), units = "mins")
gap <- c(FALSE, dt > 1.0001)
m$r_BTC <- c(NA, diff(m$logP_BTC)); m$r_BTC[gap] <- NA
m$r_ETH <- c(NA, diff(m$logP_ETH)); m$r_ETH[gap] <- NA
cat("Merged panel:", nrow(m), "one-minute observations,",
    format(min(m$timestamp)), "to", format(max(m$timestamp)), "\n")
cat("Flagged gap returns: BTC =", sum(gap & is.na(m$r_BTC)), ", ETH =", sum(gap & is.na(m$r_ETH)), "\n\n")

## ---- Gap-aware predictability regression (the fix) ------------------------
## r must be the FULL, chronologically-ordered return vector, gaps left as NA.
predictability_reg <- function(r, k) {
  n <- length(r)
  absr <- abs(r)
  RV30 <- rep(NA_real_, n)
  for (t in 31:n) RV30[t] <- sum(r[(t - 30):(t - 1)]^2)          # no na.rm: NA propagates across gaps
  fwd <- rep(NA_real_, n)
  for (t in 1:(n - k)) fwd[t] <- sum(r[(t + 1):(t + k)])          # no na.rm: NA propagates across gaps
  keep <- !is.na(fwd) & !is.na(absr) & !is.na(RV30)
  if (sum(keep) < 30) return(NULL)
  df <- data.frame(fwd = fwd[keep], x = absr[keep], RV30 = RV30[keep])
  fit <- lm(fwd ~ x + RV30, data = df)
  hac <- coeftest(fit, vcov = NeweyWest(fit, lag = k, prewhite = FALSE))
  list(est = hac["x", "Estimate"], se = hac["x", "Std. Error"],
       t = hac["x", "t value"], p = hac["x", "Pr(>|t|)"], n = sum(keep))
}

## ---- Table 8: r_(t+k) ~ |r_t| + RV_t^(30), coefficient on |r_t| -----------
cat("Computing Table 8...\n")
horizons <- c(1, 5, 15, 30)
table8 <- data.frame()
for (asset in c("BTC", "ETH")) {
  r <- if (asset == "BTC") m$r_BTC else m$r_ETH
  for (k in horizons) {
    res <- predictability_reg(r, k)
    if (!is.null(res)) {
      table8 <- rbind(table8, data.frame(
        Asset = asset, Horizon = k, Estimate = res$est, SE = res$se, t = res$t, p = res$p, N = res$n
      ))
    }
  }
}
print(table8)

## ---- FDR (Benjamini-Hochberg) adjustment within the Table 8 family -------
cat("\nComputing FDR adjustment...\n")
table8$p_BH <- p.adjust(table8$p, method = "BH")
fdr_table <- table8[, c("Asset", "Horizon", "p", "p_BH")]
colnames(fdr_table) <- c("Asset", "Horizon", "p_raw", "p_BH")
print(fdr_table)

## ---- Word output -----------------------------------------------------------
doc <- read_docx()
doc <- body_add_par(doc, "Table 8 and FDR-Adjustment Recheck", style = "heading 1")
doc <- body_add_par(doc, paste("Generated:", format(Sys.time()), "| Sample:",
                               format(min(m$timestamp)), "to", format(max(m$timestamp))), style = "Normal")

t8_display <- table8[, c("Asset","Horizon","Estimate","SE","t","p","N")]
for (cn in c("Estimate","SE","t","p")) t8_display[[cn]] <- round(t8_display[[cn]], 4)
ft8 <- flextable(t8_display)
ft8 <- set_caption(ft8, "Table 8. r_(t+k) ~ |r_t| + RV_t coefficient on |r_t|, by asset and horizon.")
ft8 <- autofit(ft8)
doc <- body_add_flextable(doc, ft8)
doc <- body_add_par(doc, "", style = "Normal")

fdr_display <- fdr_table
fdr_display$p_raw <- round(fdr_display$p_raw, 4)
fdr_display$p_BH <- round(fdr_display$p_BH, 4)
ftF <- flextable(fdr_display)
ftF <- set_caption(ftF, "Table 21. Table 8 coefficients: raw vs. Benjamini-Hochberg FDR-adjusted p-values.")
ftF <- autofit(ftF)
doc <- body_add_flextable(doc, ftF)

print(doc, target = OUT_DOCX)
cat("\nDone. Results written to", OUT_DOCX, "\n")
