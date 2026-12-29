# =====================================================================
# Topic: Forecasting (Nahmias, Chapter 2)
#
#   Stationary series : Moving Average, Weighted Moving Average,
#                       Simple Exponential Smoothing, Seasonal Factors
#   Trend series      : Holt's method
#   Seasonal series   : Decomposition with moving averages, Winters' method
#   Box-Jenkins       : AR, MA, ARMA, ARIMA
#
# Forecast error:  e_t = F_t - D_t
# MAD = mean|e_t| ,  MSE = mean(e_t^2) ,  MAPE = mean|e_t / D_t| x 100
#
# Only base R, shiny and readxl are used.
# =====================================================================


# ---------------------------------------------------------------------
# 1) COMMON HELPERS
# ---------------------------------------------------------------------

# Example data, so that the app can be tried without a file.
forecasting_example <- data.frame(
  Period = 1:24,
  Stationary = c(203, 195, 210, 188, 199, 207, 192, 204, 198, 211, 190, 201,
                 206, 194, 200, 209, 187, 202, 196, 208, 193, 205, 199, 203),
  Trend = c(112, 118, 121, 130, 133, 137, 146, 149, 151, 160, 166, 168,
            177, 179, 186, 193, 195, 203, 206, 214, 217, 225, 228, 236),
  Seasonal = c(82, 118, 145, 97, 91, 130, 161, 105, 99, 143, 175, 116,
               108, 155, 192, 125, 116, 170, 206, 137, 126, 181, 224, 147)
)

# Reads .xlsx, .xls or .csv. Handles "," and ";" separated csv files.
fc_read_file <- function(path, name) {
  ext <- tolower(tools::file_ext(name))
  if (ext %in% c("xlsx", "xls")) {
    return(as.data.frame(readxl::read_excel(path)))
  }
  if (ext != "csv") stop("Please upload an .xlsx, .xls or .csv file.")
  first <- readLines(path, n = 1, warn = FALSE)
  if (grepl(";", first, fixed = TRUE)) {
    x <- read.csv(path, sep = ";", dec = ",", check.names = FALSE, fileEncoding = "UTF-8-BOM")
    y <- read.csv(path, sep = ";", dec = ".", check.names = FALSE, fileEncoding = "UTF-8-BOM")
    if (sum(sapply(y, is.numeric)) > sum(sapply(x, is.numeric))) y else x
  } else {
    read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  }
}

# Turns "0.5, 0.3, 0.2" into a numeric vector.
fc_parse_numbers <- function(txt) {
  parts <- trimws(strsplit(txt, "[,; ]+")[[1]])
  suppressWarnings(as.numeric(parts[parts != ""]))
}

# MAD, MSE and MAPE over the periods in idx (zero demand is skipped in MAPE).
fc_errors <- function(d, F, idx) {
  e <- F[idx] - d[idx]
  nz <- d[idx] != 0
  c(MAD = mean(abs(e)), MSE = mean(e^2),
    MAPE = if (any(nz)) mean(abs(e[nz] / d[idx][nz])) * 100 else NA)
}

# Same measures for many parameter sets at once.
# P has one row per period and one column per parameter set.
fc_score <- function(d, P) {
  E <- P - d
  nz <- d != 0
  s <- data.frame(
    MAD = colMeans(abs(E)), MSE = colMeans(E^2),
    MAPE = if (any(nz)) colMeans(abs(E[nz, , drop = FALSE] / d[nz])) * 100 else NA)
  s[!is.finite(as.matrix(s))] <- Inf
  s
}

# Straight line D_t = a + b t fitted to the first k periods.
fc_regression <- function(d, k = length(d)) {
  t <- seq_len(k)
  b <- cov(t, d[t]) / var(t)
  c(a = mean(d[t]) - b * mean(t), b = b)
}

# Season number (1 ... N) of period t.
fc_season <- function(t, N) (t - 1) %% N + 1

# Season length suggested by the highest peak of the autocorrelation
# function, after a linear trend is removed. NA if there is no peak.
fc_detect_season <- function(d) {
  n <- length(d)
  r <- fc_regression(d)
  e <- d - r["a"] - r["b"] * seq_len(n)
  if (var(e) < 1e-9) return(NA)
  L <- floor(n / 2)
  a <- as.numeric(acf(e, lag.max = L + 1, plot = FALSE)$acf)[-1]
  k <- 2:L
  peak <- k[a[k] > a[k - 1] & a[k] >= a[k + 1] & a[k] > 0]
  if (length(peak) == 0) NA else peak[which.max(a[peak])]
}


# ---------------------------------------------------------------------
# 2) METHODS
# Every method returns a list with:
#   F      : one-step forecasts for periods 1 ... n (NA if not available)
#   future : forecasts for periods n+1 ... n+h
#   idx    : periods used in the error measures
#   label  : name of the method with its parameters
#   info   : table of parameters and initial values
#   extra  : additional columns for the period table
#   search : table of the best parameter values (auto mode only)
# ---------------------------------------------------------------------

# --- Weighted moving average. w[1] belongs to the most recent period --
# (equal weights 1/N give the simple moving average)
fc_wma <- function(d, w) {
  n <- length(d)
  N <- length(w)
  F <- rep(NA_real_, n + 1)
  for (t in (N + 1):(n + 1)) F[t] <- sum(w * d[(t - 1):(t - N)])
  F
}

fc_method_ma <- function(d, h, N, auto = FALSE, Nmax = 12, crit = "MAD") {
  n <- length(d)
  search <- NULL
  first <- N + 1
  if (auto) {
    # All N values are compared over the same periods: Nmax+1 ... n
    first <- Nmax + 1
    P <- sapply(1:Nmax, function(k) fc_wma(d, rep(1 / k, k))[first:n])
    P <- matrix(P, ncol = Nmax)
    search <- cbind(N = 1:Nmax, fc_score(d[first:n], P))
    N <- search$N[which.min(search[[crit]])]
    search <- search[order(search[[crit]]), ]
  }
  F <- fc_wma(d, rep(1 / N, N))
  list(F = F[1:n], future = rep(F[n + 1], h), idx = first:n,
       label = paste0("MA(", N, ")"),
       info = data.frame(Parameter = "N (periods in the average)", Value = N),
       search = search)
}

fc_method_wma <- function(d, h, w, auto = FALSE, N = 3, crit = "MAD") {
  n <- length(d)
  search <- NULL
  if (auto) {
    # All weight sets that add up to 1, in steps of 0.05 (0.10 if N > 4)
    m <- if (N <= 4) 20 else 10
    G <- as.matrix(expand.grid(rep(list(0:m), N - 1)))
    G <- G[rowSums(G) <= m, , drop = FALSE]
    G <- unname(cbind(G, m - rowSums(G))) / m
    X <- sapply(1:N, function(i) d[((N + 1):n) - i])
    X <- matrix(X, ncol = N)
    s <- fc_score(d[(N + 1):n], X %*% t(G))
    w <- G[which.min(s[[crit]]), ]
    colnames(G) <- paste0("w", 1:N)
    search <- cbind(as.data.frame(G), s)[order(s[[crit]]), ]
  }
  N <- length(w)
  F <- fc_wma(d, w)
  list(F = F[1:n], future = rep(F[n + 1], h), idx = (N + 1):n,
       label = paste0("WMA(", N, ")"),
       info = data.frame(
         Parameter = paste0("w", 1:N, " (weight of period t-", 1:N, ")"), Value = w),
       search = search)
}

# --- Simple exponential smoothing: F_t = a D_(t-1) + (1-a) F_(t-1) ----
# alpha can be a vector; the result has one column for each alpha.
fc_ses <- function(d, alpha, F1) {
  n <- length(d)
  P <- matrix(F1, n + 1, length(alpha))
  for (t in 1:n) P[t + 1, ] <- alpha * d[t] + (1 - alpha) * P[t, ]
  P
}

fc_method_ses <- function(d, h, alpha, init, auto = FALSE, crit = "MAD") {
  n <- length(d)
  search <- NULL
  F1 <- init$level
  if (auto) {
    g <- seq(0.01, 1, 0.01)
    s <- fc_score(d, fc_ses(d, g, F1)[1:n, , drop = FALSE])
    alpha <- g[which.min(s[[crit]])]
    search <- cbind(alpha = g, s)[order(s[[crit]]), ]
  }
  F <- fc_ses(d, alpha, F1)[, 1]
  list(F = F[1:n], future = rep(F[n + 1], h), idx = 1:n,
       label = paste0("Simple exponential smoothing (alpha = ", alpha, ")"),
       info = rbind(data.frame(Parameter = "alpha", Value = alpha), init$info),
       search = search)
}

# --- Holt's method ----------------------------------------------------
#   S_t = alpha D_t + (1-alpha)(S_(t-1) + G_(t-1))
#   G_t = beta (S_t - S_(t-1)) + (1-beta) G_(t-1)
#   F_(t,t+k) = S_t + k G_t
fc_holt <- function(d, alpha, beta, S0, G0) {
  n <- length(d)
  k <- length(alpha)
  S <- G <- P <- matrix(NA_real_, n, k)
  s <- rep(S0, k)
  g <- rep(G0, k)
  for (t in 1:n) {
    P[t, ] <- s + g
    s_new <- alpha * d[t] + (1 - alpha) * (s + g)
    g <- beta * (s_new - s) + (1 - beta) * g
    s <- s_new
    S[t, ] <- s
    G[t, ] <- g
  }
  list(P = P, S = S, G = G)
}

fc_method_holt <- function(d, h, alpha, beta, init, auto = FALSE, crit = "MAD") {
  n <- length(d)
  search <- NULL
  if (auto) {
    g <- expand.grid(alpha = seq(0.01, 1, 0.01), beta = seq(0, 1, 0.01))
    s <- fc_score(d, fc_holt(d, g$alpha, g$beta, init$level, init$slope)$P)
    best <- which.min(s[[crit]])
    alpha <- g$alpha[best]
    beta <- g$beta[best]
    search <- cbind(g, s)[order(s[[crit]]), ]
  }
  r <- fc_holt(d, alpha, beta, init$level, init$slope)
  list(F = r$P[, 1], future = r$S[n, 1] + (1:h) * r$G[n, 1], idx = 1:n,
       label = paste0("Holt's method (alpha = ", alpha, ", beta = ", beta, ")"),
       info = rbind(data.frame(Parameter = c("alpha", "beta"), Value = c(alpha, beta)),
                    init$info),
       extra = data.frame("Level (S)" = r$S[, 1], "Slope (G)" = r$G[, 1],
                          check.names = FALSE),
       search = search)
}

# --- Seasonal factors, quick and dirty method (no trend) --------------
#   1. mean of all data   2. D_t / mean   3. average for each season
fc_method_factors <- function(d, h, N) {
  n <- length(d)
  used <- (n - floor(n / N) * N + 1):n      # complete seasons only
  m <- mean(d[used])
  f <- as.numeric(tapply(d[used] / m, factor(fc_season(used, N), 1:N), mean))
  F <- rep(NA_real_, n)
  F[used] <- m * f[fc_season(used, N)]
  list(F = F, future = m * f[fc_season(n + 1:h, N)], idx = used,
       label = paste0("Seasonal factors (N = ", N, ")"),
       info = data.frame(
         Parameter = c("N (season length)", "Overall mean", paste("Factor of season", 1:N)),
         Value = c(N, m, f)),
       extra = data.frame("D / mean" = replace(rep(NA_real_, n), used, d[used] / m),
                          check.names = FALSE))
}

# --- Seasonal decomposition with moving averages ----------------------
#   1. centered moving average   2. D_t / CMA_t   3. average for each
#   season, scaled to add up to N   4. deseasonalized series
#   5. regression line on it   6. forecast = line x factor
fc_method_decomposition <- function(d, h, N, fill = TRUE) {
  n <- length(d)
  half <- floor(N / 2)
  w <- if (N %% 2 == 0) c(0.5, rep(1, N - 1), 0.5) / N else rep(1 / N, N)
  cma <- as.numeric(stats::filter(d, w, sides = 2))
  if (fill) {
    ok <- which(!is.na(cma))
    cma[seq_len(min(ok) - 1)] <- mean(cma[head(ok, half)])
    cma[(max(ok) + 1):n] <- mean(cma[tail(ok, half)])
  }
  ratio <- d / cma
  s <- fc_season(1:n, N)
  raw <- as.numeric(tapply(ratio, factor(s, 1:N), mean, na.rm = TRUE))
  f <- raw * N / sum(raw)
  des <- d / f[s]
  r <- unname(fc_regression(des))
  t2 <- n + 1:h
  list(F = (r[1] + r[2] * (1:n)) * f[s],
       future = (r[1] + r[2] * t2) * f[fc_season(t2, N)], idx = 1:n,
       label = paste0("Seasonal decomposition (N = ", N, ")"),
       info = data.frame(
         Parameter = c("N (season length)", "Intercept of the deseasonalized line",
                       "Slope of the deseasonalized line", paste("Factor of season", 1:N)),
         Value = c(N, r, f)),
       extra = data.frame("Centered MA" = cma, "D / CMA" = ratio,
                          "Deseasonalized" = des, check.names = FALSE))
}

# --- Winters' method (multiplicative seasonality) ---------------------
#   S_t = alpha D_t / c_(t-N) + (1-alpha)(S_(t-1) + G_(t-1))
#   G_t = beta (S_t - S_(t-1)) + (1-beta) G_(t-1)
#   c_t = gamma D_t / S_t + (1-gamma) c_(t-N)
#   F_(t,t+k) = (S_t + k G_t) c_(t+k-N)
fc_winters <- function(d, alpha, beta, gamma, S0, G0, c0) {
  n <- length(d)
  N <- length(c0)
  k <- length(alpha)
  S <- G <- C <- P <- matrix(NA_real_, n, k)
  cc <- matrix(c0, N, k)                    # latest factor of each season
  s <- rep(S0, k)
  g <- rep(G0, k)
  for (t in 1:n) {
    j <- fc_season(t, N)
    P[t, ] <- (s + g) * cc[j, ]
    s_new <- alpha * d[t] / cc[j, ] + (1 - alpha) * (s + g)
    g <- beta * (s_new - s) + (1 - beta) * g
    s <- s_new
    cc[j, ] <- gamma * d[t] / s + (1 - gamma) * cc[j, ]
    S[t, ] <- s
    G[t, ] <- g
    C[t, ] <- cc[j, ]
  }
  list(P = P, S = S, G = G, C = C, last = cc)
}

fc_method_winters <- function(d, h, alpha, beta, gamma, init, auto = FALSE, crit = "MAD") {
  n <- length(d)
  N <- length(init$factors)
  search <- NULL
  if (auto) {
    run <- function(g) cbind(g, fc_score(d,
      fc_winters(d, g$alpha, g$beta, g$gamma, init$level, init$slope, init$factors)$P))
    # First a coarse grid (step 0.05), then a fine grid (0.01) around the best
    x <- seq(0, 1, 0.05)
    r1 <- run(expand.grid(alpha = c(0.01, x[-1]), beta = x, gamma = x))
    b <- r1[which.min(r1[[crit]]), ]
    near <- function(v, lo) {
      z <- round(v + (-5:5) / 100, 2)
      z[z >= lo & z <= 1]
    }
    r2 <- run(expand.grid(alpha = near(b$alpha, 0.01), beta = near(b$beta, 0),
                          gamma = near(b$gamma, 0)))
    search <- r2[order(r2[[crit]]), ]
    alpha <- search$alpha[1]
    beta <- search$beta[1]
    gamma <- search$gamma[1]
  }
  r <- fc_winters(d, alpha, beta, gamma, init$level, init$slope, init$factors)
  list(F = r$P[, 1],
       future = (r$S[n, 1] + (1:h) * r$G[n, 1]) * r$last[fc_season(n + 1:h, N), 1],
       idx = 1:n,
       label = paste0("Winters' method (alpha = ", alpha, ", beta = ", beta,
                      ", gamma = ", gamma, ", N = ", N, ")"),
       info = rbind(data.frame(Parameter = c("alpha", "beta", "gamma"),
                               Value = c(alpha, beta, gamma)), init$info),
       extra = data.frame("Level (S)" = r$S[, 1], "Slope (G)" = r$G[, 1],
                          "Factor (c)" = r$C[, 1], check.names = FALSE),
       search = search)
}

# --- Box-Jenkins ------------------------------------------------------
# y_t = c + phi1 y_(t-1) + ... + e_t + theta1 e_(t-1) + ...
# where y is the series after d differences.

# Rule of thumb: the best d gives the smallest standard deviation.
fc_suggest_d <- function(d) {
  s <- c(sd(d), sd(diff(d)), sd(diff(d, differences = 2)))
  which.min(s) - 1
}

fc_arima_fit <- function(d, p, k, q, constant = TRUE) {
  n <- length(d)
  drift <- constant && k == 1
  for (m in c("CSS-ML", "ML", "CSS")) {
    fit <- tryCatch(suppressWarnings(
      if (drift) arima(d, c(p, k, q), xreg = cbind(drift = 1:n), method = m)
      else arima(d, c(p, k, q), include.mean = constant && k == 0, method = m)),
      error = function(e) NULL)
    if (!is.null(fit)) break
  }
  if (is.null(fit)) return(NULL)
  K <- length(fit$coef) + 1                 # estimated parameters + variance
  m <- n - k
  ll <- if (is.na(fit$loglik)) NA else fit$loglik
  aic <- -2 * ll + 2 * K
  fit$measures <- c(AIC = aic,
                    AICc = if (m - K - 1 > 0) aic + 2 * K * (K + 1) / (m - K - 1) else Inf,
                    BIC = -2 * ll + K * log(m))
  fit$drift <- drift
  fit
}

fc_method_arima <- function(d, h, p, k, q, constant = TRUE, auto = FALSE,
                            type = "ARIMA", pmax = 3, qmax = 3, crit = "AICc") {
  n <- length(d)
  search <- NULL
  if (auto) {
    k <- if (type == "ARIMA") fc_suggest_d(d) else 0
    g <- switch(type,
      AR = expand.grid(p = 1:pmax, q = 0),
      MA = expand.grid(p = 0, q = 1:qmax),
      ARMA = expand.grid(p = 1:pmax, q = 1:qmax),
      ARIMA = expand.grid(p = 0:pmax, q = 0:qmax))
    m <- t(sapply(seq_len(nrow(g)), function(i) {
      f <- fc_arima_fit(d, g$p[i], k, g$q[i], constant)
      if (is.null(f)) c(AIC = Inf, AICc = Inf, BIC = Inf) else f$measures
    }))
    search <- data.frame(p = g$p, d = k, q = g$q, m)
    search <- search[order(search[[crit]]), ]
    search <- search[is.finite(search[[crit]]), ]
    if (nrow(search) == 0) return(NULL)
    p <- search$p[1]
    q <- search$q[1]
  }
  fit <- fc_arima_fit(d, p, k, q, constant)
  if (is.null(fit)) return(NULL)
  pr <- if (fit$drift) predict(fit, h, newxreg = cbind(drift = n + 1:h)) else predict(fit, h)
  est <- fit$coef
  coef <- NULL
  if (length(est) > 0) {
    se <- suppressWarnings(sqrt(diag(fit$var.coef)))
    nm <- names(est)
    nm <- sub("^ar", "phi", nm)
    nm <- sub("^ma", "theta", nm)
    nm[nm == "intercept"] <- "mean"
    z <- est / se
    coef <- data.frame(Parameter = nm, Estimate = est, "Std. error" = se,
                       "z value" = z, "p value" = 2 * pnorm(-abs(z)), check.names = FALSE)
  }
  res <- as.numeric(fit$residuals)
  idx <- (k + 1):n
  L <- max(min(10, floor(length(idx) / 5)), p + q + 1)
  lb <- Box.test(res[idx], lag = L, type = "Ljung-Box", fitdf = p + q)
  F <- d - res
  F[seq_len(k)] <- NA
  name <- switch(type, AR = paste0("AR(", p, ")"), MA = paste0("MA(", q, ")"),
                 ARMA = paste0("ARMA(", p, ",", q, ")"),
                 ARIMA = paste0("ARIMA(", p, ",", k, ",", q, ")"))
  se_f <- as.numeric(pr$se)
  list(F = F, future = as.numeric(pr$pred), idx = idx, label = paste("Box-Jenkins", name),
       lower = as.numeric(pr$pred) - 1.96 * se_f, upper = as.numeric(pr$pred) + 1.96 * se_f,
       info = data.frame(
         Parameter = c("Residual variance", "AIC", "AICc", "BIC",
                       paste0("Ljung-Box p value (lag ", L, ")")),
         Value = c(fit$sigma2, fit$measures, lb$p.value)),
       coef = coef, residuals = res[idx], k = k, search = search)
}


# ---------------------------------------------------------------------
# 3) SCREEN (UI)
# group is "stationary", "trend", "seasonal" or "boxjenkins"
# ---------------------------------------------------------------------
fc_methods <- list(
  stationary = c("Moving average" = "ma", "Weighted moving average" = "wma",
                 "Simple exponential smoothing" = "ses",
                 "Seasonal factors (quick and dirty)" = "factors"),
  trend      = c("Holt's method (double exponential smoothing)" = "holt"),
  seasonal   = c("Seasonal decomposition with moving averages" = "decomposition",
                 "Winters' method" = "winters"),
  boxjenkins = c("AR(p)" = "AR", "MA(q)" = "MA", "ARMA(p,q)" = "ARMA",
                 "ARIMA(p,d,q)" = "ARIMA")
)

forecasting_ui <- function(id, group) {
  ns <- NS(id)
  # Shows its content only for the given methods (and mode)
  only <- function(methods, ..., mode = NULL) {
    cond <- paste0("['", paste(methods, collapse = "','"), "'].indexOf(input.method) >= 0")
    if (!is.null(mode)) cond <- paste0(cond, " && input.mode == '", mode, "'")
    conditionalPanel(condition = cond, ns = ns, ...)
  }

  parameters <- switch(group,
    stationary = tagList(
      only("ma", mode = "manual", numericInput(ns("N"), "N (number of past periods)", 3, 1, step = 1)),
      only("ma", mode = "auto", numericInput(ns("Nmax"), "Largest N to try", 8, 2, step = 1)),
      only("wma", mode = "manual",
           textInput(ns("w"), "Weights, most recent period first", "0.5, 0.3, 0.2")),
      only("wma", mode = "auto",
           numericInput(ns("Nw"), "Number of weights (2 to 6)", 3, 2, 6, step = 1)),
      only("ses", mode = "manual", sliderInput(ns("alpha"), "alpha", 0.01, 1, 0.2, 0.01))),
    trend = only("holt", mode = "manual",
      sliderInput(ns("alpha"), "alpha (level)", 0.01, 1, 0.2, 0.01),
      sliderInput(ns("beta"), "beta (slope)", 0, 1, 0.1, 0.01)),
    seasonal = only("winters", mode = "manual",
      sliderInput(ns("alpha"), "alpha (level)", 0.01, 1, 0.2, 0.01),
      sliderInput(ns("beta"), "beta (slope)", 0, 1, 0.1, 0.01),
      sliderInput(ns("gamma"), "gamma (seasonal factors)", 0, 1, 0.1, 0.01)),
    boxjenkins = tagList(
      only(c("AR", "ARMA", "ARIMA"), mode = "manual", numericInput(ns("p"), "p (AR order)", 1, 0, 5, 1)),
      only("ARIMA", mode = "manual", numericInput(ns("d"), "d (number of differences)", 1, 0, 2, 1)),
      only(c("MA", "ARMA", "ARIMA"), mode = "manual", numericInput(ns("q"), "q (MA order)", 1, 0, 5, 1)),
      only(c("AR", "ARMA", "ARIMA"), mode = "auto", numericInput(ns("pmax"), "Largest p to try", 3, 1, 5, 1)),
      only(c("MA", "ARMA", "ARIMA"), mode = "auto", numericInput(ns("qmax"), "Largest q to try", 3, 1, 5, 1)),
      checkboxInput(ns("constant"), "Include a constant (mean, or drift if d = 1)", TRUE))
  )

  season_methods <- c("factors", "decomposition", "winters")
  season <- if (group %in% c("stationary", "seasonal")) tagList(
    only(season_methods,
         radioButtons(ns("season_mode"), "Season length N",
                      c("Enter manually" = "manual",
                        "Detect from the autocorrelation" = "auto")),
         conditionalPanel("input.season_mode == 'manual'", ns = ns,
                          numericInput(ns("season_N"), "Periods in one season", 4, 2, step = 1))),
    if (group == "seasonal") only("decomposition",
         checkboxInput(ns("fill"), "Fill the missing centered averages at both ends", TRUE)))

  init_methods <- c("ses", "holt", "winters")
  initial <- if (group != "boxjenkins") only(init_methods,
    radioButtons(ns("init"), "Initial values",
                 c("Fit a regression line" = "regression", "Enter manually" = "manual")),
    conditionalPanel("input.init == 'regression'", ns = ns,
      numericInput(ns("base"), "Periods used in the regression (empty = all)", NA, 2, step = 1)),
    conditionalPanel("input.init == 'manual'", ns = ns,
      numericInput(ns("S0"), if (group == "stationary") "Initial level (forecast of period 1)"
                   else "Initial level S0 (at period 0)", 100),
      if (group != "stationary") numericInput(ns("G0"), "Initial slope G0", 0),
      if (group == "seasonal")
        textInput(ns("c0"), "Initial seasonal factors (empty = from the data)", "")))

  mode <- radioButtons(ns("mode"), "How should the parameters be chosen?",
                       c("I will enter them" = "manual", "Find the best values" = "auto"))
  criterion <- conditionalPanel("input.mode == 'auto'", ns = ns,
    selectInput(ns("criterion"), "Choose the best by",
                if (group == "boxjenkins") c("AICc", "AIC", "BIC") else c("MAD", "MSE", "MAPE")))

  sidebarLayout(
    sidebarPanel(
      fileInput(ns("file"), "Upload an Excel or csv file", accept = c(".xlsx", ".xls", ".csv")),
      actionLink(ns("example"), "Use the example data"),
      p(em(textOutput(ns("source"), inline = TRUE))),
      selectInput(ns("column"), "Series to forecast", choices = NULL),
      hr(),
      selectInput(ns("method"), "Method", fc_methods[[group]]),
      only(setdiff(fc_methods[[group]], c("factors", "decomposition")), mode, criterion),
      parameters, season, initial,
      hr(),
      numericInput(ns("h"), "Number of future periods to forecast", 4, 1, 60, 1)
    ),
    mainPanel(
      h4(textOutput(ns("title"))),
      plotOutput(ns("plot"), height = "360px"),
      fluidRow(
        column(6, h4("Forecasts"), tableOutput(ns("future"))),
        column(6, h4("Error measures"), tableOutput(ns("errors")))),
      if (group == "boxjenkins") tagList(
        h4("ACF and PACF of the series"),
        textOutput(ns("d_note")),
        plotOutput(ns("acf"), height = "280px"),
        h4("Parameter estimates"),
        tableOutput(ns("coef"))),
      h4(if (group == "boxjenkins") "Model fit" else "Parameters and initial values"),
      tableOutput(ns("info")),
      if (group == "boxjenkins") tagList(
        h4("ACF of the residuals"),
        p("For a good model the bars stay inside the dashed lines and the Ljung-Box p value is above 0.05."),
        plotOutput(ns("res_acf"), height = "240px")),
      uiOutput(ns("search_title")),
      tableOutput(ns("search")),
      h4("Calculations by period"),
      tableOutput(ns("periods"))
    )
  )
}


# ---------------------------------------------------------------------
# 4) CALCULATIONS (SERVER)
# ---------------------------------------------------------------------

# One data store is shared by all forecasting pages,
# so the file is uploaded only once.
forecasting_store <- function() reactiveValues(data = NULL, name = NULL)

forecasting_server <- function(id, group, store) {
  moduleServer(id, function(input, output, session) {

    # --- Data ----------------------------------------------------------
    observeEvent(input$file, {
      x <- tryCatch(fc_read_file(input$file$datapath, input$file$name), error = function(e) e)
      if (inherits(x, "error")) {
        showNotification(paste("The file could not be read:", conditionMessage(x)), type = "error")
      } else if (!any(sapply(x, is.numeric))) {
        showNotification("The file has no numeric column.", type = "error")
      } else {
        store$data <- x
        store$name <- input$file$name
      }
    })

    observeEvent(input$example, {
      store$data <- forecasting_example
      store$name <- "example data"
    })

    observeEvent(store$data, {
      cols <- names(store$data)[sapply(store$data, is.numeric)]
      # In the example data every page starts with the matching series
      wanted <- switch(group, stationary = "Stationary", trend = "Trend",
                       seasonal = "Seasonal", boxjenkins = "Trend")
      sel <- if (identical(store$name, "example data")) wanted else tail(cols, 1)
      updateSelectInput(session, "column", choices = cols, selected = sel)
    })

    output$source <- renderText({
      if (is.null(store$data)) "No data yet."
      else paste0("Current data: ", store$name, " (", nrow(store$data), " rows)")
    })

    demand <- reactive({
      validate(need(store$data, "Upload a file or use the example data to start."))
      req(input$column %in% names(store$data))
      x <- as.numeric(store$data[[input$column]])
      ok <- which(!is.na(x))
      validate(need(length(ok) >= 4, "The series needs at least 4 observations."))
      x <- x[min(ok):max(ok)]
      validate(need(!anyNA(x), "The series has empty cells in the middle. Please fill them in."))
      x
    })

    # --- Input checks ---------------------------------------------------
    whole <- function(x, lo, hi, name) {
      validate(need(isTRUE(x >= lo && x <= hi && x == round(x)),
                    paste0(name, " must be a whole number between ", lo, " and ", hi, ".")))
      x
    }

    season_length <- function(d) {
      hi <- floor(length(d) / 2)
      if (input$season_mode == "auto") {
        N <- if (length(d) >= 6) fc_detect_season(d) else NA
        validate(need(!is.na(N), "No season was detected. Please enter the season length."))
        N
      } else whole(input$season_N, 2, hi, "The season length (at least 2 full seasons are needed)")
    }

    # Initial level, slope and seasonal factors
    initial_values <- function(d, method, N = NULL) {
      n <- length(d)
      if (input$init == "regression") {
        k <- if (is.na(input$base)) n else whole(input$base, 2, n, "The number of regression periods")
        if (!is.null(N)) {
          validate(need(k >= N, "The regression needs at least one full season."))
          k <- floor(k / N) * N             # full seasons only
        }
        r <- fc_regression(d, k)
        S0 <- r[["a"]]
        G0 <- r[["b"]]
        info <- data.frame(Parameter = c(paste0("Regression intercept (periods 1-", k, ")"),
                                         "Regression slope"), Value = c(S0, G0))
      } else {
        validate(need(is.finite(input$S0), "Please enter the initial level."))
        S0 <- input$S0
        G0 <- 0
        if (method != "ses") {
          validate(need(is.finite(input$G0), "Please enter the initial slope."))
          G0 <- input$G0
        }
        k <- if (is.null(N)) n else floor(n / N) * N
        info <- NULL
      }
      if (method == "ses") {
        # There is no slope in this method: F1 is the line at period 1
        return(list(level = S0 + G0, info = rbind(info,
          data.frame(Parameter = "Initial forecast F1", Value = S0 + G0))))
      }
      info <- data.frame(Parameter = c("Initial level S0", "Initial slope G0"), Value = c(S0, G0))
      if (is.null(N)) return(list(level = S0, slope = G0, info = info))

      given <- if (input$init == "manual") fc_parse_numbers(input$c0) else numeric(0)
      if (length(given) > 0) {
        validate(need(length(given) == N && all(is.finite(given)) && all(given > 0),
                      paste("Please enter", N, "positive seasonal factors.")))
        f <- given
      } else {
        line <- S0 + G0 * (1:k)
        validate(need(all(line > 0),
          "The initial level and slope give a negative line. Please change the initial values."))
        f <- as.numeric(tapply(d[1:k] / line, factor(fc_season(1:k, N), 1:N), mean))
        f <- f * N / sum(f)
      }
      list(level = S0, slope = G0, factors = f, info = rbind(info,
        data.frame(Parameter = paste("Initial factor of season", 1:N), Value = f)))
    }

    # --- Run the chosen method ------------------------------------------
    result <- reactive({
      d <- demand()
      n <- length(d)
      m <- input$method
      h <- whole(input$h, 1, 60, "The number of future periods")
      auto <- input$mode == "auto"
      crit <- input$criterion
      if (m %in% c("factors", "decomposition", "winters")) {
        validate(need(all(d > 0), "Seasonal methods need demand values greater than zero."))
      }
      if (auto && identical(crit, "MAPE")) {
        validate(need(any(d != 0), "MAPE cannot be computed because all values are zero."))
      }
      r <- switch(m,
        ma = if (auto) {
          fc_method_ma(d, h, 1, TRUE, whole(input$Nmax, 2, n - 1, "The largest N"), crit)
        } else fc_method_ma(d, h, whole(input$N, 1, n - 1, "N")),
        wma = if (auto) {
          fc_method_wma(d, h, NULL, TRUE,
                        whole(input$Nw, 2, min(6, n - 1), "The number of weights"), crit)
        } else {
          w <- fc_parse_numbers(input$w)
          validate(
            need(length(w) > 0 && all(is.finite(w)) && all(w >= 0),
                 "Weights must be non-negative numbers separated by commas, e.g. 0.5, 0.3, 0.2"),
            need(length(w) < n, "There are more weights than past periods."))
          validate(need(abs(sum(w) - 1) < 0.001,
                        paste0("The weights must add up to 1 (now ", round(sum(w), 3), ").")))
          fc_method_wma(d, h, w)
        },
        ses = fc_method_ses(d, h, input$alpha, initial_values(d, "ses"), auto, crit),
        factors = fc_method_factors(d, h, season_length(d)),
        holt = fc_method_holt(d, h, input$alpha, input$beta, initial_values(d, "holt"), auto, crit),
        decomposition = fc_method_decomposition(d, h, season_length(d), input$fill),
        winters = fc_method_winters(d, h, input$alpha, input$beta, input$gamma,
                                    initial_values(d, "winters", season_length(d)), auto, crit),
        {
          validate(need(n >= 10, "Box-Jenkins models need at least 10 observations."),
                   need(var(d) > 0, "The series is constant."))
          p <- q <- k <- 0
          pmax <- qmax <- 1
          has_p <- m != "MA"
          has_q <- m != "AR"
          lo <- if (m == "ARIMA") 0 else 1
          if (auto) {
            if (has_p) pmax <- whole(input$pmax, 1, 5, "The largest p")
            if (has_q) qmax <- whole(input$qmax, 1, 5, "The largest q")
          } else {
            if (has_p) p <- whole(input$p, lo, 5, "p")
            if (has_q) q <- whole(input$q, lo, 5, "q")
            if (m == "ARIMA") k <- whole(input$d, 0, 2, "d")
            validate(need(n - k > p + q + 3, "The series is too short for this model."))
          }
          x <- fc_method_arima(d, h, p, k, q, input$constant, auto, m, pmax, qmax, crit)
          validate(need(x, "This model could not be estimated. Please try other orders."))
          x
        })
      r$d <- d
      r$h <- h
      r$errors <- fc_errors(d, r$F, r$idx)
      validate(need(all(is.finite(r$future)),
                    "These parameters do not give a valid forecast. Please change them."))
      r
    })

    # --- Outputs ----------------------------------------------------------
    output$title <- renderText({
      r <- result()
      paste0(r$label, "  -  next-period forecast: ", round(r$future[1], 2))
    })

    output$plot <- renderPlot({
      r <- result()
      n <- length(r$d)
      t2 <- n + seq_len(r$h)
      plot(1:n, r$d, type = "o", pch = 19, col = "grey30", xlim = c(1, n + r$h),
           ylim = extendrange(c(r$d, r$F, r$future, r$lower, r$upper), f = c(0.04, 0.18)),
           xlab = "Period", ylab = input$column, main = r$label)
      if (!is.null(r$lower)) {
        polygon(c(t2, rev(t2)), c(r$lower, rev(r$upper)), col = "#F3DDD2", border = NA)
      }
      lines(1:n, r$F, type = "o", pch = 17, lty = 2, col = "#2F6FB0")
      lines(t2, r$future, type = "o", pch = 17, cex = 1.3, col = "#B4501E")
      abline(v = n + 0.5, lty = 3, col = "grey60")
      band <- !is.null(r$lower)
      legend("topleft", bty = "n", horiz = TRUE,
             legend = c("Actual", "One-step / fitted", "Future forecast", if (band) "95% interval"),
             col = c("grey30", "#2F6FB0", "#B4501E", if (band) "#F3DDD2"),
             pch = c(19, 17, 17, if (band) 15), lty = c(1, 2, 1, if (band) NA))
    })

    output$future <- renderTable({
      r <- result()
      x <- data.frame(Period = as.integer(length(r$d) + seq_len(r$h)), Forecast = r$future)
      if (!is.null(r$lower)) {
        x[["Lower 95%"]] <- r$lower
        x[["Upper 95%"]] <- r$upper
      }
      x
    })

    output$errors <- renderTable({
      r <- result()
      data.frame("Measure" = c("MAD", "MSE", "MAPE (%)"), "Value" = unname(r$errors),
                 "Periods evaluated" = paste0(min(r$idx), "-", max(r$idx)),
                 check.names = FALSE)
    }, digits = 3)

    output$info <- renderTable({
      x <- result()$info
      x$Value <- sapply(x$Value, function(v) format(round(v, 4), scientific = FALSE))
      x
    }, align = "lr")

    output$search_title <- renderUI({
      s <- result()$search
      if (!is.null(s)) h4(paste0("Best parameter values (top ", min(10, nrow(s)), ")"))
    })

    output$search <- renderTable({
      s <- result()$search
      req(s)
      for (v in intersect(names(s), c("N", "p", "d", "q"))) s[[v]] <- as.integer(s[[v]])
      head(s, 10)
    })

    output$periods <- renderTable({
      r <- result()
      x <- data.frame("Period" = seq_along(r$d), "Demand (D)" = r$d, check.names = FALSE)
      if (!is.null(r$extra)) x <- cbind(x, r$extra)
      x[["Forecast (F)"]] <- r$F
      x[["Error (e = F - D)"]] <- r$F - r$d
      x
    }, na = "")

    if (group == "boxjenkins") {
      output$d_note <- renderText({
        d <- demand()
        s <- fc_suggest_d(d)
        k <- result()$k
        paste0("Differences used in this model: d = ", k, ". Suggested by the smallest ",
               "standard deviation rule: d = ", s, ".",
               if (s > k) " The series may not be stationary; consider ARIMA with this d." else "")
      })

      output$acf <- renderPlot({
        r <- result()
        y <- if (r$k > 0) diff(r$d, differences = r$k) else r$d
        validate(need(var(y) > 1e-9, "The differenced series is constant."))
        name <- if (r$k > 0) paste0("series after ", r$k, " difference(s)") else "original series"
        par(mfrow = c(1, 2))
        a <- acf(y, plot = FALSE)
        a$acf <- a$acf[-1, , , drop = FALSE]        # lag 0 is always 1
        a$lag <- a$lag[-1, , , drop = FALSE]
        plot(a, main = paste("ACF,", name), ylim = c(-1, 1))
        pacf(y, main = paste("PACF,", name), ylim = c(-1, 1))
      })

      output$coef <- renderTable({
        x <- result()$coef
        validate(need(x, "This model has no parameters to estimate."))
        x
      }, digits = 4)

      output$res_acf <- renderPlot({
        a <- acf(result()$residuals, plot = FALSE)
        a$acf <- a$acf[-1, , , drop = FALSE]
        a$lag <- a$lag[-1, , , drop = FALSE]
        plot(a, main = "", ylim = c(-1, 1))
      })
    }
  })
}
