# SCOV screening for right-censored survival outcomes in multiple studies
#
# Dependency: survival. Install once with install.packages("survival") if needed.
# Usage:
#   source("SCOV.R")
#   fit <- SCOV(datlist, alpha = 0.05)
#   fit$index                       # retained feature indices, starting at 1
#   fit$selected                    # retained feature names
#   fit$within                      # signed statistics, p features by K studies
#   fit$omega                       # sum of squares for each feature
#   fit$threshold                   # upper alpha quantile of chi-square(K)
#   fit$ranking                     # indices in decreasing score order, omitting NA
#   head(fit$omega[fit$ranking])    # largest aggregate scores
# Run Rscript SCOV.R for a standalone example. Sourcing only defines functions.
#
# datlist is a list of K numeric matrices or data frames, one per study.
# Each row represents one subject. Columns, in order, are
#   1   observed follow-up time Y
#   2   event indicator delta (1 = event, 0 = right censored)
#   3+  the same p features in each study
# Study sizes may differ. Use unique feature names in every study, or leave
# all features unnamed and supply them in the same order throughout. Unnamed
# features are labeled X1, ..., Xp in the output.
# Indices refer to the feature block of the first study. Feature j is in
# column j + 2 of that study. No records are pooled across studies.

SCOV <- function(datlist, alpha = 0.05) {
  if (!is.list(datlist) || is.data.frame(datlist) || !length(datlist))
    stop("Supply a nonempty list of study matrices or data frames.")

  scov.list <- lapply(datlist, cross.within)
  cross.aggregate(scov.list, alpha = alpha)
}

# 1. Within-study statistics
# Compute the two Kaplan-Meier curves only once per study.
ycomp <- function(Y, delta) {
  survt <- survival::survfit(survival::Surv(Y, delta) ~ 1)
  survc <- survival::survfit(survival::Surv(Y, delta == 0) ~ 1)

  # S(Y) includes jumps at Y. G(Y-) includes only jumps strictly before Y.
  it <- findInterval(Y, survt$time)
  ic <- findInterval(Y, survc$time, left.open = TRUE)
  sy.est <- c(1, survt$surv)[it + 1L]
  gy.est <- c(1, survc$surv)[ic + 1L]
  if (any(gy.est <= 0))
    stop("The estimated censoring survival G(Y-) must be positive.")

  U <- delta * sy.est / gy.est
  if (all(U == U[1L]))
    stop("The IPCW response is constant. Check the event times and indicators.")
  return(U - mean(U))
}

lightcov <- function(x, y) {
  # y is the centered IPCW response. Both moments use the divisor n.
  prod <- (x - mean(x)) * y
  num <- mean(prod)
  denom <- sqrt(mean((prod - num)^2))
  if (!is.finite(denom) || denom == 0) return(NA_real_)
  return(sqrt(length(x)) * num / denom)
}

cross.within <- function(dat) {
  if (!(is.matrix(dat) || is.data.frame(dat)) || ncol(dat) < 3L || nrow(dat) < 2L)
    stop("Each study needs at least two rows and columns Y, delta and X.")
  if (is.data.frame(dat)) dat <- as.matrix(dat)
  if (!is.numeric(dat) || any(!is.finite(dat)))
    stop("Use numeric data with no missing or infinite values.")

  Y <- dat[, 1L]
  delta <- dat[, 2L]
  if (any(Y < 0) || any(!delta %in% c(0, 1)))
    stop("Y must be nonnegative and delta must be coded 0 or 1.")

  y <- ycomp(Y, delta)
  cols <- seq.int(3L, ncol(dat))
  scores <- vapply(cols, function(j) lightcov(dat[, j], y), numeric(1))
  names(scores) <- colnames(dat)[cols]
  return(scores)
}

# 2. Across-study aggregation and screening
# The center needs only the K vectors returned by cross.within().
# The chi-square upper-tail probability alpha applies to each feature.
# An undefined statistic in any study gives that feature an NA aggregate.
cross.aggregate <- function(scov.list, alpha = 0.05) {
  if (!is.list(scov.list) || is.data.frame(scov.list) || !length(scov.list))
    stop("Supply a nonempty list of within-study score vectors.")
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1)
    stop("alpha must be a number strictly between 0 and 1.")

  # cbind(Y, delta, X) may give every unnamed feature an empty label.
  feature.names <- function(x) {
    nm <- names(x)
    if (is.null(nm) || isTRUE(all(nm == ""))) return(NULL)
    if (anyNA(nm) || any(nm == "") || anyDuplicated(nm))
      stop("Feature names must be unique and complete, or all absent.")
    nm
  }

  K <- length(scov.list)
  p <- length(scov.list[[1L]])
  if (p == 0L) stop("Each study must supply at least one feature statistic.")
  ref <- feature.names(scov.list[[1L]])
  features <- if (is.null(ref)) paste0("X", seq_len(p)) else ref
  studies <- names(scov.list)
  if (is.null(studies)) studies <- paste0("Study", seq_len(K))

  within <- matrix(NA_real_, nrow = p, ncol = K, dimnames = list(features, studies))
  omega <- numeric(p)
  for (k in seq_len(K)) {
    z <- scov.list[[k]]
    if (!is.numeric(z) || !is.null(dim(z)) || length(z) != p)
      stop("Each study must supply a numeric vector of the same positive length.")
    nm <- feature.names(z)
    if (!identical(nm, ref)) {
      if (is.null(nm) || is.null(ref) || !setequal(nm, ref))
        stop("Feature names in study ", k, " do not match study 1.")
      z <- z[ref]
    }

    # Never replace an undefined study statistic with zero or reduce K.
    z[!is.finite(z)] <- NA_real_
    within[, k] <- z
    omega <- omega + z^2
  }
  names(omega) <- features
  if (anyNA(omega))
    warning(sum(is.na(omega)), " feature(s) have undefined statistics. ",
            "Their scores are NA and they are excluded from screening. ",
            "Inspect which(is.na(fit$within), arr.ind = TRUE).", call. = FALSE)

  threshold <- stats::qchisq(alpha, df = K, lower.tail = FALSE)
  index <- unname(which(omega >= threshold))
  list(index = index, selected = features[index], omega = omega,
       within = within, ranking = order(omega, decreasing = TRUE, na.last = NA),
       threshold = threshold, alpha = alpha)
}

# 3. Example with different study sizes and opposite effects of gene1
if (sys.nframe() == 0L) local({
  set.seed(2026)
  make.study <- function(n, beta) {
    X <- matrix(rnorm(n * 10), nrow = n)
    colnames(X) <- paste0("gene", seq_len(ncol(X)))
    T.event <- rexp(n, rate = exp(beta * X[, 1]))
    C <- rexp(n, rate = 0.5)
    cbind(Y = pmin(T.event, C), delta = as.integer(T.event <= C), X)
  }
  datlist <- list(A = make.study(120, 1), B = make.study(150, -1),
                  C = make.study(100, 0))
  fit <- SCOV(datlist)
  print(fit[c("index", "selected", "threshold")])
  print(cbind(fit$within, omega = fit$omega))

  # Equivalent workflow when each study sends only its score vector.
  scov.list <- lapply(datlist, cross.within)
  fit.center <- cross.aggregate(scov.list, alpha = 0.05)
  stopifnot(identical(fit, fit.center),
            isTRUE(all.equal(fit$omega, rowSums(fit$within^2))))
})
