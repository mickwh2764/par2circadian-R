#' Test one series for a rhythm of a fixed period (single-component cosinor)
#'
#' Fits \eqn{y = m + b\cos(2\pi t/P) + c\sin(2\pi t/P)} by least squares and
#' tests \eqn{b = c = 0} with the F test on \eqn{(2, n - 3)} degrees of
#' freedom. For two numerator degrees of freedom the F tail has the closed form
#' \eqn{p = (RSS_{full} / RSS_{null})^{(n-3)/2}}. The p-value is exact when the
#' residuals are independent Gaussian noise; autocorrelated noise makes it
#' anti-conservative, as it does for JTK_CYCLE and Lomb-Scargle.
#'
#' @param x Numeric vector of expression values. Missing values are dropped
#'   together with their times, so uneven sampling is handled.
#' @param times Numeric vector of sampling times, one per value.
#' @param period Period tested, in the units of \code{times}.
#'
#' @return A list with \code{n} (values used), \code{amplitude},
#'   \code{acrophase} (time of peak in \code{[0, period)}, in the units of
#'   \code{times}) and \code{p_value}. All but \code{n} are \code{NA} when fewer
#'   than 4 values remain or the series is constant.
#'
#' @examples
#' t <- seq(0, 46, by = 2)
#' cosinor_test(cos(2 * pi * (t - 6) / 24) + rnorm(24, sd = 0.5), t)
#'
#' @export
cosinor_test <- function(x, times, period = 24) {
  x <- as.numeric(x)
  times <- as.numeric(times)
  if (length(x) != length(times)) {
    stop("x and times must be the same length", call. = FALSE)
  }
  if (!(is.numeric(period) && length(period) == 1L && period > 0)) {
    stop("period must be positive", call. = FALSE)
  }
  if (any(is.infinite(x))) {
    stop("x must not contain infinite values", call. = FALSE)
  }
  keep <- !is.na(x)
  y <- x[keep]
  t <- times[keep]
  n <- length(y)
  out <- list(n = n, amplitude = NA_real_, acrophase = NA_real_, p_value = NA_real_)
  if (n < 4L) {
    return(out)
  }
  if (diff(range(y)) <= 1e-12 * max(abs(y))) {
    return(out)
  }
  rss_null <- sum((y - mean(y))^2)
  w <- 2 * pi * t / period
  design <- cbind(1, cos(w), sin(w))
  singular <- svd(design, nu = 0L, nv = 0L)$d
  if (singular[3L] < 1e-8 * singular[1L]) {
    return(out)
  }
  fit <- stats::lm.fit(design, y)
  rss_full <- sum(fit$residuals^2)
  b <- unname(fit$coefficients[2L])
  c <- unname(fit$coefficients[3L])
  out$amplitude <- sqrt(b^2 + c^2)
  out$acrophase <- (atan2(c, b) * period / (2 * pi)) %% period
  out$p_value <- min(1, max(0, rss_full / rss_null))^((n - 3) / 2)
  out
}

#' Place every gene on two axes: AR(2) persistence and rhythmicity
#'
#' Each gene gets its \eqn{|\lambda|} (as \code{\link{fit_ar2}}) and a cosinor
#' test for a rhythm of \code{period} (see \code{\link{cosinor_test}}), with
#' Benjamini-Hochberg q-values over every gene with a rhythm p-value. The two
#' axes are computed independently, so a gene can have one without the other.
#' Genes are then labelled:
#' \describe{
#'   \item{\code{persistent_rhythmic}}{\eqn{|\lambda| \ge} \code{lambda_cutoff} and \eqn{q <} \code{q_cutoff}}
#'   \item{\code{rhythmic_only}}{\eqn{|\lambda| <} \code{lambda_cutoff} and \eqn{q <} \code{q_cutoff}}
#'   \item{\code{persistent_only}}{\eqn{|\lambda| \ge} \code{lambda_cutoff} and \eqn{q \ge} \code{q_cutoff}}
#'   \item{\code{neither}}{\eqn{|\lambda| <} \code{lambda_cutoff} and \eqn{q \ge} \code{q_cutoff}}
#'   \item{\code{unclassified}}{either metric unavailable (constant series, fewer than 6 values, a missing value inside the series, or a failed AR(2) fit)}
#' }
#'
#' Leading and trailing missing values are trimmed; a gap inside the series
#' leaves \eqn{|\lambda|} unavailable, because the AR(2) lags assume
#' consecutive samples.
#'
#' The labels are threshold summaries, not findings. The axes are not
#' independent: a strong rhythm alone raises \eqn{|\lambda|}, and trends or
#' random walks are "persistent" without being oscillators (check
#' \code{unstable} and \code{root_type}). Autocorrelated noise also passes the
#' rhythm test more often than the nominal rate. \code{neither} means neither
#' test passed, not that the gene is noise.
#'
#' \code{residual_eigenvalue} separates the two: it is \eqn{|\lambda|} of the
#' AR(2) errors once a wave of \code{period} is fitted jointly with them
#' (cosinor with AR(2) errors, feasible GLS), i.e. how long departures from the
#' fitted rhythm persist. It is unchanged by adding any wave of that period to
#' a series, so rhythm strength alone cannot raise it. It needs at least 8
#' contiguous values and is \code{NA} when the wave fits exactly. In short
#' series it is biased low (about 0.47 for a true 0.6 with 48 samples), so
#' compare genes within a design rather than against a fixed threshold.
#' \code{class_2d} still uses \code{eigenvalue}. \eqn{|\lambda|} is per sample, so
#' choose \code{lambda_cutoff} for the sampling design; \code{timescale}
#' (decay time constant in the units of \code{times}) is reported so results
#' can be compared across designs. Numerically equivalent to \code{scan_2d()}
#' in the Python package \code{par2-circadian}.
#'
#' @param expression A numeric matrix of genes (rows) by timepoints (columns).
#'   \code{NA} marks a missing value.
#' @param times Sampling time of each column, strictly increasing and evenly
#'   spaced.
#' @param period Period tested for rhythmicity, in the units of \code{times}.
#' @param lambda_cutoff,q_cutoff Thresholds for the two axes.
#' @param gene_names Optional unique gene identifiers. Defaults to the matrix
#'   rownames, or \code{Gene_0 ... Gene_(n-1)} as in the Python package.
#'
#' @return A data frame with one row per input gene, in input order, and
#'   columns \code{gene}, \code{n}, \code{eigenvalue}, \code{root_type},
#'   \code{timescale}, \code{unstable}, \code{residual_eigenvalue},
#'   \code{residual_timescale}, \code{amplitude}, \code{acrophase},
#'   \code{p_value}, \code{q_value} and \code{class_2d}.
#'
#' @examples
#' set.seed(1)
#' t <- seq(0, 46, by = 2)
#' m <- rbind(
#'   t(replicate(5, 3 * cos(2 * pi * (t - runif(1, 0, 24)) / 24) + rnorm(24, sd = 0.3))),
#'   t(replicate(5, rnorm(24)))
#' )
#' rownames(m) <- paste0("g", 1:10)
#' res <- scan_2d(m, t)
#' table(res$class_2d)
#'
#' @export
scan_2d <- function(expression, times, period = 24, lambda_cutoff = 0.6,
                    q_cutoff = 0.05, gene_names = NULL) {
  m <- as.matrix(expression)
  if (!is.numeric(m)) {
    stop("expression must be numeric", call. = FALSE)
  }
  storage.mode(m) <- "double"
  times <- validate_times(times, ncol(m))
  if (is.null(gene_names)) {
    gene_names <- rownames(m)
  }
  if (is.null(gene_names)) {
    gene_names <- paste0("Gene_", seq_len(nrow(m)) - 1L)
  }
  gene_names <- as.character(gene_names)
  if (length(gene_names) != nrow(m)) {
    stop("gene_names must have one entry per row of expression", call. = FALSE)
  }
  if (anyDuplicated(gene_names)) {
    stop("gene_names must be unique", call. = FALSE)
  }
  dt <- if (length(times) > 1L) times[2L] - times[1L] else NULL

  rows <- lapply(seq_len(nrow(m)), function(i) {
    row <- m[i, ]
    rhythm <- cosinor_test(row, times, period = period)
    observed <- which(!is.na(row))
    contiguous <- length(observed) > 0L &&
      observed[length(observed)] - observed[1L] + 1L == length(observed)
    fit <- NULL
    values <- row[observed]
    varying <- length(observed) > 0L &&
      diff(range(values)) > 1e-12 * max(abs(values))
    if (length(observed) >= 6L && contiguous && varying) {
      fit <- tryCatch(fit_ar2(values, sampling_interval = dt),
        error = function(e) NULL
      )
    }
    residual <- if (contiguous && varying) {
      residual_persistence(values, times[observed], period)
    } else {
      NA_real_
    }
    data.frame(
      gene = gene_names[i],
      n = rhythm$n,
      eigenvalue = if (is.null(fit)) NA_real_ else fit$eigenvalue,
      root_type = if (is.null(fit)) NA_character_ else fit$root_type,
      timescale = if (is.null(fit) || is.null(fit$timescale)) NA_real_ else fit$timescale,
      unstable = if (is.null(fit)) NA else fit$eigenvalue >= 1,
      residual_eigenvalue = residual,
      residual_timescale = if (is.na(residual)) NA_real_ else timescale(residual, dt),
      amplitude = rhythm$amplitude,
      acrophase = rhythm$acrophase,
      p_value = rhythm$p_value,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(
      gene = character(0), n = integer(0), eigenvalue = numeric(0),
      root_type = character(0), timescale = numeric(0), unstable = logical(0),
      residual_eigenvalue = numeric(0), residual_timescale = numeric(0),
      amplitude = numeric(0), acrophase = numeric(0), p_value = numeric(0),
      stringsAsFactors = FALSE
    )
  }
  out$q_value <- stats::p.adjust(out$p_value, method = "BH")
  persistent <- out$eigenvalue >= lambda_cutoff
  rhythmic <- out$q_value < q_cutoff
  out$class_2d <- ifelse(
    is.na(persistent) | is.na(rhythmic), "unclassified",
    ifelse(rhythmic,
      ifelse(persistent, "persistent_rhythmic", "rhythmic_only"),
      ifelse(persistent, "persistent_only", "neither")
    )
  )
  rownames(out) <- NULL
  out
}

validate_times <- function(times, n_cols) {
  times <- as.numeric(times)
  if (length(times) != n_cols) {
    stop("times must have one entry per column of expression", call. = FALSE)
  }
  if (any(!is.finite(times))) {
    stop("times must be finite", call. = FALSE)
  }
  steps <- diff(times)
  if (any(steps <= 0)) {
    stop("times must be strictly increasing", call. = FALSE)
  }
  if (length(steps) && max(abs(steps - steps[1L])) > 1e-8 * max(1, abs(steps[1L]))) {
    stop("times must be evenly spaced: the AR(2) fit assumes one sampling ",
      "interval between consecutive columns",
      call. = FALSE
    )
  }
  times
}

ar2_modulus <- function(phi1, phi2) {
  disc <- phi1 * phi1 + 4 * phi2
  if (disc >= 0) {
    root <- sqrt(disc)
    return(max(abs(phi1 + root), abs(phi1 - root)) / 2)
  }
  sqrt(-phi2)
}

ar2_lstsq <- function(e) {
  n <- length(e)
  design <- cbind(e[2:(n - 1L)], e[1:(n - 2L)])
  dec <- svd(design)
  singular <- dec$d
  if (singular[1L] == 0 || singular[2L] <= 1e-8 * singular[1L]) {
    return(NULL)
  }
  as.vector(dec$v %*% (crossprod(dec$u, e[3:n]) / singular))
}

# |lambda| of the AR(2) errors in y = m + b cos + c sin + e, by iterated
# Cochrane-Orcutt (feasible GLS). Mirrors _residual_persistence in Python.
residual_persistence <- function(y, t, period) {
  n <- length(y)
  if (n < 8L) {
    return(NA_real_)
  }
  y <- y - mean(y)
  w <- 2 * pi * t / period
  design <- cbind(1, cos(w), sin(w))
  singular <- svd(design, nu = 0L, nv = 0L)$d
  if (singular[3L] < 1e-8 * singular[1L]) {
    return(NA_real_)
  }
  lag1 <- 2:(n - 1L)
  lag2 <- 1:(n - 2L)
  now <- 3:n
  beta <- unname(stats::lm.fit(design, y)$coefficients)
  # Scale by the departures from the rhythm, not the whole series, so the
  # iteration (and its convergence) does not depend on rhythm amplitude.
  scale <- sqrt(mean(drop(y - design %*% beta)^2))
  if (scale <= 1e-10 * max(abs(y))) {
    return(NA_real_)
  }
  y <- y / scale
  beta <- beta / scale
  phi <- c(0, 0)
  converged <- FALSE
  for (iter in seq_len(100L)) {
    e <- drop(y - design %*% beta)
    if (sum(e^2) <= 1e-20 * n) {
      return(NA_real_)
    }
    new <- ar2_lstsq(e)
    if (is.null(new)) {
      return(NA_real_)
    }
    modulus <- ar2_modulus(new[1L], new[2L])
    filt <- if (modulus >= 1) {
      shrink <- 0.999 / modulus
      c(new[1L] * shrink, new[2L] * shrink * shrink)
    } else {
      new
    }
    ys <- y[now] - filt[1L] * y[lag1] - filt[2L] * y[lag2]
    xs <- design[now, , drop = FALSE] - filt[1L] * design[lag1, , drop = FALSE] -
      filt[2L] * design[lag2, , drop = FALSE]
    beta_new <- unname(stats::lm.fit(xs, ys)$coefficients)
    done <- max(abs(new - phi)) < 1e-10 && max(abs(beta_new - beta)) < 1e-10
    phi <- new
    beta <- beta_new
    if (done) {
      converged <- TRUE
      break
    }
  }
  if (!converged) {
    return(NA_real_)
  }
  final <- ar2_lstsq(drop(y - design %*% beta))
  if (is.null(final)) {
    return(NA_real_)
  }
  ar2_modulus(final[1L], final[2L])
}
