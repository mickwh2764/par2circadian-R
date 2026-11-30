t24 <- seq(0, 46, by = 2)

make_matrix <- function() {
  set.seed(1)
  rhythmic <- t(sapply(0:4, function(k) 3 * cos(2 * pi * (t24 - k) / 24) + rnorm(24, sd = 0.3)))
  noise <- t(replicate(5, rnorm(24)))
  short <- c(1, 2, 3, 4, rep(NA, 20))
  m <- rbind(rhythmic, noise, rep(1, 24), short)
  rownames(m) <- paste0("g", seq_len(nrow(m)))
  m
}

test_that("cosinor p-value matches the F distribution", {
  set.seed(3)
  y <- 0.5 * cos(2 * pi * t24 / 24) + rnorm(24)
  res <- cosinor_test(y, t24)
  fit <- lm(y ~ cos(2 * pi * t24 / 24) + sin(2 * pi * t24 / 24))
  f <- summary(fit)$fstatistic
  expect_equal(res$p_value, unname(pf(f[1], f[2], f[3], lower.tail = FALSE)), tolerance = 1e-10)
})

test_that("amplitude and acrophase are recovered", {
  res <- cosinor_test(5 + 2 * cos(2 * pi * (t24 - 6) / 24), t24)
  expect_equal(res$amplitude, 2)
  expect_equal(res$acrophase, 6)
  expect_lt(res$p_value, 1e-100)
})

test_that("constant and short series are untestable", {
  expect_true(is.na(cosinor_test(rep(1, 24), t24)$p_value))
  expect_true(is.na(cosinor_test(1:3, 0:2)$p_value))
})

test_that("missing values drop with their times", {
  y <- cos(2 * pi * t24 / 24)
  y_missing <- y
  y_missing[c(4, 11)] <- NA
  keep <- !is.na(y_missing)
  expect_equal(cosinor_test(y_missing, t24)$n, 22L)
  expect_equal(cosinor_test(y_missing, t24)$acrophase, cosinor_test(y[keep], t24[keep])$acrophase)
})

test_that("white-noise false-positive rate is nominal", {
  set.seed(20261130)
  p <- replicate(4000, cosinor_test(rnorm(24), t24)$p_value)
  expect_gt(mean(p < 0.05), 0.04)
  expect_lt(mean(p < 0.05), 0.06)
})

test_that("scan_2d returns every gene in input order", {
  m <- make_matrix()
  res <- scan_2d(m, t24)
  expect_identical(res$gene, rownames(m))
  expect_true(all(res$class_2d[1:5] == "persistent_rhythmic"))
  expect_identical(res$class_2d[11:12], c("unclassified", "unclassified"))
  expect_false(is.na(res$q_value[12]))
  expect_true(is.na(res$eigenvalue[12]))
  expect_equal(res$q_value, p.adjust(res$p_value, "BH"))
})

test_that("scan_2d does not depend on row order", {
  m <- make_matrix()
  a <- scan_2d(m, t24)
  set.seed(7)
  b <- scan_2d(m[sample(nrow(m)), ], t24)
  b <- b[match(a$gene, b$gene), ]
  rownames(b) <- NULL
  expect_equal(a, b)
})

test_that("lambda cutoff is inclusive, q cutoff exclusive", {
  m <- make_matrix()[1, , drop = FALSE]
  r <- scan_2d(m, t24)
  expect_identical(scan_2d(m, t24, lambda_cutoff = r$eigenvalue)$class_2d, "persistent_rhythmic")
  expect_identical(scan_2d(m, t24, lambda_cutoff = r$eigenvalue, q_cutoff = r$q_value)$class_2d, "persistent_only")
})

test_that("bad inputs are rejected", {
  m <- make_matrix()
  expect_error(scan_2d(m, seq(0, 44, by = 2)), "one entry per column")
  expect_error(scan_2d(m, c(seq(0, 44, by = 2), 47)), "evenly spaced")
  expect_error(scan_2d(m, rev(t24)), "strictly increasing")
  expect_error(scan_2d(m, c(NA, t24[-1])), "finite")
  expect_error(scan_2d(m[1:2, ], t24, gene_names = c("a", "a")), "unique")
})

test_that("every gene matches the Python scan_2d", {
  series <- read_fixture("gse11923_subset.csv")
  reference <- read_fixture("python_scan2d_reference.csv")
  times <- as.numeric(sub("^CT", "", names(series)[-1L]))
  res <- scan_2d(as.matrix(series[, -1L]), times, gene_names = series[[1L]])

  expect_identical(res$gene, reference$gene)
  expect_identical(res$class_2d, reference$class_2d)
  expect_identical(res$root_type, reference$root_type)
  expect_identical(res$unstable, reference$unstable)
  expect_identical(res$n, reference$n)
  for (column in c("eigenvalue", "timescale", "residual_eigenvalue",
                   "residual_timescale", "amplitude", "acrophase")) {
    expect_equal(res[[column]], reference[[column]], tolerance = 1e-10, info = column)
  }
  for (column in c("p_value", "q_value")) {
    expect_equal(res[[column]], reference[[column]], tolerance = 1e-8, info = column)
  }
})

test_that("infinite values are rejected", {
  expect_error(cosinor_test(c(Inf, cos(2 * pi * t24[-1] / 24)), t24), "infinite")
})

test_that("the constant check does not depend on units", {
  set.seed(2)
  y <- cos(2 * pi * t24 / 24) + rnorm(24, sd = 0.5)
  p <- cosinor_test(y, t24)$p_value
  expect_equal(cosinor_test(y * 1e-9, t24)$p_value, p, tolerance = 1e-6)
  expect_equal(cosinor_test(1e6 + y, t24)$p_value, p, tolerance = 1e-6)
})

test_that("half-period sampling is untestable", {
  t <- seq(0, 84, by = 12)
  set.seed(4)
  expect_true(is.na(cosinor_test(cos(2 * pi * t / 24) + rnorm(8, sd = 0.1), t)$p_value))
})

test_that("an interior gap leaves persistence unavailable", {
  m <- make_matrix()[1:2, ]
  m[1, 11] <- NA
  m[2, c(1, 24)] <- NA
  res <- scan_2d(m, t24)
  expect_identical(res$class_2d[1], "unclassified")
  expect_true(is.na(res$eigenvalue[1]))
  expect_false(res$class_2d[2] == "unclassified")
  expect_identical(res$n[2], 22L)
})

test_that("a gene whose AR(2) fit fails does not abort the scan", {
  m <- rbind(make_matrix()[1:3, ], alternating = rep(c(0, 1), 12))
  res <- scan_2d(m, t24)
  expect_identical(nrow(res), 4L)
  expect_identical(res$class_2d[4], "unclassified")
})

test_that("the two axes are computed independently", {
  m <- make_matrix()
  m[1, 11] <- NA
  res <- scan_2d(m, t24)
  expect_false(is.na(res$p_value[1]))
  expect_true(is.na(res$eigenvalue[1]))
  expect_equal(res$q_value, p.adjust(res$p_value, "BH"))
  t <- seq(0, 84, by = 12)
  set.seed(5)
  half <- scan_2d(matrix(rnorm(2 * length(t)), 2), t)
  expect_true(all(is.na(half$p_value)) && all(!is.na(half$eigenvalue)))
  expect_true(all(half$class_2d == "unclassified"))
})

test_that("integer input with a wide range does not overflow", {
  m <- rbind(a = as.integer(c(0, rep(c(2e9, 1e9), 11), 3e8)), b = as.integer(round(1000 * cos(2 * pi * t24 / 24))))
  res <- scan_2d(m, t24)
  expect_identical(nrow(res), 2L)
  expect_false(is.na(res$eigenvalue[1]))
})

ar_noise <- function(n, phi, burn = 200L) {
  as.numeric(stats::filter(rnorm(n + burn), phi, method = "recursive"))[-seq_len(burn)]
}

test_that("residual persistence is unchanged by the rhythm", {
  set.seed(11)
  t <- 0:47
  noise <- t(replicate(20, ar_noise(48, 0.5)))
  wave <- 5 * cos(2 * pi * (t - 3) / 24)
  plain <- scan_2d(noise, t)
  rhythmic <- scan_2d(sweep(noise, 2, wave + 100, "+"), t)
  expect_equal(rhythmic$residual_eigenvalue, plain$residual_eigenvalue, tolerance = 1e-8)
  expect_gt(stats::median(rhythmic$eigenvalue - plain$eigenvalue), 0.2)
})

test_that("residual persistence availability is unchanged by the rhythm", {
  set.seed(13)
  t <- 0:11
  walks <- t(apply(matrix(stats::rnorm(200 * 12), 200), 1, cumsum))
  plain <- scan_2d(walks, t)
  rhythmic <- scan_2d(sweep(walks, 2, 50 * cos(2 * pi * t / 24), "+"), t)
  expect_identical(is.na(rhythmic$residual_eigenvalue), is.na(plain$residual_eigenvalue))
  expect_equal(rhythmic$residual_eigenvalue, plain$residual_eigenvalue, tolerance = 1e-8)
})

test_that("residual persistence tracks the noise persistence", {
  set.seed(12)
  t <- 0:479
  wave <- 3 * cos(2 * pi * t / 24)
  for (phi in c(0.3, 0.8)) {
    m <- t(replicate(10, wave + ar_noise(480, phi)))
    expect_equal(stats::median(scan_2d(m, t)$residual_eigenvalue), phi, tolerance = 0.08 / phi)
  }
})

test_that("residual timescale uses time units", {
  set.seed(13)
  r <- scan_2d(matrix(ar_noise(48, 0.6), nrow = 1), seq(0, 94, by = 2))
  expect_equal(r$residual_timescale, -2 / log(r$residual_eigenvalue))
})

test_that("residual persistence is unavailable for gaps, short, constant and exact-wave series", {
  set.seed(14)
  t <- 0:23
  gap <- cos(2 * pi * t / 24) + rnorm(24, sd = 0.3)
  gap[11] <- NA
  short <- c(rnorm(7), rep(NA, 17))
  res <- scan_2d(unname(rbind(gap, short, rep(2, 24), 3 + cos(2 * pi * t / 24))), t)
  expect_true(all(is.na(res$residual_eigenvalue)))
  expect_true(all(is.na(res$residual_timescale)))
})
