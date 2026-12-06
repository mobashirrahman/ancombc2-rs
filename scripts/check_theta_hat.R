# Differential check: the Rust sampling fractions (.rust_theta_hat) and the R fast path
# for data_sanity_check's non-numeric test (.rust_non_numeric) against the original
# code from the pinned source, compared with serialize(). Usage:
#   Rscript scripts/check_theta_hat.R   (with the candidate ANCOMBC on .libPaths())
suppressPackageStartupMessages(library(ANCOMBC))
`%||%` <- function(a, b) if (is.null(a)) b else a
ns <- asNamespace("ANCOMBC")
ser <- function(v) serialize(v, NULL, xdr = TRUE, version = 3)
orig_theta <- function(x, y1, beta1) {           # ancombc_prep.R, verbatim
  theta_hat = matrix(NA, nrow = nrow(y1), ncol = ncol(y1))
  n_samp = nrow(x)
  for (i in seq_len(nrow(y1))) {
    theta_hat[i, ] = y1[i, ] -
      base::rowSums(x * rep(beta1[i, ], each = n_samp), na.rm = TRUE)
  }
  colMeans(theta_hat, na.rm = TRUE)
}
pass <- 0L; fail <- 0L
check <- function(name, a, b) {
  if (identical(ser(a), ser(b))) pass <<- pass + 1L
  else { fail <<- fail + 1L; cat("FAIL", name, "\n"); print(head(a)); print(head(b)) }
}
set.seed(4242)
for (case in 1:60) {
  nt <- sample(c(1, 2, 7, 50, 300), 1); n <- sample(c(1, 3, 12, 80, 400), 1)
  p <- sample(c(1, 2, 3, 5, 10), 1)
  x <- cbind(1, matrix(rnorm(n * (p - 1)) * 10^sample(-3:3, 1), n, p - 1))[, seq_len(p), drop = FALSE]
  y1 <- matrix(rnorm(nt * n, sd = 3), nt, n)
  beta1 <- matrix(rnorm(nt * p) * 10^sample(-2:4, 1), nt, p)
  if (case %% 3 == 0) y1[sample(length(y1), length(y1) %/% 3)] <- NA
  if (case %% 4 == 0) beta1[sample(length(beta1), max(1, length(beta1) %/% 5))] <- NA
  if (case %% 5 == 0 && n > 1) x[sample(n, 1), sample(p, 1)] <- NA
  if (case %% 6 == 0) y1[, sample(n, 1)] <- NA                     # an all-NA sample
  if (case %% 7 == 0 && p > 1) { beta1[1, 1] <- Inf; beta1[1, 2] <- -Inf; x[, 2] <- abs(x[, 2]) }
  if (case %% 11 == 0) y1[] <- NA                                    # every sample empty
  if (case %% 13 == 0) beta1[] <- beta1 * 1e300                       # overflowing products
  for (thr in c(1L, 4L)) {
    .Call(ns$C_ancombc2_rb_set_threads, thr, PACKAGE = "ANCOMBC")
    got <- .Call(ns$C_ancombc2_rb_theta_hat, unname(x), as.vector(t(y1)),
                 as.vector(t(beta1)), PACKAGE = "ANCOMBC")
    check(sprintf("theta case %d (%dx%dx%d) threads %d", case, nt, n, p, thr),
          got, orig_theta(x, y1, beta1))
  }
  check(sprintf("theta wrapper case %d", case), ns$.rust_theta_hat(x, y1, beta1),
        orig_theta(x, y1, beta1))
}
orig_nn <- function(feature_table) vapply(feature_table, function(col) !is.numeric(col), logical(1))
mats <- list(dbl = matrix(rnorm(12), 3), int = matrix(1:12, 3), chr = matrix(letters[1:6], 2),
             lgl = matrix(c(TRUE, NA), 2, 2), cpl = matrix(1i, 2, 2), empty = matrix(numeric(0), 0, 3),
             na = matrix(NA_real_, 2, 2), named_dims = matrix(1, 2, 2, dimnames = list(c("a", "b"), c("c", "d"))),
             df_mat = as.matrix(data.frame(a = 1:2, b = c("x", "y"))))
for (nm in names(mats)) {
  check(paste("non_numeric", nm), ns$.rust_non_numeric(mats[[nm]]) %||% orig_nn(mats[[nm]]),
        orig_nn(mats[[nm]]))
  # Through the namespace `vapply`, with the call written as data_sanity_check writes it.
  f <- function(feature_table) vapply(feature_table, function(col) !is.numeric(col), logical(1))
  environment(f) <- ns
  check(paste("namespace vapply", nm), f(mats[[nm]]), orig_nn(mats[[nm]]))
}
# Other calls go to base::vapply unforced and keep their own error calls.
g <- function(x) vapply(x, function(v) c(v, v), numeric(1))
environment(g) <- ns
e1 <- tryCatch(g(1:3), error = identity)
e0 <- tryCatch((function(x) vapply(x, function(v) c(v, v), numeric(1)))(1:3), error = identity)
check("vapply error message", conditionMessage(e1), conditionMessage(e0))
check("vapply error call", deparse(conditionCall(e1)), deparse(conditionCall(e0)))
n_eval <- 0L
h <- function() vapply({ n_eval <<- n_eval + 1L; 1:3 }, function(v) v * 2, numeric(1), USE.NAMES = FALSE)
environment(h) <- ns
check("vapply other call", h(), c(2, 4, 6)); check("vapply evaluates X once", n_eval, 1L)
cat(sprintf("%d/%d checks passed\n", pass, pass + fail))
quit(status = if (fail) 1L else 0L)
