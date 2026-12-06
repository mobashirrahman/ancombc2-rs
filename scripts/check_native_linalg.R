# R's `%*%`, MASS::ginv, chol and chol2inv, computed in Rust on R's own BLAS/LAPACK,
# compared with R byte for byte (make native-linalg-check).
suppressPackageStartupMessages(library(ANCOMBC))
mp <- ANCOMBC:::rb_native_matprod
la <- ANCOMBC:::rb_native_linalg
bits <- function(v) serialize(v, NULL, xdr = FALSE, version = 3)
n_ok <- 0L; n_bad <- 0L
chk <- function(name, got, want) {
  if (identical(bits(unname(got)), bits(unname(want)))) n_ok <<- n_ok + 1L
  else { n_bad <<- n_bad + 1L; if (n_bad <= 20) cat("MISMATCH", name, "\n") }
}
set.seed(1)
# matprod: every shape the stages use, odd and even widths, vectors, non-finite
for (rep in 1:20) for (m in c(1:13, 17, 31, 64)) for (k in c(1:9, 15, 40, 300)) for (n in c(1:9, 13)) {
  a <- matrix(rnorm(m * k), m, k); b <- matrix(rnorm(k * n), k, n)
  if (rep == 2) a[sample(length(a), 1)] <- NA_real_
  if (rep == 3) b[sample(length(b), 1)] <- Inf
  if (rep == 4) { a[1] <- 1e308; if (length(a) > 1) a[2] <- 1e308 }
  chk(sprintf("matprod %dx%d %%*%% %dx%d rep%d", m, k, k, n, rep), mp(a, b), a %*% b)
}
# ginv: square, rectangular, rank-deficient, 1x1, zero, the sandwich's Gram shape
for (rep in 1:300) {
  n <- sample(1:12, 1); p <- sample(1:12, 1)
  x <- matrix(rnorm(n * p), n, p)
  if (rep %% 5 == 0 && p > 1) x[, p] <- x[, 1]          # rank-deficient
  if (rep %% 17 == 0) x[] <- 0                           # all zero
  if (rep %% 3 == 0) x <- crossprod(x)                    # symmetric PSD
  if (rep %% 7 == 0) { d <- matrix(rnorm(40 * p), 40, p); x <- t(d) %*% d }
  chk(sprintf("ginv %dx%d rep%d", nrow(x), ncol(x), rep), la("ginv", x), MASS::ginv(x))
}
chk("ginv NA -> R error", is.null(la("ginv", matrix(c(1, NA, 2, 3), 2))),
    inherits(try(MASS::ginv(matrix(c(1, NA, 2, 3), 2)), silent = TRUE), "try-error"))
# chol / chol2inv
for (rep in 1:300) {
  n <- sample(1:10, 1); d <- matrix(rnorm((n + 3) * n), n + 3, n)
  A <- crossprod(d) + if (rep %% 2) diag(1e-10, n) else 0
  R <- chol(A)
  chk(sprintf("chol %d rep%d", n, rep), la("chol", A), R)
  chk(sprintf("chol2inv %d rep%d", n, rep), la("chol2inv", R), chol2inv(R))
}
bad <- matrix(c(1, 2, 2, 1), 2)
chk("chol non-PD -> R error", is.null(la("chol", bad)),
    inherits(try(chol(bad), silent = TRUE), "try-error"))
cat(sprintf("NATIVE LINALG: %d/%d byte-identical\n", n_ok, n_ok + n_bad))
if (n_bad) quit(status = 1)
