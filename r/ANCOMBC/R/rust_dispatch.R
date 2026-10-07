# Rust execution of the numerical leaves of `.iter_mle` / `.bias_em`.
#
# Each wrapper below returns the *exact object* the function it shadows returns, or
# `NULL`, in which case the caller runs the original R code unchanged. `NULL` is the
# answer whenever Rust cannot vouch for byte identity:
#
#   * the backend is switched off (`ANCOMBC_RUST=0` or `options(ANCOMBC.rust = FALSE)`);
#   * the native bridge is not loaded;
#   * R's BLAS is neither of the two the calibration recognises (`rb_blas_kind()` is NA);
#   * the problem is large enough (> 10000 samples) for OpenBLAS to thread `ddot`/`daxpy`,
#     where R's own answer depends on its thread count;
#   * the case needs the per-taxon `lm()` fallback, or a reference error path that quotes
#     taxon names.
#
# Every stage used here is compared byte for byte with the pinned original by
# `make fit-stages`, `make sandwich-check` and `make bias-em-check`; see
# IMPLEMENTATION_STATUS.md S09-S12. The counters let a run *prove* the Rust path executed.

.rust_state <- new.env(parent = emptyenv())
.rust_state$calls <- c(lm_fit_all = 0L, sandwich_vcov = 0L, bias_em = 0L)
.rust_state$declined <- c(lm_fit_all = 0L, sandwich_vcov = 0L, bias_em = 0L)

.rust_enabled <- function() {
  # On by default. Off with `ANCOMBC_RUST=0` or `options(ANCOMBC.rust = FALSE)`; an
  # explicit option wins over the environment. Every wrapper below still declines to the
  # original R code whenever Rust cannot vouch for byte identity, so "on" means "Rust
  # where it is verified", never "Rust at the cost of a different answer".
  opt <- getOption("ANCOMBC.rust")
  on <- if (!is.null(opt)) isTRUE(opt) else !identical(Sys.getenv("ANCOMBC_RUST"), "0")
  if (!on) return(FALSE)
  if (is.null(.rust_state$ready)) {
    .rust_state$ready <- tryCatch(isTRUE(rb_available()) && !is.na(rb_blas_kind()),
                                  error = function(e) FALSE)
  }
  .rust_state$ready
}

.rust_decline <- function(what) {
  .rust_state$declined[[what]] <- .rust_state$declined[[what]] + 1L
  NULL
}
.rust_count <- function(what) {
  .rust_state$calls[[what]] <- .rust_state$calls[[what]] + 1L
}

#' How many times each Rust-backed stage ran, and how many times it declined.
rb_backend_counts <- function() list(ran = .rust_state$calls, declined = .rust_state$declined)

.rust_lm_fit_all <- function(x, Ymat, meta_data, tformula) {
  if (!.rust_enabled()) return(NULL)
  n_samp <- ncol(Ymat)
  if (n_samp > 10000L || !is.numeric(x) || !is.numeric(Ymat)) return(.rust_decline("lm_fit_all"))
  storage.mode(x) <- "double"
  y <- Ymat; storage.mode(y) <- "double"
  observed <- matrix(is.finite(y), nrow(y), ncol(y))
  args <- list(unname(x), unname(y), observed, as.double(n_samp), as.double(ncol(x)),
               as.double(nrow(y)), TRUE)
  out <- .Call(C_ancombc2_rb_fit_probe, args, PACKAGE = "ANCOMBC")
  if (isTRUE(out$fallback)) return(.rust_decline("lm_fit_all"))
  tax_id <- rownames(Ymat); samp_id <- colnames(Ymat)
  beta <- out$beta
  dimnames(beta) <- list(tax_id, colnames(x))
  fitted <- out$fitted
  dimnames(fitted) <- list(tax_id, samp_id)
  dof <- as.integer(out$dof)
  names(dof) <- tax_id
  .rust_count("lm_fit_all")
  list(beta = beta, fitted = fitted, dof = dof)
}

.rust_sandwich_vcov <- function(x, eps, fix_eff) {
  if (!.rust_enabled()) return(NULL)
  if (ncol(eps) > 10000L) return(.rust_decline("sandwich_vcov"))
  # R's `%*%` is OpenBLAS `dgemm`, and its kernel computes a leftover odd final column
  # with a different accumulation order from the rest. Measured against R over 200
  # random products per size: every even order matches the Rust emulation, 3 matches,
  # and every odd order from 5 up differs in that last column. Rust does not vouch for
  # those, so an odd design width above 3 runs the original R code (found by the matrix
  # cells `covariates-10-interaction` and `int-5group-10cov-binary`).
  p_cols <- ncol(x)
  if (p_cols > 3L && p_cols %% 2L == 1L) return(.rust_decline("sandwich_vcov"))
  # The two statements the reference starts with. `ginv` is an LAPACK SVD and the Gram
  # product is a blocked `dgemm`, so R computes them and Rust takes the result.
  x_cc <- x[stats::complete.cases(x), ]
  XTX_inv <- MASS::ginv(t(x_cc) %*% x_cc)
  p <- ncol(x)
  if (!is.matrix(XTX_inv) || !identical(dim(XTX_inv), c(p, p))) return(.rust_decline("sandwich_vcov"))
  got <- rb_sandwich_probe(unname(x), unname(eps), XTX_inv)
  dn <- list(fix_eff, fix_eff)
  vcov_hat <- lapply(got$vcov_hat, function(m) { dimnames(m) <- dn; m })
  .rust_count("sandwich_vcov")
  list(vcov_hat = vcov_hat, var_hat = got$var_hat)
}

.rust_bias_em <- function(beta, var_hat, tol, max_iter) {
  if (!.rust_enabled()) return(NULL)
  nu0 <- var_hat
  neither_na <- !(is.na(beta) | is.na(nu0))
  b <- beta[neither_na]; v <- nu0[neither_na]
  # The reference's zero-variance error quotes taxon names, and an empty input is an
  # error path of its own: both are left to the original code.
  if (length(b) < 2L || any(v == 0)) return(.rust_decline("bias_em"))
  if (!is.finite(tol) || !is.finite(max_iter) || max_iter < 1) return(.rust_decline("bias_em"))
  got <- rb_em_probe(unname(b), unname(v), tol, max_iter)
  .rust_count("bias_em")
  c(delta_em = got$out[1L], delta_wls = got$out[2L], var_delta = got$out[3L])
}

.onLoad <- function(libname, pkgname) {
  if (identical(Sys.getenv("ANCOMBC_RUST_REPORT"), "1")) {
    reg.finalizer(.rust_state, function(e) {
      cat(sprintf("ANCOMBC-RUST-BACKEND ran lm_fit_all=%d sandwich_vcov=%d bias_em=%d declined lm_fit_all=%d sandwich_vcov=%d bias_em=%d\n",
                  e$calls[["lm_fit_all"]], e$calls[["sandwich_vcov"]], e$calls[["bias_em"]],
                  e$declined[["lm_fit_all"]], e$declined[["sandwich_vcov"]], e$declined[["bias_em"]]),
          file = stderr())
    }, onexit = TRUE)
  }
}
