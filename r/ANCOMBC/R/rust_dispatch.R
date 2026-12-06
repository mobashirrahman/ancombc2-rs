# Rust execution of the numerical leaves of `.iter_mle` / `.bias_em`.
#
# Each wrapper below returns the *exact object* the function it shadows returns, or
# `NULL`, in which case the caller runs the original R code unchanged. `NULL` is the
# answer whenever Rust cannot vouch for byte identity:
#
#   * the backend is switched off (`ANCOMBC_RUST=0` or `options(ANCOMBC.rust = FALSE)`);
#   * the native bridge is not loaded;
#   * R's BLAS is neither of the two the calibration recognises (`rb_blas_kind()` is NA);
#   * (no sample-count limit: the fit's ddot/daxpy/dnrm2 and every product are R's own
#     BLAS through the native seam, so they thread -- or not -- exactly as R's do;
#     above 10000 samples, where OpenBLAS may thread level-1 calls, the Rust stages run
#     on one thread so those calls are made one at a time, as R makes them);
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

# Counters per stage; a stage first seen here starts at zero.
.rust_bump <- function(slot, what) {
  v <- .rust_state[[slot]]
  v[[what]] <- (if (is.na(v[what])) 0L else v[[what]]) + 1L
  .rust_state[[slot]] <- v
}
.rust_decline <- function(what) {
  .rust_bump("declined", what)
  NULL
}
.rust_count <- function(what) .rust_bump("calls", what)

#' How many times each Rust-backed stage ran, and how many times it declined.
rb_backend_counts <- function() list(ran = .rust_state$calls, declined = .rust_state$declined)

# The Rust thread budget for a stage: the registered foreach worker count, which is 1
# under registerDoSEQ() and n_cl inside ancombc2(); 1 above 10000 samples (see top).
.rust_threads <- function(n_samp) {
  if (n_samp > 10000L) return(1L)
  k <- tryCatch(as.integer(foreach::getDoParWorkers()), error = function(e) 1L)
  if (length(k) != 1L || is.na(k) || k < 1L) 1L else k
}

.rust_lm_fit_all <- function(x, Ymat, meta_data, tformula) {
  if (!.rust_enabled()) return(NULL)
  n_samp <- ncol(Ymat)
  if (!is.numeric(x) || !is.numeric(Ymat)) return(.rust_decline("lm_fit_all"))
  .Call(C_ancombc2_rb_set_threads, .rust_threads(n_samp), PACKAGE = "ANCOMBC")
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
  .Call(C_ancombc2_rb_set_threads, .rust_threads(ncol(eps)), PACKAGE = "ANCOMBC")
  # `XTX_inv = MASS::ginv(t(x_cc) %*% x_cc)` and every `%*%` of the sandwich are
  # formed in Rust on R's own BLAS/LAPACK with R's dispatch (`matrix::native`), so
  # they are R's bits for any design width. A single complete design row is left to
  # R: there `x[cc, ]` drops to a vector and the reference's shapes change.
  if (sum(stats::complete.cases(x)) == 1L) return(.rust_decline("sandwich_vcov"))
  got <- rb_sandwich_probe(unname(x), unname(eps), NULL)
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

# The per-process backend report (ANCOMBC_RUST_REPORT=1): one stderr line at exit,
# which the exact harness reads from each candidate arm. A diagnostic for the
# harness, not a startup message.
.rust_report <- function(e) {
  kv <- function(v) paste(sprintf("%s=%d", names(v), v), collapse = " ")
  cat(sprintf("ANCOMBC-RUST-BACKEND ran %s declined %s\n", kv(e$calls), kv(e$declined)),
      file = stderr())
}

.onLoad <- function(libname, pkgname) {
  if (identical(Sys.getenv("ANCOMBC_RUST_REPORT"), "1")) {
    reg.finalizer(.rust_state, .rust_report, onexit = TRUE)
  }
}

# `p.adjust`'s method as the bridge's code, or NA where R's own `p.adjust` would
# raise the error (so the original code runs and raises it).
.rust_adjust_code <- function(method) {
  m <- tryCatch(match.arg(method, stats::p.adjust.methods), error = function(e) NA_character_)
  if (is.na(m)) return(NA_integer_)
  if (m == "fdr") m <- "BH"
  match(m, c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "none")) - 1L
}


# `.ancombc2_core` steps 3-4: the bias-variance adjustment, `s02`, `se_hat`, the
# per-taxon `vcov_hat` diagonals, `W`, `p_hat` (R's `pt`, transcribed), `q_hat` and
# `diff_abn`. Returns the named objects the reference creates, or NULL.
.rust_primary <- function(beta_hat, var_hat, var_delta, s0_perc, dof, vcov_hat,
                          p_adj_method, alpha) {
  if (!.rust_enabled()) return(NULL)
  code <- .rust_adjust_code(p_adj_method)
  ok <- is.matrix(beta_hat) && is.double(beta_hat) && nrow(beta_hat) >= 2L &&
    is.matrix(var_hat) && is.double(var_hat) && identical(dim(var_hat), dim(beta_hat)) &&
    is.double(var_delta) && length(var_delta) == ncol(beta_hat) &&
    !is.null(dof) && identical(dim(dof), dim(beta_hat)) && is.numeric(dof) &&
    is.list(vcov_hat) && length(vcov_hat) == nrow(beta_hat) && !is.na(code) &&
    is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) &&
    (is.null(s0_perc) || (is.numeric(s0_perc) && length(s0_perc) == 1L &&
                          is.finite(s0_perc) && s0_perc >= 0 && s0_perc <= 1))
  if (!ok) return(.rust_decline("primary"))
  out <- .Call(C_ancombc2_rb_primary, beta_hat, var_hat, as.double(var_delta), s0_perc,
               dof, code, as.double(alpha), vcov_hat, PACKAGE = "ANCOMBC")
  .rust_count("primary")
  out
}

# `.ancombc_global_F` with `dof` given: the per-taxon `t(b) %*% ginv(V) %*% b`, `pf`,
# `p.adjust`. Returns list(W, p_val, q_val, diff_abn) or NULL.
.rust_global_F <- function(beta_hat, vcov_hat, group_ind, dof, p_adj_method, alpha) {
  if (!.rust_enabled()) return(NULL)
  code <- .rust_adjust_code(p_adj_method)
  n <- nrow(beta_hat); p <- ncol(beta_hat)
  ok <- !is.null(dof) && is.matrix(beta_hat) && is.double(beta_hat) && !is.na(code) &&
    any(group_ind) && length(group_ind) == p && is.list(vcov_hat) && length(vcov_hat) == n &&
    is.matrix(dof) && nrow(dof) == n && is.numeric(alpha) && length(alpha) == 1L &&
    is.finite(alpha) &&
    all(vapply(vcov_hat, function(v) is.double(v) && identical(dim(v), c(p, p)), NA))
  # `unique(dof[i, ])` must be one value per taxon, as the reference assumes.
  if (ok) ok <- isTRUE(all(dof == dof[, 1L]))
  if (!ok) return(.rust_decline("global_F"))
  out <- .Call(C_ancombc2_rb_global_f, beta_hat, vcov_hat, which(group_ind),
               as.double(dof[, 1L]), code, as.double(alpha), PACKAGE = "ANCOMBC")
  .rust_count("global_F")
  out
}

# `.ancombc_pair` for fixed effects: pairwise differences, their variances, W, the
# mdFDR screen (the BH global test) and the per-taxon FWER adjustment. Returns the
# reference's list(beta, se, W, p_val, q_val, diff_abn) or NULL.
.rust_pair <- function(x, group, beta_hat, vcov_hat, dof, fwer_ctrl_method, alpha,
                       rand_formula) {
  if (!.rust_enabled() || !is.null(rand_formula)) return(NULL)
  covariates <- colnames(x)
  group_ind <- grepl(group, covariates) & !grepl(":", covariates)
  code <- .rust_adjust_code(fwer_ctrl_method)
  n <- nrow(beta_hat); p <- ncol(beta_hat)
  ok <- sum(group_ind) >= 2L && !is.na(code) && n >= 2L && is.matrix(beta_hat) &&
    is.double(beta_hat) && !is.null(dof) && is.matrix(dof) && identical(dim(dof), dim(beta_hat)) &&
    is.list(vcov_hat) && length(vcov_hat) == n && is.numeric(alpha) && length(alpha) == 1L &&
    is.finite(alpha) &&
    all(vapply(vcov_hat, function(v) is.double(v) && identical(dim(v), c(p, p)), NA))
  if (ok) ok <- isTRUE(all(dof == dof[, 1L]))
  if (!ok) return(.rust_decline("pairwise"))
  nm_g <- colnames(beta_hat)[group_ind]
  combn_mat <- utils::combn(nm_g, 2)
  dn <- list(rownames(beta_hat), c(nm_g, paste(combn_mat[2, ], combn_mat[1, ], sep = "_")))
  out <- .Call(C_ancombc2_rb_pairwise, beta_hat, vcov_hat, which(group_ind),
               as.double(dof[, 1L]), code, as.double(alpha), dn, PACKAGE = "ANCOMBC")
  if (is.null(out)) return(.rust_decline("pairwise"))
  .rust_count("pairwise")
  out
}

# `.ancombc_dunn`: the Dunnett-type test, including the B rounds of `rt` null draws,
# which Rust takes from (and advances) the global `.Random.seed` exactly as R would.
# Returns the reference's list(beta, se, W, p_val, q_val, diff_abn) or NULL.
.rust_dunn <- function(x, group, beta_hat, var_hat, dof, B, fwer_ctrl_method, alpha) {
  if (!.rust_enabled()) return(NULL)
  covariates <- colnames(x)
  group_ind <- grepl(group, covariates) & !grepl(":", covariates)
  code <- .rust_adjust_code(fwer_ctrl_method)
  ok <- sum(group_ind) >= 2L && !is.na(code) && is.matrix(beta_hat) && nrow(beta_hat) >= 2L &&
    is.double(beta_hat) && is.matrix(var_hat) && identical(dim(var_hat), dim(beta_hat)) &&
    is.numeric(var_hat) && is.matrix(dof) && identical(dim(dof), dim(beta_hat)) &&
    is.numeric(dof) && is.numeric(B) && length(B) == 1L && isTRUE(B >= 1) &&
    isTRUE(B == trunc(B)) && B <= 1e7 && is.numeric(alpha) && length(alpha) == 1L &&
    is.finite(alpha) && as.double(nrow(beta_hat)) * sum(group_ind) < .Machine$integer.max &&
    exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (ok) {
    v <- var_hat[, group_ind]; d <- dof[, group_ind]
    # rt() warns on NA/non-positive df and sqrt() on a negative variance: leave to R.
    ok <- all(is.finite(d) & d > 0) && !any(v < 0, na.rm = TRUE)
    # se takes var_hat's dimnames and W/p/q beta_hat's: require them to agree.
    b <- beta_hat[, group_ind]
    ok <- ok && !is.null(dimnames(b)) && identical(dimnames(b), dimnames(v))
  }
  if (!ok) return(.rust_decline("dunnett"))
  out <- .Call(C_ancombc2_rb_dunnett, b, as.double(v), as.double(d), as.double(B), code,
               as.double(alpha), dimnames(b), PACKAGE = "ANCOMBC")
  if (is.null(out)) return(.rust_decline("dunnett"))
  .rust_count("dunnett")
  c(list(beta = b), out)
}

# `.ancombc_trend`: the constrained (quadprog) estimates, the L-infinity statistic and
# its null distribution. The two `%dorng%` loops of the reference are run here with
# trivial bodies -- their effect on the global RNG and the per-iteration L'Ecuyer
# streams do not depend on the body -- and Rust draws each round's `rnorm` from its
# stream. Everything that could make the reference fail or warn is checked first, so
# a decline never follows an RNG side effect. Returns the reference's output or NULL.
.rust_trend <- function(x, group, beta_hat, var_hat, vcov_hat, p_adj_method, alpha,
                        trend_control) {
  if (!.rust_enabled()) return(NULL)
  decline <- function() .rust_decline("trend")
  covariates <- colnames(x)
  group_ind <- grepl(group, covariates) & !grepl(":", covariates)
  k <- sum(group_ind); n <- nrow(beta_hat); p <- ncol(beta_hat)
  code <- .rust_adjust_code(p_adj_method)
  contrast <- trend_control$contrast; node <- trend_control$node; B <- trend_control$B
  ok <- k >= 2L && is.matrix(beta_hat) && is.double(beta_hat) && n >= 2L && !is.na(code) &&
    is.matrix(var_hat) && is.double(var_hat) && identical(dim(var_hat), dim(beta_hat)) &&
    is.list(vcov_hat) && length(vcov_hat) >= n &&
    all(vapply(vcov_hat[seq_len(n)], function(v) is.double(v) && identical(dim(v), c(p, p)), NA)) &&
    is.list(contrast) && length(contrast) >= 1L && !is.null(names(contrast)) &&
    !anyNA(names(contrast)) && all(nzchar(names(contrast))) &&
    is.list(node) && length(node) >= length(contrast) &&
    is.numeric(B) && length(B) == 1L && isTRUE(B >= 1) && isTRUE(B == trunc(B)) &&
    B <= 1e7 && is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha)
  if (!ok) return(decline())
  n_con <- length(contrast)
  ok <- all(vapply(contrast, function(cm) is.matrix(cm) && is.numeric(cm) &&
                     ncol(cm) == k && all(is.finite(cm)), NA)) &&
    all(vapply(node[seq_len(n_con)], function(nd) is.numeric(nd) && length(nd) >= 1L &&
                 all(is.finite(nd)) && all(nd == trunc(nd)) && all(nd >= 1 & nd <= k), NA))
  if (!ok) return(decline())
  vsub <- var_hat[, group_ind, drop = FALSE]
  if (any(vsub < 0, na.rm = TRUE)) return(decline())
  # A non-finite vcov block needs no guard: R's chol() (OpenBLAS dpotrf) propagates
  # NaN with info = 0, and .Fortran's refusal of the NaN Dmat makes .constrain_est
  # return zeros -- both reproduced by the Rust path through the same LAPACK.
  # The reference selects each trend's columns of the unlisted optimum by grepl().
  cn <- names(unlist(lapply(contrast, function(cm) numeric(k))))
  sel <- lapply(names(contrast), function(nm) which(grepl(nm, cn)))
  if (!all(lengths(sel) == k)) return(decline())
  sel <- as.integer(unlist(sel) - 1L)
  contrast_d <- lapply(contrast, function(cm) { storage.mode(cm) <- "double"; cm })
  node_i <- lapply(node[seq_len(n_con)], function(nd) as.integer(nd) - 1L)
  fit <- .Call(C_ancombc2_rb_trend_fit, beta_hat, vcov_hat, which(group_ind), contrast_d,
               sel, node_i, PACKAGE = "ANCOMBC")
  if (is.null(fit)) return(decline())
  # The reference's two %dorng% loops, for their RNG effects and streams.
  i <- b <- NULL
  invisible(foreach(i = seq_len(n)) %dorng% NULL)
  streams <- attr(foreach(b = seq_len(B)) %dorng% NULL, "rng")
  seeds <- vapply(streams, function(s) as.integer(s), integer(7))
  null <- .Call(C_ancombc2_rb_trend_null, unname(vsub), fit$W, contrast_d, sel, node_i,
                seeds, code, as.double(alpha), PACKAGE = "ANCOMBC")
  .rust_count("trend")
  tax_id <- rownames(beta_hat)
  W_trend <- fit$W; names(W_trend) <- tax_id
  beta_trend <- fit$beta
  rownames(beta_trend) <- tax_id; colnames(beta_trend) <- colnames(beta_hat)[group_ind]
  # rowSums() over the null matrix names p by its rows: split()'s "1", "2", ...
  # (sprintf, not as.character: the latter is an ALTREP deferred string, which
  # serializes differently from the reference's materialised names.)
  rn <- sprintf("%d", seq_len(n))
  p_trend <- null$p_val; names(p_trend) <- rn
  q_trend <- null$q_val; names(q_trend) <- rn
  diff_trend <- null$diff_abn; names(diff_trend) <- rn
  list(beta = beta_trend, se = sqrt(vsub), W = W_trend, p_val = p_trend,
       q_val = q_trend, diff_abn = diff_trend)
}

# `.ancombc2_sens_fit` (non-conservative sensitivity, one pseudo-count): the model
# frame and matrix are built here exactly as `lm()` builds them (symbolic work); Rust
# does the zero filling, logs, centring and every taxon's `lm`/`summary`/`vcov`/`anova`
# arithmetic. Returns the reference's p-value matrix or NULL.
.rust_sens_fit <- function(data, samp_frac, meta_data, fix_formula, fix_eff, pseudo,
                           group, group_eff, pairwise, global) {
  if (!.rust_enabled()) return(NULL)
  decline <- function() .rust_decline("sens_fit")
  O <- as.matrix(data)
  if (!is.numeric(O) || !is.numeric(samp_frac) || length(samp_frac) != ncol(O) ||
      !is.numeric(pseudo) || length(pseudo) != 1L || !is.finite(pseudo) || pseudo <= 0 ||
      nrow(O) < 1L || !is.character(fix_eff)) return(decline())
  storage.mode(O) <- "double"
  n_samp <- ncol(O)
  df <- data.frame(y = rep(0, n_samp), meta_data)
  if (nrow(df) != n_samp) return(decline())
  mf <- tryCatch(stats::lm(stats::formula(paste0("y ~ ", fix_formula)), data = df,
                           method = "model.frame"), error = function(e) NULL)
  if (is.null(mf)) return(decline())
  mt <- attr(mf, "terms")
  if (!is.null(stats::model.offset(mf)) || !is.null(stats::model.weights(mf)) ||
      stats::is.empty.model(mt)) return(decline())
  X <- stats::model.matrix(mt, mf, NULL)
  if (!identical(colnames(X), fix_eff)) return(decline())
  rows <- match(rownames(mf), rownames(df))
  if (anyNA(rows)) return(decline())
  pair_names <- character(0); pairs <- integer(0)
  if (isTRUE(pairwise)) {
    if (length(group_eff) < 2L || anyDuplicated(group_eff)) return(decline())
    cm <- utils::combn(group_eff, 2)
    id1 <- match(cm[2, ], fix_eff); id2 <- match(cm[1, ], fix_eff)
    if (anyNA(id1) || anyNA(id2)) return(decline())
    pairs <- as.integer(rbind(id1, id2) - 1L)
    pair_names <- paste(cm[2, ], cm[1, ], sep = "_")
  }
  group_term <- -1L
  if (isTRUE(global)) {
    group_term <- match(group, attr(mt, "term.labels"))
    if (length(group_term) != 1L || is.na(group_term)) return(decline())
  }
  taxa <- names(data.frame(t(O)[0L, , drop = FALSE], check.names = FALSE))
  dn <- list(taxa, c(fix_eff, pair_names, if (group_term >= 0L) "global"))
  assign <- as.integer(attr(X, "assign"))
  X <- unname(X); storage.mode(X) <- "double"; attr(X, "assign") <- NULL
  out <- .Call(C_ancombc2_rb_sens_p, unname(O), as.double(samp_frac), as.double(pseudo),
               as.integer(rows), X, pairs, assign,
               as.integer(group_term), dn, PACKAGE = "ANCOMBC")
  if (is.null(out)) return(decline())
  .rust_count("sens_fit")
  out
}

# `.ancombc2_core`'s sampling fractions: per sample, colMeans(na.rm = TRUE) over taxa
# of y1[i, ] - rowSums(x * rep(beta1[i, ], each = n_samp), na.rm = TRUE). Returns the
# unnamed double vector the original's colMeans() returns, or NULL. Declines outside
# the shapes the original's loop handles as plain double matrices (no taxa leaves the
# original's logical NA matrix in place; a beta width other than ncol(x) recycles).
.rust_theta_hat <- function(x, y1, beta1) {
  if (!.rust_enabled()) return(NULL)
  ok <- is.matrix(x) && is.matrix(y1) && is.matrix(beta1) &&
    is.double(x) && is.double(y1) && is.double(beta1) &&
    nrow(y1) >= 1L && ncol(x) >= 1L && nrow(x) >= 1L &&
    ncol(y1) == nrow(x) && nrow(beta1) == nrow(y1) && ncol(beta1) == ncol(x)
  if (!ok) return(.rust_decline("theta_hat"))
  .Call(C_ancombc2_rb_set_threads, .rust_threads(nrow(x)), PACKAGE = "ANCOMBC")
  out <- .Call(C_ancombc2_rb_theta_hat, unname(x), as.vector(t(y1)), as.vector(t(beta1)),
               PACKAGE = "ANCOMBC")
  .rust_count("theta_hat")
  out
}

# `data_sanity_check`'s `vapply(feature_table, function(col) !is.numeric(col), logical(1))`
# visits every *element* of the matrix (10 million closure calls on a 1000 x 10000
# table). For a plain atomic matrix every element `X[[i]]` has the matrix's own type,
# so the answer is that one test repeated. Anything with a class or names (where
# `[[` or `USE.NAMES` could behave differently) gets NULL: run the original. Pure R.
.rust_non_numeric <- function(feature_table) {
  if (!.rust_enabled()) return(NULL)
  if (!is.atomic(feature_table) || is.object(feature_table) || !is.null(names(feature_table)))
    return(NULL)
  rep(!is.numeric(feature_table), length(feature_table))
}

# The hook for that check cannot live in `data_sanity_check`'s body: `ancombc2()` reaches
# it through `do.call`, so its error conditions carry the *deparsed function literal* as
# their call, and an edited body would change every such error. Instead this namespace
# binding shadows `base::vapply` for the package's own code:
#   * the one call expression above, written exactly so, takes `.rust_non_numeric`
#     when that applies (its argument is a variable, so forcing it twice is harmless);
#   * every other call -- and that one when the fast path declines -- is re-evaluated
#     *unforced, as written* in the caller's frame with `vapply` bound to `base::vapply`,
#     so arguments are evaluated once and the frame's call, hence any error's call, is
#     the original's own `vapply(...)` expression.
.rust_sanity_vapply <- function(cl) {
  length(cl) == 4L && is.null(names(cl)) && identical(cl[[2L]], quote(feature_table)) &&
    identical(cl[[4L]], quote(logical(1))) && is.call(cl[[3L]]) &&
    identical(deparse(cl[[3L]][[3L]]), "!is.numeric(col)") &&
    identical(names(cl[[3L]][[2L]]), "col")
}
vapply <- function(X, FUN, FUN.VALUE, ..., USE.NAMES = TRUE) {
  cl <- sys.call()
  env <- parent.frame()
  if (.rust_sanity_vapply(cl) && identical(cl[[3L]][[1L]], as.name("function"))) {
    got <- .rust_non_numeric(get("feature_table", envir = env))
    if (!is.null(got)) return(got)
  }
  eval(cl, list(vapply = base::vapply), env)
}
