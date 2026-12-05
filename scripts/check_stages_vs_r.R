# Differential check of the Rust-backed ANCOM-BC2 stages against the package's own
# retained R code, byte for byte (make stage-diff-check).
#
# For each stage the *same installed package* is called twice on the same inputs: once
# with the backend off (`options(ANCOMBC.rust = FALSE)`: the original upstream R code
# runs) and once on (Rust runs). Results, warnings and errors must serialize
# identically, and the Rust run must actually have used Rust (the stage counters
# prove it), so a stage that silently declined cannot pass as "identical".
suppressPackageStartupMessages(library(ANCOMBC))
suppressPackageStartupMessages({ library(foreach); library(rngtools); library(doRNG) })
foreach::registerDoSEQ()  # as ancombc2() does with n_cl = 1
ns <- asNamespace("ANCOMBC")
bits <- function(v) serialize(v, NULL, xdr = FALSE, version = 3)
n_ok <- 0L; n_bad <- 0L; n_unused <- 0L

capture <- function(expr_fun) {
  conds <- list()
  val <- withCallingHandlers(
    tryCatch(expr_fun(), error = function(e) structure(conditionMessage(e), class = "err")),
    warning = function(w) { conds[[length(conds) + 1L]] <<- conditionMessage(w); invokeRestart("muffleWarning") },
    message = function(m) { conds[[length(conds) + 1L]] <<- conditionMessage(m); invokeRestart("muffleMessage") })
  list(val = val, conds = conds)
}

show_diff <- function(x, y, path = "") {
  if (identical(bits(x), bits(y))) return(invisible(FALSE))
  if (is.list(x) && is.list(y) && length(x) == length(y)) {
    for (i in seq_along(x)) if (show_diff(x[[i]], y[[i]], paste0(path, "[[", if (!is.null(names(x)) && nzchar(names(x)[i])) names(x)[i] else i, "]]"))) return(invisible(TRUE))
    if (!identical(attributes(x), attributes(y))) { cat("  ATTR", path, "\n"); str(attributes(x)); str(attributes(y)) }
    return(invisible(TRUE))
  }
  if (is.atomic(x) && is.atomic(y) && length(x) == length(y) && identical(attributes(x), attributes(y))) {
    d <- which(!(x %in% y & x == y) | xor(is.na(x), is.na(y)) | (is.nan(x) != is.nan(y)))
    d <- d[!mapply(identical, as.list(x[d]), as.list(y[d]))]
    cat("  ", path, ": ", length(d), " of ", length(x), " differ; first idx ", head(d, 3), "\n")
    if (length(d)) print(cbind(ref = x[head(d, 4)], rust = y[head(d, 4)]), digits = 17)
  } else { cat("  ", path, "STRUCT\n"); str(x); str(y) }
  invisible(TRUE)
}

run_both <- function(name, stage, f) {
  set.seed(99); options(ANCOMBC.rust = FALSE); ref <- capture(f); s_ref <- .Random.seed
  before <- ns$rb_backend_counts()$ran[stage]
  set.seed(99); options(ANCOMBC.rust = TRUE); got <- capture(f); s_got <- .Random.seed
  used <- !is.na(ns$rb_backend_counts()$ran[stage]) &&
    (is.na(before) || ns$rb_backend_counts()$ran[stage] > before)
  same <- identical(bits(ref), bits(got)) && identical(s_ref, s_got)
  if (same && used) n_ok <<- n_ok + 1L
  else if (same) { n_unused <<- n_unused + 1L; if (n_unused <= 5) cat("NOT-RUST", name, "\n") }
  else {
    n_bad <<- n_bad + 1L
    if (n_bad <= 25) { cat("MISMATCH", name, "\n"); show_diff(ref, got) }
    dump <- Sys.getenv("STAGE_DUMP_DIR")
    if (nzchar(dump) && !file.exists(file.path(dump, paste0(stage, ".rds"))))
      saveRDS(list(name = name, stage = stage, f = f, vars = mget(ls(globalenv()), envir = globalenv())), file.path(dump, paste0(stage, ".rds")))
  }
}

mk_case <- function(n, k_grp, n_cov, na_beta = 0, na_v = 0, inf_w = FALSE) {
  covs <- c("(Intercept)", paste0("grpB", LETTERS[seq_len(k_grp)]),
            if (n_cov) paste0("cov", seq_len(n_cov)))
  p <- length(covs)
  x <- matrix(rnorm(20 * p), 20, p, dimnames = list(NULL, covs))
  beta <- matrix(rnorm(n * p, sd = 2), n, p, dimnames = list(paste0("T", 1:n), covs))
  if (na_beta) beta[sample(length(beta), na_beta)] <- NA
  if (inf_w) beta[1, 2] <- 1e300
  if (na_beta && n >= 2) beta[2, 2] <- NA  # a group coefficient: NaN W, NaN global p
  vcov <- lapply(seq_len(n), function(i) {
    a <- matrix(rnorm(p * (p + 2)), p + 2, p) * runif(1, 0.05, 1)
    v <- crossprod(a); dimnames(v) <- list(covs, covs); v
  })
  if (na_v) for (i in sample(n, na_v)) vcov[[i]][2, 2] <- NA
  var_hat <- t(vapply(vcov, diag, double(p))); dimnames(var_hat) <- dimnames(beta)
  dofv <- sample(c(3:200, 999L), n, replace = TRUE)
  dof <- matrix(rep(dofv, p), ncol = p, dimnames = dimnames(beta))
  list(x = x, beta = beta, vcov = vcov, var_hat = var_hat, dof = dof, p = p)
}

methods <- c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "none", "fdr")
set.seed(2026)
for (rep in 1:160) {
  n <- sample(c(2:12, 50, 300), 1)
  k <- sample(1:5, 1)
  cs <- mk_case(n, k, sample(0:2, 1), na_beta = if (rep %% 4 == 0) 3 else 0,
                na_v = if (rep %% 5 == 0) min(n, 2) else 0, inf_w = rep %% 9 == 0)
  meth <- methods[(rep %% length(methods)) + 1L]
  alpha <- c(0.05, 0.1, 0.5, 1e-8)[(rep %% 4) + 1L]
  # --- primary results: the reference's own statements vs the Rust stage
  vd <- abs(rnorm(cs$p, sd = 0.1)); if (rep %% 7 == 0) vd[1] <- 0
  s0 <- if (rep %% 6 == 0) NULL else c(0.05, 0, 1, 0.5)[(rep %% 4) + 1L]
  f_prim <- function() {
    beta_hat <- cs$beta; var_hat <- cs$var_hat; var_delta <- vd; s0_perc <- s0
    dof <- cs$dof; p_adj_method <- meth
    para2 <- list(vcov_hat = setNames(cs$vcov, rownames(beta_hat)))
    n_tax <- nrow(beta_hat)
    rust_prim <- ns$.rust_primary(beta_hat, var_hat, var_delta, s0_perc, dof,
                                  para2$vcov_hat, p_adj_method, alpha)
    if (is.null(rust_prim)) {
      # ancombc_prep.R, verbatim
      var_hat = sweep(var_hat, 2, var_delta, "+") +
        2 * sqrt(sweep(var_hat, 2, var_delta, "*"))
      if (is.null(s0_perc)) { s02 = 0 } else {
        s02 = apply(var_hat, 2, function(x) stats::quantile(x, s0_perc, na.rm = TRUE)) }
      var_hat = t(t(var_hat) + s02)
      var_hat[is.na(beta_hat)] = NA
      se_hat = sqrt(var_hat)
      vcov_hat = lapply(seq_len(n_tax), function(i) {
        diag(para2$vcov_hat[[i]]) = var_hat[i, ]
        return(para2$vcov_hat[[i]])
      })
      W = beta_hat/se_hat
      p_hat = 2 * pt(abs(W), df = dof, lower.tail = FALSE)
      p_hat[is.na(p_hat)] = 1
      q_hat = apply(p_hat, 2, function(x) p.adjust(x, method = p_adj_method))
      diff_abn = q_hat <= alpha & !is.na(q_hat)
    } else list2env(rust_prim, envir = environment())
    list(var_hat, se_hat, vcov_hat, W, p_hat, q_hat, diff_abn)
  }
  run_both(sprintf("primary n=%d k=%d %s rep%d", n, k, meth, rep), "primary", f_prim)
  # --- global test
  f_glob <- function() ns$.ancombc_global_F(x = cs$x, group = "grp", beta_hat = cs$beta,
                                            vcov_hat = cs$vcov, dof = cs$dof,
                                            p_adj_method = meth, alpha = alpha)
  run_both(sprintf("global n=%d k=%d %s rep%d", n, k, meth, rep), "global_F", f_glob)
  # --- pairwise (needs >= 2 group coefficients)
  if (k >= 2 && meth != "fdr") {
    f_pair <- function() ns$.ancombc_pair(x = cs$x, group = "grp", beta_hat = cs$beta,
      var_hat = cs$var_hat, vcov_hat = cs$vcov, dof = cs$dof, fwer_ctrl_method = meth,
      alpha = alpha, full_model = NULL, fix_formula = NULL, rand_formula = NULL,
      control = NULL, y = NULL, meta_data = NULL)
    run_both(sprintf("pairwise n=%d k=%d %s rep%d", n, k, meth, rep), "pairwise", f_pair)
  }
  # --- Dunnett (draws rt() from .Random.seed; run_both compares the final seed too)
  if (k >= 2 && meth != "fdr") {
    rk <- if (rep %% 3 == 0) "L'Ecuyer-CMRG" else "Mersenne-Twister"
    Bd <- c(1, 2, 7, 50)[(rep %% 4) + 1L]
    vh <- cs$var_hat; vh[is.na(cs$beta)] <- NA
    f_dunn <- function() {
      RNGkind(rk, "Inversion"); set.seed(rep)
      ns$.ancombc_dunn(x = cs$x, group = "grp", beta_hat = cs$beta, var_hat = vh,
                       dof = cs$dof, B = Bd, fwer_ctrl_method = meth, alpha = alpha)
    }
    run_both(sprintf("dunnett n=%d k=%d %s B=%d %s rep%d", n, k, meth, Bd, rk, rep),
             "dunnett", f_dunn)
    RNGkind("Mersenne-Twister", "Inversion")
  }
  # --- trend (quadprog per taxon; null draws from doRNG streams)
  if (k >= 2 && meth != "fdr" && rep %% 2 == 0) {
    inc <- diag(k); for (j in 2:k) inc[j, j - 1] <- -1
    um <- inc; if (k >= 3) um[(ceiling(k / 2) + 1):k, ] <- -um[(ceiling(k / 2) + 1):k, ]
    contrast <- list(monotonically_increasing = inc, monotonically_decreasing = -inc,
                     umbrella = um)[seq_len(if (rep %% 4 == 0) 3 else 2)]
    node <- list(k, k, ceiling(k / 2))[seq_along(contrast)]
    Bt <- c(1, 3, 20)[(rep %% 3) + 1L]
    vh <- cs$var_hat; vh[is.na(cs$beta)] <- NA
    f_tr <- function() ns$.ancombc_trend(x = cs$x, group = "grp", beta_hat = cs$beta,
      var_hat = vh, vcov_hat = cs$vcov, p_adj_method = meth, alpha = alpha,
      trend_control = list(contrast = contrast, node = node, B = Bt))
    run_both(sprintf("trend n=%d k=%d %s B=%d rep%d", n, k, meth, Bt, rep), "trend", f_tr)
  }
}
# --- non-conservative sensitivity refit (.ancombc2_sens_fit)
set.seed(77)
for (rep in 1:60) {
  n_samp <- sample(c(8, 15, 40, 120), 1); n_tax <- sample(c(1, 2, 5, 30, 200), 1)
  n_lev <- sample(2:4, 1)
  meta <- data.frame(grp = factor(sample(letters[1:n_lev], n_samp, replace = TRUE), levels = letters[1:n_lev]),
                     cov1 = rnorm(n_samp))
  meta$grp[1:n_lev] <- letters[1:n_lev]
  rownames(meta) <- paste0("S", 1:n_samp)
  if (rep %% 7 == 0) meta$cov1[2] <- NA
  O <- matrix(rpois(n_tax * n_samp, sample(c(0.5, 3, 50), 1)), n_tax, n_samp,
              dimnames = list(paste0("T", 1:n_tax), rownames(meta)))
  sf <- rnorm(n_samp, sd = 0.3)
  ff <- if (rep %% 3 == 0) "grp" else "grp + cov1"
  fe <- colnames(model.matrix(stats::formula(paste0("~ ", ff)), meta))
  ge <- fe[grepl("grp", fe)]
  pw <- rep %% 2 == 0; gl <- rep %% 4 < 2
  f_ss <- function() ns$.ancombc2_sens_fit(data = O, samp_frac = sf, meta_data = meta,
    fix_formula = ff, fix_eff = fe, pseudo = c(0.01, 0.17, 0.5)[(rep %% 3) + 1L],
    group = "grp", group_eff = ge, pairwise = pw, global = gl, p_fun = ns$.ancombc2_sens_p)
  run_both(sprintf("sens n_samp=%d n_tax=%d lev=%d %s pw=%s gl=%s rep%d", n_samp, n_tax,
                   n_lev, ff, pw, gl, rep), "sens_fit", f_ss)
}
cat(sprintf("STAGES VS R: %d byte-identical with Rust executing, %d identical but Rust declined, %d MISMATCH\n",
            n_ok, n_unused, n_bad))
if (n_bad) quit(status = 1)
