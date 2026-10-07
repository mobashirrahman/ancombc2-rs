# S11: the E-M bias estimate against the pinned `.bias_em`, byte for byte.
#
#   R_LIBS=<replacement lib> Rscript scripts/check_bias_em.R
#
# The reference is the pinned source, sourced unmodified, so the Nelder-Mead steps run
# through the *installed* `nloptr`. `.bias_em` returns only `c(delta_em, delta_wls,
# var_delta)`, so a per-iteration trace is recovered by running it with `max_iter = 1,
# 2, ...`: the loop is deterministic, so the run capped at k iterations *is* the first k
# iterations of the long run, and agreement at every k pins every iteration's
# parameters (each of which feeds `delta_em` or the WLS clusters).

suppressMessages(library(ANCOMBC))
stopifnot(ANCOMBC:::rb_available())
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(sub("^--file=", "", args[grep("^--file=", args)]))
E <- new.env(parent = asNamespace("stats"))
sys.source(file.path(here, "..", "reference", "ANCOMBC", "R", "ancombc_bias_correct.R"), envir = E)

checks <- 0L; fails <- 0L
ok <- function(what, cond, why = "") {
  checks <<- checks + 1L
  if (isTRUE(cond)) cat("ok   ", what, "\n")
  else { fails <<- fails + 1L; cat("FAIL ", what, if (nzchar(why)) paste0(" -- ", why), "\n") }
}
hex <- function(d) paste0("0x", paste(rev(as.character(writeBin(d, raw()))), collapse = ""))
same <- function(a, b) identical(vapply(as.double(a), hex, ""), vapply(as.double(b), hex, ""))
show <- function(a, b) paste(sprintf("%s got %s want %s", c("delta_em", "delta_wls", "var_delta")[seq_along(a)],
                                     vapply(as.double(a), hex, ""), vapply(as.double(b), hex, "")), collapse = "; ")

run_case <- function(name, beta, var_hat, tol = 1e-5, max_iter = 100L) {
  cat(sprintf("\n--- %s  (n = %d, tol %g, max_iter %d)\n", name, length(beta), tol, max_iter))
  names(beta) <- names(var_hat) <- paste0("t", seq_along(beta))
  want <- try(E$.bias_em(beta, var_hat, tol, max_iter), silent = TRUE)
  got <- try(ANCOMBC:::rb_em_probe(beta, var_hat, tol, max_iter), silent = TRUE)
  if (inherits(want, "try-error")) {
    ok(paste0(name, ": reference errors, so must the candidate"), inherits(got, "try-error"),
       paste("reference said:", trimws(as.character(want))))
    return(invisible())
  }
  if (inherits(got, "try-error")) return(ok(paste0(name, ": the probe runs"), FALSE, as.character(got)))
  ok(paste0(name, ": the probe runs"), TRUE)
  ok(paste0(name, ": delta_em, delta_wls, var_delta are byte-identical"),
     same(got$out, want), show(got$out, want))
  # Trace: agreement after each truncated number of iterations.
  k_end <- min(got$iterations, 12L)
  bad <- NULL
  for (k in seq_len(k_end)) {
    w <- E$.bias_em(beta, var_hat, tol, k)
    g <- ANCOMBC:::rb_em_probe(beta, var_hat, tol, k)$out
    if (!same(g, w)) { bad <- k; break }
  }
  ok(paste0(name, ": agrees at every iteration cap 1..", k_end, " (", got$iterations, " iterations)"),
     is.null(bad), if (!is.null(bad)) sprintf("first disagreement at max_iter = %d: %s", bad,
        show(ANCOMBC:::rb_em_probe(beta, var_hat, tol, bad)$out, E$.bias_em(beta, var_hat, tol, bad))) else "")
}

set.seed(7)
mix <- function(n, p0 = 0.8, d = 0.05, l1 = -2, l2 = 2.5) {
  z <- sample(0:2, n, TRUE, c(p0, (1 - p0) / 2, (1 - p0) / 2))
  nu <- runif(n, 0.01, 0.3)
  b <- d + c(0, l1, l2)[z + 1] + rnorm(n, sd = sqrt(nu + c(0, 0.4, 0.6)[z + 1]))
  list(beta = b, nu = nu)
}

m <- mix(30);   run_case("30 taxa", m$beta, m$nu)
m <- mix(200);  run_case("200 taxa", m$beta, m$nu)
m <- mix(200);  run_case("200 taxa, tight tol", m$beta, m$nu, tol = 1e-9, max_iter = 200L)
m <- mix(2000); run_case("2000 taxa", m$beta, m$nu)
m <- mix(500, p0 = 0.98); run_case("500 taxa, almost no outliers", m$beta, m$nu)
m <- mix(500, p0 = 0.5);  run_case("500 taxa, half outliers", m$beta, m$nu)
m <- mix(60); m$beta[c(3, 9)] <- NA; m$nu[14] <- NA
run_case("60 taxa with NA beta / NA variance", m$beta, m$nu)
m <- mix(12);   run_case("12 taxa", m$beta, m$nu)
m <- mix(8);    run_case("8 taxa", m$beta, m$nu)
m <- mix(100);  m$beta <- round(m$beta, 1); run_case("100 taxa, heavy ties", m$beta, m$nu)
run_case("identical beta (every fallback fires)", rep(0.3, 20), runif(20, 0.1, 0.2))
m <- mix(50);   m$nu[5] <- 0; run_case("a zero variance (reference stops)", m$beta, m$nu)
m <- mix(300);  run_case("max_iter = 3 (non-convergence)", m$beta, m$nu, tol = 1e-12, max_iter = 3L)

cat(sprintf("\n%d/%d checks passed\n", checks - fails, checks))
if (fails > 0L) quit(status = 1L)
