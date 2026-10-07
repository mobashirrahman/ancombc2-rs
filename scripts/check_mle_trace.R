# S09: the iterative MLE, iteration by iteration, against the pinned reference.
#
#   R_LIBS=<replacement lib> Rscript scripts/check_mle_trace.R
#
# The reference side is the *pinned source itself*: `reference/ANCOMBC/R/
# ancombc_bias_correct.R` is sourced unmodified, so `.lm_fit_all` and `.iter_mle` are
# the original functions. `.iter_mle` returns only the final `epsilon`-free result, so
# the per-iteration trace comes from a transcription of its loop (the same statements,
# with `epsilon` recorded) that calls the *original* `.lm_fit_all`. The transcription
# is itself checked against `.iter_mle`'s own `beta` and `theta`, so it cannot drift
# unnoticed.
#
# The candidate side is `ANCOMBC:::rb_mle_probe()`, which runs the Rust
# `iter_mle_estimate_theta`. Everything is compared with `serialize()`, not `==`.

suppressMessages(library(ANCOMBC))
stopifnot(ANCOMBC:::rb_available())

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(sub("^--file=", "", args[grep("^--file=", args)]))
src <- file.path(here, "..", "reference", "ANCOMBC", "R", "ancombc_bias_correct.R")
E <- new.env(parent = asNamespace("stats"))
sys.source(src, envir = E)

checks <- 0L; fails <- 0L
ok <- function(what, cond, why = "") {
  checks <<- checks + 1L
  if (isTRUE(cond)) cat("ok   ", what, "\n")
  else { fails <<- fails + 1L; cat("FAIL ", what, if (nzchar(why)) paste0(" -- ", why), "\n") }
}
bytes <- function(x) serialize(x, NULL, ascii = FALSE, xdr = TRUE, version = 3)
same <- function(a, b) identical(bytes(a), bytes(b))
bits <- function(v) vapply(as.double(v), function(d)
  sprintf("0x%016s", paste(rev(as.character(writeBin(d, raw()))), collapse = "")), "")
diff_at <- function(a, b, k = 3L) {
  a <- as.double(a); b <- as.double(b)
  if (length(a) != length(b)) return(sprintf("length %d vs %d", length(a), length(b)))
  i <- which(bits(a) != bits(b)); if (!length(i)) return("(bits agree; attributes differ)")
  paste(sprintf("%d: got %s want %s", head(i, k), bits(a)[head(i, k)], bits(b)[head(i, k)]),
        collapse = "; ")
}

# `.iter_mle`'s `theta = NULL` loop, with epsilon recorded. Statement for statement.
ref_trace <- function(x, y, meta_data, tformula, tol, max_iter) {
  theta <- rep(0, ncol(y))
  beta <- E$.lm_fit_all(x, sweep(y, 2, theta, "-"), meta_data, tformula)$beta
  iterNum <- 0; epsilon <- 100; y_crt_hat <- NULL; trace <- numeric(0)
  while (epsilon > tol & iterNum < max_iter) {
    fit_res <- E$.lm_fit_all(x, sweep(y, 2, theta, "-"), meta_data, tformula)
    beta_new <- fit_res$beta
    y_crt_hat <- fit_res$fitted
    theta_new <- colMeans(y - y_crt_hat, na.rm = TRUE)
    epsilon <- sqrt(sum((beta_new - beta)^2, na.rm = TRUE) +
                      sum((theta_new - theta)^2, na.rm = TRUE))
    iterNum <- iterNum + 1
    beta <- beta_new
    theta <- theta_new
    trace <- c(trace, epsilon)
  }
  if (is.null(y_crt_hat)) {
    y_crt_hat <- E$.lm_fit_all(x, sweep(y, 2, theta, "-"), meta_data, tformula)$fitted
  }
  eps <- t(t(y - y_crt_hat) - theta)
  list(beta = beta, theta = theta, eps = eps, trace = trace, iterations = iterNum)
}

run_case <- function(name, meta, formula, y, tol = 1e-2, max_iter = 20L) {
  cat(sprintf("\n--- %s  (%d taxa x %d samples, tol %g, max_iter %d)\n", name,
              nrow(y), ncol(y), tol, max_iter))
  x <- stats::model.matrix(stats::formula(paste("~", formula)), meta)
  storage.mode(x) <- "double"
  tf <- stats::formula(paste0("y_crt ~ ", formula))
  rn <- paste0("t", seq_len(nrow(y))); cn <- as.character(seq_len(ncol(y)))
  dimnames(y) <- list(rn, cn)
  rownames(meta) <- cn
  want <- ref_trace(x, y, meta, tf, tol, max_iter)
  set.seed(1)
  whole <- E$.iter_mle(x = x, y = y, meta_data = meta, formula = formula,
                       theta = NULL, tol = tol, max_iter = max_iter)
  ok(paste0(name, ": the transcription's beta is .iter_mle's"),
     same(unname(want$beta), unname(whole$beta)), "the transcription has drifted")
  ok(paste0(name, ": the transcription's theta is .iter_mle's"),
     same(unname(want$theta), unname(whole$theta)), "the transcription has drifted")
  cat(sprintf("  reference: %d iterations, final epsilon %.6g\n", want$iterations,
              tail(want$trace, 1)))

  got <- try(ANCOMBC:::rb_mle_probe(x, unname(y), tol, max_iter), silent = TRUE)
  if (inherits(got, "try-error")) { ok(paste0(name, ": the probe runs"), FALSE, as.character(got)); return(invisible()) }
  ok(paste0(name, ": the probe runs"), TRUE)
  ok(paste0(name, ": iteration count"), identical(got$iterations, as.integer(want$iterations)),
     sprintf("got %d want %d", got$iterations, want$iterations))
  gt <- got$trace[seq_len(got$iterations)]
  ok(paste0(name, ": epsilon trace is byte-identical, every iteration"),
     same(gt, want$trace), diff_at(gt, want$trace))
  ok(paste0(name, ": beta is byte-identical"), same(got$beta, unname(want$beta)),
     diff_at(got$beta, want$beta))
  ok(paste0(name, ": theta is byte-identical"), same(got$theta, unname(want$theta)),
     diff_at(got$theta, want$theta))
  ok(paste0(name, ": residuals eps are byte-identical"), same(got$eps, unname(want$eps)),
     diff_at(got$eps, want$eps))
}

set.seed(2026)
mk_y <- function(nt, ns, shift = 1) matrix(rnorm(nt * ns), nt, ns) + shift

n <- 12
g2 <- factor(rep(c("a", "b"), each = n / 2))
meta2 <- data.frame(g = g2)
run_case("two-group", meta2, "g", mk_y(8, n))
run_case("two-group tight tol", meta2, "g", mk_y(8, n), tol = 1e-6, max_iter = 50L)

g3 <- factor(rep(c("a", "b", "c"), each = 4))
y3 <- mk_y(10, n); y3[2, 3] <- NA; y3[5, 6] <- NA
run_case("three-group, scattered NA", data.frame(g = g3), "g", y3, tol = 1e-5)

y3b <- mk_y(6, n); y3b[2, g3 == "c"] <- NA; y3b[3, g3 == "b"] <- NA
run_case("three-group, a level absent for a taxon", data.frame(g = g3), "g", y3b, tol = 1e-5)

ybig <- mk_y(6, n); ybig[1, ] <- ybig[1, ] * 1e12
run_case("one huge taxon", meta2, "g", ybig, tol = 1e-4)

g5 <- factor(rep(letters[1:5], length.out = 40))
y5 <- mk_y(30, 40, shift = 3); y5[sample(length(y5), 60)] <- NA
run_case("five-group, 30 taxa, 5% NA", data.frame(g = g5), "g", y5, tol = 1e-5, max_iter = 40L)

two <- data.frame(g = factor(rep(c("a", "b"), 20)), h = factor(rep(c("u", "v"), each = 20)))
y40 <- mk_y(25, 40); y40[sample(length(y40), 40)] <- NA
run_case("two factors", two, "g + h", y40, tol = 1e-6, max_iter = 40L)

# Interaction: the formula the reference accepts as `g * h`'s expansion.
yi <- mk_y(12, 40)
run_case("interaction", two, "g + h + g:h", yi, tol = 1e-6, max_iter = 40L)
yi2 <- yi; yi2[sample(length(yi2), 50)] <- NA
run_case("interaction, scattered NA", two, "g + h + g:h", yi2, tol = 1e-6, max_iter = 40L)

# Sparse: most cells missing, so taxa are underdetermined (fewer observations than
# coefficients) and some see a single level, which makes the per-taxon lm() fail.
set.seed(77)
ys <- mk_y(20, 30, shift = 2); ys[sample(length(ys), 0.7 * length(ys))] <- NA
g5s <- factor(rep(letters[1:5], length.out = 30))
run_case("sparse five-group (underdetermined, one-level taxa)", data.frame(g = g5s), "g",
         ys, tol = 1e-5, max_iter = 30L)

# One taxon observed in a single sample only, and one with no observation at all.
yo <- mk_y(6, 12); yo[2, -1] <- NA; yo[4, ] <- NA
run_case("single-observation and empty taxa", meta2, "g", yo, tol = 1e-5)

cat(sprintf("\n%d/%d checks passed\n", checks - fails, checks))
if (fails > 0L) quit(status = 1L)
