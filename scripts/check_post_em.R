# S12 (part): the arithmetic after the E-M, and p.adjust, byte for byte.
#
#   R_LIBS=<replacement lib> Rscript scripts/check_post_em.R
#
# `p` itself is *not* compared here: it is `2 * pt(abs(W), df, lower.tail = FALSE)`, and
# R's `pt` (TOMS 708) is asked of R rather than transcribed. What is compared is
#   1. `ancombc_prep.R:222-246` -- the bias-adjusted variance, `s02`, the regularised
#      variance, `se` and `W` -- written here as the reference's own statements;
#   2. `p.adjust` for every method the pipeline accepts, against `stats::p.adjust`.

suppressMessages(library(ANCOMBC))
stopifnot(ANCOMBC:::rb_available())
checks <- 0L; fails <- 0L
ok <- function(what, cond, why = "") {
  checks <<- checks + 1L
  if (isTRUE(cond)) cat("ok   ", what, "\n")
  else { fails <<- fails + 1L; cat("FAIL ", what, if (nzchar(why)) paste0(" -- ", why), "\n") }
}
bytes <- function(x) serialize(x, NULL, ascii = FALSE, xdr = TRUE, version = 3)
hex <- function(d) paste0("0x", paste(rev(as.character(writeBin(d, raw()))), collapse = ""))
fd <- function(a, b) {
  a <- as.double(a); b <- as.double(b)
  if (length(a) != length(b)) return(sprintf("length %d vs %d", length(a), length(b)))
  i <- which(vapply(seq_along(a), function(k) hex(a[k]) != hex(b[k]), NA))
  if (!length(i)) return("(bits agree; attributes differ)")
  paste(sprintf("%d: got %s want %s", head(i, 3), vapply(a[head(i, 3)], hex, ""),
                vapply(b[head(i, 3)], hex, "")), collapse = "; ")
}

post_case <- function(name, beta, var_hat, var_delta, s0_perc) {
  cat(sprintf("\n--- post-E-M: %s  (%d x %d, s0_perc %s)\n", name, nrow(beta), ncol(beta),
              format(s0_perc)))
  # ancombc_prep.R:222-246, statement for statement
  vh <- sweep(var_hat, 2, var_delta, "+") + 2 * sqrt(sweep(var_hat, 2, var_delta, "*"))
  var_bc <- vh
  if (is.null(s0_perc)) { s02 <- 0 } else {
    s02 <- apply(vh, 2, function(x) stats::quantile(x, s0_perc, na.rm = TRUE))
  }
  vh <- t(t(vh) + s02)
  vh[is.na(beta)] <- NA
  se <- sqrt(vh)
  W <- beta / se
  got <- ANCOMBC:::rb_post_probe(beta, var_hat, var_delta, s0_perc)
  ok(paste0(name, ": bias-adjusted variance"), identical(bytes(got$var_bc), bytes(unname(var_bc))), fd(got$var_bc, var_bc))
  ok(paste0(name, ": s02"), identical(bytes(got$s02), bytes(rep(unname(s02), length.out = ncol(beta)))), fd(got$s02, rep(s02, length.out = ncol(beta))))
  ok(paste0(name, ": regularised variance"), identical(bytes(got$var), bytes(unname(vh))), fd(got$var, vh))
  ok(paste0(name, ": se_hat"), identical(bytes(got$se), bytes(unname(se))), fd(got$se, se))
  ok(paste0(name, ": W"), identical(bytes(got$W), bytes(unname(W))), fd(got$W, W))
}

set.seed(12)
mk <- function(n, p, na = 0) {
  b <- matrix(rnorm(n * p), n, p); v <- matrix(runif(n * p, 0.001, 0.5), n, p)
  if (na > 0) { b[sample(length(b), na)] <- NA; v[sample(length(v), na)] <- NA }
  list(b = b, v = v)
}
m <- mk(50, 2);        post_case("50 x 2", m$b, m$v, runif(2, 0.001, 0.05), 0.05)
m <- mk(500, 5);       post_case("500 x 5", m$b, m$v, runif(5, 0.001, 0.05), 0.05)
m <- mk(500, 3);       post_case("s0_perc = NULL", m$b, m$v, runif(3, 0.001, 0.05), NULL)
m <- mk(80, 4, na = 30); post_case("NA beta and NA variance", m$b, m$v, runif(4, 0.001, 0.05), 0.1)
m <- mk(40, 2);        post_case("var_delta = 0", m$b, m$v, c(0, 0), 0.05)
m <- mk(40, 2);        post_case("var_delta >> variance", m$b, m$v, c(5, 50), 0.05)
m <- mk(30, 2);        m$v[3, 1] <- 0; m$b[3, 1] <- 0
post_case("zero variance and zero beta (0/0)", m$b, m$v, c(0, 0), NULL)
m <- mk(30, 1);        post_case("one column", m$b, m$v, 0.01, 0.05)
m <- mk(12, 2);        m$v[2, 1] <- Inf; post_case("an infinite variance", m$b, m$v, c(0.01, 0.01), 0.05)

pa_case <- function(name, p, n = length(p)) {
  for (meth in c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "none")) {
    want <- stats::p.adjust(p, method = meth, n = n)
    got <- ANCOMBC:::rb_padjust_probe(p, meth, n)
    ok(sprintf("p.adjust %-10s %s", meth, name), identical(bytes(got), bytes(unname(want))), fd(got, want))
  }
}
cat("\n--- p.adjust\n")
pa_case("n = 1", 0.3)
pa_case("n = 2", c(0.01, 0.2))
pa_case("n = 5", runif(5))
pa_case("n = 100", runif(100))
pa_case("n = 1000", runif(1000)^3)
pa_case("heavy ties", round(runif(60), 1))
pa_case("zeros and ones", c(0, 0, 1, 1, 0.5, 0.5, 1e-300, 1))
pa_case("n larger than length", runif(20), n = 50)

cat(sprintf("\n%d/%d checks passed\n", checks - fails, checks))
if (fails > 0L) quit(status = 1L)
