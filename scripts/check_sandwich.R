# S10: the sandwich variance against the pinned `.sandwich_vcov`, byte for byte.
#
#   R_LIBS=<replacement lib> Rscript scripts/check_sandwich.R
#
# The reference is the pinned source sourced unmodified. `XTX_inv` is computed by R
# (`MASS::ginv(t(x_cc) %*% x_cc)`, an LAPACK SVD and a blocked `dgemm`) and handed to
# the Rust side, so the comparison is of everything *else*: the outer products, the
# per-sample accumulation, the `NA -> 0.1` rule, and the two `%*%` per taxon.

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
bytes <- function(x) serialize(x, NULL, ascii = FALSE, xdr = TRUE, version = 3)
hex <- function(d) paste0("0x", paste(rev(as.character(writeBin(d, raw()))), collapse = ""))
first_diff <- function(a, b) {
  a <- as.double(a); b <- as.double(b)
  if (length(a) != length(b)) return(sprintf("length %d vs %d", length(a), length(b)))
  i <- which(vapply(seq_along(a), function(k) hex(a[k]) != hex(b[k]), NA))
  if (!length(i)) return("(bits agree; attributes differ)")
  paste(sprintf("%d: got %s want %s", head(i, 3), vapply(a[head(i, 3)], hex, ""),
                vapply(b[head(i, 3)], hex, "")), collapse = "; ")
}

run_case <- function(name, x, eps) {
  cat(sprintf("\n--- %s  (%d taxa x %d samples, p = %d)\n", name, nrow(eps), ncol(eps), ncol(x)))
  fe <- colnames(x)
  x_cc <- x[stats::complete.cases(x), , drop = FALSE]
  xtx_inv <- MASS::ginv(t(x_cc) %*% x_cc)
  want <- E$.sandwich_vcov(x, eps, fe)
  got <- try(ANCOMBC:::rb_sandwich_probe(x, eps, xtx_inv), silent = TRUE)
  if (inherits(got, "try-error")) return(ok(paste0(name, ": the probe runs"), FALSE, as.character(got)))
  ok(paste0(name, ": the probe runs"), TRUE)
  wv <- lapply(want$vcov_hat, unname)
  ok(paste0(name, ": vcov_hat is byte-identical for every taxon"),
     identical(bytes(got$vcov_hat), bytes(wv)),
     { k <- which(!vapply(seq_along(wv), function(i) identical(bytes(got$vcov_hat[[i]]), bytes(wv[[i]])), NA))[1]
       paste("first differing taxon", k, "--", first_diff(got$vcov_hat[[k]], wv[[k]])) })
  wh <- unname(want$var_hat)
  ok(paste0(name, ": var_hat is byte-identical"), identical(bytes(got$var_hat), bytes(wh)),
     first_diff(got$var_hat, wh))
}

set.seed(31)
mk <- function(nt, ns) matrix(rnorm(nt * ns), nt, ns) * 0.3

g2 <- factor(rep(c("a", "b"), each = 6))
x2 <- model.matrix(~ g2); colnames(x2) <- c("(Intercept)", "g2b")
run_case("two-group", x2, mk(8, 12))

x1 <- matrix(1, 12, 1); colnames(x1) <- "(Intercept)"
run_case("intercept only (p = 1)", x1, mk(5, 12))

g3 <- factor(rep(c("a", "b", "c"), each = 4))
x3 <- model.matrix(~ g3); colnames(x3) <- c("(Intercept)", "g3b", "g3c")
e3 <- mk(10, 12); e3[2, 3] <- NA; e3[5, 6] <- NA; e3[7, ] <- NA
run_case("three-group, missing residuals", x3, e3)

g5 <- factor(rep(letters[1:5], length.out = 40))
x5 <- model.matrix(~ g5); colnames(x5) <- c("(Intercept)", paste0("g5", letters[2:5]))
run_case("five-group, 60 taxa", x5, mk(60, 40))

xi <- x3; xi[5, 2] <- NA
run_case("incomplete design row", xi, mk(6, 12))

xs <- cbind(x2, dup = x2[, 2]); colnames(xs)[3] <- "dup"
run_case("singular design (ginv does the work)", xs, mk(6, 12))

eb <- mk(6, 12); eb[1, ] <- eb[1, ] * 1e150
run_case("huge residuals (overflow to Inf)", x2, eb)

two <- data.frame(g = factor(rep(c("a", "b"), 20)), h = factor(rep(c("u", "v"), each = 20)))
xt <- model.matrix(~ g * h, two)
run_case("interaction, 200 taxa", xt, mk(200, 40))

cat(sprintf("\n%d/%d checks passed\n", checks - fails, checks))
if (fails > 0L) quit(status = 1L)
