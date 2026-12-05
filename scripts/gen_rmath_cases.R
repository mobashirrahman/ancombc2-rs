# Inputs and R's own answers for the nmath transcription check (make rmath-check).
#
# Writes little-endian doubles, 7 per record:
#   fn (1 = pt, 2 = pf, 3 = pbeta), x, a, b, lower_tail, log_p, R's value
# Every region of TOMS 708 `bratio` is covered on purpose: the ANCOM-BC2 call
# shapes (pt upper tail at integer df, pf with small df1) plus direct pbeta over
# wide (a, b, x) so bpser/bup/bgrat/bfrac/basym/apser/fpser all run.
args <- commandArgs(trailingOnly = TRUE)
out <- args[[1]]
n_rand <- if (length(args) > 1) as.integer(args[[2]]) else 200000L
set.seed(20261205)
recs <- list()
add <- function(fn, x, a, b, lower, logp, val) {
  recs[[length(recs) + 1L]] <<- cbind(fn, x, a, b, lower, logp, val)
}
# --- pt: the primary-results call 2 * pt(abs(W), df, lower.tail = FALSE)
W <- c(10^runif(n_rand, -10, 3.5), abs(rnorm(n_rand, sd = 3)), 0, 1e-300, 5e-324,
       1e50, 1e60, 1e150, 1e300, Inf, NaN, NA)
df <- c(sample(1:3000, length(W) - 7L, replace = TRUE), 1, 2, 5, 30, 100, 1000, 5)
df <- rep_len(df, length(W))
for (lt in c(FALSE, TRUE)) for (lp in c(FALSE, TRUE)) {
  add(1, W, df, 0, lt, lp, pt(W, df, lower.tail = lt, log.p = lp))
  add(1, -W, df, 0, lt, lp, pt(-W, df, lower.tail = lt, log.p = lp))
}
# non-integer and large df
x2 <- rnorm(n_rand, sd = 5); df2 <- 10^runif(n_rand, -2, 7)
add(1, x2, df2, 0, FALSE, FALSE, pt(x2, df2, lower.tail = FALSE))
add(1, x2, df2, 0, TRUE, FALSE, pt(x2, df2, lower.tail = TRUE))
# --- pf: the global test pf(W, n_grp, dof, both tails)
Wf <- c(10^runif(n_rand, -8, 5), 0, 1e300, Inf)
d1 <- rep_len(sample(1:12, length(Wf), replace = TRUE), length(Wf))
d2 <- rep_len(sample(1:3000, length(Wf), replace = TRUE), length(Wf))
for (lt in c(FALSE, TRUE)) add(2, Wf, d1, d2, lt, FALSE, pf(Wf, d1, d2, lower.tail = lt))
d1b <- 10^runif(n_rand, -1, 4); d2b <- 10^runif(n_rand, -1, 5); Wb <- 10^runif(n_rand, -4, 4)
add(2, Wb, d1b, d2b, FALSE, FALSE, pf(Wb, d1b, d2b, lower.tail = FALSE))
add(2, Wb, d1b, d2b, TRUE, TRUE, pf(Wb, d1b, d2b, lower.tail = TRUE, log.p = TRUE))
# --- pbeta, wide
for (rg in list(c(-3, 0), c(-3, 1), c(0, 1.3), c(0, 2), c(1, 3), c(1.5, 4), c(-6, 5))) {
  a <- 10^runif(n_rand %/% 2, rg[1], rg[2]); b <- 10^runif(n_rand %/% 2, rg[1], rg[2])
  x <- runif(n_rand %/% 2)
  x[seq(1, length(x), 7)] <- 10^runif(length(seq(1, length(x), 7)), -20, -1)
  x[seq(2, length(x), 11)] <- 1 - 10^runif(length(seq(2, length(x), 11)), -15, -1)
  for (lt in c(FALSE, TRUE)) for (lp in c(FALSE, TRUE))
    add(3, x, a, b, lt, lp, suppressWarnings(pbeta(x, a, b, lower.tail = lt, log.p = lp)))
}
# near a/b ~ lambda boundaries for basym
a <- 10^runif(n_rand %/% 2, 2, 5); b <- a * runif(n_rand %/% 2, 0.5, 2)
x <- a / (a + b) + rnorm(n_rand %/% 2, sd = 0.01); x <- pmin(pmax(x, 1e-9), 1 - 1e-9)
for (lt in c(FALSE, TRUE)) for (lp in c(FALSE, TRUE))
  add(3, x, a, b, lt, lp, pbeta(x, a, b, lower.tail = lt, log.p = lp))
m <- do.call(rbind, recs)
storage.mode(m) <- "double"
con <- file(out, "wb"); writeBin(as.vector(t(m)), con, size = 8, endian = "little"); close(con)
cat(sprintf("wrote %d records to %s\n", nrow(m), out))
