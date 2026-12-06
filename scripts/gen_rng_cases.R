# Cases for the Rust port of R's RNG (crates/ancombc2-stats/src/rmath/rng.rs):
# per case, the starting .Random.seed, the draw kind, its parameter, the draws (as bit
# patterns) and the final .Random.seed. Written as text for examples/rng_check.rs.
args <- commandArgs(TRUE); out <- args[1]
con <- file(out, "w")
emit <- function(kind, par, n) {
  force(n)  # n is a lazy sample() call: draw it before the seed snapshot
  s0 <- .Random.seed
  d <- switch(kind, unif = runif(n), norm = rnorm(n), exp = rexp(n),
              gamma = rgamma(n, par), chisq = rchisq(n, par), t = rt(n, par))
  s1 <- .Random.seed
  writeLines(c(sprintf("case %s %.17g %d", kind, par, n),
               paste(s0, collapse = " "),
               paste(sprintf("%s", vapply(d, function(v) paste(as.character(rev(writeBin(v, raw(), endian = "little"))), collapse = ""), "")), collapse = " "),
               paste(s1, collapse = " ")), con)
}
set.seed(1)
n_case <- 0
for (rk in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
  for (rep in 1:60) {
    RNGkind(rk, "Inversion"); set.seed(rep * 7919 + nchar(rk))
    # advance a random amount so MT's mti sits anywhere, including near 624
    invisible(runif(sample(0:1300, 1)))
    for (kind in c("unif", "norm", "exp", "gamma", "chisq", "t")) {
      par <- switch(kind, gamma = c(0.05, 0.5, 0.999, 1, 2.5, 3.686, 5, 13.022, 20, 1e4)[(rep %% 10) + 1],
                    chisq = c(0.3, 1, 2, 3, 7.5, 30, 101, 1e5)[(rep %% 8) + 1],
                    t = c(0.5, 1, 2, 3, 5, 10, 29, 100, 1e6, Inf)[(rep %% 10) + 1], 0)
      emit(kind, par, sample(c(1, 2, 5, 50, 700), 1)); n_case <- n_case + 1
    }
  }
}
close(con); cat("rng cases:", n_case, "\n")
