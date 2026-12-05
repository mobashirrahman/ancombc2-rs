# p.adjust with an explicit (often fractional) n, as ANCOM-BC2's mdFDR calls it:
# R's own p.adjust vs the Rust port through rb_padjust_probe, byte for byte. A case
# where R errors or warns must make Rust decline (an error from the probe).
suppressPackageStartupMessages(library(ANCOMBC)); ns <- asNamespace("ANCOMBC")
set.seed(11)
ok <- 0L; bad <- 0L; declined <- 0L; r_err <- 0L
meths <- c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "none")
for (rep in 1:20000) {
  lp <- sample(c(1:12, 30, 101), 1)
  p <- runif(lp)^sample(1:6, 1)
  if (rep %% 3 == 0) p[sample(lp, min(lp, 2))] <- NA
  if (rep %% 7 == 0) p[sample(lp, 1)] <- 1
  if (rep %% 11 == 0) p <- round(p, 2)
  nn <- sum(!is.na(p))
  n <- switch(rep %% 5 + 1, length(p), nn, nn * runif(1, 1, 4), nn + sample(0:5, 1) + 0.5,
              (lp * sample(2:60, 1)) / sample(1:30, 1))
  if (n < nn) n <- nn
  m <- meths[rep %% length(meths) + 1]
  ref <- tryCatch(withCallingHandlers(p.adjust(p, m, n = n), warning = function(w) stop(conditionMessage(w))),
                  error = function(e) NULL)
  got <- tryCatch(ns$rb_padjust_probe(p, m, n), error = function(e) NULL)
  if (is.null(ref)) { r_err <- r_err + 1L; if (!is.null(got)) { bad <- bad + 1L; cat("R FAILS, RUST NOT", m, lp, n, "\n") }; next }
  if (is.null(got)) { declined <- declined + 1L; if (nzchar(Sys.getenv("SHOW_DECLINES"))) cat("DECLINE", m, "lp", lp, "nn", nn, "n", n, "\n"); next }
  if (identical(serialize(unname(ref), NULL), serialize(got, NULL))) ok <- ok + 1L else {
    bad <- bad + 1L
    if (bad <= 8) { cat("MISMATCH", m, "lp", lp, "n", format(n, digits = 17), "\n"); print(rbind(ref, got), digits = 17) }
  }
}
cat(sprintf("P.ADJUST(n): %d identical, %d Rust declined (R succeeded), %d R failed, %d MISMATCH\n",
            ok, declined, r_err, bad))
if (bad) quit(status = 1)
