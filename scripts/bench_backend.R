# Diagnostic timing of one ancombc2() call, original vs replacement(+Rust backend).
#   R_LIBS=<lib> [ANCOMBC_RUST=1] Rscript scripts/bench_backend.R N_TAXA N_SAMP REPS
# Not a release gate (IMPROVED_PLAN B1/P1-P5): single host, 1 core, small synthetic data.
suppressMessages(library(ANCOMBC))
a <- as.integer(commandArgs(trailingOnly = TRUE))
nt <- a[[1]]; ns <- a[[2]]; reps <- a[[3]]
set.seed(2026)
grp <- factor(rep(c("a", "b"), length.out = ns))
mu <- exp(rnorm(nt, 3, 1))
cnt <- matrix(rnbinom(nt * ns, mu = mu * ifelse(grp[col(matrix(0, nt, ns))] == "b" & row(matrix(0, nt, ns)) <= nt / 10, 3, 1), size = 2), nt, ns)
rownames(cnt) <- paste0("t", seq_len(nt)); colnames(cnt) <- paste0("s", seq_len(ns))
meta <- data.frame(group = grp, batch = factor(rep(c("x", "y", "z"), length.out = ns)), row.names = colnames(cnt))
run <- function() suppressMessages(suppressWarnings(
  ANCOMBC::ancombc2(data = cnt, taxa_are_rows = TRUE, meta_data = meta, fix_formula = "group",
                    p_adj_method = "holm", prv_cut = 0.05, lib_cut = 0, group = "group",
                    pseudo_sens = FALSE, alpha = 0.05, n_cl = 1, verbose = FALSE)))
res <- run()                           # warm-up, and the result whose digest is reported
f <- tempfile(); writeBin(serialize(res, NULL, ascii = FALSE, xdr = TRUE, version = 3), f)
digest <- unname(tools::md5sum(f)); unlink(f)
t <- vapply(seq_len(reps), function(i) system.time(run())[["elapsed"]], 0)
cat(sprintf("%-11s %5d x %-4d  median %.3fs  min %.3fs  (%d reps)  result md5 %s\n",
            if (identical(Sys.getenv("ANCOMBC_RUST"), "1")) "replacement+" else "baseline",
            nt, ns, median(t), min(t), reps, substr(digest, 1, 12)))
