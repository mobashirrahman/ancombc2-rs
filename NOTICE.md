# Third-party provenance and licensing

This file records which code in this repository is a translation of, or was written
against, third-party source, and under what terms that source is distributed. **It
flags an open licensing decision for the maintainer** (see "Open decision").

## Translations of R's own sources

The "exact replacement" work (`IMPROVED_PLAN.md`) reproduces R's arithmetic
bit for bit, and for that the routines below are statement-for-statement
transcriptions of files in the R 4.5.3 distribution. R's own sources are licensed
**GPL-2.0-or-later** (GPL-2 | GPL-3), copyright the R Core Team and contributors.

| Rust | Transcribed from (R-4.5.3) |
| --- | --- |
| `crates/ancombc2-core/src/matrix/dqrls.rs` (`dqrdc2`, `dqrsl`, `dqrls`, reference `dnrm2`) | `src/appl/dqrdc2.f`, `src/appl/dqrsl.f`, `src/appl/dqrls.f`, `src/extra/blas/blas2.f90` |
| `crates/ancombc2-core/src/rnum.rs` (`dnorm4`, `r_mean`, `r_var_narm`, `r_quantile7_narm`, `r_sum_narm`) | `src/nmath/dnorm.c`, `src/main/summary.c`, `src/library/stats/src/cov.c`, `src/library/stats/R/quantile.R` |

## Translation of NLopt

`rnum.rs::nlopt_nelder_mead` is a transcription of NLopt 2.10.0
`src/algs/neldermead/nldrmd.c`, `src/util/stop.c` and `src/api/options.c`, which are
**MIT-licensed**, copyright Massachusetts Institute of Technology and Steven G. Johnson:

> Permission is hereby granted, free of charge, to any person obtaining a copy of this
> software and associated documentation files (the "Software"), to deal in the Software
> without restriction, including without limitation the rights to use, copy, modify, merge,
> publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons
> to whom the Software is furnished to do so, subject to the following conditions: The above
> copyright notice and this permission notice shall be included in all copies or substantial
> portions of the Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.

## Behaviour read from, but not copied from, other projects

* `matrix/dqrls.rs` (`OpenBlasHaswell`) and `matrix/gemm.rs` reproduce the *accumulation
  order* of OpenBLAS's Haswell/Zen `ddot`, `daxpy`, `dnrm2` and `dgemm` kernels
  (BSD-3-Clause), as read from `kernel/x86_64/*`. They are an independent
  implementation of that order, not a copy of the kernels.

## Upstream ANCOMBC

`reference/ANCOMBC/` and `r/ANCOMBC/` carry the upstream package's R sources
(Artistic-2.0, as the upstream `DESCRIPTION` states).

## Open decision (maintainer)

The workspace and the R wrapper declare **Artistic-2.0**. GPL-2.0-or-later code cannot
be relicensed under Artistic-2.0, so the two R-derived rows above are not covered by
the current declaration. Artistic-2.0 is GPL-compatible, so the straightforward
resolution is to license the *combined* Rust workspace as **GPL-2.0-or-later** (and keep
the Artistic-2.0 text for the vendored upstream R code). The alternative is to remove the
R-derived transcriptions and obtain the same arithmetic by calling R at run time, as the
row-reduction and `XTX_inv` seams already do; that keeps the Rust code free of R's
sources but gives up speed on those stages.

**Do not publish a release until this is decided.** No further R C/Fortran sources
(for example `toms708.c` for an exact `pt`, or `pgamma.c` for `pchisq`) should be
transcribed until it is.
