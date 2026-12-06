# Third-party provenance and licensing

This file records which code in this repository is a translation of, or was written
against, third-party source, and under what terms that source is distributed. **It
records the licensing decision** (see "Licensing decision").

## Translations of R's own sources

The "exact replacement" work (`IMPROVED_PLAN.md`) reproduces R's arithmetic
bit for bit, and for that the routines below are statement-for-statement
transcriptions of files in the R 4.5.3 distribution. R's own sources are licensed
**GPL-2.0-or-later** (GPL-2 | GPL-3), copyright the R Core Team and contributors,
and the Rust files transcribing them are distributed under the same terms.

| Rust | Transcribed from (R-4.5.3) |
| --- | --- |
| `crates/ancombc2-core/src/matrix/dqrls.rs` (`dqrdc2`, `dqrsl`, `dqrls`, reference `dnrm2`) | `src/appl/dqrdc2.f`, `src/appl/dqrsl.f`, `src/appl/dqrls.f`, `src/extra/blas/blas2.f90` |
| `crates/ancombc2-stats/src/rmath/` (`pt`, `pf`, `pbeta`, `bratio` and the TOMS 708 helpers, `lbeta`, `gammafn`, `lgammafn`, `lgammacor`, `stirlerr`, `chebyshev_eval`, `sinpi`, `logspace_add`) | `src/nmath/pt.c`, `pf.c`, `pbeta.c`, `toms708.c`, `lbeta.c`, `gamma.c`, `lgamma.c`, `lgammacor.c`, `stirlerr.c`, `chebyshev.c`, `cospi.c`, `pgamma.c` |
| `crates/ancombc2-stats/src/rmath/rng.rs` (Mersenne-Twister and L'Ecuyer-CMRG `unif_rand`, inversion `norm_rand`, `exp_rand`, `rgamma`, `rchisq`, `rt`, `qnorm5`) | `src/main/RNG.c`, `src/nmath/snorm.c`, `sexp.c`, `rgamma.c`, `rchisq.c`, `rt.c`, `qnorm.c` |
| `crates/ancombc2-core/src/matrix/native.rs` (`matprod` dispatch, `La_svd`, `La_chol`, `La_chol2inv`; `MASS::ginv`, GPL-2 \| GPL-3, from MASS 7.3) | `src/main/array.c`, `src/modules/lapack/Lapack.c` |
| `crates/ancombc2-core/src/quadprog.rs` (`dpofa`) | `src/appl/dpofa.f` |
| `crates/ancombc2-core/src/rnum.rs` (`dnorm4`, `r_mean`, `r_var_narm`, `r_quantile7_narm`, `r_sum_narm`) | `src/nmath/dnorm.c`, `src/main/summary.c`, `src/library/stats/src/cov.c`, `src/library/stats/R/quantile.R` |

## Translation of quadprog

`crates/ancombc2-core/src/quadprog.rs` (`qpgen2`, `dposl`, `dpori`) transcribes
quadprog 1.5-8 `src/solve.QP.f` and `src/util.f` (S original by Berwin A. Turlach, R
port by Andreas Weingessel), licensed **GPL (>= 2)**, and is distributed under the
same terms.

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

## Licensing decision (2026-12-05)

The maintainer decided to license the Rust workspace under **GPL-2.0-or-later**,
so R's own sources may be transcribed. Crates with no GPL-derived code
(`ancombc2-io`, `ancombc2-sim`) are additionally offered under MIT
(`GPL-2.0-or-later OR MIT`). The NLopt transcription keeps its MIT notice above.
The replacement R package links the bridge and is therefore declared
`GPL (>= 2)`; its retained upstream R sources keep Artistic-2.0, which is
GPL-compatible. Licence texts are in `LICENSES/`; the summary is `LICENSE`.
