# Replacement build provenance

This directory is a **replacement build** of ANCOMBC. It is not the upstream
tarball and does not claim to be. This file says exactly what was carried over,
what was changed, and what the change is for, so that a reader never has to
guess which is which.

## Upstream

| item | value |
| --- | --- |
| package | ANCOMBC |
| version | 2.15.2 |
| commit | `dc4febdf59badb3a8dfe0c767ef2186323c2199a` |
| commit date | 2026-09-18 12:18:29 -0400 |
| commit subject | `Add the ANCOMBC-concepts help topic and bump version to 2.15.2` |
| repository | <https://github.com/FrederickHuangLin/ANCOMBC> |
| licence | Artistic-2.0 |
| declared R requirement | `R (>= 4.5.0)` |
| retained upstream source | `reference/ANCOMBC/`, an immutable oracle checkout |

## What is carried over, byte for byte

`R/`, `NAMESPACE`, `NEWS`, `README.md`, `data/`, `man/`, `inst/CITATION`,
`inst/REFERENCES.bib`, `tests/` and `vignettes/`, copied from the pinned commit
with no edits. `inst/UPSTREAM_MANIFEST.sha256` lists every file in this package
with the SHA-256 of the copy here and of the pinned checkout, and marks which
files upstream's own digest list covers.

Attribution is unchanged: `Authors@R` and `inst/CITATION` are upstream's, and
the retained upstream R sources stay under upstream's Artistic-2.0. The
`License` field is `GPL (>= 2)` because the package as built links the Rust
bridge, which contains statement-for-statement transcriptions of R's own
GPL-2.0-or-later sources (see the repository's `NOTICE.md`). Artistic-2.0 is
GPL-compatible, so the combined package is distributed under the GPL while the
upstream files keep their own terms, recorded in `X-Upstream-License`.

## What this build adds

| file | why |
| --- | --- |
| `DESCRIPTION` | the upstream fields verbatim except `License` (see above), plus `SystemRequirements` (Cargo, rustc, GNU make: the Rust bridge is compiled at install), `X-Replacement-Of`, `X-Build-Provenance` and `X-Upstream-License`, so the installed package does not misrepresent its build provenance. |
| `inst/REPLACEMENT_PROVENANCE.md` | this file. Its presence is what lets `scripts/exact_runner.R` refuse to run the original under the candidate's name. |
| `inst/UPSTREAM_MANIFEST.sha256` | the per-file provenance record, with a verification script. |
| `NAMESPACE` | upstream's, plus one `useDynLib(ANCOMBC, .registration = TRUE)` line. The only change to a retained upstream file, and the reason is in the next section. |
| `R/bridge.R` | the R side of the typed native bridge: the input transport (S06) and the output transport (S07). Reached from nowhere in the retained upstream code. |
| `R/assemble.R` | rebuilds the original's `.ancombc2_core()` result from transported payloads. Reached from nowhere in the retained upstream code. |
| `src/init.c`, `src/Makevars` | the native bridge: R type checks, buffer ownership, `.Call` registration, and the output emit shim. |
| `tests/bridge_selftest.R` | the input transport's acceptance checks (IMPROVED_PLAN.md S06). |
| `tests/output_selftest.R` | the output transport's acceptance checks (IMPROVED_PLAN.md S07). |
| `tests/bridge-check.R` | runs both selftests under `R CMD check`. |

## Local modifications to retained upstream files

`scripts/upstream_manifest.py --verify` lists every file in this package whose
digest differs from `reference/ANCOMBC/`, and refuses any that this table does not
name. Every hook below has the same shape -- `rust_x = .rust_<stage>(...)`, then the
original code runs only when that is `NULL` -- and every wrapper lives in
`R/rust_dispatch.R`. A wrapper returns the exact object the original code produces,
or `NULL`, and `NULL` means the original body runs untouched. Wrappers decline
whenever Rust cannot vouch for byte identity, and in particular **before** any side
effect wherever the original would warn or raise an error, so those conditions
always come from the original code. The backend is on by default; switch it off
with `ANCOMBC_RUST=0` or `options(ANCOMBC.rust = FALSE)`.

| file | change | why |
| --- | --- | --- |
| `NAMESPACE` | one `useDynLib(ANCOMBC, .registration = TRUE)` directive added, above `import(stats, except = filter)` | `.registration = TRUE` is what makes `R_init_ANCOMBC` in `src/init.c` run (which also installs R's own BLAS/LAPACK into the Rust core), and it makes a renamed Rust entry point a **load-time** error. No import or export changes. |
| `R/ancombc_bias_correct.R` | hooks at the top of `.lm_fit_all`, `.sandwich_vcov` and `.bias_em` | the per-taxon fits, the sandwich variance and the bias EM. |
| `R/ancombc_prep.R` | two hooks in `.ancombc2_core`, around the primary-results block (variance of delta, `s0_perc` regularisation, `vcov_hat` diagonals; then `W`, `pt`, `p.adjust`, `diff_abn`) | the primary results: one Rust call, whose outputs replace the two original blocks with `list2env`. |
| `R/ancombc_mult.R` | hooks at the top of `.ancombc_pair`, `.ancombc_dunn` and `.ancombc_trend`, and one in `.ancombc_global_F` after `group_ind` | the global, pairwise (with the mdFDR screen), Dunnett (its `rt` null draws come from, and advance, `.Random.seed` exactly as R's) and trend (quadprog per taxon; the two `%dorng%` loops run in R with trivial bodies for their RNG effects and streams) tests. |
| `R/ancombc_prep.R` | a hook around the sampling-fraction loop in `.ancombc2_core` (`theta_hat`: per-taxon `rowSums` then `colMeans`) | the loop is 4 s of R on a 1000-taxon, 10000-sample table; Rust computes the same `long double` reductions. |
| `R/ancombc2.R` | hook at the top of `.ancombc2_sens_fit` | the non-conservative pseudo-count sensitivity refit (`lm`, `summary.lm`, `vcov.lm`, `anova.lm` per taxon). The model frame and matrix are still built by `lm()`'s own machinery. |

`R/rust_dispatch.R` also defines a namespace-level `vapply` (the package's own code
sees it; nothing is exported). It answers `data_sanity_check`'s per-element
non-numeric test, `vapply(feature_table, function(col) !is.numeric(col), logical(1))`,
with one `is.numeric` test repeated when the table is a plain atomic matrix (that
`vapply` is 10 million closure calls on a 1000 x 10000 table), and re-evaluates every
other call unforced and as written against `base::vapply`, so arguments, results and
error calls are the original's. `R/data_sanity_check.R` itself is unmodified: its
errors deparse the function literal, so a hook in its body would change them.

`.iter_mle`, `.iter_remle` (random effects, which stay on `lme4`), `ancombc2()`'s
orchestration and everything outside the hooked functions are byte-identical to
the pinned commit.

## Numerical code transcribed into the Rust core

All GPL-2.0-or-later or compatible; see `NOTICE.md` and the provenance header of
each file.

| Rust | transcribed from |
| --- | --- |
| `ancombc2-stats/src/rmath/{mod,toms708}.rs` | R 4.5.3 nmath: `pt`, `pf`, `pbeta`, `bratio` (TOMS 708), `lgammafn`, `gammafn`, ... |
| `ancombc2-stats/src/rmath/rng.rs` | R 4.5.3 `RNG.c` (Mersenne-Twister, L'Ecuyer-CMRG), nmath `snorm.c` (inversion), `sexp.c`, `rgamma.c`, `rchisq.c`, `rt.c`, `qnorm.c` |
| `ancombc2-core/src/matrix/dqrls.rs` | R 4.5.3 `dqrdc2.f`, `dqrsl.f`, `dqrls.f` |
| `ancombc2-core/src/matrix/native.rs` | R 4.5.3 `array.c` (`matprod` dispatch), `Lapack.c` (`La_svd`, `La_chol`, `La_chol2inv`), `MASS::ginv` |
| `ancombc2-core/src/quadprog.rs` | quadprog 1.5-8 `solve.QP.f` (`qpgen2`), `util.f` (`dposl`, `dpori`); R 4.5.3 `dpofa.f` |

The BLAS/LAPACK kernels themselves are not transcribed: the Rust core calls the
very library R is linked to, through the function pointers `R_init_ANCOMBC`
installs, so `%*%`, `svd`, `chol`, `chol2inv` and LINPACK's level-1 calls round
exactly as they do in R.

## What stays in R

* Formula handling, model frames and model matrices (R's own `model.frame` /
  `model.matrix`), data import (`phyloseq`/`TreeSummarizedExperiment`),
  aggregation and output assembly;
* random effects: `lme4::lmer`, `lmerTest` and the likelihood-ratio global test;
* the doRNG/foreach orchestration (Rust consumes the streams it produces);
* every warning and error path (the wrappers decline before reaching one).

## Why the scaffold is the right first step

The numerical stages that will move to Rust are guarded by `lme4`, `MASS::ginv`,
`nloptr`, `multcomp`, `quadprog`, R's formula semantics and R's own QR and
solve. Re-deriving those from a function name is how a "compatible"
reimplementation quietly diverges. Retaining the original code, and proving
byte-identical results against the installed original first, means every later
Rust change is measured against a baseline that is known to be exact rather than
against a baseline that was already approximate.

## How to verify this file

```sh
python3 scripts/upstream_manifest.py --verify
make exact-env-check PROFILE=linux-r453-openblas
```

The first proves every retained file is still byte-identical to the pinned
checkout and that no local modification is undocumented. The second proves the
runtime, the pinned digests and the installed original.
