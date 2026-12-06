# ANCOM-BC2 paper figures: original vs Rust port

We re-ran the figures of Lin & Peddada, *Multigroup analysis of compositions of microbiomes with
covariate adjustments and repeated measures*, Nature Methods 21, 83–91 (2024). Each figure was
built twice from the authors' own code archive, once with each ANCOMBC package:

- **original**: upstream ANCOMBC 2.15.2 (commit `dc4febdf`), the version this repository pins;
- **rust**: this repository's drop-in replacement, which runs `ancombc2()`'s fixed-effects stages in Rust.

The arms differ only in the installed ANCOMBC package. Both use the same R 4.5.3 with OpenBLAS,
the same packages, the same seeds and the same patched scripts.

## Result

| | identical between arms |
|---|---|
| Simulation result tables feeding the figures (`data/**/*_ancombc*.csv`) | **20 / 20**, byte-identical |
| Real-data `ancombc2()` fits (Qiita 10360, 11546; saved `.rds`) | **2 / 2**, byte-identical |
| Real-data result tables (`results/outputs/*.csv`) | **6 / 6**, byte-identical |
| Figures (PDF / JPEG files) | **11 / 11**, byte-identical, 0 differing pixels |

`comparison.json` lists every SHA-256. The Rust code genuinely ran: over the whole campaign the
backend reported 93,608 `ancombc2()` primary analyses, 515,056 linear-model fits, 383,400 bias-EM
solves, 18,000 pairwise and global tests, 21,599 Dunnett tests and 4,501 trend tests handled in
Rust. A further 32,202 `lm_fit_all` calls (about 6%) were declined by the port's input guards and
ran in R, as designed.

Wall time for the ANCOM-BC simulation scripts (6 workers, same host; host load varied between runs):

| | original | rust |
|---|---|---|
| Fixed-effects scripts (16 scripts, 100 iterations) | 5.58 h | 1.19 h |
| Mixed-effects scripts (4 scripts, 10 iterations) | 6.53 h | 7.19 h |

Random-effects models (`lmerTest`) stay in R in the port, so the mixed-effects scripts run at R
speed in both arms.

## Figures

Each image has four panels: the figure as published in the authors' archive, the original-package
rebuild, the Rust-port rebuild, and a pixel diff of the two rebuilds, with differing pixels in red.

> **The published panel is not expected to match the rebuilds.** The comparison that matters is
> original vs Rust. See [What differs from the published figures](#what-differs-from-the-published-figures).

### Fig. 1: URT simulations, continuous and binary exposure
![Fig. 1](img/main_urt_sim_fixed1_side_by_side.png)

### Fig. 2: URT simulations, multigroup (Dunnett, pairwise, pattern)
![Fig. 2](img/main_urt_sim_fixed2_side_by_side.png)

### Fig. 3: URT simulations, random intercept and random slope
![Fig. 3](img/main_urt_sim_mixed_side_by_side.png)

### Fig. 4: Qiita 10360, soil aridity
![Fig. 4](img/main_qiita_10360_side_by_side.png)

### Fig. 5: Qiita 11546, longitudinal mixed model
![Fig. 5](img/main_qiita_11546_side_by_side.png)

### Extended Data Fig. 1: batch effects
![ED Fig. 1](img/extend_sim_batch_effects_side_by_side.png)

### Extended Data Fig. 2: false-to-actual-positive ratio
![ED Fig. 2](img/extend_sim_fap_side_by_side.png)

### Extended Data Fig. 3: QMP simulations, continuous and binary exposure
![ED Fig. 3](img/extend_qmp_sim_fixed1_side_by_side.png)

### Extended Data Fig. 4: QMP simulations, multigroup
![ED Fig. 4](img/extend_qmp_sim_fixed2_side_by_side.png)

### Extended Data Fig. 5: QMP simulations, random intercept and random slope
![ED Fig. 5](img/extend_qmp_sim_mixed_side_by_side.png)

### Extended Data Fig. 6: flowchart
This is a static image in the archive, not computed, and is included only for completeness.
![ED Fig. 6](img/extend_flowchart_side_by_side.png)

## What differs from the published figures

Every item below applies identically to both arms.

- **Competing methods are not drawn.** CORNCOB, LinDA, LOCOM and LMM-CLR were not rerun.
  `paper/ancombc_only.R` (`PAPER_ANCOMBC_ONLY=1`) gives the figure scripts an empty placeholder
  for each competitor result and removes those rows before plotting. Every other line of the
  authors' plotting code runs as written, and the ANCOM-BC colours stay as published.
  LOCOM could not be rerun faithfully anyway. The scripts call LOCOM 1.x (`prev.cut`,
  `adjustment = "holm"`), which is no longer obtainable. LOCOM 2.x defaults to about 760k
  permutations per call, roughly 36 min each, times 2,500 calls per script.
- **Iterations.** Fixed-effects simulations use the paper's 100 iterations per setting. The
  mixed-effects simulations (Fig. 3, ED Fig. 5) use **10**, versus 100 published, to fit the
  compute budget. Their curves are therefore noisier and their error bars wider.
- **Software drift since 2023.** The archive's scripts were run against current packages with the
  smallest patches that let them run, all in `paper/reproduce.py`:
  - `ancombc(phyloseq = NULL)`: the argument was removed upstream, so it is dropped from the calls.
  - Trend test: ANCOMBC now solves the constrained fit with `quadprog` rather than ECOS. This
    affects the pattern panels and the Fig. 4 trend heatmap.
  - dplyr 1.2 made a size-0 `summarise()` an error. `reframe()`, dplyr's replacement with the
    old semantics, is used in `qiita10360.Rmd`.
  - mia ≥ 1.13 changed `agglomerateByRank()`. `paper/legacy_mia.R` restores the 2023 behaviour
    and reproduces the authors' saved 748 genera / 451 species exactly, names and order included.
- **Upstream 2.15.2 bug.** `.lmer_struct_all` deletes a list slot when a random-effects fit
  fails (`structs[[g]] = NULL`), which crashes both Qiita analyses. Upstream fixed this in
  2.15.3 (commit `642b29c2`). `paper/build_fixed_libs.sh` builds both arms with exactly that one
  line changed (`paper/apply_lmer_struct_fix.py`). The Qiita figures come from those builds;
  the simulations ran on the unmodified pinned packages (`.rlib/original`, `.rlib/replacement`).
- Fig. 5 matches the published version except one heatmap cell (−1.67 vs −1.68). Fig. 4 differs
  in the trend heatmap because of the trend-solver change above.

## Reproduce

```sh
export PAPER_WORK=/path/to/fresh/dir PAPER_ITER=100 PAPER_ITER_MIXED=10 PAPER_ANCOMBC_ONLY=1
python3 paper/reproduce.py prepare                 # copy archive @ paper/ARCHIVE into original/, rust/, shared/
paper/build_fixed_libs.sh                          # libraries with the 2.15.3 lmer_struct fix (Qiita only)
PAPER_NCORES=6 python3 paper/reproduce.py sims original   # ANCOM-BC / ANCOM-BC2 scripts only
PAPER_NCORES=6 python3 paper/reproduce.py sims rust
python3 paper/reproduce.py render original
python3 paper/reproduce.py render rust
python3 paper/reproduce.py compare                 # writes docs/paper_figures/
```

The defaults point at the machine this was run on. Override them with `PAPER_MAIN_CHECKOUT`
(the checkout that holds `reference/ANCOMBC` and `.rlib/`), `PAPER_ARCHIVE`, `PAPER_EXTRA_LIB`
(the figure scripts' extra R packages) and `PAPER_LIBS`. The R toolchain is the micromamba
environment set in `R_PREFIX` in `paper/reproduce.py`.

The authors' archive is
[FrederickHuangLin/ANCOM-BC2-Code-Archive](https://github.com/FrederickHuangLin/ANCOM-BC2-Code-Archive)
at commit `2321e991`, MIT licence, © Huang Lin. The published panels are rendered from the
figure files in that archive.
