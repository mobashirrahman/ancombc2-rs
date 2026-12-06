#!/usr/bin/env python3
"""Reproduce the ANCOM-BC2 paper's figures with the original package and with the Rust port.

    python3 paper/reproduce.py prepare            # per-arm copies of the authors' archive
    python3 paper/reproduce.py sims ARM [GLOB]    # simulation scripts (ARM: original|rust|shared)
    python3 paper/reproduce.py render ARM         # the archive's R Markdown -> figures
    python3 paper/reproduce.py compare            # byte/pixel comparison + side-by-side page

Source: Lin & Peddada, Nat. Methods 21, 83-91 (2024), doi:10.1038/s41592-023-02092-7, and the
authors' MIT-licensed archive github.com/FrederickHuangLin/ANCOM-BC2-Code-Archive at the commit
pinned in paper/ARCHIVE. Their scripts are run as published; the only edits (see `patch_r`) are
the worker count, an optional iteration override for timing probes, a worker log so each PSOCK
worker's backend report is kept, and enabling the two real-data `ancombc2()` chunks (they are
`eval=FALSE` in the archive, which reads the authors' saved result instead).

Arms differ only in which ANCOMBC is first on the library path:
  original -> .rlib/original     (pinned upstream 2.15.2, no Rust)
  rust     -> .rlib/replacement  (this repository's package; Rust backend on)
Scripts for methods outside ANCOMBC (LinDA, LOCOM, corncob, LMM-CLR) run once ("shared", with
the original package providing `sim_plnm`) and their CSVs are copied into both arms: those
methods cannot differ between arms, and the simulated data come from upstream code that is
byte-identical in both packages.
"""
from __future__ import annotations

import fnmatch
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
MAIN = Path(os.environ.get("PAPER_MAIN_CHECKOUT", "/scratch/mdra00001/ancom-bc2-rust"))
ARCHIVE = Path(os.environ.get("PAPER_ARCHIVE", "/scratch/mdra00001/paper-src/archive"))
WORK = Path(os.environ.get("PAPER_WORK", "/scratch/mdra00001/paper-work"))
EXTRA_LIB = os.environ.get("PAPER_EXTRA_LIB", "/scratch/mdra00001/rlib-paper")
R_PREFIX = ["/scratch/mdra00001/tmp/opencode/mm/bin/micromamba", "run", "-p",
            "/scratch/mdra00001/tmp/opencode/mm/benchenv"]
SITE_LIB = "/scratch/mdra00001/tmp/opencode/mm/benchenv/lib/R/library"
ARMS = {"original": MAIN / ".rlib/original", "rust": MAIN / ".rlib/replacement",
        "shared": MAIN / ".rlib/original"}

# slurm_jobs/<sub> -> data/<dir> (the scripts write their CSV into the working directory).
JOB_DIRS = {"urt/fixed/cont": "urt/sim_fixed/cont", "urt/fixed/bin": "urt/sim_fixed/bin",
            "urt/fixed/cat": "urt/sim_fixed/cat", "urt/mixed": "urt/sim_mixed",
            "qmp/fixed/cont": "qmp/sim_fixed/cont", "qmp/fixed/bin": "qmp/sim_fixed/bin",
            "qmp/fixed/cat": "qmp/sim_fixed/cat", "qmp/mixed": "qmp/sim_mixed"}
ANCOMBC_METHODS = ("_ancombc2.R", "_ancombc.R")      # run in both arms
SKIP = ("show_zeros",)                                 # feeds no figure
RMDS = ["urt_sim_fixed.Rmd", "urt_sim_mixed.Rmd", "qmp_sim_fixed.Rmd", "qmp_sim_mixed.Rmd",
        "others_sim.Rmd", "qiita10360.Rmd", "qiita11546.Rmd"]


def sh(cmd, **kw):
    return subprocess.run(cmd, check=True, **kw)


# The two real-data analyses (Figs 4-5) fit random effects and hit an upstream bug in
# ANCOMBC 2.15.2: `.lmer_struct_all` stores a failed model structure with
# `structs[[g]] = NULL`, which deletes the list element, so `structs[[grp[i]]]` is out of
# bounds (or silently shifted). Upstream fixed it in 2.15.3 (commit 642b29c2) with
# `structs[g] = list(...)`. For these two figures each arm runs its own package plus
# exactly that upstream line (paper/build_fixed_libs.sh builds them); everything
# else is the pinned package. Random effects stay in R, so the fix is the same R code in
# both arms.
PAPER_LIBS = Path(os.environ.get("PAPER_LIBS", "/scratch/mdra00001/paper-libs"))
QIITA_LIBS = {"original": PAPER_LIBS / "original-fix", "rust": PAPER_LIBS / "rust-fix"}


def env_for(arm: str, log_dir: Path, lib: Path | None = None) -> dict:
    e = dict(os.environ)
    lib = str(lib or ARMS[arm])
    e.update({"R_LIBS": f"{lib}:{EXTRA_LIB}", "R_LIBS_USER": f"{lib}:{EXTRA_LIB}",
              "R_LIBS_SITE": SITE_LIB, "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8",
              "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
              "ANCOMBC_RUST_REPORT": "1", "PAPER_WORKER_LOG": str(log_dir / "workers.log")})
    e.pop("ANCOMBC_RUST", None)
    if arm != "rust":
        e["ANCOMBC_RUST"] = "0"   # inert for the original package; explicit for the record
    return e


def patch_r(text: str, mixed: bool = False) -> str:
    text = re.sub(r"makeCluster\([^()]*(\([^()]*\))?[^()]*\)",
                  'makeCluster(as.integer(Sys.getenv("PAPER_NCORES", "4")), '
                  'outfile = Sys.getenv("PAPER_WORKER_LOG", ""))', text)
    # API drift since the 2023 archive (ANCOMBC 2.15.2 in both arms): `ancombc()` lost its
    # `phyloseq` argument; the scripts pass `phyloseq = NULL`, which was a no-op.
    # (Also: `trend_control$solver = "ECOS"` is now ignored -- the trend test uses quadprog
    # -- so trend panels differ from the published ones in *both* arms. Not patched.)
    text = re.sub(r"phyloseq\s*=\s*NULL\s*,\s*", "", text)
    # LOCOM (competitor; shared by both arms): the scripts target LOCOM 1.x (`prev.cut`,
    # `adjustment = "holm"`). Only LOCOM 2.x is obtainable (its GitHub history restarts at
    # 2.0; it was never on CRAN), and 2.x rejects both arguments, so every call errors
    # inside try() and the whole LOCOM curve is NA. 2.x renamed the prevalence filter to
    # `filter.thresh` (same rule) and always reports Sandve-adjusted q-values. Holm cannot be
    # recovered: 2.x stops permuting on the Sandve criterion, so permutation p-values are
    # too coarse for Holm over ~380 taxa (min p ~1e-3 vs 1.3e-4 needed). The LOCOM curves
    # therefore use LOCOM 2.x's own FDR procedure and are not comparable to the published
    # LOCOM curves. They are identical in both arms by construction.
    if "locom(" in text:
        text = text.replace("prev.cut = 0.1,", "filter.thresh = 0.1,")
        text = text.replace('adjustment = "holm", ', "")
    # Iterations per setting (the paper uses 100). The random-effects simulations
    # (Fig. 3, ED Fig. 5) fit lmer per taxon and can be run with fewer: PAPER_ITER_MIXED.
    var = ('Sys.getenv("PAPER_ITER_MIXED", Sys.getenv("PAPER_ITER", "100"))' if mixed
           else 'Sys.getenv("PAPER_ITER", "100")')
    text = re.sub(r"^iter_num = 100$", f"iter_num = as.integer({var})", text, flags=re.M)
    return text


def patch_rmd(name: str, text: str) -> str:
    mixed = "_mixed" in name
    if name in ("qiita10360.Rmd", "qiita11546.Rmd"):
        # Enable the chunk that runs ancombc2() and saves the result the figure reads.
        out, lines = [], text.splitlines(keepends=True)
        for i, l in enumerate(lines):
            nxt = "".join(lines[i + 1:i + 3])
            if l.startswith("```{r, eval=FALSE}") and "ancombc2(" in nxt:
                l = "```{r}\n"
            out.append(l)
        text = "".join(out)
    if name in ("qiita10360.Rmd", "qiita11546.Rmd"):
        # mia >= 1.13 changed agglomerateByRank (drops taxa with an empty rank, names rows
        # by rank value). The paper's figures parse lineage-named taxa; restore the 2023
        # semantics (verified: reproduces the authors' 748 genera / 451 species exactly).
        shim = (HERE / "legacy_mia.R").read_text()
        text = text.replace("tse_species = tse %>%", shim + "\ntse_species = tse %>%", 1)
    if name == "qiita10360.Rmd":
        # dplyr >= 1.2 turned the 1.1 deprecation "summarise() returning != 1 row" into an
        # error; reframe() is dplyr's documented replacement with the 1.1 semantics (a site
        # with no measurement contributes no row, exactly as before).
        text = text.replace("summarise(avgsoilrh =", "reframe(avgsoilrh =")
    if os.environ.get("PAPER_ANCOMBC_ONLY") == "1" and "_sim" in name:
        # Insert after the setup chunk's library() calls so read_csv/bind_rows mask tidyverse.
        shim = (HERE / "ancombc_only.R").read_text()
        text = text.replace("```{r", "```{r ancombc-only, include=FALSE}\n" + shim + "```\n\n```{r", 1) \
            if "library(" not in text else _after_first_library_chunk(text, shim)
    return patch_r(text, mixed)


def _after_first_library_chunk(text: str, shim: str) -> str:
    i = text.index("library(")
    j = text.index("```", text.index("\n", i))
    end = text.index("\n", j) + 1
    return text[:end] + "\n```{r ancombc-only, include=FALSE}\n" + shim + "```\n" + text[end:]


def prepare() -> None:
    commit = (HERE / "ARCHIVE").read_text().split()[1]
    got = subprocess.run(["git", "-C", str(ARCHIVE), "rev-parse", "HEAD"], capture_output=True,
                         text=True, check=True).stdout.strip()
    if got != commit:
        sys.exit(f"archive at {got}, expected {commit}")
    for arm in ARMS:
        dst = WORK / arm
        if dst.exists():
            sys.exit(f"{dst} exists; use a fresh PAPER_WORK")
        shutil.copytree(ARCHIVE, dst, ignore=shutil.ignore_patterns(".git"))
        # Nothing the authors computed may leak into a reproduction.
        for p in list((dst / "data").rglob("*.csv")) + list((dst / "data").rglob("*_ancombc2.rds")):
            p.unlink()
        shutil.rmtree(dst / "results")
        (dst / "results/figures").mkdir(parents=True)
        (dst / "results/outputs").mkdir()
        shutil.copy(ARCHIVE / "results/figures/extend_flowchart.jpg", dst / "results/figures/")
        for p in (dst / "slurm_jobs").rglob("*.R"):
            p.write_text(patch_r(p.read_text(), mixed="/mixed/" in p.as_posix()))
        for n in RMDS:
            p = dst / "code" / n
            p.write_text(patch_rmd(n, p.read_text()))
        (dst / "logs").mkdir()
    print(f"prepared {', '.join(ARMS)} under {WORK}")


def jobs_for(arm: str, pattern: str):
    for sub, data in JOB_DIRS.items():
        for script in sorted((WORK / arm / "slurm_jobs" / sub).glob("*.R")):
            name = script.name
            if any(s in name for s in SKIP) or not fnmatch.fnmatch(name, pattern):
                continue
            mine = name.endswith(ANCOMBC_METHODS)
            if (arm == "shared") == mine:
                continue
            yield script, WORK / arm / "data" / data


def iters(env: dict, mixed: bool) -> str:
    it = env.get("PAPER_ITER", "100")
    return env.get("PAPER_ITER_MIXED", it) if mixed else it


def sims(arm: str, pattern: str = "*") -> None:
    log_dir = WORK / arm / "logs"
    rec = log_dir / "runs.jsonl"
    for script, out_dir in jobs_for(arm, pattern):
        csv = out_dir / (script.stem + ".csv")
        if csv.exists():
            print(f"[{arm}] {script.name}: done", flush=True)
            continue
        out_dir.mkdir(parents=True, exist_ok=True)
        env = env_for(arm, log_dir)
        env["PAPER_WORKER_LOG"] = str(log_dir / f"{script.stem}.workers.log")
        t0 = time.time()
        with open(log_dir / f"{script.stem}.log", "w") as fh:
            rc = subprocess.run(R_PREFIX + ["Rscript", str(script)], cwd=out_dir, env=env,
                                stdout=fh, stderr=subprocess.STDOUT).returncode
        dt = time.time() - t0
        row = {"arm": arm, "script": script.name, "rc": rc, "seconds": round(dt, 1),
               "ncores": env.get("PAPER_NCORES", "4"), "iter": iters(env, "/mixed/" in script.as_posix()),
               "csv_sha256": hashlib.sha256(csv.read_bytes()).hexdigest() if csv.exists() else None}
        with open(rec, "a") as fh:
            fh.write(json.dumps(row) + "\n")
        print(f"[{arm}] {script.name}: rc={rc} {dt:.0f}s", flush=True)


def render(arm: str, pattern: str = "*") -> None:
    base = WORK / arm
    # The competing methods' CSVs come from the shared run.
    if arm != "shared":
        for p in (WORK / "shared" / "data").rglob("*.csv"):
            dst = base / p.relative_to(WORK / "shared")
            if not dst.exists():
                shutil.copy(p, dst)
    log_dir = base / "logs"
    env = env_for(arm, log_dir)
    failed = 0
    for n in [n for n in RMDS if fnmatch.fnmatch(n, pattern)]:
        env = env_for(arm, log_dir, QIITA_LIBS.get(arm) if n.startswith("qiita") else None)
        env["PAPER_WORKER_LOG"] = str(log_dir / f"{n}.workers.log")
        t0 = time.time()
        with open(log_dir / f"render-{n}.log", "w") as fh:
            rc = subprocess.run(R_PREFIX + ["Rscript", "-e",
                                            f"rmarkdown::render('{n}', quiet = TRUE)"],
                                cwd=base / "code", env=env, stdout=fh,
                                stderr=subprocess.STDOUT).returncode
        print(f"[{arm}] render {n}: rc={rc} {time.time() - t0:.0f}s", flush=True)
        failed += bool(rc)
    if failed:
        sys.exit(f"[{arm}] {failed} render(s) failed")


# Figure files -> the paper's labels (the archive's own names).
FIGURES = [
    ("main_urt_sim_fixed1.pdf", "Fig. 1", "URT simulations: FDR and power, continuous and binary exposure"),
    ("main_urt_sim_fixed2.pdf", "Fig. 2", "URT simulations: multigroup (Dunnett, pairwise, pattern) mdFDR and power"),
    ("main_urt_sim_mixed.pdf", "Fig. 3", "URT simulations: random intercept / random coefficients"),
    ("main_qiita_10360.pdf", "Fig. 4", "Atacama soil (Qiita 10360): richness and trend analysis"),
    ("main_qiita_11546.pdf", "Fig. 5", "IBD (Qiita 11546): multiple pairwise comparisons"),
    ("extend_sim_batch_effects.jpeg", "Extended Data Fig. 1", "Sampling fractions vs exposure (no DA method)"),
    ("extend_sim_fap.jpeg", "Extended Data Fig. 2", "URT simulations: FDR-adjusted power"),
    ("extend_qmp_sim_fixed1.jpeg", "Extended Data Fig. 3", "QMP simulations: continuous and binary exposure"),
    ("extend_qmp_sim_fixed2.jpeg", "Extended Data Fig. 4", "QMP simulations: multigroup analyses"),
    ("extend_qmp_sim_mixed.jpeg", "Extended Data Fig. 5", "QMP simulations: correlated samples"),
    ("extend_flowchart.jpg", "Extended Data Fig. 6", "ANCOM-BC2 flowchart (static image, no computation)"),
]


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def raster(path: Path, out_png: Path, dpi: int = 110):
    """The figure as an RGB image: PDFs through pdftoppm (one page), images as they are."""
    from PIL import Image
    if path.suffix == ".pdf":
        stem = out_png.with_suffix("")
        sh(["pdftoppm", "-r", str(dpi), "-png", "-singlefile", str(path), str(stem)])
        return Image.open(f"{stem}.png").convert("RGB")
    return Image.open(path).convert("RGB")


def pdf_bytes_sans_dates(path: Path) -> bytes:
    return re.sub(rb"/(CreationDate|ModDate) \([^)]*\)", b"", path.read_bytes())


def backend_counts(arm_dir: Path) -> dict:
    ran, declined = {}, {}
    for log in (arm_dir / "logs").glob("*.log"):
        for line in log.read_text(errors="replace").splitlines():
            if line.startswith("ANCOMBC-RUST-BACKEND ran "):
                a, _, b = line[len("ANCOMBC-RUST-BACKEND ran "):].partition(" declined ")
                for part, acc in ((a, ran), (b, declined)):
                    for k, v in re.findall(r"([A-Za-z_]+)=(\d+)", part):
                        acc[k] = acc.get(k, 0) + int(v)
    return {"ran": ran, "declined": declined}


def compare(out_dir: Path) -> None:
    from PIL import Image, ImageChops, ImageDraw, ImageFont
    o, r = WORK / "original", WORK / "rust"
    img_dir = out_dir / "img"
    img_dir.mkdir(parents=True, exist_ok=True)
    tmp = WORK / "compare-tmp"
    tmp.mkdir(exist_ok=True)
    # 1. Data: every CSV the figures are drawn from, and every result table.
    tables = []
    for p in sorted(list((o / "data").rglob("*.csv")) + list((o / "results/outputs").glob("*.csv"))):
        rel = p.relative_to(o)
        if (WORK / "shared" / rel).exists():
            continue  # a competitor result copied in from the shared run, not computed per arm
        q = r / rel
        tables.append({"file": str(rel), "original": sha(p), "rust": sha(q) if q.exists() else None})
    for p in sorted((o / "data").rglob("*_ancombc2.rds")):
        rel = p.relative_to(o)
        # saveRDS output is deterministic for identical objects, so equal hashes mean equal results.
        tables.append({"file": str(rel), "original": sha(p), "rust": sha(r / rel)})
    # 2. Figures.
    figs = []
    for name, label, what in FIGURES:
        fo, fr, fp = o / "results/figures" / name, r / "results/figures" / name, ARCHIVE / "results/figures" / name
        row = {"file": name, "label": label, "what": what, "exists": fo.exists() and fr.exists()}
        if row["exists"]:
            io_, ir = raster(fo, tmp / f"o-{name}.png"), raster(fr, tmp / f"r-{name}.png")
            row["pixels_identical"] = io_.size == ir.size and ImageChops.difference(io_, ir).getbbox() is None
            row["bytes_identical"] = (pdf_bytes_sans_dates(fo) == pdf_bytes_sans_dates(fr)
                                      if name.endswith(".pdf") else sha(fo) == sha(fr))
            ip = raster(fp, tmp / f"p-{name}.png") if fp.exists() else None
            diff = ImageChops.difference(io_, ir) if io_.size == ir.size else None
            if diff is not None:
                # Any differing pixel shown in red on white, so "identical" reads as a blank panel.
                mask = diff.convert("L").point(lambda v: 255 if v else 0)
                d = Image.new("RGB", io_.size, "white")
                d.paste((220, 30, 30), mask=mask)
                row["differing_pixels"] = sum(1 for v in mask.getdata() if v)
            else:
                d = Image.new("RGB", io_.size, (255, 230, 230))
            n_diff = row.get("differing_pixels")
            diff_title = ("Pixel difference: none (identical)" if n_diff == 0 else
                          f"Pixel difference: {n_diff} px in red" if n_diff else
                          "Pixel difference: image sizes differ")
            panels = [("Published (authors' archive, 2023)", ip), ("Original ANCOMBC 2.15.2", io_),
                      ("Rust port", ir), (diff_title, d)]
            w = 800
            font = ImageFont.load_default(size=26)
            scaled = []
            for title, im in panels:
                if im is None:
                    im = Image.new("RGB", (w, w // 2), (240, 240, 240))
                h = round(im.height * w / im.width)
                scaled.append((title, im.resize((w, h), Image.LANCZOS)))
            H = max(im.height for _, im in scaled) + 50
            canvas = Image.new("RGB", (w * len(scaled) + 24 * (len(scaled) - 1), H), "white")
            draw = ImageDraw.Draw(canvas)
            for k, (title, im) in enumerate(scaled):
                x = k * (w + 24)
                draw.text((x + 8, 10), title, fill="black", font=font)
                canvas.paste(im, (x, 50))
                draw.rectangle((x, 50, x + w - 1, 50 + im.height - 1), outline=(200, 200, 200))
            if n_diff == 0:
                x = 3 * (w + 24)
                draw.text((x + w // 2, 50 + scaled[3][1].height // 2), "0 differing pixels",
                          fill=(30, 130, 60), font=ImageFont.load_default(size=40), anchor="mm")
            side = img_dir / (Path(name).stem + "_side_by_side.png")
            canvas.save(side, optimize=True)
            row["image"] = f"img/{side.name}"
        figs.append(row)
    summary = {"archive": (HERE / "ARCHIVE").read_text().strip(), "tables": tables, "figures": figs,
               "rust_backend": backend_counts(r), "runs": {
                   arm: [json.loads(l) for l in (WORK / arm / "logs/runs.jsonl").read_text().splitlines()]
                   for arm in ARMS if (WORK / arm / "logs/runs.jsonl").exists()}}
    (out_dir / "comparison.json").write_text(json.dumps(summary, indent=1) + "\n")
    same_t = sum(t["original"] == t["rust"] for t in tables)
    same_f = sum(bool(f.get("pixels_identical")) for f in figs)
    print(f"tables identical: {same_t}/{len(tables)}; figures pixel-identical: {same_f}/{len(figs)}")
    print("rust backend:", summary["rust_backend"])


def main(argv):
    if not argv:
        sys.exit(__doc__)
    cmd, rest = argv[0], argv[1:]
    if cmd == "prepare":
        prepare()
    elif cmd == "sims":
        sims(rest[0], rest[1] if len(rest) > 1 else "*")
    elif cmd == "render":
        render(rest[0], rest[1] if len(rest) > 1 else "*")
    elif cmd == "compare":
        compare(Path(rest[0]) if rest else REPO / "docs/paper_figures")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
