#!/usr/bin/env python3
"""Package-vs-package benchmark campaign (IMPROVED_PLAN.md S15/S16).

    python3 scripts/bench_pkg.py --profile <profile.json> \
        --input-index benchmarks/package/inputs/built.json \
        [--cases bm1-w1,bm1-w8] [--repeats 3] [--warmups 1] \
        [--out benchmarks/package/campaigns]

Each arm is launched exactly as scripts/run_exact.py launches it (same argv and
environment via `run_exact.arm_command`): a fresh R process, an isolated library
holding exactly one ANCOMBC, the same saved argument object and initial RNG state.
So a timed run is also a compared run.

Per run it records
  * call_seconds      the runner's own proc.time() around the ancombc2() call
                      (warm complete-call time); pre_call_seconds is process start
                      to the call (R start-up, package load, input read)
  * wall_seconds      external wall time of the whole process
  * vm_hwm_kb         the main R process's kernel high-water mark (VmHWM)
  * tree_rss_peak_kb  peak of the summed RSS of the process tree, *sampled* every
                      0.1 s -- a labelled diagnostic, NOT the P4 metric (P4 needs a
                      per-arm cgroup v2 memory.peak; see ENV-2)
  * workers_max       the most PSOCK workers (`parallel` worker processes) seen
                      alive at once -- the proof that n_cl > 1 ran in parallel
  * result_sha        sha256 of the serialized result; every run of a case, both
                      arms, must agree or the case is not scored
  * backend counters  the candidate's ANCOMBC-RUST-BACKEND line (proof of Rust work)

Arm order alternates by repetition (original first on even repetitions). Warm-up
runs are recorded with kind="warmup" and never scored. A campaign directory is
created once under a fresh campaign ID and never reused; each run is appended to
runs.jsonl as soon as it finishes, so a failed repetition stays failed.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import platform
import re
import statistics
import subprocess
import sys
import threading
import time
from pathlib import Path

import psutil

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_exact import (REPO, arm_command, identity_digest_of, read_kv,  # noqa: E402
                       sha256_file)

SCHEMA = "ancombc2-bench-campaign/1"
NO_STAGE_TIMING = False
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "RAYON_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
BACKEND_RE = re.compile(r"ANCOMBC-RUST-BACKEND ran (.*?)(?: declined (.*))?$", re.M)


def sha256_text(t: str) -> str:
    return hashlib.sha256(t.encode()).hexdigest()


def git(*a: str) -> str:
    return subprocess.run(["git", *a], cwd=REPO, capture_output=True, text=True).stdout


def environment(profile_path: Path, profile: dict, budget: int) -> dict:
    vm = psutil.virtual_memory()
    cg = Path("/proc/self/cgroup").read_text().strip()
    mem_max = "unavailable"
    for p in (Path("/sys/fs/cgroup") / cg.split("::", 1)[-1].lstrip("/") / "memory.max",
              Path("/sys/fs/cgroup/memory.max")):
        if p.is_file():
            mem_max = p.read_text().strip()
            break
    libs = {arm: str(Path(profile[k]["installed_library"]).resolve())
            for arm, k in (("original", "oracle"), ("candidate", "replacement"))}
    return {
        "git_sha": git("rev-parse", "HEAD").strip(),
        "git_dirty_diff_sha256": sha256_text(git("diff", "HEAD")),
        "git_dirty": bool(git("status", "--porcelain", "--untracked-files=no").strip()),
        "profile": str(profile_path), "profile_sha256": sha256_file(profile_path),
        "libraries": libs,
        "package_identity": {arm: identity_digest_of(str(Path(lib) / "ANCOMBC"))
                             for arm, lib in libs.items()},
        "host": platform.node(), "kernel": platform.release(),
        "cpu_physical": psutil.cpu_count(logical=False),
        "cpu_logical": psutil.cpu_count(logical=True),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "mem_total_bytes": vm.total, "cgroup": cg, "cgroup_memory_max": mem_max,
        "worker_budget": budget,
        "profile_thread_env": {k: v for k, v in (profile["runtime"].get("env") or {}).items()
                               if k in THREAD_VARS},
    }


class Sampler(threading.Thread):
    """Samples the arm's processes every `dt` seconds.

    `parallel::makeCluster()` starts PSOCK workers through a backgrounded shell, so
    they are re-parented away from the arm's process tree. Workers are therefore
    found system-wide: a `workRSOCK` process started after this run began whose
    R_LIBS starts with this arm's own library (each arm has a distinct one).
    """

    def __init__(self, pid: int, own_lib: str, t_start: float, dt: float = 0.1):
        super().__init__(daemon=True)
        self.pid, self.own_lib, self.t_start, self.dt = pid, own_lib, t_start, dt
        self.stop = threading.Event()
        self.tree_rss_peak = 0
        self.workers_max = 0
        self.worker_pids: set[int] = set()
        self.samples = 0

    def _workers(self) -> list[psutil.Process]:
        out = []
        for p in psutil.process_iter(["cmdline", "create_time"]):
            try:
                if (p.info["create_time"] or 0) < self.t_start - 1:
                    continue
                if "workRSOCK" not in " ".join(p.info["cmdline"] or ()):
                    continue
                if p.environ().get("R_LIBS", "").split(":")[0] == self.own_lib:
                    out.append(p)
            except psutil.Error:
                pass
        return out

    def run(self) -> None:
        try:
            root = psutil.Process(self.pid)
        except psutil.Error:
            return
        while not self.stop.is_set():
            try:
                procs = [root] + root.children(recursive=True)
            except psutil.Error:
                break
            workers = self._workers()
            self.worker_pids.update(w.pid for w in workers)
            seen = {p.pid for p in procs}
            rss = 0
            for p in procs + [w for w in workers if w.pid not in seen]:
                try:
                    rss += p.memory_info().rss
                except psutil.Error:
                    pass
            self.tree_rss_peak = max(self.tree_rss_peak, rss)
            self.workers_max = max(self.workers_max, len(workers))
            self.samples += 1
            self.stop.wait(self.dt)


def counters(stderr: str) -> dict:
    m = BACKEND_RE.search(stderr or "")
    if not m:
        return {}
    kv = lambda s: {k: int(v) for k, v in (x.split("=") for x in (s or "").split())}  # noqa: E731
    return {"ran": kv(m.group(1)), "declined": kv(m.group(2))}


def run_once(profile: dict, arm: str, case_id: str, inp: Path, out: Path,
             workers: int, timeout: int) -> dict:
    out.mkdir(parents=True, exist_ok=False)
    extra = {k: str(workers) if k == "RAYON_NUM_THREADS" else "1" for k in THREAD_VARS}
    extra["ANCOMBC_RUST_REPORT"] = "1"
    extra["ANCOMBC_STAGE_TIMING"] = "0" if NO_STAGE_TIMING else "1"
    argv, env = arm_command(profile, arm, inp, out, extra)
    load_before = os.getloadavg()[0]
    t0 = time.perf_counter()
    t_epoch = time.time()
    proc = subprocess.Popen(argv, cwd=str(REPO), env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True)
    s = Sampler(proc.pid, env["R_LIBS"].split(":")[0], t_epoch)
    s.start()
    try:
        so, se = proc.communicate(timeout=timeout)
        rc = proc.returncode
    except subprocess.TimeoutExpired:
        proc.kill()
        so, se = proc.communicate()
        rc = "timeout"
    wall = time.perf_counter() - t0
    s.stop.set()
    s.join()
    (out / "stderr.txt").write_text(se or "")
    meta = read_kv(out / "meta.tsv")
    rb = out / "result.bytes"
    rec = {
        "case": case_id, "arm": arm, "returncode": rc,
        "outcome": meta.get("outcome", "<no-meta>"),
        "result_sha": sha256_file(rb) if rb.is_file() else None,
        "call_seconds": float(meta["call_seconds"]) if "call_seconds" in meta else None,
        "pre_call_seconds": float(meta["pre_call_seconds"]) if "pre_call_seconds" in meta else None,
        "wall_seconds": wall,
        "loadavg_1m_before": load_before, "loadavg_1m_after": os.getloadavg()[0],
        "kernel_seconds": float(meta["kernel_seconds"]) if meta.get("kernel_seconds", "NA") != "NA" else None,
        "post_kernel_seconds": float(meta["post_kernel_seconds"]) if meta.get("post_kernel_seconds", "NA") != "NA" else None,
        "core_calls_main_process": int(meta.get("core_calls_main_process", "0") or 0),
        "vm_hwm_kb": float(meta["vm_hwm_kb"]) if meta.get("vm_hwm_kb", "NA") != "NA" else None,
        "tree_rss_peak_kb": s.tree_rss_peak / 1024, "rss_samples": s.samples,
        "tree_rss_note": "sampled every 0.1 s, main tree + this arm's PSOCK workers; diagnostic",
        "workers_requested": workers, "workers_max": s.workers_max,
        "workers_distinct": len(s.worker_pids),
        "n_cl": meta.get("n_cl"), "pkg_path": meta.get("pkg_path"),
        "result_tables": [t for t in meta.get("result_tables", "").split(",") if t],
        "passed_ss_columns": int(meta.get("passed_ss_columns", "0") or 0),
        "backend": counters(se) if arm == "candidate" else None,
        "thread_env": {k: env.get(k) for k in THREAD_VARS},
    }
    if rb.is_file():
        rb.unlink()  # the digest is the record; results can be hundreds of MB
    return rec


def judge(case_id: str, workers: int, recs: list[dict], repeats: int,
          bench: dict | None = None) -> dict:
    timed = [r for r in recs if r["kind"] == "timed"]
    problems = []
    for arm in ("original", "candidate"):
        n = sum(1 for r in timed if r["arm"] == arm)
        if n != repeats:
            problems.append(f"{arm}: {n} of {repeats} timed runs recorded")
    bad = [r for r in recs if r["returncode"] != 0 or r["outcome"] != "success"]
    if bad:
        problems.append(f"{len(bad)} run(s) failed (rc/outcome)")
    shas = {r["result_sha"] for r in recs}
    exact = len(shas) == 1 and None not in shas
    if not exact:
        problems.append(f"results differ across runs/arms ({len(shas)} distinct digests)")
    cand = [r for r in recs if r["arm"] == "candidate"]
    if not all(sum((r.get("backend") or {}).get("ran", {}).values()) > 0 for r in cand):
        problems.append("a candidate run shows no Rust execution")
    if workers > 1 and not all(r["workers_max"] >= 2 for r in recs):
        problems.append("n_cl > 1 but a run never showed >= 2 live workers (unverified workers)")
    # The requested work must be visible in every run's result.
    want = bench or {}
    for r in recs:
        tabs = set(r.get("result_tables") or [])
        if want.get("global") and "res_global" not in tabs:
            problems.append(f"{r['arm']}: global requested but res_global absent")
        if want.get("pairwise") and "res_pair" not in tabs:
            problems.append(f"{r['arm']}: pairwise requested but res_pair absent")
        if want.get("sensitivity") is not None and \
                bool(r.get("passed_ss_columns")) != bool(want["sensitivity"]):
            problems.append(f"{r['arm']}: sensitivity={want['sensitivity']} but "
                            f"{r.get('passed_ss_columns')} passed_ss columns")
    problems = list(dict.fromkeys(problems))
    med = {arm: statistics.median([r["call_seconds"] for r in timed if r["arm"] == arm])
           if any(r["arm"] == arm and r["call_seconds"] for r in timed) else None
           for arm in ("original", "candidate")}
    def med_of(key):
        return {arm: statistics.median([r[key] for r in timed if r["arm"] == arm and r.get(key) is not None])
                if any(r["arm"] == arm and r.get(key) is not None for r in timed) else None
                for arm in ("original", "candidate")}
    out = {"case": case_id, "workers": workers, "exact": exact, "problems": problems,
           "median_kernel_seconds": med_of("kernel_seconds"),
           "median_post_kernel_seconds": med_of("post_kernel_seconds"),
           "valid": not problems, "median_call_seconds": med,
           "median_vm_hwm_kb": {arm: statistics.median([r["vm_hwm_kb"] for r in timed
                                                        if r["arm"] == arm and r["vm_hwm_kb"]])
                                if any(r["arm"] == arm and r["vm_hwm_kb"] for r in timed) else None
                                for arm in ("original", "candidate")}}
    out["speedup_call"] = (med["original"] / med["candidate"]
                           if not problems and med["candidate"] else None)
    k = out["median_kernel_seconds"]
    out["speedup_kernel"] = (k["original"] / k["candidate"]
                             if not problems and k["original"] and k["candidate"] else None)
    return out


def selftest() -> int:
    """The judge must refuse to score every defective campaign shape."""
    def rec(arm, r, **kw):
        base = {"case": "t", "arm": arm, "kind": "timed", "repeat": r, "returncode": 0,
                "outcome": "success", "result_sha": "a", "call_seconds": 2.0 if arm == "original" else 1.0,
                "vm_hwm_kb": 100.0, "workers_max": 4, "result_tables": ["res", "res_global"],
                "passed_ss_columns": 3,
                "backend": {"ran": {"primary": 1}, "declined": {}} if arm == "candidate" else None}
        base.update(kw)
        return base
    want = {"sensitivity": True, "global": True}
    good = [rec(a, r) for r in range(2) for a in ("original", "candidate")]
    fails = 0

    def check(name, recs, workers=4, expect_valid=False):
        nonlocal fails
        j = judge("t", workers, recs, 2, want)
        ok = j["valid"] == expect_valid and (j["speedup_call"] is None) != expect_valid
        fails += not ok
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: valid={j['valid']} "
              f"speedup={j['speedup_call']} {'; '.join(j['problems'])}")

    check("well-formed campaign is scored", good, expect_valid=True)
    check("one differing digest", good[:-1] + [rec("candidate", 1, result_sha="b")])
    check("a missing timed run", good[:-1])
    check("a failed run", good[:-1] + [rec("candidate", 1, returncode=1)])
    check("no Rust execution", good[:-1] + [rec("candidate", 1, backend={"ran": {}, "declined": {}})])
    check("n_cl > 1 without live workers", good[:-1] + [rec("candidate", 1, workers_max=0)])
    check("sensitivity requested, absent", good[:-1] + [rec("candidate", 1, passed_ss_columns=0)])
    check("global requested, absent", good[:-1] + [rec("candidate", 1, result_tables=["res"])])
    check("a no-result run", good[:-1] + [rec("candidate", 1, result_sha=None)])
    print(f"{9 - fails}/9 judge checks pass")
    return 1 if fails else 0


SYNTH_PARENT = r"""
import os, subprocess, sys, time
mb, nkids, lib = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
buf = bytearray(mb * 2**20)
for i in range(0, len(buf), 4096): buf[i] = 1
child = ("import sys,time; b=bytearray(%d*2**20)\nfor i in range(0,len(b),4096): b[i]=1\n"
         "time.sleep(1.5) # workRSOCK" % (mb // 3))
env = dict(os.environ, R_LIBS=lib)
for _ in range(nkids):  # detached through a shell, as parallel::makeCluster does
    subprocess.Popen(["sh", "-c", 'python3 -c "$0" &', child], env=env)
subprocess.Popen(["sh", "-c", 'python3 -c "$0" &', child],
                 env=dict(os.environ, R_LIBS="/some/other/arm"))  # a decoy
time.sleep(2.0)
"""


def selftest_sampler() -> int:
    """S16 acceptance: the sampler finds detached workers by R_LIBS, adds their RSS,
    and a smaller second workload reports a smaller -- not zero -- peak."""
    lib = "/synthetic/arm/lib"
    out = []
    for mb, kids in ((300, 3), (90, 3)):
        t = time.time()
        p = subprocess.Popen([sys.executable, "-c", SYNTH_PARENT, str(mb), str(kids), lib])
        s = Sampler(p.pid, lib, t, dt=0.05)
        s.start()
        p.wait()
        s.stop.set()
        s.join()
        out.append((mb, s.workers_max, s.tree_rss_peak / 2**20))
        print(f"  parent {mb} MB + {kids} x {mb // 3} MB: workers_max={s.workers_max} "
              f"tree_rss_peak={s.tree_rss_peak / 2**20:.0f} MB")
    time.sleep(2)
    (b_mb, b_w, b_peak), (s_mb, s_w, s_peak) = out
    checks = [("workers found by R_LIBS (decoy excluded)", b_w == 3 and s_w == 3),
              ("peak includes the detached workers", b_peak >= 1.9 * b_mb),
              ("smaller run after larger is smaller and nonzero", 0 < s_peak < b_peak)]
    for n, ok in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {n}")
    return 0 if all(ok for _, ok in checks) else 1


def main(argv: list[str]) -> int:
    if argv[:1] == ["--selftest"]:
        return selftest() | selftest_sampler()
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profile", required=True)
    ap.add_argument("--input-index", default="benchmarks/package/inputs/built.json")
    ap.add_argument("--spec", default="benchmarks/package/fixtures_bench.json")
    ap.add_argument("--cases", default="", help="comma-separated case ids (default: all built)")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--warmups", type=int, default=1)
    ap.add_argument("--timeout", type=int, default=6 * 3600)
    ap.add_argument("--out", default="benchmarks/package/campaigns")
    ap.add_argument("--label", default="")
    ap.add_argument("--no-stage-timing", action="store_true",
                    help="run uninstrumented (to check the instrumentation changes no result)")
    a = ap.parse_args(argv)

    global NO_STAGE_TIMING
    NO_STAGE_TIMING = a.no_stage_timing
    profile_path = Path(a.profile).resolve()
    profile = json.loads(profile_path.read_text())
    spec = json.loads((REPO / a.spec).read_text())
    bench = {c["id"]: c.get("bench", {}) for c in spec["cases"]}
    index = json.loads((REPO / a.input_index).read_text())
    built = {c["id"]: c for c in index["cases"]}
    ids = [x for x in a.cases.split(",") if x] or list(built)
    missing = [i for i in ids if i not in built]
    if missing:
        print(f"not built: {', '.join(missing)}", file=sys.stderr)
        return 2

    sha = git("rev-parse", "--short", "HEAD").strip()
    cid = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"-{sha}" + \
        (f"-{a.label}" if a.label else "")
    root = (REPO / a.out / cid)
    root.mkdir(parents=True, exist_ok=False)
    env = environment(profile_path, profile, spec.get("worker_budget", 1))
    cases_meta = {}
    for i in ids:
        inp = Path(built[i]["input"])
        inp = inp if inp.is_absolute() else REPO / inp
        cases_meta[i] = {"input": str(inp), "input_sha256": sha256_file(inp),
                         "bench": bench.get(i, {})}
    manifest = {"schema": SCHEMA, "campaign_id": cid, "environment": env,
                "stage_timing": not NO_STAGE_TIMING,
                "protocol": {"repeats": a.repeats, "warmups": a.warmups,
                             "order": "alternating: original first on even repetitions",
                             "timer": "exact_runner.R proc.time() around the call",
                             "memory": "VmHWM of the main R process; sampled tree RSS is "
                                       "a diagnostic only (no cgroup v2 delegation)"},
                "cases": cases_meta}
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"campaign {cid} -> {root}")

    runs_f = (root / "runs.jsonl").open("a")
    summary = []
    for i in ids:
        workers = int(cases_meta[i]["bench"].get("workers", 1))
        inp = Path(cases_meta[i]["input"])
        recs = []
        plan = [("warmup", w) for w in range(a.warmups)] + [("timed", r) for r in range(a.repeats)]
        for kind, r in plan:
            order = ("original", "candidate") if r % 2 == 0 else ("candidate", "original")
            for arm in order:
                rec = run_once(profile, arm, i, inp, root / i / f"{kind}{r}-{arm}",
                               workers, a.timeout)
                rec.update(kind=kind, repeat=r)
                recs.append(rec)
                runs_f.write(json.dumps(rec) + "\n")
                runs_f.flush()
                print(f"  {i} {kind}{r} {arm:9s} call={rec['call_seconds']} "
                      f"hwm={rec['vm_hwm_kb']} workers={rec['workers_max']} "
                      f"rc={rec['returncode']}", flush=True)
        j = judge(i, workers, recs, a.repeats, cases_meta[i]["bench"])
        summary.append(j)
        print(f"{i}: {'VALID' if j['valid'] else 'INVALID'} exact={j['exact']} "
              f"speedup_call={j['speedup_call']} speedup_kernel={j['speedup_kernel']} "
              f"{'; '.join(j['problems'])}", flush=True)
    runs_f.close()
    (root / "summary.json").write_text(json.dumps(
        {"schema": SCHEMA, "campaign_id": cid, "cases": summary}, indent=2) + "\n")
    return 0 if all(j["valid"] for j in summary) else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
