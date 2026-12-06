#!/usr/bin/env python3
"""Gate report from exactly ONE benchmark campaign (IMPROVED_PLAN.md S16.5/S17).

    python3 scripts/bench_report.py benchmarks/package/campaigns/<campaign-id>

Reads that directory's manifest.json, runs.jsonl and summary.json and nothing
else, so rows from different campaigns cannot be mixed. It refuses a campaign
whose schema is unknown, whose runs disagree with its manifest (case, campaign,
package path), or which is incomplete. It writes report.md and gates.json into
the same directory.

Statistics (IMPROVED_PLAN.md section 3): per arm the median and IQR of the timed
repetitions; the speedup is median(original)/median(candidate) with a paired
bootstrap 95% interval (repetition pairs resampled, 10,000 resamples, fixed seed).
A speed gate passes only on its lower bound; a point estimate over the target
with a lower bound under it is "inconclusive".

Gates measurable on this host: P1 (bm5 one-worker kernel >= 3x) and P2 (bm4,
bm5, bm6 one-worker complete call >= 2x). P3/P5 need >= 16 physical cores
(ENV-1) and P4 a per-arm cgroup v2 memory.peak (ENV-2); they are reported as
blocked with the measurable diagnostic alongside, never as passed.
"""
from __future__ import annotations

import json
import random
import statistics
import sys
from pathlib import Path

SCHEMA = "ancombc2-bench-campaign/1"
SEED = 20261205
RESAMPLES = 10_000
MIN_REPEATS, MIN_WARMUPS = 7, 2


def quartiles(v: list[float]) -> tuple[float, float]:
    if len(v) < 2:
        return (v[0], v[0]) if v else (float("nan"), float("nan"))
    q = statistics.quantiles(v, n=4, method="inclusive")
    return q[0], q[2]


def paired_speedup(pairs: list[tuple[float, float]]) -> dict:
    """pairs = [(original, candidate)] per repetition."""
    o = [a for a, _ in pairs]
    c = [b for _, b in pairs]
    point = statistics.median(o) / statistics.median(c)
    rng = random.Random(SEED)
    boots = []
    for _ in range(RESAMPLES):
        s = [pairs[rng.randrange(len(pairs))] for _ in pairs]
        boots.append(statistics.median(a for a, _ in s) / statistics.median(b for _, b in s))
    boots.sort()
    lo, hi = boots[int(0.025 * RESAMPLES)], boots[int(0.975 * RESAMPLES) - 1]
    return {"point": point, "ci95": [lo, hi], "n_pairs": len(pairs),
            "original": {"median": statistics.median(o), "iqr": quartiles(o)},
            "candidate": {"median": statistics.median(c), "iqr": quartiles(c)}}


def gate(est: dict | None, target: float) -> str:
    if est is None:
        return "not-measured"
    if est["ci95"][0] >= target:
        return "pass"
    if est["point"] >= target:
        return "inconclusive"
    return "fail"


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    root = Path(argv[0])
    man = json.loads((root / "manifest.json").read_text())
    if man.get("schema") != SCHEMA:
        print(f"refusing: schema {man.get('schema')!r} is not {SCHEMA}", file=sys.stderr)
        return 2
    runs = [json.loads(l) for l in (root / "runs.jsonl").read_text().splitlines() if l.strip()]
    summ = {c["case"]: c for c in json.loads((root / "summary.json").read_text())["cases"]}
    problems = []
    libs = man["environment"]["libraries"]
    for r in runs:
        if r["case"] not in man["cases"]:
            problems.append(f"run for {r['case']} is not in this campaign's manifest")
        pp = r.get("pkg_path") or ""
        if not pp.startswith(libs[r["arm"]]):
            problems.append(f"{r['case']} {r['arm']}: package {pp} is outside {libs[r['arm']]}")
    for c in man["cases"]:
        if c not in summ:
            problems.append(f"{c}: no summary (campaign incomplete)")
    if problems:
        print("refusing an inconsistent campaign:\n  " + "\n  ".join(problems), file=sys.stderr)
        return 2

    proto = man["protocol"]
    protocol_ok = proto["repeats"] >= MIN_REPEATS and proto["warmups"] >= MIN_WARMUPS
    env = man["environment"]
    # A host busy with other work makes timings unrepresentative. The 1-minute load
    # average before each run must stay under half the physical cores (the arm's own
    # load is at most its worker budget, which the gates run at 1).
    limit = env["cpu_physical"] / 2
    busy = [r for r in runs if r.get("loadavg_1m_before") is not None
            and r["loadavg_1m_before"] > limit]
    contended = bool(busy) or any("loadavg_1m_before" not in r for r in runs)
    certified = protocol_ok and not env.get("git_dirty") and not contended

    est: dict[str, dict] = {}
    for case, s in summ.items():
        timed = [r for r in runs if r["case"] == case and r["kind"] == "timed"]
        by = {(r["repeat"], r["arm"]): r for r in timed}
        reps = sorted({r["repeat"] for r in timed})
        e = {"valid": s["valid"], "problems": s["problems"], "workers": s["workers"]}
        if s["valid"]:
            for key in ("call_seconds", "kernel_seconds", "post_kernel_seconds", "pre_call_seconds"):
                pairs = [(by[(k, "original")][key], by[(k, "candidate")][key]) for k in reps
                         if by[(k, "original")].get(key) is not None
                         and by[(k, "candidate")].get(key) is not None
                         and by[(k, "candidate")][key] > 0]
                if pairs:
                    e[key] = paired_speedup(pairs)
            hwm = [(by[(k, "candidate")]["vm_hwm_kb"] / by[(k, "original")]["vm_hwm_kb"])
                   for k in reps if by[(k, "original")].get("vm_hwm_kb")
                   and by[(k, "candidate")].get("vm_hwm_kb")]
            e["vm_hwm_ratio_median"] = statistics.median(hwm) if hwm else None
        est[case] = e

    def get(case, key):
        return (est.get(case) or {}).get(key)

    gates = {
        "P1": {"target": ">= 3x bm5 one-worker kernel", "case": "bm5-w1",
               "estimate": get("bm5-w1", "kernel_seconds"),
               "status": gate(get("bm5-w1", "kernel_seconds"), 3.0)},
        "P2": {"target": ">= 2x one-worker complete call on bm4, bm5, bm6",
               "estimates": {c: get(c, "call_seconds") for c in ("bm4-w1", "bm5-w1", "bm6-w1")}},
        "P3": {"target": ">= 5x bm6 sensitivity stage at 16 workers", "status": "blocked (ENV-1)",
               "diagnostic_bm6_w8_post_kernel": get("bm6-w8", "post_kernel_seconds")},
        "P4": {"target": "<= 70% of original peak cgroup memory on bm5 at 1 and 16 workers",
               "status": "blocked (ENV-2: no cgroup v2 delegation)",
               "diagnostic_bm5_w1_vm_hwm_ratio": get("bm5-w1", "vm_hwm_ratio_median")},
        "P5": {"target": "T(1)/(16 T(16)) >= 0.70 on bm5 and bm6", "status": "blocked (ENV-1)"},
    }
    p2 = [gate(v, 2.0) for v in gates["P2"]["estimates"].values()]
    gates["P2"]["status"] = ("pass" if all(x == "pass" for x in p2) else
                             "not-measured" if "not-measured" in p2 else
                             "fail" if "fail" in p2 else "inconclusive")
    for g in ("P1", "P2"):
        if gates[g]["status"] == "pass" and not certified:
            gates[g]["status"] = "pass-uncertified"
    regressions = [c for c, e in est.items() if e.get("call_seconds")
                   and e["call_seconds"]["ci95"][1] < 0.95]
    doc = {"schema": "ancombc2-bench-report/1", "campaign_id": man["campaign_id"],
           "certified": certified, "protocol_ok": protocol_ok,
           "git_dirty": env.get("git_dirty"), "contended_runs": len(busy), "gates": gates, "cases": est,
           "regressions_over_5pct": regressions,
           "statistics": {"bootstrap_seed": SEED, "resamples": RESAMPLES}}
    (root / "gates.json").write_text(json.dumps(doc, indent=2) + "\n")

    def fmt(x):
        if not x:
            return "--"
        return (f"{x['point']:.2f}x [{x['ci95'][0]:.2f}, {x['ci95'][1]:.2f}] "
                f"({x['original']['median']:.3f}s / {x['candidate']['median']:.3f}s)")
    lines = [f"# Benchmark report: campaign `{man['campaign_id']}`", "",
             f"- certified: **{certified}** (protocol >= {MIN_REPEATS} repeats after "
             f">= {MIN_WARMUPS} warm-ups: {protocol_ok}; clean tree: {not env.get('git_dirty')}; "
             f"quiet host: {not contended} -- {len(busy)} run(s) started at 1-min load > {limit:g})",
             f"- host: {env['cpu_physical']} physical / {env['cpu_logical']} logical cores, "
             f"cgroup memory.max: {env['cgroup_memory_max']}",
             f"- git {env['git_sha']}; candidate identity {env['package_identity']['candidate'][:16]}",
             "", "| case | valid | complete call | kernel | after kernel | VmHWM cand/orig |",
             "| --- | --- | --- | --- | --- | --- |"]
    for c, e in est.items():
        post = e.get("post_kernel_seconds")
        if post and post["original"]["median"] < 0.01:
            post = None  # no sensitivity stage: assembly only
        hwm = e.get("vm_hwm_ratio_median")
        lines.append(f"| {c} | {'yes' if e['valid'] else 'NO: ' + '; '.join(e['problems'])} | "
                     f"{fmt(e.get('call_seconds'))} | {fmt(e.get('kernel_seconds'))} | "
                     f"{fmt(post)} | {f'{hwm:.2f}' if hwm else '--'} |")
    lines += ["", "Speedup = median(original)/median(candidate) [paired bootstrap 95% CI] "
              "(original median / candidate median).", "", "## Gates", ""]
    for g, v in gates.items():
        lines.append(f"- **{g}** ({v['target']}): {v['status']}")
    lines += ["", f"Complete-call regressions over 5% (upper CI bound < 0.95): "
              f"{', '.join(regressions) or 'none'}"]
    (root / "report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
