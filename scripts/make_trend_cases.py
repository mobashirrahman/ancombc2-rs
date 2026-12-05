#!/usr/bin/env python3
"""Exact cases that run the trend test end to end (IMPROVED_PLAN.md S13).

The required 114-case manifest only reaches trend through its argument checks
(contrast = NULL), so the trend stage would otherwise have stage-level evidence
only. These cases reuse fx03 (3 groups) and two 5-group fixture-matrix cells:
predictor-5group and the 90%-sparse int-sparsity90-5group. (fx04 also has 5 groups
but a single reference run on its 10,000 x 500 table takes many minutes.)

    python3 scripts/make_trend_cases.py
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
base = json.loads((REPO / "validation/exact/fixtures.json").read_text())


def mat(rows):
    k = len(rows)
    vals = ", ".join(repr(float(v)).rstrip("0").rstrip(".") if v != int(v) else str(int(v))
                     for r in rows for v in r)
    return f"matrix(c({vals}), nrow = {k}, byrow = TRUE)"


def inc(k):
    return [[1 if j == i else -1 if j == i - 1 else 0 for j in range(k)] for i in range(k)]


def neg(m):
    return [[-v for v in r] for r in m]


def umbrella(k, peak):
    # increasing up to `peak` (1-based), decreasing after it
    rows = []
    for i in range(k):
        if i < peak:
            rows.append([1 if j == i else -1 if j == i - 1 else 0 for j in range(k)])
        else:
            rows.append([-1 if j == i else 1 if j == i - 1 else 0 for j in range(k)])
    return rows


def tc(contrasts, nodes, B, named=False):
    if named:
        cs = ", ".join(f"{n} = {mat(m)}" for n, m in contrasts)
        ns = ", ".join(f"{n} = {v}" for (n, _), v in zip(contrasts, nodes))
    else:
        cs = ", ".join(mat(m) for _, m in contrasts)
        ns = ", ".join(str(v) for v in nodes)
    return {"__rlit__": f"list(contrast = list({cs}), node = list({ns}), B = {B})"}


MT = None
FX03 = {"dir": "validation/fixtures/fx03"}
P5 = {"dir": "validation/matrix/fixtures/predictor-5group",
      "config": "config-predictor-5group.json"}
S5 = {"dir": "validation/matrix/fixtures/int-sparsity90-5group",
      "config": "config-int-sparsity90-5group.json"}
LECUYER = ["L'Ecuyer-CMRG", "Inversion", "Rejection"]
specs = [
    # id, fixture, contrasts, nodes, B, named, extra overrides, rng
    ("fx03-trend-inc", FX03, [("inc", inc(2))], [2], 100, False, [], MT),
    ("fx03-trend-inc-dec", FX03, [("inc", inc(2)), ("dec", neg(inc(2)))], [2, 2], 100, True, [], MT),
    ("fx03-trend-all", FX03, [("inc", inc(2)), ("dec", neg(inc(2)))], [2, 2], 50, True,
     ["dunnet=TRUE", "global=TRUE", "pairwise=TRUE"], MT),
    ("fx03-trend-lecuyer", FX03, [("inc", inc(2))], [2], 100, False, [], LECUYER),
    ("p5-trend-inc", P5, [("inc", inc(4))], [4], 100, False, [], MT),
    ("p5-trend-shapes", P5,
     [("inc", inc(4)), ("dec", neg(inc(4))), ("umb2", umbrella(4, 2)), ("umb3", umbrella(4, 3))],
     [4, 4, 2, 3], 100, True, [], MT),
    ("p5-trend-bh-lecuyer", P5, [("inc", inc(4)), ("umb3", umbrella(4, 3))], [4, 3], 30, True,
     ["dunnet=TRUE", "mdfdr_control=list(fwer_ctrl_method = 'BH', B = 30)"], LECUYER),
    ("p5-trend-B1", P5, [("inc", inc(4))], [4], 1, False, [], MT),
    ("s5-trend-shapes", S5,
     [("inc", inc(4)), ("umb3", umbrella(4, 3))], [4, 3], 50, True, [], MT),
]
cases = []
for cid, src, contrasts, nodes, B, named, extra, rng in specs:
    overrides = ["trend=TRUE"]
    args = {"trend_control": tc(contrasts, nodes, B, named)}
    for o in extra:
        k, v = o.split("=", 1)
        if k == "mdfdr_control":
            args[k] = {"__rlit__": v}
        else:
            overrides.append(o)
    if not any(o.startswith("global=") for o in extra):
        overrides += ["global=FALSE", "pairwise=FALSE"]
    state = {"seed": 42}
    if rng:
        state["rng_kind"] = rng
    cases.append({
        "id": cid,
        "source": src,
        "call_style": "named", "threads": 1, "state": state,
        "overrides": overrides, "args": args,
        "expect": {"outcome": "success"},
        "tags": ["trend", src["dir"].rsplit("/", 1)[1]] + (["lecuyer"] if rng else []),
    })
doc = {"schema": base["schema"],
       "note": "Trend tests with real contrast matrices. Not part of the required 114-case manifest.",
       "formal_order": base["formal_order"], "cases": cases}
out = REPO / "validation/exact/fixtures_trend.json"
out.write_text(json.dumps(doc, indent=2) + "\n")
print(f"wrote {len(cases)} cases -> {out.relative_to(REPO)}")
