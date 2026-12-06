#!/usr/bin/env python3
"""Generate the seeded exact cases (IMPROVED_PLAN.md S14: "100+ generated seeds").

    python3 scripts/make_generated_cases.py [--n 120]

Writes, deterministically (python's `random.Random(seed)`, one seed per case):

    validation/exact/generated-src/gNNN/{counts.tsv,meta.tsv,formula.txt}
    validation/exact/fixtures_generated.json      (same schema as fixtures.json)

The cases deliberately vary what the hand-built set holds fixed: shape, number of groups,
number of covariates, zero rate, adjustment method, pseudo-count and whether the
sensitivity analysis runs. Every case has at least two metadata columns (a one-column
`meta_data` collapses to a vector in the pinned original and is an error case already
covered by fx01-basic). Counts are integers written as exact text, so reading them back
is the identity.

They are kept out of `fixtures.json` on purpose: that manifest is the required 114-case
set whose completeness `make exact-cases-required` enforces, and widening it is a
decision about the contract, not a side effect of generating cases.
"""
from __future__ import annotations

import argparse
import json
import math
import random
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / "validation" / "exact" / "generated-src"
MANIFEST = REPO / "validation" / "exact" / "fixtures_generated.json"

METHODS = ["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "none"]


def poisson(rng: random.Random, mu: float) -> int:
    if mu < 30:
        limit, k, p = math.exp(-mu), 0, 1.0
        while True:
            p *= rng.random()
            if p <= limit:
                return k
            k += 1
    return max(0, int(round(rng.gauss(mu, math.sqrt(mu)))))


def make(case: int):
    rng = random.Random(710_000 + case)
    n_tax = rng.choice([12, 20, 40, 80, 150, 300])
    n_samp = rng.choice([12, 18, 24, 36, 60, 80])
    n_group = rng.choice([2, 2, 3, 4])
    n_cont = rng.choice([1, 1, 2])
    zero_rate = rng.choice([0.0, 0.0, 0.1, 0.3, 0.5])
    n_samp -= n_samp % n_group          # balanced enough that every group has >= 3 samples
    n_samp = max(n_samp, 3 * n_group)

    groups = [(j % n_group) + 1 for j in range(n_samp)]
    cont = [[round(rng.gauss(0, 1), 6) for _ in range(n_samp)] for _ in range(n_cont)]
    base = [math.exp(rng.gauss(3.0, 1.0)) for _ in range(n_tax)]
    lib = [math.exp(rng.gauss(0, 0.3)) for _ in range(n_samp)]
    diff = {i: rng.gauss(0, 0.8) for i in range(n_tax) if rng.random() < 0.15}
    counts = []
    for i in range(n_tax):
        row = []
        for j in range(n_samp):
            mu = base[i] * lib[j] * math.exp(diff.get(i, 0.0) * (groups[j] - 1))
            gam = rng.gammavariate(2.0, 0.5)          # overdispersion
            c = poisson(rng, mu * gam)
            if rng.random() < zero_rate:
                c = 0
            row.append(c)
        counts.append(row)
    d = SRC / f"g{case:03d}"
    d.mkdir(parents=True, exist_ok=True)
    samples = [f"S{j + 1:03d}" for j in range(n_samp)]
    with open(d / "counts.tsv", "w") as f:
        f.write("\t".join(samples) + "\n")
        for i, row in enumerate(counts):
            f.write("\t".join([f"T{i + 1:04d}"] + [str(v) for v in row]) + "\n")
    with open(d / "meta.tsv", "w") as f:
        f.write("\t".join(["group"] + [f"x{k + 1}" for k in range(n_cont)]) + "\n")
        for j in range(n_samp):
            f.write("\t".join([samples[j], str(groups[j])] +
                              [repr(cont[k][j]) for k in range(n_cont)]) + "\n")
    formula = " + ".join(["group"] + [f"x{k + 1}" for k in range(n_cont)])
    (d / "formula.txt").write_text(formula + "\n")

    overrides = [f"p_adj_method={METHODS[case % len(METHODS)]}"]
    sens = case % 4 == 0                              # a quarter run the sensitivity analysis
    if not sens:
        overrides.append("pseudo_sens=FALSE")
    if case % 5 == 0:
        overrides.append("pseudo=0.5")
    if case % 7 == 0:
        overrides.append("prv_cut=0.2")
    tags = ["generated", f"{n_group}group", f"cont{n_cont}",
            "sens" if sens else "nosens", f"zero{int(zero_rate * 100)}"]
    return {
        "id": f"gen-{case:03d}",
        "source": {"dir": f"validation/exact/generated-src/g{case:03d}"},
        "call_style": "named",
        "threads": 1,
        "state": {"seed": 42},
        "overrides": overrides,
        "expect": {"outcome": "success"},
        "tags": tags,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=120)
    n = ap.parse_args().n
    base = json.loads((REPO / "validation/exact/fixtures.json").read_text())
    cases = [make(i) for i in range(1, n + 1)]
    doc = {"schema": base["schema"],
           "note": "Seeded generated cases (scripts/make_generated_cases.py). Not part of the "
                   "required 114-case manifest.",
           "formal_order": base["formal_order"], "cases": cases}
    MANIFEST.write_text(json.dumps(doc, indent=2) + "\n")
    print(f"wrote {n} cases -> {MANIFEST.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
