#!/usr/bin/env python3
"""Manifest of the 38 fixture-matrix cells and the four real datasets as exact cases
(IMPROVED_PLAN.md S14), reusing the committed inputs and configs unchanged.

    python3 scripts/make_matrix_real_cases.py
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
cells = json.loads((REPO / "validation/matrix/cells.json").read_text())
base = json.loads((REPO / "validation/exact/fixtures.json").read_text())
cases = []
for c in cells["cells"]:
    d = REPO / "validation/matrix/fixtures" / c["inputs"]
    cfg = f"config-{c['name']}.json"
    if not (d / cfg).is_file():
        raise SystemExit(f"missing {d / cfg}")
    cases.append({
        "id": f"matrix-{c['name']}",
        "source": {"dir": f"validation/matrix/fixtures/{c['inputs']}", "config": cfg},
        "call_style": "named", "threads": 1, "state": {"seed": 42},
        "expect": {"outcome": "success"},
        "tags": ["matrix", c["name"]],
    })
for name in ["atlas1006", "dietswap", "qmp-real", "qmp-vignette"]:
    cases.append({
        "id": f"real-{name}",
        "source": {"dir": f"validation/realdata/{name}", "config": "analysis.tsv"},
        "call_style": "named", "threads": 1, "state": {"seed": 42},
        "expect": {"outcome": "success"},
        "tags": ["realdata", name],
    })
doc = {"schema": base["schema"],
       "note": "The 38 fixture-matrix cells and the four real datasets, with their committed "
               "inputs and configs. Not part of the required 114-case manifest.",
       "formal_order": base["formal_order"], "cases": cases}
out = REPO / "validation/exact/fixtures_matrix_real.json"
out.write_text(json.dumps(doc, indent=2) + "\n")
print(f"wrote {len(cases)} cases -> {out.relative_to(REPO)}")
