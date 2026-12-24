#!/usr/bin/env python3
"""Public-data integrity verifier for the frozen five-county baseline register.

Verifies the staged public baseline datasets under `data/baseline/` (without
requiring private reference photos or HTML release bundles excluded from the
open repository). If optional regenerated outputs (`model.json` or
`release/burglary-study.sqlite`) exist in `data/baseline/`, verifies their core
invariants as well.
"""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path
from urllib.parse import urlparse


def resolve_base_dir() -> Path:
    script_dir = Path(__file__).resolve().parent
    if (script_dir / "observations.json").exists():
        return script_dir
    return script_dir.parents[1] / "data" / "baseline"


def main() -> None:
    base_dir = resolve_base_dir()

    obs = json.loads((base_dir / "observations.json").read_text(encoding="utf-8"))
    forces = json.loads((base_dir / "forces.json").read_text(encoding="utf-8"))
    supplements = json.loads((base_dir / "supplements.json").read_text(encoding="utf-8"))
    towns_lines = [
        line.strip()
        for line in (base_dir / "towns.txt").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]

    rows = obs["rows"]
    assert len(rows) == 115, f"Expected 115 rows, found {len(rows)}"
    assert len({r["id"] for r in rows}) == 115, "Duplicate incident IDs found"

    ref_rows = [r for r in rows if r.get("focus")]
    assert len(ref_rows) == 1 and ref_rows[0]["id"] == "DOR-15", "Expected single focus row DOR-15"

    primary = [r for r in rows if not r.get("focus") and not r.get("omit")]
    broad = [r for r in rows if r.get("kind") == "Individual"]
    assert len(primary) == 79, f"Expected 79 Primary rows, found {len(primary)}"
    assert len(broad) == 99, f"Expected 99 Broad Individual rows, found {len(broad)}"

    for r in rows:
        assert "2021-12-25" <= r["start"] <= r["end"] <= "2026-12-24", (
            f"Date bounds violated for {r['id']}: {r['start']}..{r['end']}"
        )
        assert r.get("sources"), f"Missing sources for {r['id']}"
        for src in r["sources"]:
            parsed = urlparse(src["url"])
            assert parsed.scheme == "https" and parsed.hostname, (
                f"Invalid source URL for {r['id']}: {src['url']}"
            )

    assert len(forces) == 5, f"Expected 5 forces, found {len(forces)}"
    for f in forces:
        assert len(f["rates"]) == 5, f"Expected 5 annual rates for {f.get('force')}"
    assert len(obs["forces"]) == 5
    assert len(towns_lines) >= 60, f"Unexpectedly few towns in towns.txt: {len(towns_lines)}"
    assert isinstance(supplements, (list, dict)) and len(supplements) > 0

    # Optional checks if scripts/baseline/analysis.py or database.py have been executed
    model_path = base_dir / "model.json"
    if model_path.exists():
        model = json.loads(model_path.read_text(encoding="utf-8"))
        assert len(model["rows"]) == 115
        assert len(model["referencePairs"]) == 99
        for k, v in model["runs"].items():
            assert len(v["groups"]) == 27 and len(v["density"]["15"]) == 1881
            for run in v["groups"].values():
                ids = [i for g in run for i in g]
                assert len(set(ids)) == len(ids) and set(ids) <= set(model["cohorts"][k])

    sqlite_path = base_dir / "release" / "burglary-study.sqlite"
    if sqlite_path.exists():
        conn = sqlite3.connect(f"file:{sqlite_path}?mode=ro", uri=True)
        q = lambda s: conn.execute(s).fetchall()
        assert q("pragma integrity_check") == [("ok",)] and not q("pragma foreign_key_check")
        assert q("select count(*) from incidents") == [(115,)]
        assert q("select count(*) from v_primary_trial") == [(15,)]
        assert q("select count(*) from pairs where with_reference=0") == [(4851,)]
        assert q("select count(*) from cohort_members where incident_id='DOR-15'") == [(0,)]
        assert all(n == 9999 for n, in q("select sum(draws) from null_distribution group by cohort"))
        conn.close()

    print(
        f"Baseline public register verified ({base_dir}): "
        f"115 rows (79 Primary, 99 Broad, 1 Reference DOR-15), 5 forces, {len(towns_lines)} towns, valid HTTPS sources."
    )


if __name__ == "__main__":
    main()
