#!/usr/bin/env python3
"""Offline snapshot checks for the Stalbridge and Poole sensitivity studies.

Resolves data files from the local directory if present, otherwise from
`../../data/stalbridge/` relative to this script. Optional static HTML snapshot
checks execute automatically when `stalbridge-review.html` and
`poole-review.html` are present.
"""

from __future__ import annotations

import csv
import json
from html.parser import HTMLParser
from math import isclose
from pathlib import Path
from urllib.parse import urlparse

_script_dir = Path(__file__).resolve().parent
root = (
    _script_dir
    if (_script_dir / "results.json").exists()
    else _script_dir.parents[1] / "data" / "stalbridge"
)


def js(name: str):
    return json.loads((root / name).read_text(encoding="utf-8"))


def readcsv(name: str):
    with (root / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def main() -> None:
    sta = js("results.json")
    poo = js("poole-results.json")
    assert len(js("sample.json")) == 99 and len(js("timing.json")) == 104
    assert sta["counts"]["Main register, reviewed coding"] == [79, 48, 23, 12]
    assert sta["counts"]["Main, Dorset in 2026"] == [8, 4, 4, 3]

    cs = readcsv("controls.csv")
    assert len(cs) == 71 and cs[0]["register_id"] == "DOR-H18"
    assert sum(float(c["mean_similarity"]) >= 0.225 for c in cs[1:]) == 48
    assert sta["timing"][0]["gaps"] == [[249, 256], [71, 75]] and sta["timing"][1]["choices"] == 120
    assert sta["thresholds"]["90"]["max"]["exact"] == "3/14"
    assert sta["variants"]["Dorset 2026, safe thefts only"]["exact"] == "1/2"
    assert sta["annual"]["p_two_sided"] == 0.5078125

    assert len(poo["known"]) == 7 and len(poo["context"]) == 15
    ts = [
        r
        for r in readcsv("timing-audit.csv")
        if r["scope"] == "Primary" and r["state"] in ["Partial", "Inside", "Outside"]
    ]
    assert len(ts) == 40
    for t in ts:
        start = int(t["clock_start_minute"])
        span = int(t["duration_minutes"])
        minutes = {(start + i) % 1440 for i in range(span + 1)}
        hits = {v for v in minutes if v <= 615 or v >= 960}
        assert t["state"] == ("Inside" if minutes == hits else "Partial" if hits else "Outside")
    assert sum(t["state"] != "Outside" for t in ts) == 37
    assert poo["clock"]["Main register"]["at_least"] == 407
    assert 0 == len(poo["features"]["Main register"]["standard"]["property_method"])

    gold = {tuple(sorted(t["ids"])) for t in poo["known"]}
    assert len(gold) == 7
    for v in list(poo["screen"].values()) + list(poo["trial_grid"].values()):
        ids = {tuple(sorted(p)) for p in v["pair_ids"]}
        assert len(ids) == v["candidates"] and len(gold & ids) == v["retrieved"]
    assert poo["trial_grid"]["90/30"]["retrieved"] == 7 and poo["trial_grid"]["90/30"]["candidates"] == 80
    assert isclose(poo["two_towns"]["p_two_sided"], 0.3136262812345407)

    class Inspect(HTMLParser):
        def __init__(self):
            super().__init__()
            self.ids = []
            self.links = []

        def handle_starttag(self, name, attrs):
            d = dict(attrs)
            assert name not in {"script", "iframe", "form", "object", "embed"}
            if "id" in d:
                self.ids.append(d["id"])
            if name == "a":
                u = d["href"]
                assert u.startswith("#") or (urlparse(u).scheme == "https" and urlparse(u).hostname)
                self.links.append(u)

    html_checked = 0
    for base in ["stalbridge", "poole"]:
        html_path = root / (base + "-review.html")
        if html_path.exists():
            page = Inspect()
            page.feed(html_path.read_text(encoding="utf-8"))
            page.close()
            assert len(page.ids) == len(set(page.ids))
            assert all(u[1:] in page.ids for u in page.links if u.startswith("#"))
            assert len(page.links) > 90
            html_checked += 1

    print(
        f"Offline checks passed for Stalbridge & Poole comparisons ({root}; "
        f"optional HTML reports verified: {html_checked}/2)."
    )


if __name__ == "__main__":
    main()
