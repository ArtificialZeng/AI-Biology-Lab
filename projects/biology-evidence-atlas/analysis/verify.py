"""Offline checks over the public aggregate tables. Run with Python 3.10+."""

import csv
import hashlib
import math
import re
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]


def rows(name):
    p = HERE / name
    with p.open(encoding="utf-8-sig", newline="") as f:
        parsed = list(csv.DictReader(f, delimiter="," if p.suffix == ".csv" else "\t"))
    assert parsed and all(
        None not in r and None not in r.values() for r in parsed
    ), name
    return parsed


def total(v, key):
    return sum(int(r[key]) for r in v)


def single(v, **filters):
    selected = [r for r in v if all(r[k] == val for k, val in filters.items())]
    assert len(selected) == 1, (filters, len(selected))
    return selected[0]


def check_docs():
    catalog = rows("catalog.tsv")
    assert [int(r["rank"]) for r in catalog] == list(range(1, 32))
    assert len({r["record"] for r in catalog}) == 31
    for r in catalog:
        assert r["topic"] in (HERE / r["record"]).read_text(encoding="utf8")
        for name in ["README.md", "ENGLISH.md"]:
            assert "](" + r["record"] + ")" in (HERE / name).read_text(encoding="utf8")
    sources = rows("provenance.tsv")
    assert len(sources) == 85 and len({r["sha256"] for r in sources}) == 79
    index = (HERE / "README.md").read_text(encoding="utf-8")
    english = (HERE / "ENGLISH.md").read_text(encoding="utf-8")
    for r in catalog:
        entry = "| {rank} | [{topic}]({record}) | {finding} | {grade} | {analysis} |".format(
            **r
        )
        assert index.count(entry) == 1, entry
        assert any(
            line.startswith("| " + r["rank"] + " | ")
            and "](" + r["record"] + ")" in line
            for line in english.splitlines()
        )
        card = (HERE / r["record"]).read_text(encoding="utf-8")
        assert all(
            r[k] in card for k in ["analysis", "grade", "finding", "limitation"]
        ), r["record"]
    tables = 0
    for p in (HERE / "studies").glob("*.md"):
        for block in p.read_text(encoding="utf-8").split("\n\n"):
            if not block.startswith("|"):
                continue
            lines = block.splitlines()
            widths = {len(re.split(r"(?<!\\)\|", l)) for l in lines}
            assert (
                len(widths) == 1
                and len(lines) >= 3
                and all(
                    re.fullmatch(r":?-{3,}:?", f.strip())
                    for f in lines[1].strip("|").split("|")
                )
            ), p
            tables += 1
    assert tables == 156
    print(tables, "embedded tables and", len(sources), "source mappings checked")
    for p in HERE.rglob("*.md"):
        for uri in re.findall(r"\]\(([^)]+)\)", p.read_text(encoding="utf8")):
            if uri.startswith("https://"):
                continue
            assert (p.parent / uri.split("#")[0]).exists(), (p.name, uri)
    files = list((HERE / "data").rglob("*.*"))
    for p in files:
        rows(p)
    print(
        len(catalog),
        "topics,",
        len(files),
        "data tables, internal links and column counts checked",
    )


def check_mouse():
    path = "data/mouse/"
    a = single(rows(path + "K_impact.csv"), tag="all", source="blank", variant="all")
    assert (
        int(a["n"]) == 17677
        and round(float(a["choice_raw"]), 3) == 0.670
        and round(float(a["choice_std"]), 3) == -0.146
    )
    b = single(rows(path + "K_schedule.csv"), tag="all", origin="blank")
    assert float(b["extreme"]) == 1066 and float(b["pole_errors"]) == 0
    x = single(
        rows(path + "F_forecast.csv"),
        family="Q",
        test="main_1",
        metric="late",
        method="pooled",
    )
    assert (
        x["mice"] == "71"
        and round(float(x["highgroup"]) - float(x["lowgroup"]), 2) == -0.80
    )
    l = single(
        rows(path + "L_prediction.csv"),
        group="all",
        outcome="Y",
        version="primary",
        score="mse",
    )
    gain = 100 * (1 - float(l["added"]) / float(l["baseline"]))
    assert int(l["n"]) == 136719 and round(gain, 2) == 0.07
    q = [
        r
        for r in rows(path + "W3_primary.csv")
        if r["group"] == "middle_12" and r["outcome"] == "wrong"
    ]
    assert total(q, "available") == 417764 and total(q, "mice") == 186
    assert all(
        float(r["effect"]) < 0
        and math.isclose(float(r["effect"]), float(r["high"]) - float(r["low"]))
        for r in q
    )
    print(
        "Mouse: allocation, waiting, prediction error and 417764-trial comparison checked"
    )


def check_plant():
    pairs = [
        r
        for r in rows("data/green/rank136.tsv")
        if r["series"] == "48" and r["metric"] == "raw" and r["rank"]
    ]
    assert len(pairs) == 35
    x = single(pairs, rank="1")
    assert [round(100 * float(x[h]), 2) for h in ("day1", "day2")] == [72.62, 72.62]
    v = rows("data/green/permutation118.tsv")
    assert len(v) == 720 and len({r["qc_order_as_in_qc118"] for r in v}) == 720
    assert (
        single(v, same="True")["sq_rank"] == "714"
        and single(v, cross="True")["sq_rank"] == "1"
    )
    assert len(rows("data/green/order85.tsv")) == 48
    w = rows("data/plastid/screen115.tsv")
    assert len(w) == 228 and total(w, "at_least_two") == 0
    t = rows("data/probe/coverage152.tsv")
    assert len(t) == 17 and total(t, "spots") == 12732970 and total(t, "arm") == 4
    print(
        "Plants: ranking, 720 permutations, 48 columns, 228 structure windows and coverage checked"
    )


def check_rna():
    v = rows("data/probe/cross161.tsv")
    assert len(v) == 76
    both = [
        r
        for r in v
        if max(float(r["hf"]), float(r["hc"])) < 0.05
        and (float(r["ORf"]) - 1) * (float(r["ORc"]) - 1) > 0
    ]
    assert len(both) == 8 and total(both, "replicated") == 8
    strict = [
        r
        for r in rows("data/probe/stress163.tsv")
        if r["mode"] == "uniqueJoint" and float(r["holm"]) < 0.05
    ]
    shared = set.intersection(
        *[{(r["pos"], r["end"]) for r in strict if r["cohort"] == c} for c in "FD"]
    )
    assert shared == {("69942", "3")}
    runs = rows("data/probe/pairRunsFD167.tsv") + rows("data/probe/pairRunsH167.tsv")
    assert len({r["run"] for r in runs}) == 13
    for code, expected in [
        ("F", (6704, 7120, 3546, 5071)),
        ("D", (493, 501, 718, 990)),
        ("H", (751, 791, 734, 1181)),
    ]:
        v = [r for r in runs if r["cohort"] == code]
        a, b, c, d = [total(v, k) for k in "abcd"]
        assert (a, a + b, c, c + d) == expected
        x = y = 0
        for r in v:
            a, b, c, d = [int(r[k]) for k in "abcd"]
            n = a + b + c + d
            assert a * d > b * c
            x += a * d / n
            y += b * c / n
        if code == "H":
            assert round(x / y, 2) == 11.26
        print(code, expected, "stratified OR", round(x / y, 2))
    z = rows("data/orthogonal/comparisons178.tsv")
    assert len(z) == 6 and total(z, "spots") == 61841536
    assert [total(z, v) for v in ("Qpass", "Aall", "Ball")] == [33, 6, 0]
    main = single(z, run="SRR5838019")
    assert [int(main[k]) for k in ("spots", "Aall", "Ball")] == [56841536, 2, 0]
    assert all(not r["p"] and r["decision"] == "insufficient" for r in z)
    print("Illumina: insufficient coverage for the comparison")


def check_controls():
    panel = rows("data/calibration/controls.tsv")
    seeds = rows("data/calibration/seeds.tsv")
    pairs = rows("data/calibration/pairs.tsv")
    hard = rows("data/orthogonal/followup181.tsv")
    assert len(panel) == 23 and len(seeds) == 687 and total(seeds, "selfHit") == 659
    assert (
        len(hard) == 28
        and total(hard, "rfamModeAny") == total(hard, "defaultAny") == 0
        and total(hard, "exhaustiveOwn") == 3
    )
    assert {(r["rfam"], r["sample_id"]) for r in hard} == {
        (r["rfam"], r["sample_id"]) for r in seeds if r["selfHit"] == "0"
    }
    hits = Counter()
    for row in panel:
        v = [r for r in seeds if r["rfam"] == row["rfam"]]
        assert len(v) == int(row["sample"]) and total(v, "selfHit") == int(
            row["selfHits"]
        )
        assert len(set(r["sha256"] for r in v)) == len(v)
        for k, m in [("rawPairs", 1), ("pairs23", 23), ("pairs10000", 10000)]:
            n = sum(
                float(r["E"]) * m <= 0.05 for r in pairs if r["rfam"] == row["rfam"]
            )
            assert n == int(row[k])
            hits[m] += int(n >= 2)
    assert [hits[q] for q in (1, 23, 10000)] == [5, 3, 2]
    assert {r["class"] for r in panel if int(r["pairs23"]) >= 2} == {
        "tRNA",
        "RNaseP",
        "SRP",
    }
    print(
        "RNA controls: 28 misses, 3 recovered in the own-model sensitivity check, family counts 5/3/2"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        h, name = line.split("  ", 1)
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == h, name
    check_docs()
    check_mouse()
    check_plant()
    check_rna()
    check_controls()
    print(
        "PASS. Aggregate checks only. No independent biological confirmation is implied."
    )
