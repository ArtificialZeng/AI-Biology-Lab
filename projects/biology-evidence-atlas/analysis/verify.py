"""Offline checks over the public aggregate tables. Run with Python 3.10+."""

import csv
import hashlib
import math
import re
import runpy
from collections import Counter
from fractions import Fraction
from itertools import combinations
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
    assert [int(r["rank"]) for r in catalog] == list(range(1, 48))
    records = {r["record"] for r in catalog}
    assert len(records) == 47
    assert records == {
        str(p.relative_to(HERE)) for p in (HERE / "studies").glob("*.md")
    }
    # Rank reflects contribution. The evidence grade is a separate field.
    assert [Path(r["record"]).stem for r in catalog[:3]] == [
        "gapdh",
        "allocation",
        "waiting",
    ]
    for r in catalog:
        assert r["topic"] in (HERE / r["record"]).read_text(encoding="utf8")
        for name in ["README.md", "ENGLISH.md"]:
            assert "](" + r["record"] + ")" in (HERE / name).read_text(encoding="utf8")
    sources = rows("provenance.tsv")
    assert len(sources) == 155 and len({r["sha256"] for r in sources}) == 135
    assert {r["topic"] for r in sources} == {Path(s).stem for s in records}
    assert all(re.fullmatch("[a-f0-9]{64}", r["sha256"]) for r in sources)
    assert len({(r["topic"], r["source"], r["report"]) for r in sources}) == len(
        sources
    )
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
    for p in [*(HERE / "studies").glob("*.md"), *(HERE / "reports").glob("*.md")]:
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
    assert tables == 203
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


def check_front_pages():
    catalog = rows("catalog.tsv")
    guide = (HERE / "ENGLISH.md").read_text(encoding="utf-8")
    prefix = "projects/biology-evidence-atlas/"
    for name in ["README.md", "README.zh-CN.md"]:
        text = (HERE.parents[1] / name).read_text(encoding="utf-8")
        section = text.split("## Codex", 1)[1].split("\n## ", 1)[0]
        ranked = [
            line for line in section.splitlines() if re.match(r"^\| \d+ \|", line)
        ]
        assert len(ranked) == len(catalog)
        assert "<details" not in section.lower(), name
        expected = (
            f"{len(catalog)} ranked studies"
            if name == "README.md"
            else f"{len(catalog)} 项研究成果"
        )
        assert expected in section.splitlines()[0], name
        assert "\n".join(ranked) in section, name
        for item, line in zip(catalog, ranked):
            if name == "README.md":
                start = "| " + item["rank"] + " | "
                (ref,) = [l for l in guide.splitlines() if l.startswith(start)]
            else:
                ref = "| {rank} | [{topic}]({record}) | {finding} | {grade} |".format(
                    **item
                )
            assert line == ref.replace("](studies/", "](" + prefix + "studies/"), line
        for uri in re.findall(r"\]\(([^)]+)\)", section):
            assert (HERE.parents[1] / uri).is_file(), uri
    index = (HERE.parents[1] / "docs/PROJECT_INDEX.md").read_text(encoding="utf-8")
    assert f"[{len(catalog)} 个课题的中文排序表](../{prefix}README.md)" in index
    print(
        "Both landing pages and the project index match all", len(catalog), "study rows"
    )


def check_joint():
    def joint(name):
        return rows("data/joint/" + name + ".tsv")

    scores = rows("data/terminal/allSummary305.tsv")
    units = rows("data/terminal/allBySample305.tsv")
    for site, effect in [("149", 5.99), ("80", 8.28)]:
        opts = dict(group="T", geno="K", site=site, mode="main")
        score = single(scores, **opts)
        sub = [t for t in units if all(t[k] == v for k, v in opts.items())]
        assert len(sub) == 3
        assert round(weighted_delta(sub) * 100, 2) == effect
        assert all(total(sub, k) == int(score[k]) for k in ["a", "nA", "c", "nB"])

    runs = joint("runs361")
    assert len({t["sample"] for t in runs}) == len(runs) == 17
    assert total([t for t in runs if t["group"] == "A"], "n") == 59955268
    confirm = joint("confirm358")
    assert len(confirm) == 6 and all(t["first"] == t["second"] for t in confirm)
    assert total(confirm, "firstOnly") == total(confirm, "secondOnly") == 0
    for key in ("A", "C", "F", "trim"):
        sub = [
            t
            for t in joint("allUnit345")
            if t["source"] == key and t["mode"] == "primary"
        ]
        summary = single(joint("allScore345"), source=key, group="all", mode="primary")
        gate = single(joint("allGate345"), source=key)
        assert len(sub) == int(gate["runs"])
        assert all(total(sub, k) == int(summary[k]) for k in ["a", "nA", "c", "nB"])
        if key == "C":
            assert total(sub, "nA") == total(sub, "nB") == int(gate["passed"]) == 0
            continue
        effect = weighted_delta(sub)
        assert math.isclose(effect, float(summary["weighted"]), abs_tol=1e-10)
        good = sum(int(s["a"]) * int(s["nB"]) > int(s["c"]) * int(s["nA"]) for s in sub)
        assert good == int(summary["plus"])
        if key == "A":
            passed = (
                min(min(int(s["nA"]), int(s["nB"])) for s in sub) >= 5
                and good == len(sub) == 6
                and min(total(sub, "nA"), total(sub, "nB")) >= 40
                and effect >= 0.1
            )
            assert int(passed) == int(gate["passed"])
    panel = joint("final350")
    assert len(panel) == 286
    selected = {(t["p"], t["q"]) for t in panel if t["both"] == "1"}
    assert selected == {("12707", "13210"), ("37092", "37161"), ("116494", "116785")}
    tests = joint("scores356")
    for gate in joint("gates356"):
        group = [s for s in tests if all(s[k] == gate[k] for k in ("source", "p", "q"))]
        pooled = single(group, run="all")
        sub = [t for t in group if t["run"] != "all"]
        assert len(sub) == int(gate["runs"])
        assert total(sub, "n") == int(pooled["n"])
        wins = sum(
            float(t["threeLoss"])
            < min(float(t[k]) for k in ("constantLoss", "fiveLoss"))
            for t in sub
        )
        improves = float(pooled["threeBrier"]) < min(
            float(pooled[k]) for k in ("constantBrier", "fiveBrier")
        )
        assert int(gate["positive"]) == wins
        assert int(gate["pass"]) == int(
            wins == len(sub) and improves and min(int(t["n"]) for t in sub) >= 100
        )
    print(
        "Silique contrasts, strict endpoints, 286 pairs and held-out prediction scores checked"
    )


def weighted_delta(group):
    cells = [tuple(int(r[k]) for k in ("a", "nA", "c", "nB")) for r in group]
    cells = [(a, b, c, d) for a, b, c, d in cells if b * d]
    return sum((a * d - b * c) / (b + d) for a, b, c, d in cells) / sum(
        b * d / (b + d) for _, b, _, d in cells
    )


def check_optima():
    """Check upper and lower bounds on the cost of exact reweighting."""
    keys = ("TT", "TC", "CT", "CC")

    def frequencies(row):
        assert sum(int(row[s]) for s in keys) == int(row["n"])
        return [int(row[s]) / int(row["n"]) for s in keys]

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))

    def check(a, b):
        assert abs(a - b) < 1.0e-8, (a, b)

    def idx(row):
        return row["method"], row["target"], row["objective"]

    targets = {r["name"]: frequencies(r) for r in rows("data/joint/targets360.tsv")}
    templates = {}
    for r in rows("data/joint/templates360.tsv"):
        templates.setdefault(r["method"], {})[r["cell"]] = r
    certs = {
        idx(r): [float(r[s]) for s in keys] for r in rows("data/joint/dual363.tsv")
    }
    weights = {}
    for r in rows("data/joint/costWeights363.tsv"):
        weights.setdefault(idx(r), {})[r["cell"]] = r
    opt = {
        idx(r): float(r["minimum"])
        for r in rows("data/joint/cost363.tsv")
        if r["possible"] == "1"
    }
    assert opt.keys() == certs.keys() == weights.keys() and len(opt) == 72
    for k, best in opt.items():
        method, target, objective = k
        cells = templates[method]
        assert cells.keys() == weights[k].keys()
        n = sum(int(t["n"]) for t in cells.values())
        w = [float(weights[k][i]["fitted"]) for i in cells]
        q = [int(cells[i]["n"]) / n for i in cells]
        p = [float(weights[k][i]["price"]) for i in cells]
        distributions = [frequencies(t) for t in cells.values()]
        y = certs[k]
        x = targets[target]
        assert min(w) >= -1.0e-8 and max(p) <= 1.0e-8
        for a, b in zip(zip(*distributions), x):
            check(dot(w, a), b)
        assert all(price + dot(y, t) <= 1.0e-8 for price, t in zip(p, distributions))
        if objective == "mass":
            assert min(p) >= -1 - 1.0e-8
            check(best, sum(abs(a - b) for a, b in zip(w, q)) / 2)
            check(best, dot(x, y) + dot(p, q))
        else:
            assert objective == "peak" and -dot(p, q) <= 1 + 1.0e-8
            check(best, max(a / b for a, b in zip(w, q)))
            check(best, dot(x, y))
    print(len(opt), "primal and dual objective pairs checked")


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


def exact_probability(tables):
    """Convolve integer weights for the number of C calls in the short group."""
    distribution = Counter({0: 1})
    expected = Fraction(0)
    denom, observed = 1, 0
    for a, b, c, d in tables:
        n, short, unedited = a + b + c + d, a + b, b + d
        if not n:
            continue
        observed += b
        expected += Fraction(short * unedited, n)
        denom *= math.comb(n, unedited)
        nxt = Counter()
        for i in range(max(0, unedited - c - d), min(short, unedited) + 1):
            count = math.comb(short, i) * math.comb(c + d, unedited - i)
            for j, mass in distribution.items():
                nxt[i + j] += count * mass
        distribution = nxt
    assert sum(distribution.values()) == denom
    tail = sum(
        mass
        for i, mass in distribution.items()
        if abs(i - expected) >= abs(observed - expected)
    )
    return Fraction(tail, denom)


def check_ends():
    source = {
        r["run"]: r for r in rows("data/pai/sources261.tsv") if r["tissue"] != "F"
    }
    samples = {r["sample"]: (r["tissue"], r["rep"]) for r in source.values()}
    assert len(source) == 18 and len(samples) == 15
    assert total(source.values(), "count") == 45685464
    records = rows("data/pai/observations.tsv")
    assert len(records) == len({(r["run"], r["idx"]) for r in records}) == 6649
    assert {r["run"] for r in records} == set(source)
    assert Counter(r["lo"] for r in records) == {"36828": 3577, "36827": 3072}
    by_sample = rows("data/pai/bySample272.tsv")
    aggregate = rows("data/pai/aggregate272.tsv")
    for site, truth in [
        ("149", [2324, 2352, 1864, 1971]),
        ("80", [1256, 1292, 1008, 1137]),
    ]:
        counts = Counter(
            (source[t["run"]]["sample"], t["lo"], t["base" + site]) for t in records
        )
        tables = {}
        signs = []
        for sample in samples:
            saved = single(by_sample, site=site, method="primary", sample=sample)
            z = [counts[sample, lo, call] for lo in ("36828", "36827") for call in "TC"]
            assert z == [int(saved[k]) for k in ("AT", "AC", "BT", "BC")]
            tables[sample] = z
            a, b, c, d = z
            if min(a + b, c + d) >= 10 and a * d != b * c:
                signs.append(a * d > b * c)
        a, b, c, d = map(sum, zip(*tables.values()))
        r = single(aggregate, site=site, method="primary")
        assert (
            [a, a + b, c, c + d] == [int(r[k]) for k in ("a", "nA", "c", "nB")] == truth
        )
        prob = exact_probability(tables.values())
        assert math.isclose(float(prob), float(r["p"]), rel_tol=1e-10)
        assert math.isclose(float(2 * prob), float(r["bonferroni"]), rel_tol=1e-10)
        assert r["passed"] == "1" and 2 * prob < Fraction(1, 20)
        assert int(r["samplesPlus"]) == sum(signs) and int(r["samplesUntied"]) == len(
            signs
        )
        n = len(signs)
        tail = min(sum(signs), n - sum(signs))
        p = min(1, sum(math.comb(n, i) for i in range(tail + 1)) * 2 / 2**n)
        assert math.isclose(float(r["sampleSignP"]), p)
        for layout in [("D", "S", "T", "Y", "I"), ("D", "ST", "Y", "I")]:
            unanimous = 0
            for group in layout:
                part = [v for u, v in tables.items() if samples[u][0] in group]
                a, b, c, d = map(sum, zip(*part))
                assert a * d > b * c
                enough = [
                    a * d > b * c for a, b, c, d in part if min(a + b, c + d) >= 10
                ]
                unanimous += int(len(enough) >= 2 and all(enough))
            assert unanimous >= 2

    ends = Counter((source[t["run"]]["sample"], t["lo"]) for t in records)
    fractions = {
        samples[u]: Fraction(ends[u, "36828"], ends[u, "36828"] + ends[u, "36827"])
        for u in samples
    }
    for r in rows("data/pai/rpsContrast275.tsv"):
        if "F" in r["contrast"]:
            continue
        reps = "123" if r["set"] == "full" else "23"
        vals = [fractions[g, k] for g in r["contrast"] for k in reps]
        n = len(reps)
        d = (2 * sum(vals[:n]) - sum(vals)) / n
        null = [(2 * sum(pair) - sum(vals)) / n for pair in combinations(vals, n)]
        assert math.isclose(float(d), float(r["diff"]))
        assert len(null) == int(r["permutations"])
        assert math.isclose(
            sum(abs(i) >= abs(d) for i in null) / len(null), float(r["p"])
        )

    maize = rows("data/independent/testsummary241.tsv")
    test = [r for r in maize if r["species"] == "ZM" and r["group"] == "B"]
    controls = [r for r in maize if r not in test]
    assert total(test, "full") == 664
    assert total(test, "pairs") == total(test, "shiftedRestored") == 662
    assert total(controls, "pairs") == 7388 and total(controls, "shiftedRestored") == 0
    poplar = rows("data/independent/ptOverlap234.tsv")
    assert len(poplar) == 8 and all(
        x["nFirst"] == x["nSecond"] == x["sameSeq"] for x in poplar
    )
    bulk = [
        r
        for r in rows("data/strand/bulk207.tsv")
        if r["subset"] == "all" and r["orientation"] == "-"
    ]
    bulk.sort(key=lambda t: t["run"])
    assert [(total(v, "edited"), total(v, "total")) for v in (bulk[:2], bulk[2:])] == [
        (407, 494),
        (387, 606),
    ]
    print(
        "Plant RNA checks passed for the new observations, stage comparisons and controls"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        h, name = line.split("  ", 1)
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == h, name
    check_docs()
    check_front_pages()
    runpy.run_path(str(HERE / "analysis/splicing.py"), run_name="__main__")
    runpy.run_path(str(HERE / "analysis/closeout.py"), run_name="__main__")
    check_joint()
    check_optima()
    check_mouse()
    check_plant()
    check_rna()
    check_controls()
    check_ends()
    print(
        "PASS. Aggregate checks only. No independent biological confirmation is implied."
    )
