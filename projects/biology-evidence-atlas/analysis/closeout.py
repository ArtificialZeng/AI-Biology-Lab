"""Check the public closeout tables. No raw data, network, or model fitting."""

import csv
from collections import Counter
from fractions import Fraction
from math import comb, isclose
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1] / "data" / "archaea"


def read(name):
    with (ROOT / (name + ".tsv")).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def one(rows, key, value):
    (row,) = [x for x in rows if x[key] == value]
    return row


def counts(rows, *fields):
    return tuple(sum(int(r[k]) for r in rows) for k in fields)


def controls():
    old = read("controls")
    assert len({r["record"] for r in old}) == len(old) == 38
    assert Counter(r["target"] for r in old) == {"RF00373": 26, "RF01857": 12}
    for k in ["RF00373", "RF01857"]:
        assert counts(
            [r for r in old if r["target"] == k], "source_label", "target_overlap"
        ) == (2, 0)
    known = read("reference-checks")
    assert counts(known, "records", "bytes_match", "full_span", "public_match") == (
        953,
        953,
        953,
        18,
    )
    out = read("readout")
    assert len(out) == 13
    for k, t in [
        ("RF00373", (24, 26)),
        ("RF01857", (24, 29)),
        ("RF00059", (0, 34)),
        ("RF00005", (17, 21)),
        ("RF00001", (24, 30)),
    ]:
        row = one(out, "archived_reference", k + "_all")
        assert row["n"] == one(known, "reference", k)["records"]
        assert counts([row], "observed_count", "paired_positions") == t


def alignment():
    versions = read("history")
    pairs = read("historical-pairs")
    files = read("releases")
    assert {r["release"] for r in versions} == {"12.3", "14.0", "35_reference"}
    assert len({r["rows_sha256"] for r in versions}) == 1
    assert len(files) == 2 and len(pairs) == 72
    contacts = read("contacts")
    assert len(contacts) == 96

    def key(r):
        return r["aln_col_1"], r["aln_col_2"]

    mismatches = set()
    for v in versions:
        group = [r for r in pairs if r["release"] == v["release"]]
        assert len({key(r) for r in group}) == len(group) == 24
        assert counts(group, "mja_pair", "other_pair", "different_mapping") == (
            16,
            24,
            8,
        )
        changed = {key(r) for r in group if r["different_mapping"] == "1"}
        assert not mismatches or mismatches == changed
        mismatches = changed
        assert all(
            r["confirmed_both_versions"] == "1" for r in group if key(r) in changed
        )
        if v["release"] != "35_reference":
            assert one(files, "release", v["release"])["sha256"] == v["source_sha256"]
            assert counts(
                [v],
                "n_rows",
                "matches",
                "pairs",
                "pairs_only_in_release",
                "pairs_only_in_35",
            ) == (70, 70, 87, 5, 0)
    for pdb, expected in [("6K0A", (12.52, 3.02)), ("6K0B", (11.41, 2.77))]:
        rows = [r for r in contacts if r["pdb"] == pdb and r["chain"] == "X"]
        assert len(rows) == 24
        assert (
            sum(r["direct_NO"] == "NA" and r["curated_NO"] == "NA" for r in rows) == 3
        )
        obs = [r for r in rows if r["same"] == "0"]
        assert {(r["col1"], r["col2"]) for r in obs} == mismatches
        assert all(float(r["direct_NO"]) > float(r["curated_NO"]) for r in obs)
        assert (
            tuple(
                round(median(float(r[k]) for r in obs), 2)
                for k in ["direct_NO", "curated_NO"]
            )
            == expected
        )
    for pdb, n in [("8HKV", 19), ("8HKU", 21)]:
        rows = [
            r for r in read("five-s") if r["pdb"] == pdb and r["status"] == "measured"
        ]
        assert (
            len(rows) == 23
            and sum(abs(float(r["c1_distance_A"]) - 10.5) < 2 for r in rows) == n
        )


def overlaps():
    rows = read("attribution")
    assert len(rows) == 8 and len({r["reference"] for r in rows}) == 6
    assert counts(rows, "primary_inside") == (29,)
    assert all(r["reported"] == r["inside"] for r in rows)
    tables = read("overlap")
    assert len(tables) == 4
    for r in tables:
        a, n, b, m = counts(
            [r], "selected_hits", "selected_n", "others_hits", "others_n"
        )
        # Exact fixed-margin probability, two tails ordered by probability.
        hits = a + b
        mass = [comb(n, i) * comb(m, hits - i) for i in range(hits + 1)]
        p = Fraction(sum(x for x in mass if x <= mass[a]), comb(n + m, hits))
        assert isclose(float(p), float(r["p_two_sided"]), abs_tol=1e-12)
        if r["scope"] == "all_matched":
            assert (a, n, b, m) == {
                "declared_30": (3, 9, 0, 24),
                "single_parser_change": (2, 8, 1, 25),
            }[r["version"]]


def labels():
    scopes = read("cohorts")
    observed = one(scopes, "set", "registered_minus_missing")
    assert int(one(scopes, "set", "registered")["n"]) - int(observed["n"]) == 17
    assert counts(
        [observed], "n", "species", "genera", "families", "shared_families"
    ) == (916, 916, 569, 239, 239)
    rows = read("holdout")
    assert len(rows) == len({(r["group"], r["label"]) for r in rows}) == 8
    fields = ["missing", "zero", "one", "at_least_two"]
    for r in rows:
        assert sum(counts([r], *fields)) == int(r["total"])
        assert r["flagged"] == r["at_least_two"]
    assert counts(rows, "total", "flagged") == (50, 41)
    combined = [r for r in rows if r["label"] == "M2_REPLICATED"]
    assert counts(combined, "total", *fields) == (34, 3, 1, 1, 29)
    assert counts([r for r in combined if r["group"] == "study"], "total", *fields) == (
        26,
        3,
        0,
        0,
        23,
    )
    assert counts([r for r in rows if r["group"] == "control"], "total") == (10,)
    cases = read("simulated-labels")
    assert len(cases) == 6
    zero = [r for r in cases if r["mixed_count"] == "0"]
    assert len({r["mixed_status"] for r in zero}) == 3
    assert {r["wording"] for r in zero} == {"M2_COVARIATION_LOST"}
    acc = read("accounting")
    for pop, n in [("all_187", 187), ("frozen_50", 50), ("reviewed_20", 20)]:
        assert counts([r for r in acc if r["population"] == pop], "n") == (n,)
    assert int(one(acc, "disposition", "candidate_models")["n"]) == 5


def endpoints():
    intervals = read("known-rna")
    coverage = one(intervals, "record", "observed_coverage")
    deletion = one(intervals, "record", "published_deletion")
    assert tuple(int(coverage[k]) - int(deletion[k]) for k in ["start", "end"]) == (
        -13,
        12,
    )
    x = read("paired-libraries")
    plus = one(x, "library", "TEX_plus")
    minus = one(x, "library", "TEX_minus")
    assert plus["modal_end"] == minus["modal_end"] == coverage["start"]
    assert round(float(plus["rpm"]) / float(minus["rpm"]), 2) == 2.08


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    controls()
    alignment()
    overlaps()
    labels()
    endpoints()
    print(
        "Archaeal review: 16 tables, including 38 control records, 50 model labels and two endpoint definitions checked."
    )
