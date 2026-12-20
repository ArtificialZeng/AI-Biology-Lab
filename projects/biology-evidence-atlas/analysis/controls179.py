"""Recheck the fixed 23 published Rfam controls. Accept only the archived reference hashes."""

import re, sys, hashlib, gzip, csv, subprocess, os
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

classes = {
    "RNaseP": [373],
    "SRP": [1857],
    "CD": [95],
    "HACA": [58, 60, 64, 2794, 2795, 2796, *range(2801, 2809)],
    "Fluoride": [1734],
    "tRNA": [5],
    "Leader": [3135, 3137, 3143, 3144],
}
catalog = {f"RF{i:05d}": cat for cat, ids in classes.items() for i in ids}


def digest(x):
    return hashlib.sha256(x).hexdigest()


def tag(s, k):
    return re.search("^#=GF " + k + r" +(.+)", s, re.M)[1].strip()


def save(p, keys, rows):
    with p.open("w", encoding="utf8", newline="") as f:
        z = csv.writer(f, delimiter="\t", lineterminator="\n")
        z.writerow(keys.split())
        z.writerows(rows)


def run(cmd, d, fn):
    with (d / fn).open("w") as out, (d / (fn + ".err")).open("w") as err:
        subprocess.run(
            cmd,
            cwd=d,
            stdout=out,
            stderr=err,
            check=True,
            timeout=900,
            env={**os.environ, "OMP_NUM_THREADS": "1"},
        )


def score(item):
    k, s = item
    d = work / k
    d.mkdir(exist_ok=True)
    seq = defaultdict(str)
    for l in s.splitlines():
        if l and not l.startswith("#") and len(l.split()) == 2:
            a, b = l.split()
            seq[a] += b
    vals = set(
        x.upper().replace("-", "").replace(".", "").replace("U", "T")
        for x in seq.values()
    )
    chosen = sorted(vals, key=lambda v: digest(v.encode()))[:80]
    ids = {f"q{j:03d}": v for j, v in enumerate(chosen)}
    (d / "seed.fa").write_text(
        "".join(">" + a + "\n" + v + "\n" for a, v in ids.items())
    )
    run(
        [
            "cmsearch",
            "--cpu",
            "1",
            "--cut_ga",
            "--noali",
            "--tblout",
            "hits.tsv",
            "own.cm",
            "seed.fa",
        ],
        d,
        "search.log",
    )
    hits = {
        r.split()[0]
        for r in (d / "hits.tsv").read_text().splitlines()
        if r.strip() and not r.startswith("#")
    }
    assert hits <= ids.keys()
    run(
        [
            "mafft",
            "--quiet",
            "--thread",
            "1",
            "--nuc",
            "--retree",
            "2",
            "--maxiterate",
            "0",
            "seed.fa",
        ],
        d,
        "aligned.fa",
    )
    aln = {
        r.splitlines()[0]: "".join(r.splitlines()[1:]).upper()
        for r in (d / "aligned.fa").read_text().split(">")
        if r.strip()
    }
    assert {q: x.replace("-", "").replace("U", "T") for q, x in aln.items()} == ids
    (d / "in.sto").write_text(
        "# STOCKHOLM 1.0\n#=GF ID "
        + k
        + "\n"
        + "".join(a + "  " + v + "\n" for a, v in aln.items())
        + "//\n"
    )
    run(["R-scape", "--nofigures", "--rna", "--seed", "112", "in.sto"], d, "scape.log")
    log = (d / "scape.log").read_text()
    assert "One-set statistical test" in log
    pairs = []
    for l in (d / (k + ".cov")).read_text().splitlines():
        if not l.strip() or l.startswith(("#", "no significant")):
            continue
        b = l.split()
        pairs.append([k, int(b[1]), int(b[2]), float(b[4])])
    assert len(pairs) == int(re.search("Number of covarying pairs = (\\d+)", log)[1])
    info = re.search(r"nseq (\d+) .*?alen (\d+) .*?avgid ([0-9.]+)", log)
    counts = [sum(v[-1] * j <= 0.05 for v in pairs) for j in (1, 23, 10000)]
    line = [
        k,
        tag(s, "ID"),
        catalog[k],
        len(seq),
        len(vals),
        len(ids),
        len(hits),
        *info.groups(),
        *counts,
    ]
    print(k, counts, len(hits), len(ids), flush=True)
    return (
        line,
        pairs,
        [
            [k, name, digest(v.encode()), len(v), int(name in hits)]
            for name, v in ids.items()
        ],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not use -O")
    if len(sys.argv) != 4:
        raise SystemExit("controls179.py Rfam.seed.gz Rfam.cm OUTPUT_DIR")
    seed, cm, work = [Path(x) for x in sys.argv[1:]]
    work.mkdir(parents=True, exist_ok=True)
    print(datetime.now(timezone.utc).isoformat())
    assert (
        digest(seed.read_bytes())
        == "64811e9f259bac9c0b66bda33d1fc9aea18581541ac447c9830ff267ab89ebb9"
    )
    assert (
        digest(cm.read_bytes())
        == "22c72f3477e6b6629e07c38e6c0423ab998e6ca1873ff8a94c6f052c78d00e2a"
    )
    total = {}
    for s in gzip.open(seed, "rt", errors="replace").read().split("//\n"):
        if "#=GF AC" in s and tag(s, "AC") in catalog:
            total[tag(s, "AC")] = s
    assert len(total) == len(catalog) == 23
    got = set()
    with cm.open("rb") as f:
        buf = []
        for line in f:
            buf.append(line)
            if line.strip() != b"//" or not any(x.startswith(b"HMMER3") for x in buf):
                continue
            acc = re.search(rb"^ACC\s+(RF\d+)", b"".join(buf[:8]), re.M)
            if acc and acc[1].decode() in catalog:
                k = acc[1].decode()
                d = work / k
                d.mkdir(exist_ok=True)
                (d / "own.cm").write_bytes(b"".join(buf))
                got.add(k)
            buf = []
    assert got == catalog.keys(), got
    with ThreadPoolExecutor(6) as pool:
        res = list(pool.map(score, sorted(total.items())))
    save(
        work / "controls.tsv",
        "rfam name class seedRows distinct sample selfHits used width avgid rawPairs pairs23 pairs10000",
        [x[0] for x in res],
    )
    save(work / "pairs.tsv", "rfam left right E", [y for x in res for y in x[1]])
    save(
        work / "seeds.tsv",
        "rfam sample_id sha256 length selfHit",
        [y for x in res for y in x[2]],
    )
    print(datetime.now(timezone.utc).isoformat())
