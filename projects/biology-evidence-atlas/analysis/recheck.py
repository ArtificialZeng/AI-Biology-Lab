"""Retest only the 28 archived control misses after controls179.py."""

from pathlib import Path
import csv, sys, hashlib, subprocess


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def hits(p, i):
    return {
        s.split()[i]
        for s in p.read_text().splitlines()
        if s.strip() and not s.startswith("#")
    }


def run(cmd, p):
    with p.open("w") as f:
        subprocess.run(cmd, stdout=f, check=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    if len(sys.argv) != 3:
        raise SystemExit("recheck.py Rfam.cm OUTPUT_DIR")
    cm, d = map(Path, sys.argv[1:])
    assert (
        digest(cm) == "22c72f3477e6b6629e07c38e6c0423ab998e6ca1873ff8a94c6f052c78d00e2a"
    )
    seed = d / "seeds.tsv"
    # Account for the native CSV line terminator on different platforms.
    assert (
        hashlib.sha256(seed.read_text().encode()).hexdigest()
        == "31261a3dcbd9fe9a588a145d8d7082e2de7f4b62f4a12d3d7aab1d482f0ab6be"
    )
    with seed.open() as f:
        v = [r for r in csv.DictReader(f, delimiter="\t") if r["selfHit"] == "0"]
    assert len(v) == 28
    with (d / "miss.fa").open("w") as fp:
        for t in v:
            family = t["rfam"]
            name = t["sample_id"]
            rec = (d / family / "seed.fa").read_text().split(">")[1:]
            seq = next(x.splitlines()[1] for x in rec if x.splitlines()[0] == name)
            assert hashlib.sha256(seq.encode()).hexdigest() == t["sha256"]
            fp.write(">" + family + "_" + name + "\n" + seq + "\n")
    anyhits = []
    for i, extra in enumerate((["--rfam"], [])):
        path = d / f"scan{i}.tbl"
        run(
            [
                "cmscan",
                *extra,
                "--cut_ga",
                "--noali",
                "--cpu",
                "5",
                "--tblout",
                str(path),
                str(cm),
                str(d / "miss.fa"),
            ],
            d / f"scan{i}.log",
        )
        anyhits.append(hits(path, 2))
    own = {}
    for family in sorted({t["rfam"] for t in v}):
        a = d / family
        run(
            [
                "cmsearch",
                "--max",
                "--cpu",
                "2",
                "--cut_ga",
                "--noali",
                "--tblout",
                str(a / "max.tsv"),
                str(a / "own.cm"),
                str(a / "seed.fa"),
            ],
            a / "max.log",
        )
        own[family] = hits(a / "max.tsv", 0)
    with (d / "followup181.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("rfam sample_id rfamModeAny defaultAny exhaustiveOwn".split())
        for t in v:
            family = t["rfam"]
            name = t["sample_id"]
            writer.writerow(
                [
                    family,
                    name,
                    *[int(family + "_" + name in matches) for matches in anyhits],
                    int(name in own[family]),
                ]
            )
