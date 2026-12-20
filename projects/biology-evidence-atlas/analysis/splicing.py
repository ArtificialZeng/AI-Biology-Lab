"""Checks for the five splicing studies from published aggregate counts."""

import csv
import math
from fractions import Fraction as Q
from collections import defaultdict
from itertools import permutations
from functools import total_ordering
from math import prod, comb
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data" / "splicing"


def rows(name):
    with (DATA / (name + ".tsv")).open(encoding="utf-8", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def fields(s):
    return dict(v.split("=") for v in s.split(";"))


@total_ordering
class Quad:
    """Exact element a+b*sqrt(30)."""

    def __init__(self, a=0, b=0):
        self.a, self.b = (a.a, a.b) if isinstance(a, Quad) else (Q(a), Q(b))

    def __add__(self, y):
        z = Quad(y)
        return Quad(self.a + z.a, self.b + z.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, y):
        return self + -Quad(y)

    def __rsub__(self, y):
        return Quad(y) - self

    def __mul__(self, y):
        z = Quad(y)
        return Quad(self.a * z.a + 30 * self.b * z.b, self.a * z.b + self.b * z.a)

    __rmul__ = __mul__

    def __truediv__(self, y):
        z = Quad(y)
        d = z.a * z.a - 30 * z.b * z.b
        return self * Quad(z.a / d, -z.b / d)

    def __rtruediv__(self, y):
        return Quad(y) / self

    def __eq__(self, y):
        z = Quad(y)
        return (self.a, self.b) == (z.a, z.b)

    def __lt__(self, y):
        z = self - Quad(y)
        a, b = z.a, z.b
        if a * b >= 0:
            return a < 0 or b < 0
        return a * a > 30 * b * b if a < 0 else a * a < 30 * b * b

    def __float__(self):
        return float(self.a) + float(self.b) * 30**0.5


def measure(P):
    nodes = defaultdict(int)
    edges = defaultdict(int)
    for name, x in P.items():
        u = ""
        for i in name.split(">"):
            nodes[u] += x
            edges[u, i] += x
            u = "".join(sorted(u + i))
    assert sum(P.values()) == 1 and min(P.values()) >= 0
    return nodes, edges


def markov(P):
    nodes, e = measure(P)
    z = {}
    for name in P:
        u = ""
        x = 1
        for i in name.split(">"):
            x = x * e[u, i] / nodes[u] if nodes[u] else 0
            u = "".join(sorted(u + i))
        z[name] = x
    assert measure(z) == (nodes, e)
    return z


def compare(P, t, expected):
    q = measure(P)[0]
    assert q == expected
    leader = t["top"]
    gap = P[leader] - max(x for k, x in P.items() if k != leader)
    assert gap > 0
    return gap


def limits(Y, R):
    return max(
        max(l) / min(l)
        for i in [1, 2, 3]
        for l in [[Y[h] / R[h] for h in Y if len(h) == i]]
    )


def central():
    data = [r for r in rows("gapdh")]
    assert [r["sample"] for r in data] == ["A", "B"]

    def key(c):
        return "".join(str(j + 3) for j, v in enumerate(c) if v == "1")

    W = list(rows("weights"))
    R = {"": Q(1), **{key(t["code"]): Q(t["common"]) for t in W}}
    Y = []
    for t in data:
        assert t["transcript"] == "NM_001256799.2" and t["introns"] == "3_4_5_6"
        count = {key(k): int(v) for k, v in fields(t["counts"]).items()}
        y = {
            h: Q(count[h], sum(x for u, x in count.items() if len(u) == len(h)))
            for h in R
        }
        for w in W:
            h = key(w["code"])
            assert y[h] == Q(w[t["sample"]]) == Q(w["weight" + t["sample"]]) * R[h]
        Y.append(y)
    assert limits(*Y) == Q(27, 10)
    K = Quad(0, Q(3, 10))
    assert K * K == Q(27, 10)
    R0 = {k: Quad(v) for k, v in R.items()}
    C = R0["3"] + R0["4"]
    R0["3"] = C * Quad(0, 1) / (10 + Quad(0, 1))
    R0["4"] = C - R0["3"]
    delta = R0["3"] - R["3"]
    assert -Q(1, 10**6) < delta < 0
    for y in Y:
        assert limits(y, R) <= Q(33, 20)
        assert limits(y, R0) == K
        for j in [1, 2, 3]:
            assert sum(R0[h] for h in R0 if len(h) == j) == 1
    print("GAPDH  K* = sqrt(27/10) = %.10f  exact arithmetic OK" % float(K))
    seen = defaultdict(set)
    E = {}
    out = []
    for t in rows("initial"):
        P = {k: Q(v) for k, v in fields(t["masses"]).items()}
        assert (
            set(P) == {">".join(p) for p in permutations("3456")}
            and min(P.values()) > 0
        )
        m = t["model"]
        assert compare(P, t, R) == Q(t["margin"]) and P[t["top"]] == Q(t["top_mass"])
        assert Q(t["minimum"]) == min(P.values())
        if m == "markov":
            assert markov(P) == P
        else:
            assert E.setdefault("start", measure(P)[1]) == measure(P)[1]
        P = {k: Quad(v) for k, v in P.items()}
        P["3>4>5>6"] += delta
        P["4>3>5>6"] -= delta
        if m == "markov":
            P = markov(P)
            assert markov(P) == P
        else:
            assert E.setdefault("end", measure(P)[1]) == measure(P)[1]
        gap = compare(P, t, R0)
        assert gap > Q(88, 1000) and min(P.values()) > 0
        seen[m].add(t["top"])
        print(" ", m, t["top"], "top=%.8f gap=%.8f" % (float(P[t["top"]]), float(gap)))
        for k, v in P.items():
            out.append((m, t["top"], k, str(v.a), str(v.b), float(v)))
    assert set(seen) == {"markov", "same_edges"} and all(
        s == {"4>5>6>3", "4>5>3>6"} for s in seen.values()
    )

    actual = rows("paths")
    assert len(actual) == len(out) == 96
    for r, v in zip(actual, out):
        assert tuple(r[k] for k in ("model", "winner", "path", "a", "b")) == v[:5]
        assert abs(float(r["a+b*sqrt(30)"]) - v[5]) < 1e-12


def stratified(x, right=True):
    # Conditional distribution of 11 from independently fixed site-positive margins.
    a0 = b0 = 0.0
    obs = 0
    distribution = [1]
    info = 0
    for a, b, c, d in x:
        if not (a * d or b * c):
            continue
        n = a + b + c + d
        u = c + d
        v = b + d
        lo = max(0, u + v - n)
        hi = min(u, v)
        a0 += a * d / n
        b0 += b * c / n
        obs += d - lo
        info += 1
        q = [math.comb(u, j) * math.comb(n - u, v - j) for j in range(lo, hi + 1)]
        assert sum(q) == math.comb(n, v)
        y = [0] * (len(distribution) + len(q) - 1)
        for i, p in enumerate(distribution):
            for j, w in enumerate(q):
                y[i + j] += p * w
        distribution = y
    den = sum(distribution)
    tail = sum(distribution[obs:]) if right else sum(distribution[: obs + 1])
    return (
        Q(tail, den),
        Q(distribution[-1 if right else 0], den),
        a0 / b0 if b0 else None,
        info,
        a0 - b0,
    )


def four_sites():
    wins = rows("windows")
    assert len(wins) == 21 and len({r["gene"] for r in wins}) == 15
    strict = [r["gene"] for r in wins if r["fullOutsideRepeat"] == "1"]
    assert len(strict) == 5 and set(strict) == {"MAT2A", "EIF4A2", "RPL10"}
    samples = [t for t in rows("rpl10") if t["condition"] == "all"]
    assert len(samples) == len({r["sample"] for r in samples}) == 16
    for key, sign, total in [("any", 1, 24808), ("xor", -1, 10818)]:
        count = 0
        for r in samples:
            a, b, c, d = [int(r[key + x]) for x in ("00", "01", "10", "11")]
            assert sign * (a * d - b * c) > 0
            count += a + b + c + d
        assert count == total
    primary = [
        t
        for t in rows("panel")
        if t["project"] in {"ENCODE", "CD4", "POINT", "Nuclear"}
    ]
    assert len(primary) == len({(r["project"], r["endpoint"]) for r in primary}) == 8
    assert all(r["pass"] == "0" and float(r["p"]) * 8 > 0.05 for r in primary)
    print(
        "Four-site windows 21 to 5. RPL10 direction reversed in 16 tables, 0/8 external tests passed."
    )


def complementary():
    data = rows("products")
    primary = {}
    for ref in rows("sensitivity"):
        keep = [r for r in data if all(ref[k] == r[k] for k in ("filter", "test"))]
        values = [tuple(int(r[k]) for k in "abcd") for r in keep]
        assert sum(map(sum, values)) == int(ref["observations"])
        assert len({r["gene"] for r in keep}) == int(ref["genes"])
        p = stratified(values)[0]
        assert p == Q(int(ref["num"]), int(ref["den"]))
        drop = max(
            stratified(values[:i] + values[i + 1 :])[0] for i in range(len(values))
        )
        assert math.isclose(float(drop), float(ref["max_omit_p"]))
        if ref["filter"] == "strict":
            assert 2 * drop > 0.05
        if ref["filter"] == "all":
            primary[ref["test"]] = {r["gene"] for r in keep}
            assert round(2 * float(p), 4) == {"LI": 0.0058, "LN": 0.0045}[ref["test"]]
    assert len(primary["LI"] & primary["LN"]) == 8
    print(
        "K562 products, exact conditional tails and all single-gene omissions checked."
    )


def close(x, y):
    assert math.isclose(float(x), float(y), rel_tol=1e-10, abs_tol=1e-300), (x, y)


def binom(a, b):
    n = a + b
    if a > b:
        return 1 - binom(b - 1, a + 1) if b else Q(1)
    return Q(sum(comb(n, k) for k in range(a + 1)), 2**n)


def tail(v):
    z = [
        binom(a, b) if k % 2 == 0 else binom(b, a)
        for k, (a, b) in enumerate(zip(v[::2], v[1::2]))
    ]
    return max(z)


def unpack(counts):
    q = len(counts)
    assert q == 8 or q == 16
    if q == 8:
        return [counts[i] for i in (2, 1, 6, 5)]
    return [
        sum(counts[j] for j in p)
        for p in [
            (4, 5),
            (2, 3),
            (12, 13),
            (10, 11),
            (2, 10),
            (4, 12),
            (3, 11),
            (5, 13),
        ]
    ]


def external():
    summary = rows("followup")
    assert len(rows("candidates")) == 18
    for mode, expected in [("any", 12), ("full", 7)]:
        assert (
            sum(
                float(r["partial"]) <= 0.05
                for r in summary
                if r["width"] == "3" and r["selection"] == mode
            )
            == expected
        )

    def key(r):
        return tuple(r[k] for k in ("width", "gene", "run", "tol", "mq"))

    reference = {key(r): r for r in rows("external")}
    states = rows("states")
    assert len(reference) == len(states) == len(set(map(key, states))) == 1140
    primary = 0
    passed = []
    for r in states:
        k = key(r)
        rec = reference[k]
        v = [int(r["x" + str(i)]) for i in range(2 ** int(k[0]))]
        assert sum(v) == int(rec["observed"])
        p = tail(unpack(v))
        assert p == Q(rec["fraction"])
        close(p, rec["p"])
        close(min(1, 285 * p), rec["adjusted"])
        if k[-2:] == ("6", "20"):
            primary += 1
            if 285 * p < 0.05:
                passed.append((k[1], k[2], p))
                assert unpack(v) == [0, 18, 33, 5] and sum(v) == 2196
    assert primary == 285 and passed == [("RPS21", "SRR19443442", Q(1, 262144))]
    for r in rows("h358"):
        v = [int(r[k]) for k in ("010", "001", "110", "101")]
        assert (285 * tail(v) < 0.05) == (r["mode"] != "endpoints")
    print("RPS21 external results", passed, "over", primary, "primary tests")


def bound():
    X = [8, 18, 0, 0, 11, 5, 33, 2121, 2, 8]

    def test(z, x, y):
        a = [x, y, *z[2:8]]
        return (
            0 <= x <= z[0]
            and 0 <= y <= z[1]
            and (z[0] - x) * z[9] >= (z[1] - y) * z[8]
            and all(
                a[u & v] * a[u | v] >= a[u] * a[v] for u in range(8) for v in range(8)
            )
        )

    for x, y in [(0, 0), (Q(7, 2), 0), (Q(154, 39), Q(70, 39))]:
        assert test(X, x, y)
    # y <= 5x/11 and 4x-y <= 14 imply 39y <= 70. Attained at last vertex.
    assert (18 - Q(70, 39)) / 18 == Q(316, 351)
    report = rows("range")
    assert [int(r["observed"]) for r in report] == X
    alt = [int(r["possible"]) for r in report]
    assert alt == [12, 14, 0, 0, 7, 9, 33, 2121, 2, 8] and sum(alt) == sum(X)
    assert test(alt, 0, 0) and test(alt, 12, 14)
    # Exact inversion of two binomial tails at the proposed point of the simultaneous box.
    for v, w in zip(X, alt):
        n = sum(X)
        d = n**n
        t = lambda j: comb(n, j) * w**j * (n - w) ** (n - j)
        lower = (
            sum(t(j) for j in range(v + 1))
            if v < 1000
            else d - sum(t(j) for j in range(v + 1, n + 1))
        )
        upper = d - lower + t(v)
        assert min(lower, upper) * 400 >= d
    print("sharp plug-in bounds", Q(316, 351), "to 1; simultaneous box 0 to 1")


def clocks():
    import math

    Z = [8, 18, 0, 0, 11, 5, 33, 2121, 2, 8]
    for model in ("1", "2"):
        data = [r for r in rows("models") if r["model"] == model]
        assert len(data) == 10
        h = float(data[0]["unsplicedSkip"])
        k = float(data[0]["kSkip"])
        q = float(data[0]["kCskip"])
        expected = [0.0] * 10
        times = [(0, 8 - h), (2, 64), (120, 2106)]
        for t, n in times:
            sa, sb, sc = [
                math.exp(-r * max(0, t - a))
                for r, a in [(25, 0), (math.log(4) / 1.5, 0.5), (math.log(16 / 11), 1)]
            ]
            for j in range(8):
                expected[j] += n * prod(
                    (1 - s) if bit == "1" else s
                    for bit, s in zip(format(j, "03b"), (sa, sb, sc))
                )
        st = (
            [(1 + math.log(5) / q, 32.5)]
            if model == "1"
            else [(t, n * (28 + h) / (2178 - h)) for t, n in times]
        )
        for t, n in st:
            v = math.exp(-k * max(0, t - 0.5))
            w = math.exp(-q * max(0, t - 1))
            for j, p in zip(
                (0, 1, 8, 9), (v * w, v * (1 - w), (1 - v) * w, (1 - v) * (1 - w))
            ):
                expected[j] += n * p
        assert [int(r["observed"]) for r in data] == Z
        for r, z in zip(data, expected):
            assert abs(float(r["fitted"]) - z) < 1e-8
            assert abs(float(r["inclusion"]) + float(r["skipping"]) - z) < 1e-8
        delta = max(abs(v - w) for v, w in zip(expected, Z))
        assert delta < 1e-8
        print("clock construction", model, delta)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    central()
    four_sites()
    complementary()
    external()
    bound()
    clocks()
