"""Exact lower bounds on communication for both 42-wire RCS exchange boards.

This file uses only the standard library and QArena's local verifier.
The proof derives from the mandatory ordering of fSim gates on each wire.
"""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent.parent / "qarena-simlayout"
sys.path.insert(0, str(BUNDLE / "verifiers"))
import simlayout as official

N = 42
ALL = (1 << N) - 1
SHA256 = "3f24ce351b867e5c9c33defe2ce3c669b34ce70ac4d6e8708f678f85e96b6da7"
TARGETS = {"J": Fraction(3259791969, 390625000), "F": Fraction(3289893879, 390625000)}


def instance(profile):
    obj = json.loads(
        (BUNDLE / "instances" / "simlayout" / f"sl-rcs42-{profile}.json").read_bytes()
    )
    assert obj["circuit_sha256"] == SHA256 == official.circuit_sha256(obj)
    d = {"J": 2, "F": 3}[profile]
    fields = ("record", "profile", "n", "precision", "net_bits", "node_bits", "local_bits")
    assert tuple(obj[k] for k in fields) == ("exchange", profile, N, "c64", 7, d, N - 7 - d)
    return obj


def forbidden_chain_complement(obj):
    edges = []
    for name, qs, targets, _ in obj["gates"]:
        if name != "fsim":
            continue
        assert qs == targets and len(set(qs)) == 2
        assert all(official.qubit_type(name, qs, q) == "G" for q in qs)
        edges.append(sum(1 << q for q in qs))
    assert len(edges) == 355
    rows = []
    for a in range(N):
        row = []
        for b in range(N):
            # s reaches all wires linked to a so far. t records links from
            # a that also include an interaction on b, possibly at the start.
            s = 1 << a
            t = 0
            for edge in edges:
                if edge & s:
                    s |= edge
                if edge & t or (edge & s and edge & (1 << b)):
                    t |= edge
            assert s == ALL and t & ~s == 0
            row.append(ALL ^ t)
        rows.append(row)
    # Every ordered pair of wires is joined by such an interaction chain.
    assert all(rows[a][a] == 0 for a in range(N))
    return rows


def transpose(rows, pos):
    # out[x][y] contains z iff there is no chain through (a,b,c).
    if pos == 0:
        return rows
    if pos == 1:
        return [[rows[y][x] for y in range(N)] for x in range(N)]
    assert pos == 2
    return [
        [sum(1 << z for z in range(N) if rows[y][z] & (1 << x)) for y in range(N)]
        for x in range(N)
    ]


def has_square(rows, k):
    """Do k row masks share at least k columns?"""
    candidates = [v for v in rows if v.bit_count() >= k]

    def visit(i, n, common):
        if n == k:
            return True
        for j in range(i, len(candidates) - (k - n) + 1):
            shared = common & candidates[j]
            if shared.bit_count() >= k and visit(j + 1, n + 1, shared):
                return True
        return False

    return visit(0, 0, ALL)


def possible_shared(table, k):
    # A shared set T is possible only if every triple in T times
    # two unknown k-sets avoids all forbidden chains.
    singletons = [x for x, row in enumerate(table) if has_square(row, k)]
    others = []
    for n in (2, 3):
        hits = []
        for S in combinations(singletons, n):
            row = [ALL] * N
            for x in S:
                for y in range(N):
                    row[y] &= table[x][y]
            if has_square(row, k):
                hits.append(S)
        others.append(hits)
    pairs, triples = others
    assert not triples
    return singletons, pairs


def verify_graph(obj):
    missing = forbidden_chain_complement(obj)
    expected = {
        (7, 0): [6, 13, 34, 41],
        (7, 1): [0, 1, 6, 35, 36, 41],
        (9, 1): [0, 1, 6, 35, 36, 41],
    }
    for k in (7, 9):
        for pos in range(3):
            singles, pairs = possible_shared(transpose(missing, pos), k)
            print("blocked size", k, "index", pos, "singletons", singles, "pairs", pairs)
            assert singles == expected.get((k, pos), [])
            assert pairs == (
                [(6, 13), (34, 41)]
                if pos == 0 and k == 7
                else [(0, 1), (35, 36)] if pos == 1 else []
            )


def verify_fees(obj):
    profile = obj["profile"]
    target = TARGETS[profile]
    d = obj["node_bits"]
    machine = official.Machine(official.profiles()[profile], N, obj["local_bits"], "c64")
    costs = {}
    for h in range(8):
        for mask in range(1 << d):
            affected = tuple(i for i in range(d) if mask >> i & 1)
            if h + len(affected):
                costs[h, mask] = machine.exchange(h + len(affected), h, affected)
    device = min(v for (h, _), v in costs.items() if not h)
    network = min(v for (h, _), v in costs.items() if h)
    assert device > 0 and network > 0 and 6 * network > target
    # Each position must change twice. For 4 and 5 network exchanges,
    # relax away the order and require only per-position counts for
    # device bits and total count for network bits.
    states = {(0, (0,) * d): Fraction(0)}
    for p in range(1, 6):
        nd = {}
        for (n, touches), base in states.items():
            for (h, mask), fee in costs.items():
                if not h:
                    continue
                z = (
                    min(14, n + h),
                    tuple(min(2, u + ((mask >> j) & 1)) for j, u in enumerate(touches)),
                )
                if z not in nd or base + fee < nd[z]:
                    nd[z] = base + fee
        states = nd
        if p >= 4:
            alone = states[14, (2,) * d]
            extra = device + min(v for (h, t), v in states.items() if h == 14)
            print(
                profile,
                "network exchanges",
                p,
                "without and with device-only",
                alone,
                extra,
                "minimum",
                float(min(alone, extra)),
            )
            assert alone > target and extra > target
    # Three network exchanges: at most two stationary network bits
    # across each of the first two boundaries, none across the third.
    five = min(v for (h, _), v in costs.items() if h >= 5)
    seven = min(v for (h, _), v in costs.items() if h == 7)
    with_device = 2 * five + seven + device
    print(profile, "three network and extra device", with_device, float(with_device))
    assert with_device > target
    # With no device-only exchanges, all positions are fixed within
    # each stage. First and last exchanges move every position. Middle
    # one moves all but at most two.
    full = costs[7, (1 << d) - 1]
    mid = min(v for (h, m), v in costs.items() if h + m.bit_count() >= 7 + d - 2)
    print(
        profile,
        "full",
        full,
        "middle",
        mid,
        "lower bound",
        2 * full + mid,
        float(2 * full + mid),
    )
    assert 2 * full + mid == target


def witness(obj, path):
    result = official.check(obj, json.loads(path.read_bytes()))
    assert result["status"] == "accepted", result
    raw = result["score"]["comm_time"]
    assert Fraction(int(raw["num"], 16), int(raw["den"], 16)) == TARGETS[obj["profile"]]
    print("Attained by", path.name)


if __name__ == "__main__":
    objs = {p: instance(p) for p in TARGETS}
    assert objs["J"]["gates"] == objs["F"]["gates"]
    verify_graph(objs["J"])
    for p, o in objs.items():
        verify_fees(o)
    if len(sys.argv) > 1:
        witness(objs["J"], Path(sys.argv[1]))
    if len(sys.argv) > 2:
        witness(objs["F"], Path(sys.argv[2]))
