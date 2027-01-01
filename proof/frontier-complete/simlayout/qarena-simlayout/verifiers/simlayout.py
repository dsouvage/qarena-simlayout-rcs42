"""Board sim-layout (site key simlayout): schedule files for distributed state-vector simulation, scored in model seconds on
the JUPITER Booster profile J or the Frontier profile F (the board's statement). Track 1 only: a file is a plan for one public circuit.

Model. A circuit on n qubits runs on 2^R ranks, R = n - L, one per device. Each rank holds S = 2^L * A bytes (A = 8 for
complex64, 16 for complex128). The R rank bits are node_bits device bits (the device inside a node) and net_bits node bits.
Every qubit is local (one of L slots), on a device bit, or on a node bit. A file is
  {"node": [...], "net": [...], "ops": [["X", [[a, b], ...]], ["K", [gate indices]], ...]}:
node[i] sits on device bit i, net[j] on node bit j, every other qubit is local; ["X", pairs] swaps each non-local a with a
local b (one exchange, run by the frozen pairwise algorithm); ["K", gates] applies the listed gates in one sweep.

Exact acceptance (checked in this order; the first failure is reported with its rule and operation):
  1. the whole file's shape: exactly the keys node, net, ops; integer lists; at most ops_max operations, each ["X", pairs]
     with pairs of two integers or ["K", integers] (a shape defect anywhere beats a rule 2-5 defect earlier in the file);
  2. node and net have lengths node_bits and net_bits, hold distinct qubits, and (fusion cells) equal the frozen trace's;
  3. an exchange has 1 <= g <= n - L pairs, its a's strictly increasing and non-local, its b's distinct and local, and
     (fusion cells) equals the trace's next exchange;
  4. a kernel is a non-empty strictly increasing list of gate indices; each gate has not run, every earlier gate it does
     not commute with on a shared qubit has run (on each qubit two gates commute when both
     are block-diagonal in Z there, or both in X; the order on a qubit is split into maximal runs of Z-type or X-type
     gates, any other gate a run of its own, and a gate may run once every earlier run on each of its qubits is
     complete), none of its targets is non-local, (fusion cells) its frozen stage equals the number of exchanges so
     far; the kernel's local width w (distinct local qubits of its gates) is at most the width cap;
  5. every gate has run (fusion cells: and every trace exchange).
Targets come from the gate table (a qubit on which the gate is not block-diagonal); diagonal gates and controls need no
locality. The verifier is symbolic: positions, a pointer into each qubit's gate list, counters. It never touches amplitudes
(the build test tests/test_simlayout_replay.py executes accepted plans on amplitudes).

Exact scores (Fractions; every constant is a decimal rational from simlayout_profiles.py, pinned by SHA-256 below):
  exchange: sum over the 2^g - 1 pairwise rounds; a round moving s = S/2^g bytes per rank in m = ceil(s/c) chunks costs
            4s/beta_HBM + max over directed resources of (m_rho alpha + B_rho/beta_rho); the 2^g - 2^(g-h) network rounds
            (h pairs on node bits) load every NIC with k_NIC flows; an in-node round sends device d to d XOR delta along the
            frozen route, and a directed link carrying c flows has B = c s, m_rho = c m. Closed form for the network rounds,
            at most 7 in-node rounds, so no loop over 2^g.
  kernel:   lambda + A 2^(w+d)/beta_HBM + max(2S/beta_HBM, F/Pi), F = 8 * 2^(L+d) if d >= 1 else 6 * 2^L.
  The record of an exchange cell is the model communication time (ties: the model kernel time, then the earlier
  submission); the record of a fusion cell is the model kernel time on the instance's frozen exchange trace; the record
  of a total cell (record "total") is the model communication time plus the model kernel time,
  with no frozen trace.
Instance files are checked before any artifact (status error, never a score, on any defect). The CPU time is checked
before and after the shape pass, every 1,024 operations and before an acceptance, against 0.9 x cpu_seconds from process
start on the run_one path (parsing included); past it the result is error without a score.
"""
import ast
import hashlib
import json
import os
import time
from fractions import Fraction

from common import Reject, short

BOARD = "sim-layout"
HERE = os.path.dirname(os.path.abspath(__file__))
INSTANCE_DIR = os.path.join(os.path.dirname(HERE), "instances", "simlayout")
PROFILES_FILE = os.path.join(HERE, "simlayout_profiles.py")
PROFILES_SHA256 = "fd27eed89861a120970d31a99c717302e2dab5039f88cea0f62d2d2c9aa71cba"
POLL = 1024

BASE_KEYS = ("board", "instance", "mode", "record", "profile", "precision", "cpu_seconds", "mem_mb", "ops_max", "n",
             "local_bits", "node_bits", "net_bits", "width_cap", "circuit", "gates", "circuit_sha256")
FUSION_KEYS = ("trace", "stage", "trace_sha256")
PARAM_LIMIT = 2 ** 20

# Commutation types on a qubit: Z when the qubit is not a target (the gate is block-diagonal in
# Z there), X when the gate is block-diagonal in X there (x, sx, rx, and the target of cx and ccx), G otherwise. Two gates
# that share qubits commute when on every shared qubit both are Z or both are X (each is then a sum over a product basis of
# the shared qubits of projector times an operator on its own other qubits), so only pairs of other types are ordered.
X_TYPE = {"x": (0,), "sx": (0,), "rx": (0,), "cx": (1,), "ccx": (2,)}


def qubit_type(name, qubits, q):
    """'Z', 'X' or 'G': the commutation type of gate `name` on its qubit q."""
    pos = qubits.index(q)
    if pos not in GATES[name][2]:
        return "Z"
    return "X" if pos in X_TYPE.get(name, ()) else "G"


# name: (number of qubits, number of angle parameters, positions of the targets in the qubit list). A target is a qubit on
# which the gate is not block-diagonal; it must be local when the gate runs (the board's rules gate table: diagonal gates and the
# controls of cx, ccx, cheis, crz and cp need no locality; x is anti-diagonal, a target).
GATES = {"h": (1, 0, (0,)), "x": (1, 0, (0,)), "sx": (1, 0, (0,)), "sy": (1, 0, (0,)), "sw": (1, 0, (0,)),
         "rx": (1, 1, (0,)), "rz": (1, 1, ()),
         "fsim": (2, 2, (0, 1)), "heis": (2, 1, (0, 1)), "su4": (2, 15, (0, 1)), "hop": (2, 1, (0, 1)),
         "cp": (2, 1, ()), "rzz": (2, 1, ()), "cz": (2, 0, ()), "crz": (2, 1, ()),
         "cx": (2, 0, (1,)), "ccx": (3, 0, (2,)), "cheis": (3, 1, (1, 2))}
BYTES = {"c64": 8, "c128": 16}


class Budget(Exception):
    pass


class Fail(Exception):
    """A rejection with its rule (1..5) and operation index (-1 before the operations, len(ops) at the end)."""

    def __init__(self, rule, op, msg):
        super().__init__(msg)
        self.rule, self.op = rule, op


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def circuit_sha256(I):
    """The board's rule "Circuit hash (one definition)": SHA-256 of the canonical JSON of {family, params, n, gates}."""
    return hashlib.sha256(canonical({"family": I["circuit"]["family"], "params": I["circuit"]["params"], "n": I["n"],
                                     "gates": I["gates"]})).hexdigest()


def trace_sha256(trace):
    return hashlib.sha256(canonical(trace)).hexdigest()


def rat(fr):
    return {"num": format(fr.numerator, "x"), "den": format(fr.denominator, "x")}


def frac_text(fr):
    return f"{fr.numerator}/{fr.denominator}"


# ------------------------------------------------------------------------------------------------------------ profiles
class Profile:
    """One machine profile with exact constants and, per in-node delta, the loaded directed links of a round."""

    def __init__(self, key, P):
        self.key = key
        self.D = P["devices_per_node"]
        self.device_bits = P["device_bits"]
        if self.D != 2 ** self.device_bits:
            raise ValueError(f"profile {key}: devices_per_node is not 2^device_bits")
        self.local_bits = P["local_bits"]
        self.beta_hbm = Fraction(P["beta_hbm"])
        self.peak = {p: Fraction(v) for p, v in P["peak_flops"].items()}
        self.alpha = Fraction(P["alpha"])
        self.chunk = P["chunk_bytes"]
        self.launch = Fraction(P["launch"])
        self.width_cap = P["width_cap"]
        self.nic_beta = Fraction(P["nic"]["beta"])
        self.nic_flows = P["nic"]["flows_per_nic"]
        bw = {}
        for u, v, b in P["links"]:
            bw[u, v] = bw[v, u] = Fraction(b)
        via = {}
        for k, w in P["routes"].items():
            u, v = (int(x) for x in k.split("-"))
            via[u, v] = via[v, u] = w
        self.links = {}          # delta -> sorted distinct (flows c, bandwidth beta) of the loaded directed links
        for delta in range(1, self.D):
            load = {}
            for d in range(self.D):
                e = d ^ delta
                if (d, e) in bw:
                    hops = [(d, e)]
                else:
                    w = via[d, e]
                    if (d, w) not in bw or (w, e) not in bw:
                        raise ValueError(f"profile {key}: no route from {d} to {e}")
                    hops = [(d, w), (w, e)]
                for hop in hops:
                    load[hop] = load.get(hop, 0) + 1
            self.links[delta] = sorted({(c, bw[hop]) for hop, c in load.items()})

    def L(self, n, precision):
        v = self.local_bits[precision]
        return n - 2 if v == "n-2" else v


_PROFILES = None


def profiles():
    """The pinned profile file (so the bytes are frozen). simlayout_profiles.py is
    pure data: its one assignment PROFILES = {...} is read with ast.literal_eval, never imported or executed."""
    global _PROFILES
    if _PROFILES is None:
        with open(PROFILES_FILE, "rb") as f:
            raw = f.read()
        if hashlib.sha256(raw).hexdigest() != PROFILES_SHA256:
            raise ValueError("simlayout_profiles.py differs from the pinned profile file")
        body = ast.parse(raw.decode("utf-8")).body
        lit = [n.value for n in body if isinstance(n, ast.Assign) and [getattr(t, "id", None) for t in n.targets] == ["PROFILES"]]
        if len(lit) != 1:
            raise ValueError("simlayout_profiles.py must hold exactly one PROFILES assignment")
        _PROFILES = {k: Profile(k, v) for k, v in ast.literal_eval(lit[0]).items()}
    return _PROFILES


class Machine:
    """A profile at one instance's L and precision: the exact cost of exchanges and kernels, memoized."""

    def __init__(self, prof, n, L, precision):
        self.p = prof
        self.n, self.L = n, L
        self.A = BYTES[precision]
        self.S = 2 ** L * self.A
        self.pi = prof.peak[precision]
        self._x = {}
        self._k = {}

    def round_common(self, g):
        s = Fraction(self.S, 2 ** g)
        c = self.p.chunk
        m = -(-s.numerator // (s.denominator * c))       # ceil(s / c)
        return s, m, 4 * s / self.p.beta_hbm

    def exchange(self, g, h, devbits):
        """Model time of one exchange: g pairs, h with a on a node bit, the device bits of the other g - h a's."""
        key = (g, h, devbits)
        t = self._x.get(key)
        if t is None:
            p = self.p
            s, m, pack = self.round_common(g)
            net_rounds = 2 ** g - 2 ** (g - h)
            t = net_rounds * (pack + p.nic_flows * m * p.alpha + p.nic_flows * s / p.nic_beta)
            k = len(devbits)
            for mask in range(1, 2 ** k):
                delta = 0
                for i in range(k):
                    if mask >> i & 1:
                        delta |= 1 << devbits[i]
                t += pack + max(c * m * p.alpha + c * s / beta for c, beta in p.links[delta])
            self._x[key] = t
        return t

    def kernel(self, w, d):
        key = (w, d)
        t = self._k.get(key)
        if t is None:
            p = self.p
            flops = 8 * 2 ** (self.L + d) if d >= 1 else 6 * 2 ** self.L
            t = p.launch + Fraction(self.A * 2 ** (w + d)) / p.beta_hbm + max(Fraction(2 * self.S) / p.beta_hbm,
                                                                              Fraction(flops) / self.pi)
            self._k[key] = t
        return t


# ------------------------------------------------------------------------------------------------------- instance files
def _pairs_no_dupes(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise ValueError(f"duplicate JSON key {k!r}")
        d[k] = v
    return d


def _no_const(x):
    raise ValueError(f"non-finite number {x}")


def load_instance_strict(inst):
    """The instance file under the strict rules (duplicate keys and NaN rejected; types are checked by instance_problem)."""
    if not isinstance(inst, str) or not inst.replace("-", "").isalnum() or not inst.isascii():
        raise ValueError("bad instance name")
    with open(os.path.join(INSTANCE_DIR, inst + ".json"), "rb") as f:
        raw = f.read()
    return json.loads(raw.decode("utf-8"), object_pairs_hook=_pairs_no_dupes, parse_constant=_no_const)


def _int(v):
    return type(v) is int


def _pos(v):
    return type(v) is int and v >= 1


def gate_targets(name, qubits):
    return [qubits[i] for i in GATES[name][2]]


def instance_problem(I):
    """None if the instance file is well formed and consistent, else the defect."""
    if not isinstance(I, dict):
        return "the instance must be a JSON object"
    fusion = I.get("record") == "fusion"
    want = set(BASE_KEYS) | (set(FUSION_KEYS) if fusion else set())
    if set(I) != want:
        return f"instance keys differ from the specification ({sorted(set(I) ^ want)})"
    if I["board"] != BOARD:
        return "board differs from the specification"
    if not isinstance(I["instance"], str) or I["mode"] not in ("ranked", "practice", "debug"):
        return "instance or mode is malformed"
    if I["record"] not in ("exchange", "fusion", "total"):
        return "record must be exchange, fusion or total"
    try:
        prof = profiles().get(I["profile"]) if isinstance(I["profile"], str) else None
    except (OSError, ValueError, KeyError, TypeError) as e:
        return f"profile file: {e}"
    if prof is None:
        return "unknown profile"
    if I["precision"] not in BYTES:
        return "precision must be c64 or c128"
    for k in ("cpu_seconds", "mem_mb", "ops_max", "n", "width_cap", "local_bits"):
        if not _pos(I[k]):
            return f"{k} must be a positive integer"
    for k in ("node_bits", "net_bits"):
        if not _int(I[k]) or I[k] < 0:
            return f"{k} must be a non-negative integer"
    n, L = I["n"], I["local_bits"]
    if L != prof.L(n, I["precision"]) or I["node_bits"] != prof.device_bits or L + I["node_bits"] + I["net_bits"] != n:
        return "local_bits, node_bits and net_bits do not match the profile, the precision and n"
    if I["width_cap"] != prof.width_cap or not 1 <= I["width_cap"] <= L:
        return "width_cap does not match the profile"
    S = 2 ** L * BYTES[I["precision"]]
    if S % 2 ** (n - L):
        return "a slice of the largest exchange would not hold whole bytes"
    C = I["circuit"]
    if not isinstance(C, dict) or set(C) != {"family", "params", "generator"} or not isinstance(C["family"], str) \
            or not isinstance(C["params"], dict) or not isinstance(C["generator"], str):
        return "circuit must be an object with exactly family, params and generator"
    G = I["gates"]
    if not isinstance(G, list) or not G:
        return "gates must be a non-empty list"
    for i, g in enumerate(G):
        if not (isinstance(g, list) and len(g) == 4 and isinstance(g[0], str) and g[0] in GATES):
            return f"gate {i} {short(g)} is not [name, qubits, targets, params] with a name of the gate table"
        name, qs, ts, ps = g
        arity, npar, _ = GATES[name]
        if not (isinstance(qs, list) and len(qs) == arity and all(_int(q) and 0 <= q < n for q in qs)
                and len(set(qs)) == arity):
            return f"gate {i} {short(g)}: {name} takes {arity} distinct qubits in [0, {n})"
        if ts != gate_targets(name, qs):
            return f"gate {i} {short(g)}: targets differ from the gate table's rule"
        if not (isinstance(ps, list) and len(ps) == npar):
            return f"gate {i} {short(g)}: {name} takes {npar} parameters"
        for p in ps:
            if not (isinstance(p, list) and len(p) == 2 and _int(p[0]) and _int(p[1]) and 1 <= p[1] <= PARAM_LIMIT
                    and abs(p[0]) <= PARAM_LIMIT):
                return f"gate {i} {short(g)}: a parameter must be [num, den] with 1 <= den <= 2^20 and |num| <= 2^20"
    if I["circuit_sha256"] != circuit_sha256(I):
        return "circuit_sha256 does not match the gates"
    if fusion:
        T = I["trace"]
        if not isinstance(T, dict) or set(T) != {"node", "net", "x"}:
            return "trace must be an object with exactly node, net and x"
        if I["trace_sha256"] != trace_sha256(T):
            return "trace_sha256 does not match the trace"
        st = I["stage"]
        if not isinstance(st, list) or len(st) != len(G) or not all(_int(v) for v in st):
            return "stage must hold one integer per gate"
        try:
            got = closure_stages(I)
        except Fail as e:
            return f"the trace is not a legal plan: {e}"
        if got is None:
            return "the closure replay of the trace does not run every gate"
        if got != st:
            i = next(j for j in range(len(st)) if st[j] != got[j])
            return f"stage[{i}] = {short(st[i])}, the closure replay gives {got[i]}"
    return None


def initial_positions(n, L, node, net):
    """Position of every qubit: local slots 0..L-1 (the initially local qubits in increasing order), then device bit i at
    L + i, node bit j at L + node_bits + j."""
    pos = [None] * n
    for i, q in enumerate(node):
        pos[q] = L + i
    for j, q in enumerate(net):
        pos[q] = L + len(node) + j
    slot = 0
    for q in range(n):
        if pos[q] is None:
            pos[q] = slot
            slot += 1
    return pos


def check_layout(n, node_bits, net_bits, node, net):
    if len(node) != node_bits or len(net) != net_bits:
        raise Fail(2, -1, f"node must list {node_bits} qubit(s) and net {net_bits}, got {len(node)} and {len(net)}")
    for q in node + net:
        if not 0 <= q < n:
            raise Fail(2, -1, f"{q} is not a qubit (an integer in [0, {n}))")
    if len(set(node + net)) != node_bits + net_bits:
        raise Fail(2, -1, "node and net must hold distinct qubits (no repeat, no qubit in both)")


def check_exchange(k, pairs, pos, n, L):
    """Rule 3 on the current positions; returns (h, sorted device bits of the in-node pairs)."""
    g = len(pairs)
    if not 1 <= g <= n - L:
        raise Fail(3, k, f"op {k}: an exchange needs 1 to {n - L} pairs, got {g}")
    for a, b in pairs:
        if not (0 <= a < n and 0 <= b < n):
            raise Fail(3, k, f"op {k}: pair {short([a, b])} holds a number that is not a qubit in [0, {n})")
    for i in range(1, g):
        if pairs[i][0] <= pairs[i - 1][0]:
            raise Fail(3, k, f"op {k}: the a's of an exchange must be strictly increasing")
    for a, _ in pairs:
        if pos[a] < L:
            raise Fail(3, k, f"op {k}: a = {a} is local; the first qubit of a pair must sit on a device or node bit")
    seen = set()
    for _, b in pairs:
        if pos[b] >= L:
            raise Fail(3, k, f"op {k}: b = {b} is not local; the second qubit of a pair must be local")
        if b in seen:
            raise Fail(3, k, f"op {k}: b = {b} appears twice")
        seen.add(b)
    return pairs


def closure_stages(I):
    """The board's rule "Fusion traces": the stage of every gate under the closure replay of the frozen trace, or None if some gate
    never runs. Raises Fail if the trace itself breaks rule 2 or 3."""
    n, L, nb = I["n"], I["local_bits"], I["node_bits"]
    T = I["trace"]
    node, net, X = T["node"], T["net"], T["x"]
    if not (isinstance(node, list) and isinstance(net, list) and all(_int(q) for q in node + net)):
        raise Fail(2, -1, "trace node and net must be integer lists")
    check_layout(n, nb, I["net_bits"], node, net)
    if not isinstance(X, list):
        raise Fail(3, -1, "trace x must be a list")
    G = I["gates"]
    m = len(G)
    qubits = [g[1] for g in G]
    targets = [g[2] for g in G]
    seq = [[] for _ in range(n)]
    for i, qs in enumerate(qubits):
        for q in qs:
            seq[q].append(i)
    ptr = [0] * n
    pos = initial_positions(n, L, node, net)
    stage = [None] * m
    for t in range(len(X) + 1):
        if t:
            pairs = X[t - 1]
            if not (isinstance(pairs, list) and all(isinstance(p, list) and len(p) == 2 and _int(p[0]) and _int(p[1])
                                                    for p in pairs)):
                raise Fail(1, t - 1, f"trace exchange {t - 1} is not a list of integer pairs")
            check_exchange(t - 1, pairs, pos, n, L)
            for a, b in pairs:
                pos[a], pos[b] = pos[b], pos[a]
        work = [seq[q][ptr[q]] for q in range(n) if ptr[q] < len(seq[q])]
        while work:
            i = work.pop()
            if stage[i] is not None:
                continue
            if any(ptr[q] >= len(seq[q]) or seq[q][ptr[q]] != i for q in qubits[i]):
                continue
            if any(pos[q] >= L for q in targets[i]):
                continue
            stage[i] = t
            for q in qubits[i]:
                ptr[q] += 1
                if ptr[q] < len(seq[q]):
                    work.append(seq[q][ptr[q]])
    return None if any(s is None for s in stage) else stage


# ------------------------------------------------------------------------------------------------------------ artifact
MAX_DEPTH = 200   # rule 1: no list or object at level 200 or deeper holds a value (the file is level 0; a legal file has 5)


def _too_deep(art):
    """True when a non-empty list or object sits at level MAX_DEPTH or deeper. Without this rule the operation index of such
    a rejection would depend on the Python version, whose json module stops at its own recursion limit (about 1,000 levels
    in 3.11, about 9,000 in 3.12). Iterative, one visit per value; shape() calls it only on its failure path (a file that
    passes the shape pass is at most 5 levels deep)."""
    stack = [(art, 0)]
    while stack:
        v, k = stack.pop()
        kids = v.values() if isinstance(v, dict) else v
        if not kids:
            continue
        if k >= MAX_DEPTH:
            return True
        stack.extend((x, k + 1) for x in kids if isinstance(x, (list, dict)))
    return False


def shape(art, ops_max):
    """Rule 1 over the whole file before any other rule. The nesting rule comes first: a failure at an operation is reported
    at -1 instead when the file is nested too deep."""
    try:
        return _shape(art, ops_max)
    except Fail as e:
        if e.op != -1 and _too_deep(art):
            raise Fail(1, -1, f"the file nests lists or objects more than {MAX_DEPTH} levels deep")
        raise


def _shape(art, ops_max):
    if not isinstance(art, dict) or set(art) != {"node", "net", "ops"}:
        got = sorted(art) if isinstance(art, dict) else type(art).__name__
        raise Fail(1, -1, f"the artifact must be an object with exactly the keys node, net and ops, got {short(got)}")
    for key in ("node", "net"):
        v = art[key]
        if not isinstance(v, list) or not all(_int(q) for q in v):
            raise Fail(1, -1, f"{key} must be a list of integers")
    ops = art["ops"]
    if not isinstance(ops, list):
        raise Fail(1, -1, "ops must be a list")
    if len(ops) > ops_max:
        raise Fail(1, -1, f"{len(ops):,} operations; the cap is {ops_max:,}")
    for k, op in enumerate(ops):
        if not (isinstance(op, list) and len(op) == 2 and isinstance(op[0], str) and op[0] in ("X", "K")
                and isinstance(op[1], list)):
            raise Fail(1, k, f"op {k} must be [\"X\", pairs] or [\"K\", gate indices], got {short(op)}")
        if op[0] == "X":
            for p in op[1]:
                if not (isinstance(p, list) and len(p) == 2 and _int(p[0]) and _int(p[1])):
                    raise Fail(1, k, f"op {k}: every pair must be a list of two integers, got {short(p)}")
        elif not all(_int(i) for i in op[1]):
            raise Fail(1, k, f"op {k}: a kernel lists integer gate indices")
    return art["node"], art["net"], ops


def gate_runs(G, n):
    """Per qubit, its gates in index order split into maximal runs of Z-type or of X-type gates (any other gate is a run of
    its own): runs[q] = [[gate, ...], ...]; run_of[i][j] = the run of gate i on its j-th qubit."""
    runs = [[] for _ in range(n)]
    last = [None] * n
    run_of = []
    for i, g in enumerate(G):
        name, qs = g[0], g[1]
        row = []
        for q in qs:
            t = qubit_type(name, qs, q)
            if t != "G" and last[q] == t:
                runs[q][-1].append(i)
            else:
                runs[q].append([i])
            last[q] = t
            row.append(len(runs[q]) - 1)
        run_of.append(row)
    return runs, run_of


def replay(I, mach, node, net, ops, t0, budget):
    """Rules 2-5 in order (raises Fail at the first violation) and the exact model times."""
    n, L, nb = I["n"], I["local_bits"], I["node_bits"]
    fusion = I["record"] == "fusion"
    cap = I["width_cap"]
    G = I["gates"]
    m = len(G)
    T = I["trace"] if fusion else None
    stage = I["stage"] if fusion else None
    check_layout(n, nb, I["net_bits"], node, net)
    if fusion and (node != T["node"] or net != T["net"]):
        raise Fail(2, -1, "a fusion cell's initial layout must equal the frozen trace's node and net")
    pos = initial_positions(n, L, node, net)
    qubits = [g[1] for g in G]
    targets = [g[2] for g in G]
    runs, run_of = gate_runs(G, n)
    cur = [0] * n                    # per qubit: index of its current run
    left = [len(r[0]) if r else 0 for r in runs]   # gates of the current run that have not run
    ran = bytearray(m)
    done = 0
    comm = Fraction(0)
    kern = Fraction(0)
    nx = net_x = node_x = sweeps = max_w = max_d = 0
    net_bytes = node_bytes = Fraction(0)
    S = mach.S
    for k, (tag, pay) in enumerate(ops):
        if not k & (POLL - 1) and time.process_time() - t0 > budget:
            raise Budget
        if tag == "X":
            check_exchange(k, pay, pos, n, L)
            if fusion and (nx >= len(T["x"]) or pay != T["x"][nx]):
                raise Fail(3, k, f"op {k}: a fusion cell's exchange {nx} must equal the frozen trace's"
                                 + ("" if nx < len(T["x"]) else f" (the trace has only {len(T['x'])})"))
            h = 0
            dev = []
            for a, _ in pay:
                r = pos[a] - L
                if r >= nb:
                    h += 1
                else:
                    dev.append(r)
            g = len(pay)
            comm += mach.exchange(g, h, tuple(sorted(dev)))
            net_bytes += S - Fraction(S, 2 ** h)
            node_bytes += Fraction(S, 2 ** h) - Fraction(S, 2 ** g)
            if h:
                net_x += 1
            else:
                node_x += 1
            for a, b in pay:
                pos[a], pos[b] = pos[b], pos[a]
            nx += 1
            continue
        if not pay:
            raise Fail(4, k, f"op {k}: an empty kernel")
        for j in range(1, len(pay)):
            if pay[j] <= pay[j - 1]:
                raise Fail(4, k, f"op {k}: the gate indices of a kernel must be strictly increasing")
        if pay[0] < 0 or pay[-1] >= m:
            raise Fail(4, k, f"op {k}: gate indices must lie in [0, {m})")
        local = set()
        tset = set()
        for i in pay:
            if ran[i]:
                raise Fail(4, k, f"op {k}: gate {i} has already run")
            for j, q in enumerate(qubits[i]):
                if run_of[i][j] != cur[q]:
                    w = min(x for x in runs[q][cur[q]] if not ran[x])
                    raise Fail(4, k, f"op {k}: gate {i} {short(G[i][:2])} must wait on qubit {q} for gate {w} "
                                     f"{short(G[w][:2])}, an earlier gate it does not commute with there")
            for q in targets[i]:
                if pos[q] >= L:
                    r = pos[q] - L
                    where = f"device bit {r}" if r < nb else f"node bit {r - nb}"
                    raise Fail(4, k, f"op {k}: gate {i} {short(G[i][:2])} targets non-local qubit {q} (on {where})")
            if fusion and stage[i] != nx:
                raise Fail(4, k, f"op {k}: gate {i} belongs to stage {stage[i]} of the frozen trace, not stage {nx}")
            ran[i] = 1
            done += 1
            for q in qubits[i]:
                left[q] -= 1
                if not left[q]:
                    cur[q] += 1
                    if cur[q] < len(runs[q]):
                        left[q] = len(runs[q][cur[q]])
                if pos[q] < L:
                    local.add(q)
            tset.update(targets[i])
        w, d = len(local), len(tset)
        if w > cap:
            raise Fail(4, k, f"op {k}: the kernel's local width is {w}, above the width cap {cap}")
        kern += mach.kernel(w, d)
        sweeps += 1
        max_w, max_d = max(max_w, w), max(max_d, d)
    if done != m:
        i = next(j for j in range(m) if not ran[j])
        raise Fail(5, len(ops), f"the file ends with {m - done} of the {m} gates not run; the first is gate {i} "
                                f"{short(G[i][:2])}")
    if fusion and nx != len(T["x"]):
        raise Fail(5, len(ops), f"a fusion cell's file must make all {len(T['x'])} exchanges of the frozen trace, "
                                f"this one makes {nx}")
    final_node = [None] * nb
    final_net = [None] * I["net_bits"]
    for q in range(n):
        if pos[q] >= L:
            r = pos[q] - L
            if r < nb:
                final_node[r] = q
            else:
                final_net[r - nb] = q
    if net_bytes.denominator != 1 or node_bytes.denominator != 1:
        raise ValueError("bytes per rank are not whole")
    return {"comm_time": comm, "kernel_time": kern, "exchanges": nx, "net_exchanges": net_x, "node_exchanges": node_x,
            "net_bytes": int(net_bytes), "node_bytes": int(node_bytes), "sweeps": sweeps, "max_width": max_w,
            "max_d": max_d, "final_node": final_node, "final_net": final_net}


def verify(inst, art):
    # t0 = 0: on the run_one path the CPU budget counts from process start, so JSON parsing is included
    try:
        I = load_instance_strict(inst)
    except (OSError, ValueError, UnicodeDecodeError) as e:
        return {"status": "error", "detail": {"reason": f"invalid instance file: {str(e)[:300]}"}}
    return check(I, art, t0=0.0)


def check(I, art, cpu_budget=None, t0=None):
    """verify() on an instance given as a loaded dict (tests and the cost measurement pass instances this way)."""
    if t0 is None:
        t0 = time.process_time()
    try:
        bad = instance_problem(I)
    except (TypeError, KeyError, ValueError, IndexError, AttributeError) as e:
        bad = f"{type(e).__name__}: {short(str(e), 200)}"
    if bad:
        return {"status": "error", "detail": {"reason": f"invalid instance file: {bad}"}}
    if cpu_budget is None:
        cpu_budget = 0.9 * float(os.environ.get("QARENA_CPU", I["cpu_seconds"]))
    prof = profiles()[I["profile"]]
    mach = Machine(prof, I["n"], I["local_bits"], I["precision"])
    try:
        if time.process_time() - t0 > cpu_budget:
            raise Budget
        node, net, ops = shape(art, I["ops_max"])
        if time.process_time() - t0 > cpu_budget:
            raise Budget
        r = replay(I, mach, node, net, ops, t0, cpu_budget)
        if time.process_time() - t0 > cpu_budget:
            raise Budget
    except Budget:
        return {"status": "error", "detail": {"reason": "verification did not finish within the CPU budget (not ranked)"}}
    except Fail as e:
        return {"status": "rejected", "detail": {"reason": str(e)[:2000], "rule": e.rule, "op": e.op}}
    except Reject as e:
        return {"status": "rejected", "detail": {"reason": str(e)[:2000], "rule": 1, "op": -1}}
    exchange = I["record"] == "exchange"
    total = I["record"] == "total"
    t = r["comm_time"] if exchange else r["comm_time"] + r["kernel_time"] if total else r["kernel_time"]
    score = {"time": rat(t), "comm_time": rat(r["comm_time"]), "kernel_time": rat(r["kernel_time"]),
             "exchanges": r["exchanges"], "net_exchanges": r["net_exchanges"], "node_exchanges": r["node_exchanges"],
             "net_bytes": r["net_bytes"], "node_bytes": r["node_bytes"], "sweeps": r["sweeps"],
             "max_width": r["max_width"], "max_d": r["max_d"]}
    what = "model communication time" if exchange else "model total time (communication plus kernels)" if total else \
        "model kernel time"
    return {"status": "accepted", "score": score,
            "detail": {"record": I["record"], "profile": I["profile"], "precision": I["precision"],
                       "time_s": f"{float(t):.4f}" if t >= Fraction(1, 100) else f"{float(t):.4e}",
                       "comm_time": frac_text(r["comm_time"]),
                       "kernel_time": frac_text(r["kernel_time"]), "final_node": r["final_node"],
                       "final_net": r["final_net"], "gates": len(I["gates"]), "ops": len(ops),
                       "check": f"all {len(ops)} operations replayed on symbolic state: every exchange swaps non-local "
                                "with local qubits, every one of the "
                                f"{len(I['gates'])} gates ran once, after every earlier gate it does not commute with, "
                                "with its targets local, every "
                                f"kernel fits the width cap {I['width_cap']}; the score is the exact {what} on profile "
                                f"{I['profile']} ({I['precision']})"
                                + (", on the instance's frozen exchange trace" if I["record"] == "fusion" else "")}}
