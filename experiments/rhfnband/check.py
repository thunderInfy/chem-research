"""Checks a certificate for (Z27) of notes/nband-zone.md: E_low <= E_inf <= E_high for reduced Hartree-Fock with N bands.

    uv run python experiments/rhfnband/check.py CERTIFICATE --rho RHO --log LOG [--resume] [--jobs 2] [--only k:0 pair:box ...]

Everything in the certificate is in scaled units (energies in u, wave vectors in sqrt(u)), in exact numbers. The conditions and where
each is enforced: conditions.md. A failed condition gives UNKNOWN with its tag. `--only` runs a part, never prints an energy and ends with UNKNOWN.
`--resume` takes over the results in the log. An enclosure for which one was used rests on the log too and is not called proven.

Exit codes: 0 proven: an enclosure, every pair (a, b) and every k-point computed in this run; 1 not: no enclosure, also with --only and for a file
that is missing or malformed, or an enclosure with results from the log; 2 usage; 3 internal error, here or in a worker process: nothing proven.
"""
import os
import sys
import traceback


def internal_error(error):
    """An error of the program, not an answer: the traceback, then one line, on stderr. Returns the exit code of all our checkers for it.
    The same text as in our other programs that load nothing from src/chemcert/source.py; tests/test_exit_codes.py compares them."""
    traceback.print_exception(error)
    print(f"INTERNAL ERROR, nothing proven: {error!r}".replace("\n", "\\n"), file=sys.stderr)
    try:
        sys.stdout.flush()
    except OSError:                                                           # stdout is what failed: at the end Python would make 120 of the code
        os.dup2(os.open(os.devnull, os.O_WRONLY), 1)
    return 3


if "LOADER" not in globals():                                                 # started as a program: compile load.py from the bytes that are hashed
    try:
        os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        import types
        from pathlib import Path
        _path = Path(__file__).resolve().with_name("load.py")
        _bytes = _path.read_bytes()
        _module = types.ModuleType("load")
        _module.__file__ = str(_path)
        exec(compile(_bytes, str(_path), "exec", dont_inherit=True), _module.__dict__)
        _code = _module.Loader(read={"rhfnband/load.py": _bytes}).get("check").main()
        sys.stdout.flush()
    except Exception as error:
        _code = internal_error(error)
    sys.exit(_code)

import argparse
import fcntl
import hashlib
import json
import queue
import re
import resource
import subprocess
import threading
import time
from dataclasses import dataclass
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

crystals, zone, strips = LOADER.get("crystal"), LOADER.get("zone"), LOADER.get("strip")
need, NotProven, up, down, ball = crystals.need, crystals.NotProven, zone.up, zone.down, zone.ball

ASSUMES = """What is assumed, not proven:
  - the model: reduced Hartree-Fock (no exchange, no correlation), a local pseudopotential, clamped nuclei; the G = 0 terms are dropped;
  - the energy is that of states with the period of the lattice, per cell, in the limit of the full zone;
  - the theorem (Z27) of notes/nband-zone.md, numpy's integer arithmetic, python-flint, Python;
  - with --resume: every result taken from the log was computed by this program. The key and the checksums find damage and mixed runs,
    not a forgery; so an enclosure with such results is given as UNKNOWN.
This is a model. It is not the energy of the real crystal."""


def shown(text):
    """Text that may hold something from outside (a file name, an argument, a name in the certificate), in one line: what cannot be printed is
    escaped as in Python."""
    return "".join(c if c.isprintable() else repr(c)[1:-1] for c in str(text))


def same(x, y):
    """Equal as JSON, with the types: in Python True == 1."""
    return json.dumps(x, sort_keys=True) == json.dumps(y, sort_keys=True)


class Parser(argparse.ArgumentParser):
    def error(self, message):
        super().error(shown(message))


# --- strict reading ----------------------------------------------------------------------------------------------------------------------

def _pairs(items):
    out = dict(items)
    need(len(out) == len(items), "cert", "a name occurs twice in a JSON object")
    return out


def _refuse(text):
    raise NotProven(f"(cert) {text} is not an exact number")


def read_json(data):
    try:
        return json.loads(data, object_pairs_hook=_pairs, parse_float=_refuse, parse_constant=_refuse)
    except (ValueError, RecursionError) as e:
        raise NotProven(f"(cert) not JSON: {e}") from None


def number(x, name="number"):
    need(type(x) is str and len(x) < 400 and re.fullmatch(r"-?[0-9]+(/[0-9]*[1-9][0-9]*|\.[0-9]+)?", x) is not None, "cert", f"{name}: not an exact number in a string")
    return Fr(x)


def whole(x, name, low, high):
    need(type(x) is int and low <= x <= high, "cert", f"{name}: not an integer from {low} to {high}")
    return x


def fields(x, name, wanted):
    need(type(x) is dict and set(x) == set(wanted.split()), "cert", f"{name}: the fields must be exactly {wanted}, not {sorted(x) if type(x) is dict else type(x).__name__}")
    return x


def items(x, name, size=None):
    need(type(x) is list and (size is None or len(x) == size), "cert", f"{name}: not a list" + (f" of {size}" if size else ""))
    return x


@dataclass(frozen=True)
class Pair:
    """A claimed bound a T - b <= H at every k (scaled, for H), and how to prove it at k = 0."""
    a: Fr
    b: Fr
    proof: dict


class Certificate:
    """All fields, tested one by one. One mu, U, nu for the grid; per family one eta, rel, t and one pair for the box."""

    def __init__(self, data, crystal):
        raw = fields(read_json(data), "certificate", "model N grid orbits mu U nu pairs energy density trial c_w vertices triples cuts")
        need(type(raw["model"]) is str, "cert", "model: not a string")
        self.model, self.N = raw["model"], whole(raw["N"], "N", 1, 64)
        g = fields(raw["grid"], "grid", "m d")
        self.grid = zone.Grid(crystal, [whole(x, "m", 1, 1000) for x in items(g["m"], "m", 3)], [number(x, "d") for x in items(g["d"], "d", 3)])
        listed = [(tuple(whole(x, "n", 0, 1000) for x in items(n, "n", 3)), whole(w, "weight", 1, 1000)) for n, w in (items(o, "orbit", 2) for o in items(raw["orbits"], "orbits"))]
        self.orbits = self.grid.orbits(listed)
        self.mu, self.U, self.nu = (number(raw[x], x) for x in ("mu", "U", "nu"))
        need(self.U < self.mu < self.nu, "C1-mu", "U < mu < nu fails")

        need(type(raw["pairs"]) is dict and raw["pairs"], "cert", "pairs: not a non-empty object")
        self.pairs = {}
        for name, p in raw["pairs"].items():
            fields(p, name, "a b proof")
            self.pairs[name] = Pair(number(p["a"], "a"), number(p["b"], "b"), self.proof(p["proof"]))
            need(0 < self.pairs[name].a < 1, "a<1", f"0 < a < 1 fails for the pair {name}: (A1) at k = 0 says nothing about other k")

        e, d, t = fields(raw["energy"], "energy", "eta box"), fields(raw["density"], "density", "eta rel t box"), fields(raw["trial"], "trial", "t pair")
        self.box = {"energy": self.pair(e["box"]), "density": self.pair(d["box"])}
        self.trial_pair, self.trial_t = self.pair(t["pair"]), number(t["t"], "t")
        eta, rel, own_t = (number(d[x], x) for x in ("eta", "rel", "t"))
        need(number(e["eta"], "eta") > 0 and eta > 0, "eta>0", "eta > 0 fails")
        need(rel > 0, "Z19", "rel > 0 fails for the density")
        need(own_t > 0 and self.trial_t > 0, "t>0", "t > 0 fails")
        need(self.box["density"].a > rel, "Z17", "a > rel fails for the box of the density")
        self.families = (strips.Family("energy", self.mu, self.grid.h, number(e["eta"], "eta"), Fr(0), Fr(1)),                         # t has no effect at rel = 0
                         strips.Family("density", self.mu, self.grid.h, eta, rel, own_t))
        claims = [(number(x, "t"), number(y, "c_w")) for x, y in (items(z, "c_w", 2) for z in items(raw["c_w"], "c_w"))]
        self.c_w = dict(claims)
        need(len(self.c_w) == len(claims) and set(self.c_w) == {own_t, self.trial_t}, "t-4", "c_w must be claimed once at each t in use, and at no other")
        self.polytope = zone.Polytope([[number(x, "vertex") for x in items(v, "vertex", 3)] for v in items(raw["vertices"], "vertices")],
                                      [[whole(i, "triple", 0, 10**6) for i in items(q, "triple", 3)] for q in items(raw["triples"], "triples")], crystal.A)
        c = fields(raw["cuts"], "cuts", "rho g0 waves R_energy R_density trial count")
        self.rho_cut, self.g0, self.waves, self.R_energy, self.R_density = (number(c[x], x) for x in ("rho", "g0", "waves", "R_energy", "R_density"))
        need(min(self.rho_cut, self.g0, self.waves, self.R_energy, self.R_density) > 0, "cert", "a cutoff is not > 0")
        self.trial = whole(c["trial"], "trial", 1, 10**5)
        n = fields(c["count"], "count", "c E F")
        self.count = {"c": whole(n["c"], "c", 1, 4), "E": whole(n["E"], "E", 1, 10**4), "F": whole(n["F"], "F", 1, 10**5)}           # c >= 1: section 9 wants c > 0
        need(self.count["F"] >= self.count["E"], "cert", "F >= E fails")

    def pair(self, name):
        need(type(name) is str and name in self.pairs, "pairs", f"no pair with the name {name!r}")
        return self.pairs[name]

    @staticmethod
    def proof(p):
        need(type(p) is dict and p.get("by") in ("norm", "blocks"), "cert", "proof: `by` must be norm or blocks")
        if p["by"] == "norm":
            return fields(p, "proof", "by")
        fields(p, "proof", "by E F floor c s part")
        return {"by": "blocks", "E": whole(p["E"], "E", 1, 10**4), "F": whole(p["F"], "F", 1, 10**5), "floor": number(p["floor"], "floor"),
                "c": whole(p["c"], "c", 1, 100), "s": whole(p["s"], "s", 0, 10), "part": number(p["part"], "part")}

    def tasks(self):
        return [["pair", name] for name in self.pairs] + [["k", i] for i in range(len(self.orbits))]


# --- models --------------------------------------------------------------------------------------------------------------------------------

@dataclass
class Model:
    """The one potential for D, W, the strip and the count. solver(j, m, trial, N, kinetic) is not trusted."""
    name: str
    N: int
    crystal: object
    pot: object
    solver: object
    about: str = "  - (this model has no description)"                         # printed before the assumptions; the numbers in it come from the objects used here

    def __post_init__(self):
        self.crystal.symmetric(self.pot.G, self.pot.W, "W")
        self.unit, self.kappa = self.pot.unit, self.pot.kappa / self.pot.unit                                                          # kappa scaled
        self.tau, self.delta = up(ball(self.pot.tau) / self.unit), Fr(self.pot.delta)


def about_hcp(kp, crystal, N):
    """What `helium_hcp` computes. The names in it are text; every number is read from what the computation reads."""
    (atoms, root), ratio, p = kp.structure(np.zeros((1, 3), np.int64))[0].tolist(), 1 / crystal.A[2][2], kp.q.HELIUM       # S_0 = atoms + root sqrt(3)
    need(root == 0, "about", "S_0 is not an integer")
    return f"""  - crystal: hcp helium, a^2 = {float(kp.A2)} bohr^2 (a = {float(kp.A2)**0.5:.6f} bohr, rounded), (c/a)^2 = {ratio};
    per primitive cell: {atoms} atoms, {2 * N} electrons, {N} doubly occupied bands;
  - E: the energy per primitive cell of {atoms} atoms, in Ry;
  - potential: GTH-PADE-q2 for He, local part only (it has no other), with Z = {p["Z"]}, r_loc = {p["r"]} bohr, C1 = {p["C1"]} Ha, C2 = {p["C2"]} Ha;
  - left out of E: the ion-ion (Ewald) energy, and the finite rest of the local potential at G = 0. Both are constants that do not
    depend on the electrons' state. E cannot be compared with a total energy that includes them;"""


def helium_hcp(rho):
    kp, kept = LOADER.get("rhfhcp/kpoint.py"), {}
    raw = fields(read_json(rho), "rho", "bits description rho")
    bits, table = whole(raw["bits"], "bits", 1, 200), {}
    need(type(raw["rho"]) is dict, "cert", "rho: not an object")
    for name, x in raw["rho"].items():
        need(re.fullmatch(r"-?\d+ -?\d+ -?\d+", name) is not None, "cert", "rho: a name is not three integers")
        try:
            G = tuple(map(int, name.split()))
        except ValueError:                                                    # Python reads no integer of more than 4300 digits
            raise NotProven("(cert) rho: a name is not three integers") from None
        need(G not in table, "cert", "rho: a coefficient twice")
        table[G] = Fr(whole(x, "rho", -2**(bits + 8), 2**(bits + 8)), 2**bits)
    pot = kp.Potential(table, g2=kp.G2, far=kp.G2_FAR)

    def solver(j, m, trial, N, kinetic=1.0):
        if trial not in kept:
            kept[trial] = kp.Solver(pot, trial)
        return kept[trial](j, m, N, kinetic)[0]
    crystal, N = crystals.hcp(), 2
    return Model("hcp-helium", N, crystal, pot, solver, about_hcp(kp, crystal, N))


MODELS = {"hcp-helium": (crystals.hcp, helium_hcp)}


# --- one result -----------------------------------------------------------------------------------------------------------------------------

def in_ry(model, cert):
    """U, nu and the b's as the imported code takes them, in Ry. What it proves with these implies the scaled claims:
    nu up (levels above nu_ry are above nu), U down, b down (`floor_of` proves the pair with THIS b, and b_ry/u <= b)."""
    u = ball(model.unit)
    return {"nu": up(ball(cert.nu) * u), "U": down(ball(cert.U) * u), "pairs": {name: (p.a, down(ball(p.b) * u)) for name, p in cert.pairs.items()}}


def floor_of(model, cert, name, clock):
    """(A1) for one pair: a T - b <= H at k = 0, for H itself (delta included), hence at every k because a < 1."""
    p, (a, b_ry) = cert.pairs[name], in_ry(model, cert)["pairs"][name]
    if p.proof["by"] == "norm":                                               # T >= 0 and |W| <= sum |W_G|
        bound = Fr(sum(abs(int(x)) for x in model.pot.W), 2**44) + model.delta
        need(up(ball(bound) * ball(model.unit)) <= b_ry, "A1", f"b = {float(p.b):.8g} is not proven for {name}, only {float(bound):.8g}")
        return {"b": str(up(bound))}
    kp = LOADER.get("rhfhcp/kpoint.py")
    need(model.crystal.name == "hcp", "A1", "the proof by blocks is that of rhfhcp/kpoint.py")
    X = model.solver((0, 0, 0), 12, cert.trial, model.N, 1 - float(a))
    out = kp.kinetic(model.pot, a, X, *(p.proof[x] for x in ("E", "F", "floor", "c", "s", "part")), trial=cert.trial, clock=clock)
    need(out["b"] <= ball(b_ry), "A1", f"b = {float(p.b):.8g} is not proven for {name}, only {float(up(out['b'] / ball(model.unit))):.8g}")
    return {"b": str(up(out["b"] / ball(model.unit)))}


def cross_check(C, M, delta, ubar):
    """ubar of the imported code is Tr(C M) + N delta with the M of OUR convolutions, so both saw the same X."""
    N = len(C)
    trace = sum((C[i][k] * M[k][i] for i in range(N) for k in range(N)), Fr(0)) + N * delta
    need(trace <= ubar <= trace + Fr(1, 2**50), "X-two", f"ubar of the count and Tr(C M) differ by {float(ubar - trace):.3g}: not the same X")


def one_k(model, cert, index, cutoff, clock):
    """Everything at one k_0, from one array X."""
    def lap(name):
        clock[name] = clock.get(name, 0) + time.process_time() - lap.start
        lap.start = time.process_time()
    lap.start = time.process_time()
    pot, crystal, block, N = model.pot, model.crystal, model.crystal.block, cert.N
    need(model.N == N, "X-N", "N of the certificate is not that of the crystal")
    n = cert.orbits[index][0]
    z = cert.grid.z(n)
    j, m, _ = crystal.point(z)
    waves, t = crystal.lattice.waves(j, m, cert.trial)
    X = zone.columns(np.array(model.solver(j, m, cert.trial, N, 1.0)), N, waves)
    X.setflags(write=False)                                                   # the one X
    lap("solver, not trusted")

    ry = in_ry(model, cert)
    found = block.check(pot, crystal.lattice, j, m, X, trial=cert.trial, pairs=list(ry["pairs"].values()), nu=ry["nu"], U=ry["U"], **cert.count)
    l, ubar = down(found["l"] / model.unit), up(found["ubar"] / model.unit)
    lap("levels and count")

    Z, L = crystal.kinetic(waves, t, z)
    Gamma = block.gram(X.astype(object), X.astype(object))
    C = [[Fr(x) for x in row] for row in block.inverse([[Fr(x) for x in row] for row in Gamma])]
    rho = zone.density(cutoff, block, waves, X, C, pot)
    far = up(zone.root(ball(model.kappa) * ball(rho["far"])))                 # F_k
    T = t.astype(object)
    M = [[Fr(rho["P"][i][k], 2**44) + Fr(int((X[:, i].astype(object) * T * X[:, k]).sum()), m * m) for k in range(N)] for i in range(N)]
    cross_check(C, M, model.delta, ubar)
    lap("density")

    c_k = zone.weight(cert.grid, n, sorted(cert.c_w), cert.g0, cert.waves, model.kappa, cert.c_w)
    lap("c_w")

    point = strips.Point(crystal.A, Z, L, X, C, M, model.delta, [(p.a, p.b) for p in cert.pairs.values()], cert.nu, X)
    made = {}
    for f in cert.families:
        free = strips.choose(point, f, cert.polytope)
        need(free is not None, "C5", f"({f.name}) no sigma, omega with P_0(0) > 0 and alpha_0 > 0 found")
        margin = strips.strip(point, f, cert.polytope, free, cert.U)
        made[f.name] = {"near": str(up(margin["h r_1'"])), "far": str(up(margin["h r_1 + v r_2"])), "pair": list(cert.pairs)[free.pair],
                        "sigma": str(free.sigma), "omega": str(free.omega)}
        lap(f"strip, {f.name}")
    return {"n": list(n), "l": str(l), "ubar": str(ubar), "F": str(far), "rho": rho["values"], "c": [[str(x), str(c_k[x])] for x in sorted(c_k)], "strip": made}


# --- the sum ---------------------------------------------------------------------------------------------------------------------------------

def read_row(row, cert, cutoff, index):
    """Every number that comes back from the log, in its range."""
    fields(row, "result", "n l ubar F rho c strip")
    need(same(row["n"], list(cert.orbits[index][0])), "once", f"the result number {index} is for another k")
    l, ubar, F = (number(row[x], x) for x in ("l", "ubar", "F"))
    floor = -max(p.b for p in cert.pairs.values())
    need(cert.N * floor <= l <= ubar <= cert.N * cert.U, "order", f"N min(-b) <= l <= ubar <= N U fails at k {index}")
    need(0 <= F <= 100, "order", f"F_k is out of range at k {index}")
    values = items(row["rho"], "rho", len(cutoff.orbits))
    need(all(type(x) is int and abs(x) <= 2 * cert.N * 2**zone.DENSITY_BITS for x in values), "order", "a coefficient of rho~ is out of range: |rho~_G| <= rho~_0 = 2 N")
    need(not any(x for x, zero in zip(values, cutoff.zero) if zero), "order", "rho~ is not 0 at a forced zero")
    c = {number(x, "t"): number(y, "c_w") for x, y in (items(q, "c", 2) for q in items(row["c"], "c", len(cert.c_w)))}
    need(set(c) == set(cert.c_w) and all(0 < c[x] <= cert.c_w[x] for x in c), "Z24", f"c_k <= c_w fails at k {index}")
    need(type(row["strip"]) is dict and set(row["strip"]) == {f.name for f in cert.families}, "both", f"the strip of a family is missing at k {index}")
    for name, s in row["strip"].items():
        fields(s, "strip", "near far pair sigma omega")
        need(0 <= number(s["near"], "near") < 1 and 0 <= number(s["far"], "far") < 1, "C7-h", f"the strip of {name} fails at k {index}")
        need(type(s["pair"]) is str and s["pair"] in cert.pairs, "cert", f"the strip of {name} at k {index} names no pair of the certificate")
        number(s["sigma"], "sigma"), number(s["omega"], "omega")
    return l, ubar, F, values


def mean(cert, cutoff, rows):
    """One loop over the orbits of the grid, one weight w/total for everything: <l>, <ubar>, <alpha>, <F>, <rho~>."""
    need(len(rows) == len(cert.orbits), "once", f"{len(rows)} results for {len(cert.orbits)} orbits")
    l = ubar = F = alpha = Fr(0)
    rho, used = np.zeros(len(cutoff.orbits), object), Fr(0)
    c4 = zone.claim(cert.c_w, cert.trial_t)                                   # at the t of section 4, not at that of a strip
    for index, ((_, weight), row) in enumerate(zip(cert.orbits, rows)):
        w = Fr(weight, cert.grid.total)
        l_k, ubar_k, F_k, values = read_row(row, cert, cutoff, index)
        a_k = zone.alpha(l_k, ubar_k, cert.U, cert.nu, (cert.trial_pair.a, cert.trial_pair.b), cert.trial_t, c4)
        l, ubar, F, alpha, used = l + w * l_k, ubar + w * ubar_k, F + w * F_k, alpha + w * a_k, used + w
        rho += weight * np.array(values, object)
    need(used == 1, "once", "the weights do not add up to 1")
    return l, ubar, F, alpha, [Fr(int(x), cert.grid.total * 2**zone.DENSITY_BITS) for x in rho]


def result(model, cert, cutoff, pairs, rows):
    """(Z27). pairs: name -> what was proven; rows: one result per orbit, in the order of the certificate. Returns the parts, scaled, and both ends in Ry."""
    need(set(pairs) == set(cert.pairs), "A1", "a pair (a, b) is not proven")
    for name, x in pairs.items():
        need(number(fields(x, "pair", "b")["b"], "b") <= cert.pairs[name].b, "A1", f"the proven b is larger than that of the pair {name}")
    l, ubar, F, alpha, rho = mean(cert, cutoff, rows)
    error = zone.distance(cutoff, rho, F, model.kappa)
    energy, density = cert.families
    box = {x: (p.a, p.b) for x, p in cert.box.items()}
    A_f = zone.aliasing(cert.grid, cert.N, box["energy"], energy.mu, energy.eta, cert.R_energy)
    B = zone.aliasing(cert.grid, cert.N, box["density"], density.mu, density.eta, cert.R_density, density.rel, density.t, zone.claim(cert.c_w, density.t))
    D = zone.self_energy(cutoff, model.kappa)
    low, high = zone.enclosure(cert.N, l, ubar, A_f, D, model.tau, error, alpha, B, model.unit)
    return {"low_ry": low, "high_ry": high, "l": l, "ubar": ubar, "alpha": alpha, "F": F, "error": error, "A_f": A_f, "B": B, "D": up(D), "tau": model.tau}


# --- the log --------------------------------------------------------------------------------------------------------------------------------------

def is_task(x):
    return type(x) is list and len(x) == 2 and (x[0] == "pair" and type(x[1]) is str or x[0] == "k" and type(x[1]) is int)


def seal(line):
    return hashlib.sha256(json.dumps(line, sort_keys=True).encode()).hexdigest()[:16]


class Log:
    """Append-only, one JSON object per line, bound to `key`, one writer. A torn last line is cut off. A file with content needs resume=True.
    Two valid lines with different results for one task are refused, here and in `add`: the file is not changed, and closed, which frees the lock."""

    def __init__(self, path, key, resume=False):
        self.path, self.key, self.done, self.unused, self.file = path, key, {}, 0, open(path, "a+b")
        try:
            fcntl.flock(self.file, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            self.file.close()
            raise SystemExit(f"{shown(path)} is in use by another run") from None
        self.file.seek(0)
        data = self.file.read()
        if data and not resume:
            self.file.close()
            raise SystemExit(f"(log) {shown(path)} is not empty: use --resume to take over its results, or give a new file")
        end = data.rfind(b"\n") + 1
        for raw in data[:end].splitlines():
            try:
                line = read_json(raw)
                good = line.pop("seal") == seal(line) and line["key"] == key and set(line) == {"key", "task", "out", "cpu_ms", "memory_mb"}
                good = good and is_task(line["task"]) and type(line["out"]) is dict and type(line["cpu_ms"]) is type(line["memory_mb"]) is int
            except (NotProven, KeyError, TypeError, AttributeError):
                good = False
            if good:
                self.keep(line)
            else:
                self.unused += 1
        self.file.truncate(end)                                               # only now: a refusal leaves the file as it was

    def keep(self, line):
        """One result per task. The same result again is accepted (time and memory may differ), another one is not."""
        task = json.dumps(line["task"])
        old = self.done.setdefault(task, line)
        if not same(old["out"], line["out"]):
            self.file.close()                                                 # nothing can be written after a refusal
            raise NotProven(f"(log) {self.path}: two different results for the task {task}, both with the right key and checksum. At least one "
                            "is wrong and nothing here tells which, so no result of this log is used. Start again with a new log")

    def add(self, task, out, cpu, memory):
        line = {"key": self.key, "task": task, "out": out, "cpu_ms": round(1000 * cpu), "memory_mb": memory}
        self.keep(line)                                                       # before it is written
        self.file.write((json.dumps({**line, "seal": seal(line)}) + "\n").encode())
        self.file.flush()
        os.fsync(self.file.fileno())

    def get(self, task):
        line = self.done.get(json.dumps(task))
        return None if line is None else line["out"]


# --- running ---------------------------------------------------------------------------------------------------------------------------------------

class Job:
    """The certificate and rho, each read once; the key belongs to these bytes and to the code that runs."""

    def __init__(self, certificate, rho):
        data, table = Path(certificate).read_bytes(), Path(rho).read_bytes()
        raw = read_json(data)
        need(type(raw) is dict, "cert", "not a JSON object")
        name = raw.get("model")
        need(type(name) is str and name in MODELS, "cert", f"no model {name!r}")
        self.key = LOADER.key(certificate=hashlib.sha256(data).hexdigest(), rho=hashlib.sha256(table).hexdigest())
        crystal, build = MODELS[name]
        self.cert = Certificate(data, crystal())
        self.model = build(table)
        need(self.model.N == self.cert.N, "X-N", "N of the certificate is not that of the crystal")     # also when every result comes from the log
        self.cutoff = zone.Cutoff(self.model.crystal, self.cert.rho_cut, self.model.pot.rho)

    def do(self, task, clock):
        kind, which = task
        return floor_of(self.model, self.cert, which, clock) if kind == "pair" else one_k(self.model, self.cert, which, self.cutoff, clock)


class Crashed(Exception):
    """An internal error in a worker process."""


def worker(job):
    """Tasks on stdin, answers on stdout, one JSON object per line; the first answer is the key."""
    answers, sys.stdout = sys.stdout, sys.stderr
    print(json.dumps({"key": job.key}), file=answers, flush=True)
    for raw in sys.stdin:
        task, clock, start = json.loads(raw), {}, time.process_time()
        try:
            out = {"out": job.do(task, clock)}
        except Exception as e:                                                # any error, of ours or of the imported code, proves nothing
            refusal = type(e).__name__ == "NotProven"                         # by name: each loaded copy of rhfpsp/kpoint.py has its own class
            out = {"failed" if refusal else "crashed": f"{type(e).__name__}: {e}"}
            if not refusal:
                traceback.print_exception(e)
        memory = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
        print(json.dumps({**out, "task": task, "cpu": f"{time.process_time() - start:.3f}", "memory": memory, "clock": {k: f"{v:.2f}" for k, v in clock.items()}}), file=answers, flush=True)


def work(args, key, log, tasks, say):
    """Up to `jobs` processes. A failed task does not stop the rest. Returns the failures. An exception in a thread, such as a refusal of
    the log, ends every process and is raised again here. A process that crashed does not stop the rest either, but then this raises Crashed."""
    todo, failed, crashed, lock, running, broken = queue.Queue(), [], [], threading.Lock(), [], []
    for x in tasks:
        if log.get(x) is None:
            todo.put(x)
    if todo.qsize() < len(tasks):
        say(f"{len(tasks) - todo.qsize()} of {len(tasks)} results taken from the log")

    def one():
        if todo.empty():
            return
        command = [sys.executable, str(Path(LOADER.root) / "rhfnband" / "check.py"), args.certificate, "--rho", args.rho, "--worker"]
        with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as p:
            with lock:
                running.append(p)
            try:
                serve(p)
            except BaseException as e:
                with lock:
                    broken.append(e)
                    for x in running:
                        x.kill()

    def serve(p):
        first = p.stdout.readline()
        known = first == json.dumps({"key": key}) + "\n"
        while known and not broken:
            try:
                task = todo.get_nowait()
            except queue.Empty:
                break
            p.stdin.write(json.dumps(task) + "\n")
            p.stdin.flush()
            raw = p.stdout.readline()
            x = json.loads(raw) if raw else {"task": task, "crashed": "the process ended"}
            if x["task"] != task:
                x = {"task": task, "crashed": "an answer to another task"}
            with lock:
                if broken:                                                    # nothing counts any more
                    break
                if "crashed" in x:
                    crashed.append(f"{task}: {shown(x['crashed'])}")
                    say(f"{task}: internal error, {shown(x['crashed'])}")
                elif "failed" in x:
                    failed.append((task, x["failed"]))
                    say(f"{task}: UNKNOWN, {shown(x['failed'])}")
                else:
                    log.add(task, x["out"], float(x["cpu"]), x["memory"])
                    say(f"{task}: proven, {x['cpu']} CPU s, {x['memory']} MB, {x['clock']}")
            if not raw:
                break
        if not known:
            changed = first.startswith('{"key": ') or p.wait() == 1           # 1: it could not read the certificate or rho, which this process could
            with lock:
                if changed:
                    failed.append(("worker", "it read other files than this process"))
                else:
                    crashed.append("a worker process did not start")
        p.stdin.close()
    threads = [threading.Thread(target=one) for _ in range(args.jobs)]
    for x in threads:
        x.start()
    for x in threads:
        x.join()
    if broken:
        raise broken[0]
    if crashed:
        raise Crashed("; ".join(crashed))
    return failed


def decimal(x, up):
    """The exact number x with 8 decimals, rounded up or down, in integers."""
    x = 10**8 * Fr(x)
    n = -(-x.numerator // x.denominator) if up else x.numerator // x.denominator
    whole, rest = divmod(abs(n), 10**8)
    return ("-" if n < 0 else "") + f"{whole}.{rest:08d}"


def main(argv=None):
    parser = Parser(description=__doc__.splitlines()[0])
    parser.add_argument("certificate")
    parser.add_argument("--rho", required=True)
    parser.add_argument("--log")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--jobs", type=int, choices=(1, 2), default=2)
    parser.add_argument("--only", nargs="+", help="k:INDEX or pair:NAME; no energy is printed, the verdict is UNKNOWN")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    say = lambda text: print(text, flush=True)
    try:
        job = Job(args.certificate, args.rho)
        if args.worker:
            return worker(job)
        if not args.log:
            parser.error("--log is required")
        tasks, each = job.cert.tasks(), "(one for each pair (a, b) and each k-point)"
        everything = len(tasks)
        if args.only:
            try:
                chosen = [[a, int(b) if a == "k" else b] for a, b in (x.split(":", 1) for x in args.only)]
            except ValueError:
                chosen = [None]
            need(all(x in tasks for x in chosen), "cert", "--only: no such task")
            tasks = [x for x in tasks if x in chosen]                         # each once, however often and in whatever spelling it was named
        say(f"What is computed:\n{job.model.about}")
        say(f"  - unit of the scaled numbers: u = {float(job.model.unit.mid()):.10g} Ry (rounded);")
        say("  - versions, part of the key: " + ", ".join(f"{name} {x}" for name, x in LOADER.versions.items()) + ".")
        say(ASSUMES)
        say(f"key {job.key}")
        log = Log(args.log, job.key, args.resume)
        if log.unused:
            say(f"{log.unused} lines of the log are of another certificate, rho or code, or damaged: not used")
        old = {kind: sum(x[0] == kind and log.get(x) is not None for x in tasks) for kind in ("pair", "k")}
        failed = work(args, job.key, log, tasks, say)
        reused = old["pair"] + old["k"]
        if failed:
            say(f"UNKNOWN: {len(failed)} of {len(tasks)} failed")
            return 1
        if args.only:
            say(f"UNKNOWN: only {len(tasks)} of {everything} results {each} was asked for ({len(tasks) - reused} computed in this run, {reused} taken from the log): no enclosure")
            return 1
        rows = [log.get(["k", i]) for i in range(len(job.cert.orbits))]
        need(all(x is not None for x in rows), "once", "a result is missing in the log")
        done = {name: log.get(["pair", name]) for name in job.cert.pairs if log.get(["pair", name]) is not None}
        out = result(job.model, job.cert, job.cutoff, done, rows)
    except NotProven as e:
        say(f"UNKNOWN: {shown(e)}")
        return 1
    except OSError as e:
        if e.filename is None or Path(e.filename) not in map(Path, filter(None, (args.certificate, args.rho, args.log))):
            raise
        print(f"{shown(e.filename)}: {e.strerror}", file=sys.stderr)
        return 1
    say("Parts of the sum, for information only. These are approximate values, rounded to nearest: they are NOT bounds.")
    for name, x in out.items():
        if not name.endswith("_ry"):
            say(f"  {name:6s} {float(x):+.10e}  (scaled, approximate, NOT a bound)")
    say(f"from an existing log, not computed again: {old['pair']} pairs, {old['k']} k-points")
    say(f"computed in this run: {len(job.cert.pairs) - old['pair']} pairs, {len(rows) - old['k']} k-points")
    found = f"{decimal(out['low_ry'], up=False)} <= E <= {decimal(out['high_ry'], up=True)} Ry per cell"
    if reused:
        say(f"the enclosure below exactly: [{out['low_ry']}, {out['high_ry']}]")
        say(f"UNKNOWN: {reused} of {everything} results {each} were taken from the log, not computed in this run. Given the assumptions above {found}, "
            "but this rests on the log too: a changed result with a new checksum is not found")
        return 1
    say(f"PROVEN, given the assumptions above: {found}")
    say(f"  exactly: [{out['low_ry']}, {out['high_ry']}]")
    return 0
