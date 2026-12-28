# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Check E_low <= E_inf <= E_high for reduced Hartree-Fock in fcc helium with a published local pseudopotential, over the full zone.

    uv run experiments/rhfpsp/check.py run CERTIFICATE LOG [--recompute]     # everything; can be killed and started again
    uv run experiments/rhfpsp/check.py trial CERTIFICATE LOG 18,18,18 ...    # only these k-points (integers over m), timed; no energy

E_inf is the infimum of the energy per cell over all states of the infinite crystal with the period of the lattice. The certificate
holds the model (lattice constant, parameters of the pseudopotential), a trial density rho, the grid m, the constants of the estimates
and, unless it is a draft, E_low and E_high. It holds NO trial vectors: this program finds them with a float eigensolver that is not
trusted (`Solver` in kpoint.py), and proves what it needs about whatever comes back. A bad vector costs width or gives UNKNOWN.

Steps, with the formulas of notes/rhf-local-psp.md (section 8 has the sum with all signs):
  1. the orbits of the grid under the 48 operations: every grid point in exactly one, sizes counted;
  2. (3)' for every pair (a, b) of the certificate, in the full space at k = 0, with the rho of the certificate (`kpoint.kinetic`);
  3. at one k of every orbit (`kpoint.check`): l <= lambda_1 <= ubar <= U, at most one level below nu, the density of the trial state;
     and c_w of (13)' at that k. So the gap (mu - g, mu + g) = (U, nu) is free on the whole grid;
  4. A_f, B (`strip_sum` of ../rhf3k/check.py), alpha, D(rho, rho), |rho~ - rho|, and (11)'.

The LOG is part of the trust base of `run`: the results of steps 2 and 3 are read from it and only the final sum is done anew. Every line
is bound by a hash to the model, rho, m, all parameters, and the source files of the checker; a line with another hash, or damaged, is not
used and its result is computed again. E_low, E_high and the description are not in the hash. The hash does not
cover the versions of Python and of the libraries, compiled files (.pyc) that do not match their sources, or changes in memory. And the
log is trusted: hash and seal find accidents, not forgery. `--recompute` uses nothing from an old log: it is renamed to LOG.old and a new
one is begun; it stops if a run is writing that log.

Trust base: that of kpoint.py (Python integers and Fractions, python-flint, numpy for integer arrays), json, and from ../rhf3k/check.py
the functions c_w_squared, shell_sum, strip_sum. No BLAS or LAPACK result is trusted. At most two processes. Exit status 0 only if both
bounds are VERIFIED.
"""
import argparse
import fcntl
import hashlib
import importlib.util
import json
import os
import platform
import resource
import sys
import threading
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as Fr
from itertools import permutations, product
from multiprocessing import get_context, parent_process
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


kpoint = load("rhfpsp_kpoint", HERE / "kpoint.py")
rhf3k = load("rhf3k_check", HERE.parent / "rhf3k" / "check.py")
import flint
import numpy as np
from flint import arb, ctx

need, ball, above, below, NotProven, Undecided = kpoint.need, kpoint.ball, kpoint.above, kpoint.below, kpoint.NotProven, rhf3k.Undecided
exact, integer, fields = rhf3k.exact, rhf3k.integer, rhf3k.fields
rhf3k.RADIUS = 20           # in this copy of the module: a longer explicit sum in (12) than there, for a smaller c_w; any value >= 7 is valid
FORMAT = "rhfpsp/1"
SOURCES = [Path(__file__), HERE / "kpoint.py", HERE / "estimate.py", *(HERE.parent / x / "check.py" for x in ("rhf3k", "rhf3", "band1"))]
ASSUMES = ("assumes: the model above, its parameters read as exact numbers: reduced Hartree-Fock, so no exchange or correlation; G = 0 "
           "dropped; states with the period of the lattice; a local pseudopotential. It is a model, not real helium")
VERSIONS = (f"Python {platform.python_version()}, numpy {np.__version__}, python-flint {flint.__version__}, "
            f"FLINT {flint.__FLINT_VERSION__}")                                # noted in the log for information, not checked
OPERATIONS = [(p, s) for p in permutations(range(3)) for s in product((1, -1), repeat=3)]                 # the 48 of the cube


# --- certificate ------------------------------------------------------------------------------------------------------------

def parse(cert):
    """The certificate with its numbers read exactly. ValueError if a field is missing, unknown or of the wrong type."""
    if type(cert) is not dict or not {"format", "model", "proof"} <= set(cert) <= {"format", "model", "proof", "description", "E_low", "E_high"}:
        raise ValueError("missing or unknown field in certificate")
    if cert["format"] != FORMAT:
        raise ValueError("unknown format")
    if ("E_low" in cert) != ("E_high" in cert):
        raise ValueError("a certificate has both E_low and E_high, or neither (a draft)")
    claim = tuple(exact(cert[x]) for x in ("E_low", "E_high") if x in cert)
    if claim and claim[0] > claim[1]:
        raise ValueError("E_low > E_high")
    model, c = cert["model"], cert["proof"]
    fields(model, ["kind", "lattice", "k", "a_bohr", "pairs_per_cell", "pseudopotential"])
    if [model[x] for x in ("kind", "lattice", "k")] != ["rhf-3d", "fcc", "full zone"] or integer(model["pairs_per_cell"], 1, 1) != 1:
        raise ValueError("this checker knows only rhf-3d, fcc, full zone, one pair per cell")
    fields(model["pseudopotential"], ["Z", "r", "C1", "C2"])
    psp = {name: exact(x) for name, x in model["pseudopotential"].items()}
    fields(c, ["grid", "g2", "far", "nu", "U", "count", "trial", "kinetic", "energy", "density", "vectors", "rho"])
    fields(c["count"], ["c", "E", "F"])
    fields(c["rho"], ["bits", "coefficients"])
    p = SimpleNamespace(claim=claim, a=exact(model["a_bohr"]), psp=psp, m=integer(c["grid"], 1, 100), g2=integer(c["g2"], 3, 10**4),
                        nu=exact(c["nu"]), U=exact(c["U"]), trial=integer(c["trial"], 1, 10**4), c=integer(c["count"]["c"], 0, 4),
                        E=integer(c["count"]["E"], 1, 10**4), F=integer(c["count"]["F"], 1, 10**4))
    p.far = integer(c["far"], p.g2, 10**5)                                     # the tail of the potential cannot be left out
    if p.a <= 0 or psp["r"] <= 0 or not p.U < p.nu:
        raise ValueError("need a > 0, r > 0 and U < nu")
    bits = integer(c["rho"]["bits"], 1, 200)
    p.rho = {tuple(map(int, G.split(" "))): Fr(integer(x, -2**(bits + 8), 2**(bits + 8)), 2**bits)
             for G, x in c["rho"]["coefficients"].items()}
    if len(p.rho) != len(c["rho"]["coefficients"]):
        raise ValueError("a coefficient of rho is given twice")
    if [" ".join(map(str, G)) for G in p.rho] != list(c["rho"]["coefficients"]):
        raise ValueError("the names of the coefficients of rho must be plain integers with one space between them")
    p.pairs = {}
    for row in c["kinetic"]:
        fields(row, ["a", "b", "E", "F"])
        a = exact(row["a"])
        if a in p.pairs or not 0 < a < 1:
            raise ValueError("need 0 < a < 1, each a once")
        p.pairs[a] = exact(row["b"]), integer(row["E"], 1, 10**4), integer(row["F"], 1, 10**4)
    for name, names in (("energy", ("a", "eta")), ("density", ("a", "eta", "t", "rel")), ("vectors", ("a", "t"))):
        fields(c[name], names)
        x = {key: exact(c[name][key]) for key in names}
        if x["a"] not in p.pairs or min(x.values()) <= 0:
            raise ValueError(f"{name}: need positive constants, and an a from the list of pairs that are proven")
        setattr(p, name, {**x, "b": p.pairs[x["a"]][0]})
    return p


def key(cert):
    """The hash that binds a result to everything it depends on."""
    data = {"model": cert["model"], "proof": cert["proof"], "radius": rhf3k.RADIUS,
            "sources": [hashlib.sha256(path.read_bytes()).hexdigest() for path in SOURCES]}
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


# --- the grid -----------------------------------------------------------------------------------------------------------------

def orbits(m):
    """One j per orbit, k = j/m, and the size of its orbit. From floats: `complete` decides."""
    ks, sizes = kpoint.estimate.grid(m)
    return [(tuple(round(x * m) for x in k), int(size)) for k, size in zip(ks, sizes)]


def complete(listed, m):
    """The orbits of the listed j under the 48 operations have the listed sizes, are disjoint, and fill the m^3 points of the grid."""
    seen = np.zeros(m**3, bool)
    for j, size in listed:
        kpoint.need_k(j, m)
        need(max(map(abs, j)) <= 2**40, "j is too large for 64-bit integers")   # the sums in `primitive` and `places` stay below 2^62
        images = np.array([[s[i] * j[p[i]] for i in range(3)] for p, s in OPERATIONS])
        need(((images - images[:, :1]) % 2 == 0).all(), f"{j}/{m} is not a point of the grid")
        n = kpoint.primitive(images) % m                                       # integer coordinates modulo m times the lattice
        places = np.unique((n[:, 0] * m + n[:, 1]) * m + n[:, 2])
        need(len(places) == size, f"the orbit of {j}/{m} has {len(places)} points, not {size}")
        need(not seen[places].any(), f"the orbit of {j}/{m} is counted twice")
        seen[places] = True
    need(seen.all() and sum(size for _, size in listed) == m**3, "an orbit of the grid is missing")


# --- units of work: exact numbers in, exact numbers out ------------------------------------------------------------------------

STATE = {}


def setup(cert, expected=None):
    """`expected`: the hash of the log. A worker loads the sources anew, so they may have changed since the run began."""
    if parent := parent_process():                                             # leave no process behind if the main one is killed
        threading.Thread(target=lambda: (parent.join(), os._exit(1)), daemon=True).start()
    p = parse(cert)
    STATE.update(p=p, pot=kpoint.Potential(p.rho, p.a, p.psp, p.g2, p.far), solver=None,
                 changed=expected is not None and key(cert) != expected)


def job(task):
    """('kinetic', a) or ('k', j) -> (task, reason for failure or None, results, CPU s, peak memory in GB)."""
    what, arg = task
    p, pot, start = STATE["p"], STATE["pot"], time.process_time()
    try:
        need(not STATE["changed"], "the source files of the checker changed during the run")
        if what == "kinetic":
            b, E, F = p.pairs[Fr(arg)]
            out = {"margin": str(kpoint.kinetic(pot, Fr(arg), b, E, F)["margin"])}
        else:
            out = one_k(p, pot, tuple(arg))
        why = None
    except (NotProven, Undecided) as e:
        why, out = str(e), None
    return task, why, out, round(time.process_time() - start, 2), round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 2)


def one_k(p, pot, j):
    STATE["solver"] = STATE["solver"] or kpoint.Solver(pot, p.trial)
    for tol in (1e-5, 1e-8):                                                   # a second attempt with a better vector
        try:
            try:
                x = STATE["solver"](j, p.m, tol=tol)
            except (np.linalg.LinAlgError, RuntimeError) as e:                 # LAPACK, ARPACK: this k is lost, not the run
                raise NotProven(f"the float eigensolver failed: {e}") from None
            out = kpoint.check(pot, j, p.m, x, p.trial, pairs=[(a, b) for a, (b, _, _) in p.pairs.items()], nu=p.nu, U=p.U,
                               c=p.c, E=p.E, F=p.F)
            break
        except NotProven as e:
            why = e
    else:
        raise why
    squares = rhf3k.c_w_squared(pot, tuple(Fr(i, p.m) for i in j), [p.density["t"], p.vectors["t"]])
    return {"l": str(below(out["l"])), "u": str(above(out["rayleigh"])), "margin": str(out["margin"]),
            "far": str(above(out["density_far"].sqrt())), "c_w^2": [str(above(x)) for x in squares], "density": out["density"]}


# --- the log --------------------------------------------------------------------------------------------------------------------

def result(pot, what, out):
    """The numbers of one result, read exactly. The seal shows that a line is what was written, not that it makes sense: a float here would
    enter the sum, a negative norm would shrink it, and a short or long density would be cut to the length of the others."""
    try:
        fields(out, ["margin"] if what == "kinetic" else ["l", "u", "margin", "far", "c_w^2", "density"])
        x = {name: exact(out[name]) for name in out if name not in ("c_w^2", "density")}
        good = x["margin"] >= 0
        if what == "k":
            squares, density = out["c_w^2"], out["density"]
            good = good and type(squares) is list and len(squares) == 2 and type(density) is list and len(density) == len(pot.orbits)
            x["c_w^2"], x["density"] = [exact(c) for c in squares], [integer(d, -2**62, 2**62) for d in density]    # |rho_G| <= 2, in 2^-60
            good = good and x["l"] <= x["u"] and x["far"] >= 0 and min(x["c_w^2"]) > 0
    except (ValueError, TypeError, ZeroDivisionError) as e:
        raise NotProven(f"a result in the log cannot be read: {e}") from None
    need(good, "a result in the log is out of range")
    return x


def seal(line):
    return hashlib.sha256(json.dumps(line, sort_keys=True).encode()).hexdigest()[:16]


def lock(file, path):
    """Makes this process the one writer, for as long as `file` is open. Another run may have moved the file away before it was locked."""
    try:
        fcntl.flock(file, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if os.path.samestat(os.fstat(file.fileno()), os.stat(path)):
            return file
    except OSError:
        pass
    file.close()
    raise SystemExit(f"{path} is in use by another run")


class Log:
    """Append-only, one JSON object per line, one writer. A torn last line is cut off when the file is opened."""

    def __init__(self, path, key, recompute=False):
        self.key, self.done, self.unused = key, {}, 0
        self.file = self.begin(path) if recompute else lock(open(path, "a+b"), path)
        self.file.seek(0)
        data = self.file.read()
        end = data.rfind(b"\n") + 1
        self.file.truncate(end)
        for raw in data[:end].splitlines():
            try:
                line = json.loads(raw)
                good = line.pop("seal") == seal(line) and line["key"] == key
            except (ValueError, KeyError, TypeError, AttributeError):
                good = False
            if good:
                self.done.setdefault(self.name(line["task"]), line)
            else:
                self.unused += 1

    @staticmethod
    def begin(path):
        """A new, empty log. An old one is renamed to LOG.old, unless a run is writing it; it stays locked until the new one is."""
        backup, old = f"{path}.old", None
        try:
            if os.path.exists(path):
                old = lock(open(path, "r+b"), path)
                if os.path.exists(backup) and os.path.samefile(path, backup):              # rename would do nothing, or lose the data
                    raise SystemExit(f"{path} and {backup} are the same file: remove one of the two names, or give a new log")
                os.replace(path, backup)
            try:
                return lock(open(path, "x+b"), path)
            except FileExistsError:
                raise SystemExit(f"{path} exists again, or is a broken link: another program made it. Nothing was read from it. An old "
                                 f"log, if there was one, is now {backup}") from None
        finally:
            if old:
                old.close()

    @staticmethod
    def name(task):
        return json.dumps(task)

    def add(self, task, out, cpu, memory):
        line = {"key": self.key, "task": task, "out": out, "cpu_s": cpu, "memory_gb": memory, "versions": VERSIONS}
        self.done[self.name(task)] = json.loads(json.dumps(line))
        self.file.write((json.dumps({**line, "seal": seal(line)}) + "\n").encode())
        self.file.flush()
        os.fsync(self.file.fileno())

    def get(self, *task):
        return self.done.get(self.name(task))


def work(cert, log, tasks, jobs, out):
    """Does what is not in the log. Returns the failures, after everything else has been tried and logged."""
    todo, failed, start = [t for t in tasks if not log.get(*t)], [], time.time()
    if len(todo) < len(tasks):
        out(f"{len(tasks) - len(todo)} of {len(tasks)} results taken from the log")
    if not todo:
        return failed

    def collect(results):
        for i, (task, why, data, cpu, memory) in enumerate(results, 1):
            if why:
                failed.append(f"{task[0]} {task[1]}: {why}")
                out(f"NOT PROVEN {failed[-1]}")
            else:
                log.add(task, data, cpu, memory)
            if i % 50 == 0:
                out(f"   {i} of {len(todo)}, {time.time() - start:.0f} s")

    if jobs == 0:                                                              # in this process, for tests
        setup(cert, log.key)
        collect(map(job, todo))
    else:
        with ProcessPoolExecutor(min(jobs, 2), get_context("spawn"), setup, (cert, log.key)) as pool:
            collect(f.result() for f in as_completed([pool.submit(job, t) for t in todo]))
    return failed


# --- the sum --------------------------------------------------------------------------------------------------------------------

def enclosure(p, pot, listed, results):
    """(11)' for V: proven lower and upper bound on E_inf in Ry and the terms. `results`: for each listed orbit, what `one_k` found."""
    complete(listed, p.m)
    need(len(results) == len(listed), "need a result for every orbit")
    results = [result(pot, "k", r) for r in results]
    weights = [Fr(size, p.m**3) for _, size in listed]
    ls, us = [r["l"] for r in results], [r["u"] for r in results]
    need(all(l <= u <= p.U for l, u in zip(ls, us)), "gap: a level is not proven to be at most U")

    mu, g = ball((p.nu + p.U) / 2), ball((p.nu - p.U) / 2)                     # one level <= mu - g, the others >= mu + g
    grid = SimpleNamespace(unit=pot.unit, m=p.m, pairs=1)
    energy, density, vectors = ({name: ball(x) for name, x in d.items()} for d in (p.energy, p.density, p.vectors))
    c_density, c_vectors = (ball(max(r["c_w^2"][i] for r in results)).sqrt() for i in (0, 1))
    A = rhf3k.strip_sum(grid, mu, g, **energy)                                                             # (7)'
    B = c_density / density["rel"] * rhf3k.strip_sum(grid, mu, g, **density)                                # (8)'
    a, t, M = vectors["a"], vectors["t"], mu + vectors["b"]
    beta, tau = ((g + M) / a + t) / g, (M - g) / a + t
    need(tau > 0, "tau of (9)' is not positive")
    alpha = arb(0)
    for w, l, u in zip(weights, ls, us):
        e = ball(u - l)
        alpha += ball(w) * 2 * c_vectors * (beta * e + 2 * (beta * tau * e).sqrt())                         # (9)'

    def norm(x):
        """Dual norm of coefficients given per orbit."""
        n2 = [sum(i * i for i in G) for G in pot.orbits]
        return (pot.kappa * ball(sum(int(s) * y * y / k for s, y, k in zip(pot.sizes, x, n2)))).sqrt()

    rho = [p.rho.get(G, Fr(0)) for G in pot.orbits]
    mean = [sum(w * x for w, x in zip(weights, column)) / 2**60 for column in zip(*(r["density"] for r in results))]
    near, rounding = norm([x - y for x, y in zip(mean, rho)]), norm([Fr(1, 2**61)] * len(rho))
    far = ball(sum(w * r["far"] for w, r in zip(weights, results)))
    mismatch, hartree = near + rounding + far, norm(rho)**2 / 2
    low, high = (ball(sum(w * x for w, x in zip(weights, xs))) for xs in (ls, us))
    terms = {"4A_f": 4 * A, "(|rho~-rho| + alpha + 2B)^2/2": (mismatch + alpha + 2 * B)**2 / 2, "2<u-l>": 2 * (high - low), "4 tau": 4 * pot.tau}
    detail = {"2<l>": 2 * low, "2<u>": 2 * high, "D(rho,rho)/2": hartree, "|rho~-rho|": mismatch, "beyond the cutoff": far, "alpha": alpha,
              "2B": 2 * B, "c_w": c_density.max(c_vectors)}
    lower = 2 * low - 2 * A - hartree - 2 * pot.tau
    upper = 2 * high + 2 * A - hartree + terms["(|rho~-rho| + alpha + 2B)^2/2"] + 2 * pot.tau
    return below(lower), above(upper), terms, detail


def decimal(x, digits=8, up=False):
    """A decimal that is at most x, or at least x."""
    n = x.numerator * 10**digits
    n = -(-n // x.denominator) if up else n // x.denominator
    return f"{'-' if n < 0 else ''}{abs(n) // 10**digits}.{abs(n) % 10**digits:0{digits}d}"


def describe(low, up, terms, detail):
    """The width and every number behind it, each rounded away from what it bounds. D(rho, rho) enters both bounds: an interval."""
    show = kpoint.show
    rest = {name: show(x, 5, up=name != "2<l>") for name, x in detail.items() if name != "D(rho,rho)/2"}
    rest["D(rho,rho)/2"] = " to ".join(show(detail["D(rho,rho)/2"], 8, up=up) for up in (False, True))
    return (f"width {show(up - low, 4, up=True)} = " + "; ".join(f"{name} {show(x, 5, up=True)}" for name, x in terms.items())
            + "\nwith " + "; ".join(f"{name} {x}" for name, x in rest.items()))


def point(r):
    """What is proven at one k, from its result in the log: l down, u and u - l up, margin down, c_w up."""
    l, u, show = Fr(r["l"]), Fr(r["u"]), kpoint.show
    return (f"lambda_1 in [{decimal(l, 9)}, {decimal(u, 9, True)}], u - l {show(u - l, up=True)}, margin {show(Fr(r['margin']), up=False)} u, "
            "c_w " + ", ".join(show(ball(Fr(x)).sqrt(), 4, up=True) for x in r["c_w^2"]))


# --- command line ---------------------------------------------------------------------------------------------------------------

def summary(log, tasks, out):
    """The results in use, from the log, and the versions that made them. CPU time and memory are diagnostics,
    rounded to nearest; the margin is a bound, rounded down."""
    for what in ("kinetic", "k"):
        lines = [log.get(*t) for t in tasks if t[0] == what and log.get(*t)]
        if lines:
            cpu = [x["cpu_s"] for x in lines]
            out(f"{what}: {len(lines)} results, {sum(cpu):.0f} CPU s, mean {np.mean(cpu):.2f}, largest {max(cpu):.2f}; peak memory "
                f"{max(x['memory_gb'] for x in lines)} GB; smallest margin {kpoint.show(min(Fr(x['out']['margin']) for x in lines), up=False)} u")
    for versions in sorted({x["versions"] for t in tasks if (x := log.get(*t))}):
        out(f"computed with {versions}")


def check(cert, path, jobs=2, recompute=False, out=print):
    """Returns the verdicts on E_low and E_high, and the enclosure (or None)."""
    p, start = parse(cert), time.time()
    out(f"model: {json.dumps(cert['model'], sort_keys=True)}\n{ASSUMES}")
    log = Log(path, key(cert), recompute)
    if log.unused:
        out(f"{log.unused} lines of the log do not belong to this certificate and checker, or are damaged: not used")
    tasks = [("kinetic", str(a)) for a in p.pairs]
    try:
        listed = orbits(p.m)
        complete(listed, p.m)
        begin = time.process_time()
        pot = kpoint.Potential(p.rho, p.a, p.psp, p.g2, p.far)
        once = time.process_time() - begin
        ks = [("k", list(j)) for j, _ in listed]
        failed = work(cert, log, tasks, min(jobs, 1), out)                     # one at a time: up to 2.4 GB each
        failed = failed or work(cert, log, ks, jobs, out)
        for task in tasks + ks:
            if line := log.get(*task):
                result(pot, task[0], line["out"])
        summary(log, tasks + ks, out)
        need(not failed, f"{len(failed)} results are not proven, the first: {(failed or [''])[0]}")
        begin = time.process_time()
        low, up, terms, detail = enclosure(p, pot, listed, [log.get(*t)["out"] for t in ks])
        out(f"global part: {once:.1f} CPU s for the potential and its tail, {time.process_time() - begin:.1f} CPU s for the sum")
    except (NotProven, Undecided, ZeroDivisionError) as e:
        out(f"UNKNOWN  both bounds: {e}")
        return ("UNKNOWN", "UNKNOWN"), None
    finally:
        log.file.close()
    out(f"proven: for every real k exactly one level of -Laplacian + V^c + V_rho lies below mu = {(p.nu + p.U) / 2} Ry")
    out(f"PROVEN   {decimal(low)} <= E_inf <= {decimal(up, up=True)} Ry per cell   ({p.m}^3 k-grid, {len(listed)} orbits)")
    out(f"{describe(low, up, terms, detail)}\ntime {time.time() - start:.0f} s")
    if not p.claim:
        out("DRAFT: the certificate claims no energy")
        return ("DRAFT", "DRAFT"), (low, up)
    E_low, E_high = p.claim
    verdicts = ("VERIFIED" if E_low <= low else "REFUTED" if E_low > up else "UNKNOWN",
                "VERIFIED" if up <= E_high else "REFUTED" if E_high < low else "UNKNOWN")
    out(f"{verdicts[0]:8} E_inf >= {cert['E_low']} Ry per cell\n{verdicts[1]:8} E_inf <= {cert['E_high']} Ry per cell")
    return verdicts, (low, up)


def trial(cert, path, js, out=print):
    """Some k-points only, with what each one costs. The results go into the log and count for a later run."""
    p, listed = parse(cert), dict(orbits(parse(cert).m))
    if not js or not all(j in listed for j in js):
        raise ValueError("give k-points from the list of orbits: integers j1,j2,j3 with k = j/m")
    log = Log(path, key(cert))
    out("NO ENERGY is proven here. What is proven at these k-points holds if (3)' does, for the pairs "
        + ", ".join(f"({a}, {b})" for a, (b, _, _) in p.pairs.items()))
    failed = work(cert, log, [("k", list(j)) for j in js], 1, out)
    for j in js:
        if line := log.get("k", list(j)):
            out(f"k = {','.join(str(Fr(i, p.m)) for i in j)} ({listed[j]} points): {point(line['out'])}; "
                f"{line['cpu_s']} CPU s, {line['memory_gb']} GB")
    summary(log, [("k", list(j)) for j in js], out)
    log.file.close()
    return not failed


def main():
    parser = argparse.ArgumentParser(description="See the docstring.")
    parser.add_argument("what", choices=["run", "trial"])
    parser.add_argument("certificate")
    parser.add_argument("log")
    parser.add_argument("k", nargs="*", help="for trial: j1,j2,j3")
    parser.add_argument("--recompute", action="store_true", help="use nothing from an old log")
    args = parser.parse_args()
    if args.what == "run" and args.k:
        parser.error("run takes no k-points: it does the full zone")
    if args.what == "trial" and args.recompute:
        parser.error("trial has no --recompute: give a new log")
    say = lambda s: print(s, flush=True)
    try:
        cert = json.loads(Path(args.certificate).read_text())
        if args.what == "trial":
            return 0 if trial(cert, args.log, [tuple(map(int, k.split(","))) for k in args.k], say) else 1
        verdicts, _ = check(cert, args.log, recompute=args.recompute, out=say)
    except (ValueError, KeyError, TypeError, AttributeError, OSError) as e:
        say(f"MALFORMED {type(e).__name__}: {e}")
        return 1
    return 0 if verdicts == ("VERIFIED", "VERIFIED") else 1


if __name__ == "__main__":
    sys.exit(main())
