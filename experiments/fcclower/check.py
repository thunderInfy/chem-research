# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Check a lower bound L <= E_inf for reduced Hartree-Fock in fcc helium with a published local pseudopotential, with the direct strip bound.

    uv run experiments/fcclower/check.py run CERTIFICATE LOG             # everything; can be killed and started again
    uv run experiments/fcclower/check.py pilot CERTIFICATE LOG 0 17 ...  # only these orbits (positions in the certificate), timed; no energy

E_inf is the infimum of the energy per cell over the states of the infinite crystal that have the period of the lattice, one pair per cell. The
chain of inequalities, and where each hypothesis is verified, are in notes/fcc-lower-strip.md:

    L = 2<l> - 2 A_f - D(rho, rho)/2 - 2 tau.

The certificate holds the model, a trial density rho, the grid m, one half-width eta of the strip, one mu for the energy, the constants of the
proofs, and for every orbit of the grid its size and the parameters (mu, a, sigma, u) of the lemma. NOTHING in it is trusted: a bad value makes the
checker refuse or makes L worse. It holds no trial vectors. A float eigensolver that is not trusted finds them (`Solver` in ../rhfpsp/kpoint.py).

  1. the orbits: with their sizes they are the whole grid, every point once (`complete` of ../rhfpsp/check.py);
  2. (3)' for each pair (a, b), in the full space at k = 0 (`kpoint.kinetic`);
  3. at one k of each orbit, with ONE integer vector x: `kpoint.check` proves l <= lambda_1 <= Lambda and (7), and `strip` proves (S) at v = eta^2
     and at v = 0 with the parameters of the orbit, and at v = 0 with the common mu;
  4. the box of Lemma 2, A_f, D(rho, rho), tau and the sum. |rho~ - rho| is reported; no step of the lower bound needs it.

Anything that is not decided is a refusal. `run` takes over the results in the LOG. Its hash and checksums find accidents, not a forgery: a bound for
which one result was taken over rests on the log too and is not called proven. Trust base: that of ../rhfpsp/check.py. One process.
The slack that is printed is a float diagnostic, relative and not in Ry; it is not certified.

Exit codes: 0 proven: a bound, every result computed in this run, the pairs (a, b) included, and a claimed E_low is VERIFIED; 1 not: no bound, also with
`pilot`, or a bound with results from the log, or a claimed E_low above the bound; 2 malformed certificate, usage.
"""
import argparse
import hashlib
import importlib.util
import json
import os
import resource
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).parent
spec = importlib.util.spec_from_file_location("fcclower_rhfpsp_check", HERE.parent / "rhfpsp" / "check.py")
psp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(psp)
import numpy as np
from flint import arb

kpoint, rhf3k = psp.kpoint, psp.rhf3k
need, ball, above, below, NotProven, Undecided = psp.need, psp.ball, psp.above, psp.below, psp.NotProven, psp.Undecided
exact, integer, fields, show = psp.exact, psp.integer, psp.fields, kpoint.show
FORMAT = "fcclower/1"
SOURCES = [Path(__file__), *psp.SOURCES]
SHELLS = 4                  # shells of |K|^2 per unit in the Gram matrix


# --- certificate ------------------------------------------------------------------------------------------------------------

def unique(pairs):
    out = dict(pairs)
    if len(out) != len(pairs):
        raise ValueError("a name is given twice")
    return out


def read(path):
    return json.loads(Path(path).read_text(), object_pairs_hook=unique)


def parse(cert):
    """The certificate with its numbers read exactly. ValueError if a field is missing, unknown or of the wrong type."""
    if type(cert) is not dict or not {"format", "model", "proof"} <= set(cert) <= {"format", "model", "proof", "description", "E_low"}:
        raise ValueError("missing or unknown field in certificate")
    if cert["format"] != FORMAT:
        raise ValueError("unknown format")
    model, c = cert["model"], cert["proof"]
    fields(model, ["kind", "lattice", "k", "a_bohr", "pairs_per_cell", "pseudopotential"])
    if [model[x] for x in ("kind", "lattice", "k")] != ["rhf-3d", "fcc", "full zone"] or integer(model["pairs_per_cell"], 1, 1) != 1:
        raise ValueError("this checker knows only rhf-3d, fcc, full zone, one pair per cell")
    fields(model["pseudopotential"], ["Z", "r", "C1", "C2"])
    fields(c, ["grid", "g2", "far", "nu", "U", "mu", "eta", "count", "trial", "kinetic", "rho", "orbits"])
    fields(c["count"], ["c", "E", "F"])
    fields(c["rho"], ["bits", "coefficients"])
    p = SimpleNamespace(claim=exact(cert["E_low"]) if "E_low" in cert else None, a=exact(model["a_bohr"]),
                        psp={name: exact(x) for name, x in model["pseudopotential"].items()}, m=integer(c["grid"], 1, 100),
                        g2=integer(c["g2"], 3, 10**4), nu=exact(c["nu"]), U=exact(c["U"]), mu=exact(c["mu"]), eta=exact(c["eta"]),
                        trial=integer(c["trial"], 1, 10**4), c=integer(c["count"]["c"], 0, 4), E=integer(c["count"]["E"], 1, 10**4),
                        F=integer(c["count"]["F"], 1, 10**4))
    p.far = integer(c["far"], p.g2, 10**5)                                     # the tail of the potential cannot be left out
    if p.a <= 0 or p.psp["r"] <= 0 or not p.U < p.nu or p.eta <= 0:
        raise ValueError("need a > 0, r > 0, eta > 0 and U < nu")
    bits = integer(c["rho"]["bits"], 1, 200)
    p.rho = {tuple(map(int, G.split(" "))): Fr(integer(x, -2**(bits + 8), 2**(bits + 8)), 2**bits) for G, x in c["rho"]["coefficients"].items()}
    if [" ".join(map(str, G)) for G in p.rho] != list(c["rho"]["coefficients"]):
        raise ValueError("the names of the coefficients of rho must be plain integers with one space between them")
    p.pairs = {}
    for row in c["kinetic"]:
        fields(row, ["a", "b", "E", "F"])
        a = exact(row["a"])
        if a in p.pairs or not 0 < a < 1:
            raise ValueError("need 0 < a < 1, each a once")
        p.pairs[a] = exact(row["b"]), integer(row["E"], 1, 10**4), integer(row["F"], 1, 10**4)
    if not p.pairs or type(c["orbits"]) is not list or not c["orbits"]:
        raise ValueError("need a pair (a, b) and a list of orbits")
    p.orbits = []
    for row in c["orbits"]:
        fields(row, ["j", "size", "strip", "energy"])
        if type(row["j"]) is not list or len(row["j"]) != 3:
            raise ValueError("j needs three integers")
        fields(row["strip"], ["mu", "a", "sigma", "u"])
        fields(row["energy"], ["a", "sigma", "u"])                             # its mu is the common one
        p.orbits.append(SimpleNamespace(j=tuple(integer(x, -2**20, 2**20) for x in row["j"]), size=integer(row["size"], 1, 48),
                                        strip={k: exact(x) for k, x in row["strip"].items()},
                                        energy={"mu": p.mu, **{k: exact(x) for k, x in row["energy"].items()}}))
    return p


def key(cert):
    """The hash that binds a result to all it depends on, except the parameters of its own orbit: those are in the name of its task."""
    data = {"model": cert["model"], "proof": {k: x for k, x in cert["proof"].items() if k != "orbits"},
            "sources": [hashlib.sha256(path.read_bytes()).hexdigest() for path in SOURCES]}
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


# --- the lemma ----------------------------------------------------------------------------------------------------------------

def covering_radius(unit, m):
    """h: every real k has a point of the m^3 grid (a bcc lattice) within it."""
    return (5 * unit).sqrt() / (2 * m)


def chord(pairs, a):
    """b with (3)' for this a: an average of two pairs that are proven."""
    known = sorted((x, y[0]) for x, y in pairs.items())
    for (a1, b1), (a2, b2) in zip(known, known[1:] or known):
        if a1 <= a <= a2:
            return b1 if a1 == a2 else b1 + (b2 - b1) * (a - a1) / (a2 - a1)
    raise NotProven(f"(3)': a = {a} is not between two pairs that are proven")


def moments(j, m, G, t, x):
    """Exact sums over the trial vector x (integers, not normalised). With n = mK, S0 = sum x^2, S1 = sum x^2 n: S0, S1 and for each shell
    of |K|^2 its smallest m^2 |K|^2 and sum x^2 (S0 n_i - S1_i)(S0 n_j - S1_j), which is S0^2 times the weight of Q(2D_i)x, Q(2D_j)x in it."""
    n = m * G.astype(object) + np.array(j, object)
    need(((n**2).sum(1) == t.astype(object)).all(), "|K|^2 and K do not fit")
    w = x.astype(object)**2
    S0, S1 = int(w.sum()), [int(s) for s in (w[:, None] * n).sum(0)]
    need(S0 > 0, "the trial vector is zero")
    d = S0 * n - np.array(S1, object)
    _, first, shell = np.unique(t * SHELLS // (m * m), return_index=True, return_inverse=True)
    edges = np.full(len(first), np.iinfo(np.int64).max)
    np.minimum.at(edges, shell.ravel(), t)
    parts = {}
    for i in range(3):
        for k in range(i, 3):
            total = np.zeros(len(first), object)
            np.add.at(total, shell.ravel(), w * d[:, i] * d[:, k])
            parts[i, k] = total.tolist()
    return SimpleNamespace(S0=S0, S1=S1, m=m, edges=edges.tolist(), parts=parts)


def strip(unit, h, moments, top, nu, v, mu, a, b, sigma, u):
    """Proves the conditions of the lemma of notes/direct-strip.md for N = 1, no projectors, rel = 0, at this v (eta^2 or 0), or raises
    NotProven. top: an upper bound on Lambda. Everything in Ry and bohr. Returns balls, for comparisons."""
    mu_, nu_, a_, b_, sigma_, u_ = map(ball, (mu, nu, a, b, sigma, u))
    need(0 <= sigma <= 1 and u > 0 and a > 0, "the lemma needs 0 <= sigma <= 1, u > 0, a > 0")
    need(mu < nu and top < mu_, "Lambda < mu < nu is not proven")
    need(v >= 0 and h >= 0, "need v >= 0 and h >= 0")
    alpha1 = sigma_ * a_ - h / u_.sqrt()
    alpha0 = (1 - sigma_) * nu_ - sigma_ * b_ - mu_ - v - h * u_.sqrt()        # Q: the imaginary shift lowers H, which hurts here
    P0 = mu_ - top + v - h * h                                                 # P: and helps here
    need(alpha1 >= 0, "alpha_1 >= 0 is not proven")
    need(alpha0 > 0, "alpha_0 > 0 is not proven")
    need(P0 > 0, "P_0 > 0 is not proven")
    s, m = moments, moments.m
    real = h * 2 * unit.sqrt() * ball(sum(x * x for x in s.S1)).sqrt() / (m * s.S0)            # h |<2D>|
    weights = [4 * unit / (alpha0 + alpha1 * unit * ball(Fr(e, m * m))) for e in s.edges]
    gram = {ik: sum((w * ball(Fr(y, s.S0**3 * m * m)) for w, y in zip(weights, part) if y), arb(0)) for ik, part in s.parts.items()}
    room = P0 - real
    need(room > 0, "(S): the real shift alone is not proven to fit")
    # v lambda_max(gram) < room: room - v gram is positive definite, by its leading minors
    A = [[(room if i == k else 0) - v * gram[min(i, k), max(i, k)] for k in range(3)] for i in range(3)]
    two = A[0][0] * A[1][1] - A[0][1]**2
    three = A[2][2] * two - A[0][0] * A[1][2]**2 - A[1][1] * A[0][2]**2 + 2 * A[0][1] * A[1][2] * A[0][2]
    need(A[0][0] > 0 and two > 0 and three > 0, "(S) is not proven")
    return SimpleNamespace(alpha0=alpha0, alpha1=alpha1, P0=P0, real=real, gram=gram)


def slack(s, v):
    """1 minus the left side of (S), to nearest: a diagnostic, nothing is proven by it."""
    M = np.array([[float(s.gram[min(i, k), max(i, k)].mid()) for k in range(3)] for i in range(3)])
    return 1 - (float(s.real.mid()) + float(ball(v).mid() if isinstance(v, Fr) else v.mid()) * np.linalg.eigvalsh(M)[-1]) / float(s.P0.mid())


def box(pairs, h, eta, mu):
    """Lemma 2 of notes/direct-strip.md with d1 = r = rel = 0: half the diagonal of a box that holds the lowest level at every k0 + x + iy, |x| <= h,
    |y| <= eta, from above. mu: the largest one in use. Each proven pair gives a box; the smallest counts."""
    out = []
    for a, (b, *_) in pairs.items():
        A, B = ball(a), ball(b) + eta**2
        if A > 0 and mu + B >= 0:
            w = (h + (h * h + A * (mu + B)).sqrt()) / A
            low, imaginary = -B - h * h / A, 2 * eta * (w + h)
            out.append(above((((mu - low) / 2)**2 + imaginary**2).sqrt()))
    need(out, "Lemma 2: no pair with mu + b + eta^2 >= 0")
    return ball(min(out))


# --- units of work: exact numbers in, exact numbers out ------------------------------------------------------------------------

class Work:
    def __init__(self, cert):
        self.p = p = parse(cert)
        self.pot, self.solver = kpoint.Potential(p.rho, p.a, p.psp, p.g2, p.far), None
        self.h, self.v = covering_radius(self.pot.unit, p.m), ball(p.eta)**2

    def tasks(self):
        """The name of a task holds all that is special to it, so a result for other parameters is never taken for it."""
        name = lambda d: {k: str(x) for k, x in d.items()}
        return ([("kinetic", str(a)) for a in self.p.pairs],
                [("k", {"j": list(o.j), "strip": name(o.strip), "energy": name(o.energy)}) for o in self.p.orbits])

    def kinetic(self, a):
        return {"margin": str(kpoint.kinetic(self.pot, a, *self.p.pairs[a])["margin"])}

    def vector(self, j, tol):
        self.solver = self.solver or kpoint.Solver(self.pot, self.p.trial)
        try:
            return self.solver(j, self.p.m, tol=tol)
        except (np.linalg.LinAlgError, RuntimeError) as e:                     # LAPACK, ARPACK: this k is lost, not the run
            raise NotProven(f"the float eigensolver failed: {e}") from None

    def lemma(self, orbit, x, top):
        """(S) with the parameters of the orbit at v = eta^2 and 0, and with the common mu at 0."""
        p, pot = self.p, self.pot
        s = moments(orbit.j, p.m, *kpoint.waves(orbit.j, p.m, p.trial), x)
        out = {}
        for name, c, v in (("eta", orbit.strip, self.v), ("zero", orbit.strip, arb(0)), ("energy", orbit.energy, arb(0))):
            try:
                out[name] = strip(pot.unit, self.h, s, top, p.nu, v, c["mu"], c["a"], chord(p.pairs, c["a"]), c["sigma"], c["u"])
            except NotProven as e:
                raise NotProven(f"{name}: {e}") from None
        return out

    def one_k(self, orbit):
        p = self.p
        x = self.vector(orbit.j, 1e-5)
        out = kpoint.check(self.pot, orbit.j, p.m, x, p.trial, pairs=[(a, b) for a, (b, *_) in p.pairs.items()], nu=p.nu, U=p.U, c=p.c, E=p.E, F=p.F)
        lemma = self.lemma(orbit, x, out["rayleigh"])                          # the same x as in (7)
        return {"l": str(below(out["l"])), "top": str(above(out["rayleigh"])), "margin": str(out["margin"]),
                "far": str(above(out["density_far"].sqrt())), "density": out["density"],
                "slack": [f"{slack(lemma[name], v):.6f}" for name, v in (("eta", self.v), ("zero", arb(0)), ("energy", arb(0)))]}


def result(pot, what, out, U):
    """The numbers of one result, read exactly. U: no Rayleigh quotient may be above it."""
    try:
        fields(out, ["margin"] if what == "kinetic" else ["l", "top", "margin", "far", "density", "slack"])
        x = {name: exact(out[name]) for name in out if name not in ("density", "slack")}
        good = x["margin"] >= 0
        if what == "k":
            x["density"] = [integer(d, -2**62, 2**62) for d in out["density"]]
            good = good and x["l"] <= x["top"] and x["far"] >= 0 and len(x["density"]) == len(pot.orbits)
    except (ValueError, TypeError, ZeroDivisionError) as e:
        raise NotProven(f"a result in the log cannot be read: {e}") from None
    need(good, "a result in the log is out of range")
    need(what == "kinetic" or x["top"] <= U, "a result in the log has its Rayleigh quotient above U")
    return x


class Log(psp.Log):
    """That of ../rhfpsp/check.py; two results for one task are a refusal, also if the names inside the task have another order."""

    @staticmethod
    def name(task):
        return json.dumps(task, sort_keys=True)

    def __init__(self, path, key):
        super().__init__(path, key)
        self.file.seek(0)
        names = []
        for raw in self.file.read().splitlines():
            try:
                line = json.loads(raw)
                if line.pop("seal") == psp.seal(line) and line["key"] == key:
                    names.append(self.name(line["task"]))
            except (ValueError, KeyError, TypeError, AttributeError):
                pass
        if len(names) != len(set(names)):
            self.file.close()
            raise NotProven("the log has two results for one task")
        self.file.seek(0, os.SEEK_END)


# --- the sum --------------------------------------------------------------------------------------------------------------------

def lower_end(p, pot, results):
    """L and its terms. `results`: for each orbit of the certificate, in its order, what `one_k` proved."""
    need(len(results) == len(p.orbits), "need a result for every orbit")
    psp.complete([(o.j, o.size) for o in p.orbits], p.m)
    results = [result(pot, "k", r, p.U) for r in results]
    weights = [Fr(o.size, p.m**3) for o in p.orbits]
    h, eta = covering_radius(pot.unit, p.m), ball(p.eta)
    half = box(p.pairs, h, eta, ball(max(p.mu, *(o.strip["mu"] for o in p.orbits))))
    A_f = half * rhf3k.shell_sum(eta * p.m * pot.a / 2)                         # (7)' with N = 1

    def norm2(x):
        n2 = [sum(i * i for i in G) for G in pot.orbits]
        return pot.kappa * ball(sum(int(s) * y * y / k for s, y, k in zip(pot.sizes, x, n2)))

    rho = [p.rho.get(G, Fr(0)) for G in pot.orbits]
    hartree, levels = norm2(rho) / 2, ball(sum(w * r["l"] for w, r in zip(weights, results)))
    L = below(2 * levels - 2 * A_f - hartree - 2 * pot.tau)
    mean = [sum(w * x for w, x in zip(weights, column)) / 2**60 for column in zip(*(r["density"] for r in results))]
    mismatch = (norm2([x - y for x, y in zip(mean, rho)]).sqrt() + norm2([Fr(1, 2**61)] * len(rho)).sqrt()
                + ball(sum(w * r["far"] for w, r in zip(weights, results))))
    return L, {"2<l>": 2 * levels, "D/2": hartree, "2A_f": 2 * A_f, "2 tau": 2 * pot.tau, "2<Lambda-l>": 2 * ball(sum(w * (r["top"] - r["l"]) for w, r in
               zip(weights, results))), "h": h, "R_box": half, "|rho~-rho|": mismatch, "|rho~-rho|^2/2 (not used)": mismatch**2 / 2}


# --- command line ---------------------------------------------------------------------------------------------------------------

def check(cert, path, only=None, out=print, make=Work):
    """Returns ("PROVEN" | "VERIFIED" | "UNKNOWN", L or None). `only`: positions of orbits, for a pilot, which never gives an energy.
    L with UNKNOWN: results came from the log, so L is not proven; or L is proven and the claim in the certificate is above it."""
    log = None
    try:
        work = make(cert)
        p, pot = work.p, work.pot
        out(f"model: {json.dumps(cert['model'], sort_keys=True)}\n{psp.ASSUMES}")
        psp.complete([(o.j, o.size) for o in p.orbits], p.m)
        stamp = key(cert)
        log = Log(path, stamp)
        if log.unused:
            out(f"{log.unused} lines of the log do not belong to this certificate and checker, or are damaged: not used")
        pairs, ks = work.tasks()
        chosen = range(len(ks)) if only is None else only
        tasks = [*((t, lambda a=a: work.kinetic(a)) for t, a in zip(pairs, p.pairs)), *((ks[i], lambda i=i: work.one_k(p.orbits[i])) for i in chosen)]
        out("slack: 1 minus the left side of (S) over P_0. A float diagnostic: relative, not in Ry, not certified")
        failed, start, old = [], time.time(), {"kinetic": 0, "k": 0}
        for task, do in tasks:
            if log.get(*task):
                old[task[0]] += 1
                continue
            begin = time.process_time()
            try:
                data = do()
                need(key(cert) == stamp, "the source files of the checker changed during the run")
                log.add(task, data, round(time.process_time() - begin, 2), round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20, 2))
                out(f"{'pair a = ' + task[1] if task[0] == 'kinetic' else task[1]['j']}: {time.process_time() - begin:.1f} CPU s, {time.time() - start:.0f} s"
                    + (f", slack {data['slack']}" if "slack" in data else ""))
            except (NotProven, Undecided, ZeroDivisionError) as e:
                failed.append(f"{task[0]} {task[1]}: {e}")
                out(f"NOT PROVEN {failed[-1]}")
        lines = [log.get(*ks[i]) for i in chosen if log.get(*ks[i])]
        if lines:
            cpu = [x["cpu_s"] for x in lines]
            out(f"{len(lines)} orbits, {sum(cpu):.0f} CPU s, mean {np.mean(cpu):.2f}, largest {max(cpu):.2f}; "
                f"peak memory {max(x['memory_gb'] for x in lines)} GB; smallest slack in (S) " + ", ".join(f"{min(float(x['out']['slack'][i]) for x in lines):.4f}" for i in range(3))
                + " (float, relative, not certified)")
            for versions in sorted({x["versions"] for x in lines}):
                out(f"computed with {versions}")
        need(not failed, f"{len(failed)} results are not proven, the first: {(failed or [''])[0]}")
        for task in pairs:
            result(pot, "kinetic", log.get(*task)["out"], p.U)
        if only is not None:
            out(f"UNKNOWN: only {len(chosen)} of {len(ks)} orbits was asked for ({len(chosen) - old['k']} computed in this run, "
                f"{old['k']} taken from the log): no bound")
            return "UNKNOWN", None
        L, terms = lower_end(p, pot, [log.get(*t)["out"] for t in ks])
    except (NotProven, Undecided, ZeroDivisionError) as e:
        out(f"UNKNOWN: {e}")
        return "UNKNOWN", None
    finally:
        if log:
            log.file.close()
    low, reused, n = psp.decimal(L, 10), sum(old.values()), len(tasks)
    parts = "; ".join(f"{name} {show(x, 8 if name in ('2<l>', 'D/2') else 5, up=name != '2<l>')}" for name, x in terms.items())
    out(f"results from an existing log, not computed again: {reused}; computed in this run: {n - reused}")
    if reused:
        out(parts)
        if p.claim is not None:
            out(f"nothing is said about the claim in the certificate, E_inf >= {cert['E_low']} Ry per cell")
        out(f"UNKNOWN: {reused} of {n} results (one for each orbit and each pair (a, b)) were taken from the log, not computed in this run. "
            f"Given the assumptions above E_inf >= {low} Ry per cell, but this rests on the log too: "
            "a changed result with a new checksum is not found")
        return "UNKNOWN", L
    out(f"PROVEN   E_inf >= {low} Ry per cell   ({p.m}^3 k-grid, {len(p.orbits)} orbits, eta {p.eta})")
    out(parts)
    if p.claim is None:
        return "PROVEN", L
    verdict, why = ("VERIFIED", "it is not above") if p.claim <= L else ("UNKNOWN", "a lower bound refutes nothing, and it is above")
    out(f"{verdict}: the claim in the certificate, E_inf >= {cert['E_low']} Ry per cell; {why} the number proven above, {low} (rounded down)")
    return verdict, L


def main():
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("what", choices=["run", "pilot"])
    parser.add_argument("certificate")
    parser.add_argument("log")
    parser.add_argument("orbits", nargs="*", type=int)
    args = parser.parse_args()
    if (args.what == "pilot") != bool(args.orbits):
        parser.error("`pilot` needs orbits, `run` takes none")
    try:
        cert = read(args.certificate)
        n = len(parse(cert).orbits)
        if any(not 0 <= i < n for i in args.orbits) or len(set(args.orbits)) < len(args.orbits):
            raise ValueError(f"orbits are numbered from 0 to {n - 1}, each once")
    except (ValueError, KeyError, TypeError, AttributeError, ZeroDivisionError) as e:
        print(f"MALFORMED  {e}")
        sys.exit(2)
    verdict, _ = check(cert, args.log, args.orbits or None, out=lambda s: print(s, flush=True))
    sys.exit(0 if verdict in ("PROVEN", "VERIFIED") else 1)


if __name__ == "__main__":
    main()
