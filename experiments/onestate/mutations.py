"""Can compare.py fail? One wrong factor at a time, and the size of an error that it would miss. A test in floating point, not a proof.

    uv run python experiments/onestate/mutations.py               1. the factor is wrong in evaluator.py
    uv run python experiments/onestate/mutations.py missed        2. the largest error that is not noticed
    uv run python experiments/onestate/mutations.py programs      3. the factor is wrong in a program, in a scratch copy of experiments/

3. never writes into this folder: it copies experiments/ to a temporary one, replaces one piece of text there and runs compare.py there, two
copies at a time. A copy without a change runs too, and must pass. Exit code 0: every error was noticed.
"""
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare as cmp  # noqa: E402

ev, ROOT = cmp.ev, cmp.ROOT
MARGIN = 6.230373                                                             # micro-Ry per atom, the lower end of decide.py
E_ATOM = {"fcc": -1.40581, "hcp": -1.40593}                                   # Ry per atom, rounded from the records: only for `shift`


def scaled(*names):
    """change(relative) -> crystal -> the same crystal with these parameters times 1 + relative."""
    return lambda x: lambda c: replace(c, **{n: getattr(c, n) * (1 + x) for n in names})


def second_atom(dx):
    """The second atom of hcp moved by dx (fractions of a_1, a_2, a_3)."""
    return lambda c: c if len(c.atoms) == 1 else replace(c, atoms=c.atoms + np.array([[0, 0, 0], np.array(dx) @ c.a]))


def second_sign(c):
    if len(c.atoms) == 1:
        return c
    wrong, one, two = replace(c), replace(c, atoms=c.atoms[:1]), replace(c, atoms=c.atoms[1:])
    object.__setattr__(wrong, "V", lambda G: one.V(G) - two.V(G))
    return wrong


# Errors of the kind the question is about. The last entry of each is the crystals in which it changes anything.
ERRORS = {
    "Hartree 4 pi for 8 pi": (scaled("hartree_factor")(-.5), ("fcc", "hcp")),
    "V in Ha, not Ry": (scaled("Z", "C1", "C2")(-.5), ("fcc", "hcp")),
    "short-range part of V twice": (scaled("C1", "C2")(1.), ("fcc", "hcp")),
    "sign of C2": (scaled("C2")(-2.), ("fcc", "hcp")),
    "a 0.1 % longer": (lambda c: replace(c, a=c.a * 1.001, atoms=c.atoms * 1.001), ("fcc", "hcp")),
    "second atom: minus sign": (second_sign, ("hcp",)),
    "second atom straight above the first": (second_atom((2 / 3, 4 / 3, 0)), ("hcp",)),
    "second atom off by c/1000": (second_atom((0, 0, .001)), ("hcp",)),
}


def evaluator():
    """{error: rows}, the rows of compare.py with this error in evaluator.py."""
    return {name: (cmp.everything(change), where) for name, (change, where) in ERRORS.items()}


def noticed(rows):
    return [r for r in rows if r.off >= cmp.TOLERANCE]


# --- 2. what would be missed ----------------------------------------------------------------------------------------------------------------------

SMALL = 1e-5
PARAMETERS = {"8 pi of Hartree": scaled("hartree_factor"), "Z": scaled("Z"), "C1": scaled("C1"), "C2": scaled("C2"), "r": scaled("r"),
              "all of V": scaled("Z", "C1", "C2"), "a": lambda x: lambda c: replace(c, a=c.a * (1 + x), atoms=c.atoms * (1 + x))}


def shift(name, change):
    """The change of the energy per atom of the true ground state, first order, for a relative error SMALL: the density of the certificate stays, the
    kinetic energy is what is left of the energy per atom in the records (an estimate; it matters for `a` only)."""
    _, state = cmp.run_explicit(name)
    parts = []
    for crystal in getattr(ev, name)(), change(getattr(ev, name)()):
        G = cmp.indices(crystal, state.G) if not parts else G
        shape = tuple(int(2 * abs(x).max() + 2) for x in G.T)
        rho = cmp.full(getattr(ev, name)(), state.orbits, state.sigma, shape)
        parts.append((ev.local(crystal, rho) + ev.D(crystal, rho) / 2, crystal.a[0] @ crystal.a[0]))
    (e, a2), (e_, a2_) = parts
    n = len(crystal.atoms)
    return abs((e_ - e) / n + (E_ATOM[name] - e / n) * (a2 / a2_ - 1))


def missed():
    """Rows (crystal, program, parameter, largest relative error below the tolerance, what it does to the ground state in micro-Ry per atom)."""
    out, base = [], {(r.crystal, r.program, r.quantity): r for r in cmp.everything()}
    for name, change in PARAMETERS.items():
        rows = cmp.everything(change(SMALL))
        moved = {c: shift(c, change(SMALL)) for c in ("fcc", "hcp")}
        for crystal, program in ("fcc", "fcclower"), ("fcc", "explicit"), ("hcp", "explicit"), ("hcp", "rhfnband"):
            seen = max(abs(r.ours - base[r.crystal, r.program, r.quantity].ours) / (1 + (crystal == "hcp"))
                       for r in rows if (r.crystal, r.program) == (crystal, program) and "worst" not in r.quantity)
            relative = SMALL * cmp.TOLERANCE / seen
            out.append((crystal, program, name, relative, 1e6 * moved[crystal] * relative / SMALL))
    return out


def inside():
    """For any density, not only ours: |int d(V + W) rho| <= rho_0 sum_G |d(V + W)_G|, over the G of the program. micro-Ry per atom."""
    out = {}
    for name, (_, state) in {"fcc fcclower": cmp.run_fcclower(), "fcc explicit": cmp.run_explicit("fcc"),
                             "hcp explicit": cmp.run_explicit("hcp"), "hcp rhfnband": cmp.run_nband()}.items():
        crystal = getattr(ev, name[:3])()
        G = cmp.indices(crystal, state.G)
        sigma = cmp.full(crystal, state.orbits, state.sigma, tuple(int(2 * abs(x).max() + 2) for x in G.T))
        out[name] = 1e6 * 2 * abs(state.W - crystal.V(G) - crystal.W(G, sigma[tuple(G.T)])).sum()      # rho_0 = 2 per atom
    return out


# --- 3. wrong programs ----------------------------------------------------------------------------------------------------------------------------

UNCHANGED = "nothing changed"
WRONG = {UNCHANGED: ("rhfpsp/kpoint.py", "8 / (arb.pi() * self.a)", "8 / (arb.pi() * self.a)"),      # (file, text, what stands there instead)
    "fcc programs: Hartree 4 pi for 8 pi": ("rhfpsp/kpoint.py", "8 / (arb.pi() * self.a)", "4 / (arb.pi() * self.a)"),
    "hcp programs: Hartree 4 pi for 8 pi": ("rhfhcp/kpoint.py", "self.kappa = 8 * arb.pi()", "self.kappa = 4 * arb.pi()"),
    "all programs: V in Ha": ("rhfpsp/kpoint.py", "return 2 / self.omega * (-x2 / 2).exp()", "return 1 / self.omega * (-x2 / 2).exp()"),
    "hcp programs: cell volume of one atom": ("rhfhcp/kpoint.py", "self.omega = arb(2).sqrt() * ball(A2)", "self.omega = arb(2).sqrt() / 2 * ball(A2)"),
    "hcp programs: second atom in the wrong layer": ("rhfhcp/kpoint.py", "8 * G[:, 1] + 3 * G[:, 2]", "8 * G[:, 1] + 6 * G[:, 2]"),
    "rhfnband, explicit: D(s, s) 1e-8 too large": ("rhfnband/zone.py", "return ball(kappa) * ball(cutoff.square(cutoff.rho))",
                                                    "return ball(kappa) * ball(cutoff.square(cutoff.rho)) * ball(Fr(10**8 + 1, 10**8))"),
}


def program(name):
    """The output and exit code of compare.py in a copy of the programs with this error."""
    file, old, wrong = WRONG[name]
    with tempfile.TemporaryDirectory(prefix="onestate-") as tmp:
        copy = Path(tmp) / "experiments"
        for folder in ROOT, ROOT.parent / "src":
            shutil.copytree(folder, Path(tmp) / folder.name, ignore=shutil.ignore_patterns("__pycache__", "runs"))
        text = (copy / file).read_text()
        assert text.count(old) == 1, (file, text.count(old))
        (copy / file).write_text(text.replace(old, wrong))
        run = subprocess.run([sys.executable, str(copy / "onestate/compare.py")], capture_output=True, text=True)
    return run.returncode, run.stdout, run.stderr


def show(name, rows, where=("fcc", "hcp")):
    seen = noticed(rows)
    print(f"{name}: {len(seen)} of {sum(r.crystal in where for r in rows)} rows notice")
    for crystal, prog in dict.fromkeys((r.crystal, r.program) for r in rows):
        mine = [r for r in seen if (r.crystal, r.program) == (crystal, prog)]
        if mine:
            w = max(mine, key=lambda r: r.off if "worst" not in r.quantity else 0)
            print(f"    {crystal} {prog:8} {len(mine)} rows, most in energy: {w.quantity:54} {w.off:9.1e} Ry per atom")
    return {(r.crystal, r.program) for r in seen}


def main(what):
    good = True
    if what == "programs":
        with ThreadPoolExecutor(2) as pool:
            results = list(pool.map(program, WRONG))
        for name, (code, out, err) in zip(WRONG, results):
            if name == UNCHANGED:
                print(f"{name}: exit code {code}, {out.splitlines()[-2] if out else err}")
                good &= code == 0
                continue
            lines = [x for x in out.splitlines() if x[:4] in ("fcc ", "hcp ") and float(x.split()[-1]) >= cmp.TOLERANCE]
            print(f"{name}: exit code {code}, {len(lines)} rows notice" + ("" if out else f"; the program refuses: {err.strip().splitlines()[-1]}"))
            print("\n".join("    " + x for x in lines), flush=True)
            good &= code != 0 and bool(lines or not out)
        return 0 if good else 1
    if what != "missed":
        print("one wrong factor in evaluator.py")
        for name, (rows, where) in evaluator().items():
            seen = show(name, rows, where)
            good &= seen == {(r.crystal, r.program) for r in rows if r.crystal in where}
        return 0 if good else 1
    print(f"a relative error just below the tolerance {cmp.TOLERANCE} Ry per atom, and what it does to the ground state (estimate), micro-Ry per atom")
    rows = missed()
    for crystal, prog, name, relative, effect in rows:
        print(f"    {crystal} {prog:8} {name:16} {relative:9.1e} {effect:9.1e}")
    print(f"   largest {max(r[-1] for r in rows):.1e}, against the margin {MARGIN}")
    print("   V + W inside the cutoff, for any density, micro-Ry per atom:", {name: float(f"{x:.1e}") for name, x in inside().items()})
    return 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:] or [""]))
