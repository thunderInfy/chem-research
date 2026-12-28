# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.5", "mpmath==1.3.0", "python-flint==0.9.0"]
# ///
"""Where does the width come from? Vary one knob at a time for the insulating case; then round rho in a gapless one.

    uv run experiments/rhf1/split.py

Every row is a certificate made by make.py and accepted by check.py; the two terms are the checker's own.
Density term: D(rho_gamma - rho, rho_gamma - rho) / 2. Linear term: Tr(H_rho gamma) minus the certified
lower bound of the linear problem. gamma is always the aufbau state of the Hamiltonian of the (rounded) rho.
Last columns: `error` = D(rho - rho_min, rho - rho_min) / 2, where rho_min is the converged density at Ecut 100, and
width / error (where the density term dominates). The ratio is constant if the width is quadratic in the error of rho.
"""
import io
import re
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from fractions import Fraction

import check
import make

BASE = 100


def row(job):
    """One certificate. knobs: scf_ecut, iterations, and the arguments of make.certificate."""
    name, label, rho, t, knobs, best = job
    case = make.CASES[name][0]
    knobs = dict(knobs)
    scf_ecut, iterations = knobs.pop("scf_ecut", BASE), knobs.pop("iterations", None)
    if rho is None:
        rho, t = make.scf(case, scf_ecut, iterations)
    cert = make.certificate(case, knobs.pop("ecut", scf_ecut), rho, t, **knobs)
    text = io.StringIO()
    with redirect_stdout(text):
        verdict = check.check(cert)
    rho = cert["lower"]["rho"]
    kappa = float(Fraction(case.kappa))
    off = kappa * sum(float(Fraction(rho.get(str(G), "0")) - Fraction(str(b))) ** 2 / G**2 for G, b in enumerate(best, 1))
    assert verdict == ("VERIFIED", "VERIFIED"), text.getvalue()
    w, d, l = map(float, re.search(r"width (\S+) = density (\S+) \+ linear problem (\S+)", text.getvalue()).groups())
    return label, w, d, l, cert["E_low"], cert["E_high"], off


def sweep(pool, name, tables):
    """tables(rho, t) -> {title: [(label, rho, t, knobs)]}. Prints one table per entry."""
    rho, t = make.scf(make.CASES[name][0], BASE)
    best, tables = [make.mp.nstr(r, 40) for r in rho], tables(rho, t)
    jobs = [("reference", rho, t, {})] + [job for jobs in tables.values() for job in jobs]
    done = pool.map(row, [(name, *job, best) for job in jobs])
    ref = next(done)
    low, high = Fraction(ref[4]), Fraction(ref[5])
    print(f"\n{name}: Ecut {BASE}, converged: E_min in [{ref[4]}, {ref[5]}], width {ref[1]:.1e}")
    for title, rows in tables.items():
        print(f"\n| {title} | width | density term | linear term | E_high - E_min | E_min - E_low | error | ratio |")
        print("|---|---|---|---|---|---|---|---|")
        for _ in rows:
            label, w, d, l, lo, hi, off = next(done)
            ratio = f"{w / off:.3g}" if d > l else "-"
            print(f"| {label} | {w:.1e} | {d:.1e} | {l:.1e} | {float(Fraction(hi) - low):.1e} | "
                  f"{float(high - Fraction(lo)):.1e} | {off:.1e} | {ratio} |", flush=True)


def insulator(rho, t):
    return {
        "Ecut (SCF converged in each basis)": [(f"{e}", None, None, dict(scf_ecut=e)) for e in (4, 9, 16, 25, 36, 64, 100)],
        "Ecut of the lower bound only": [(f"{e}", rho, t, dict(ecut=e, ecut_up=BASE)) for e in (4, 9, 16, 36, 64)],
        "Ecut of the trial state only": [(f"{e}", rho, t, dict(ecut_up=e)) for e in (4, 9, 16, 36, 64)],
        "SCF iterations": [(f"{n}", None, None, dict(iterations=n)) for n in (0, 1, 2, 4, 8, 12, 16, 24)],
        "Decimals kept in rho": [(f"{d}", rho, t, dict(digits_rho=d)) for d in (1, 2, 3, 4, 6, 8, 12)],
        "Decimals kept in C": [(f"{d}", rho, t, dict(digits_C=d)) for d in (1, 2, 3, 4, 6, 8, 12)],
    }


def pinned(rho, t):
    return {"Decimals kept in rho, no gap (pinned)": [(f"{d}", rho, t, dict(digits_rho=d)) for d in (2, 3, 4, 6, 8, 12)]}


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        sweep(pool, "insulator", insulator)
        sweep(pool, "pinned", pinned)
