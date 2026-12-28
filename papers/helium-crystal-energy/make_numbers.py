# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Write numbers.tex: every number of main.tex that comes from the certificate, from the log of the full run, or from DFTK.

    uv run papers/helium-crystal-energy/make_numbers.py CERTIFICATE LOG

LOG is the log of a finished `check.py run`. It is only read. The sum over the k-points is done anew, by the function `enclosure` of
experiments/rhfpsp/check.py, and must give the interval of the certificate.

Rounding: lower bounds down, upper bounds and every part of the width up. Rounded to nearest: the shares in per cent, the constants
mu, g and units, times, memory, and everything from DFTK.

numbers.tex holds only \\newcommand lines. `from_certificate`, `from_dftk` and `from_levels` need no log; tests/test_paper_numbers.py
calls them and compares the result with the committed file."""
import hashlib
import importlib.util
import json
import sys
import tomllib
from collections import Counter
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
CODE = HERE.parents[1] / "experiments" / "rhfpsp"
DFTK = CODE / "dftk" / "results.toml"
LEVELS = CODE / "dftk" / "levels.toml"


def load_checker():
    spec = importlib.util.spec_from_file_location("paper_rhfpsp_check", CODE / "check.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def plain(x):
    """An exact decimal, without trailing zeros."""
    x = Fr(x)
    for digits in range(30):
        if (x * 10**digits).denominator == 1:
            text = f"{abs(int(x * 10**digits)):0{digits + 1}d}"
            return ("-" if x < 0 else "") + (f"{text[:-digits]}.{text[-digits:]}" if digits else text)
    raise ValueError(f"{x} has no short decimal")


def scientific(text):
    """'5.1e-05' or '0.000051' -> '5.1\\times10^{-5}', for math mode; numbers from 0.001 on stay as they are."""
    if "e" not in text.lower():
        if abs(Fr(text)) >= Fr(1, 1000):
            return text
        text = f"{Decimal(text).normalize():e}"
    mantissa, _, exponent = text.lower().partition("e")
    return f"{mantissa}\\times10^{{{int(exponent)}}}"


def group(n):
    """12345 -> 12\\,345"""
    return f"{n:,}".replace(",", "\\,")


# --- without the log ---------------------------------------------------------------------------------------------------------------

def from_certificate(cert, check):
    p = check.parse(cert)
    low, high = p.claim
    mu, g = (p.nu + p.U) / 2, (p.nu - p.U) / 2
    width = high - low
    listed = check.orbits(p.m)
    tex = {
        "Elow": cert["E_low"], "Ehigh": cert["E_high"],
        "Width": scientific(check.kpoint.show(width, 4, up=True)), "WidthHa": scientific(check.kpoint.show(width / 2, 3, up=True)),
        "WidthMicro": plain(width * 10**6),
        "Alat": plain(p.a), "PspZ": plain(p.psp["Z"]), "PspR": plain(p.psp["r"]), "PspCone": plain(p.psp["C1"]), "PspCtwo": plain(p.psp["C2"]),
        "Grid": p.m, "GridPoints": group(p.m**3), "Orbits": len(listed), "Tasks": len(listed) + len(p.pairs),
        "Gsq": p.g2, "Farsq": p.far, "RhoOrbits": len(p.rho), "RhoBits": cert["proof"]["rho"]["bits"],
        "Nu": plain(p.nu), "Ucap": plain(p.U), "Mu": plain(mu), "Gap": plain(g), "GapTwo": plain(2 * g),
        "CountC": p.c, "CountE": p.E, "CountF": p.F, "Trial": p.trial,
        "EnergyA": plain(p.energy["a"]), "EnergyB": plain(p.energy["b"]), "EnergyEta": plain(p.energy["eta"]),
        "DensityA": plain(p.density["a"]), "DensityB": plain(p.density["b"]), "DensityEta": plain(p.density["eta"]),
        "DensityT": plain(p.density["t"]), "DensityRel": plain(p.density["rel"]),
        "VectorsA": plain(p.vectors["a"]), "VectorsB": plain(p.vectors["b"]), "VectorsT": plain(p.vectors["t"]),
    }
    for name, (a, (b, E, F)) in zip(("One", "Two"), sorted(p.pairs.items()), strict=True):
        tex |= {f"Kin{name}A": plain(a), f"Kin{name}B": plain(b), f"Kin{name}E": E, f"Kin{name}F": F}
    return tex


def from_dftk(results, cert):
    """To nearest. The error estimate is that of experiments/rhfpsp/dftk/PLAN.md: last cutoff step + k-grid + SCF."""
    best, energy = results["k8_E350"], lambda run: results[run]["energy"]
    cutoff = abs(energy("k4_E350") - energy("k4_E300"))
    grid = max(abs(energy("k8_E300") - energy(run)) for run in ("k6_E300", "k6shifted_E300"))
    scf = abs(best["energy_change"])
    near = lambda x, digits: scientific(f"{x:.{digits - 1}e}")
    return {
        "DftkE": f"{best['energy']:.8f}", "DftkAbove": near(best["energy"] - float(cert["E_low"]), 3),
        "DftkBelow": near(float(cert["E_high"]) - best["energy"], 3),
        "DftkKinetic": f"{best['Kinetic']:.8f}", "DftkLocal": f"{best['AtomicLocal']:.8f}", "DftkHartree": f"{best['Hartree']:.8f}",
        "DftkErr": near(cutoff + grid + scf, 2), "DftkErrCutoff": near(cutoff, 3), "DftkErrGrid": near(grid, 2), "DftkErrScf": near(scf, 1),
        "DftkGrid": best["k_grid"], "DftkPoints": best["k_points"], "DftkCutoff": best["Ecut_Ha"],
        "DftkControl": f"{energy('control_half_hartree_k4_E300'):.6f}",
        "DftkControlBelow": f"{float(cert['E_low']) - energy('control_half_hartree_k4_E300'):.3f}",
        "DftkFormula": near(results["model"]["largest_difference_from_formula_1"], 2),
        "DftkEwald": f"{results['model']['Ewald']:.6f}", "DftkConstant": f"{results['model']['PspCorrection']:.6f}",
        "DftkTop": f"{best['levels_at_1_half_0'][0]:.7f}", "DftkSecond": f"{best['levels_at_L'][1]:.6f}",
        "DftkVersion": results["versions"]["DFTK"], "JuliaVersion": results["versions"]["Julia"],
        "PseudoVersion": results["versions"]["PseudoPotentialData"],
    }


def from_levels(results, levels):
    """Two levels: our intervals, rounded outward, the run k8_E350 of results.toml, and DFTK with our operator."""
    near = lambda x, digits: scientific(f"{x:.{digits - 1}e}")
    A, B, C = (levels[f"{name}_E350"] for name in "ABC")
    tex, points = {}, {"Top": "at_1_half_0", "L": "at_L"}
    for name, point in points.items():
        low, high = map(Decimal, map(repr, levels["intervals"][point]))
        old, digits = results["k8_E350"][f"levels_{point}"][0], Decimal("1e-9")
        tex |= {f"Lv{name}Low": low.quantize(digits, ROUND_FLOOR), f"Lv{name}High": high.quantize(digits, ROUND_CEILING),
                f"Lv{name}Dftk": f"{old:.9f}", f"Lv{name}Below": near(float(low) - old, 2), f"Lv{name}Ours": f"{A[point]:.9f}"}
        tex |= {f"Lv{name}Up": near(A[point] - float(low), 2), f"Lv{name}Down": near(float(high) - A[point], 2)}   # moves the rule misses
    mean = lambda X, Y: sum(X[point] - Y[point] for point in points.values()) / 2
    ends = lambda i: ((point, levels["intervals"][point][i]) for point in points.values())
    ours = [levels[run] for run in ("A_E300", "A_E350")]
    s = max(2 * max(run["residuals_Ha"]) for run in ours) + 1e-11 + max(run["W"]["sum_of_differences"] for run in ours)
    tex |= {"LvAllowS": near(s, 1), "LvAllowC": near(max(abs(A[point] - ours[0][point]) for point in points.values()), 2),
            "LvConstantBelow": near(min(low - levels["control_W0"][point] for point, low in ends(0)), 2),
            "LvHartreeAbove": near(min(levels["control_hartree"][point] - high for point, high in ends(1)), 2)}
    return tex | {"LvSum": near(max(levels[run]["W"]["sum_of_differences"] for run in ("A_E300", "A_E350")), 1),
                  "LvDensity": near(mean(A, C), 2), "LvBeyond": near(mean(A, B), 1)}


# --- with the log --------------------------------------------------------------------------------------------------------------------

def read_log(path, key, check):
    """{task: line}, read only. Every line must belong to this certificate and checker, and have a good seal."""
    raw = Path(path).read_bytes()
    lines = {}
    for text in raw.splitlines():
        line = json.loads(text)
        if line.pop("seal") != check.seal(line) or line["key"] != key:
            raise SystemExit("a line of the log is damaged, or belongs to another certificate or checker")
        if check.Log.name(line["task"]) in lines:
            raise SystemExit("a task is in the log twice")
        lines[check.Log.name(line["task"])] = line
    return lines, hashlib.sha256(raw).hexdigest(), len(raw)


def at(j, m):
    """k = j/m as text, in units 2 pi/a."""
    return "(" + ",".join(str(Fr(i, m)) for i in j) + ")"


def from_log(cert, path, check):
    show, ball, p = check.kpoint.show, check.ball, check.parse(cert)
    lines, digest, size = read_log(path, check.key(cert), check)
    listed = check.orbits(p.m)
    pot = check.kpoint.Potential(p.rho, p.a, p.psp, p.g2, p.far)
    outs = [lines[check.Log.name(["k", list(j)])]["out"] for j, _ in listed]
    kinetic = {a: Fr(lines[check.Log.name(["kinetic", str(a)])]["out"]["margin"]) for a in p.pairs}
    if len(lines) != len(outs) + len(kinetic) or min(kinetic.values()) < 0:
        raise SystemExit("the log does not hold exactly the tasks of this certificate")
    low, high, terms, detail = check.enclosure(p, pot, listed, outs)
    if (check.decimal(low), check.decimal(high, up=True)) != (cert["E_low"], cert["E_high"]):
        raise SystemExit("the log does not give the interval of the certificate")

    micro = lambda x, digits=2: check.decimal(check.above(x) * 10**6, digits, up=True)          # up, in 10^-6 Ry
    up = lambda x, digits: scientific(show(x, digits, up=True))
    alpha, twoB, mismatch = detail["alpha"], detail["2B"], detail["|rho~-rho|"]
    whole = terms["(|rho~-rho| + alpha + 2B)^2/2"]
    inside = {"AlphaAlpha": alpha**2 / 2, "BB": twoB**2 / 2, "AlphaB": alpha * twoB, "Mismatch": mismatch * (mismatch / 2 + alpha + twoB)}
    parts = {"Grid": terms["4A_f"], "Tail": terms["4 tau"], "Levels": terms["2<u-l>"], "Density": whole, **inside}
    tex = {f"Part{name}": micro(x) for name, x in parts.items()}
    tex |= {f"Share{name}": f"{100 * float(x.mid()) / float(high - low):.1f}" for name, x in parts.items()}
    tex |= {"Alpha": up(alpha, 5), "TwoB": up(twoB, 5), "Mismatch": up(mismatch, 5), "Beyond": up(detail["beyond the cutoff"], 5),
            "TauSum": up(pot.tau, 6), "TauFar": up(pot.tau_far, 2), "DeltaRy": up(pot.unit * ball(pot.delta), 2),
            "NormW": up(pot.unit * ball(pot.modulus + pot.delta), 3), "HalfAfTau": up(terms["4A_f"] / 2 + terms["4 tau"] / 2, 3),
            "Hartree": check.decimal(check.above(detail["D(rho,rho)/2"]), 8, up=True)}

    # The part of the mismatch that `enclosure` adds for its rounding: 2^-61 in every coefficient up to |G|^2 = g2.
    rounding = pot.kappa * ball(sum(Fr(int(n), sum(i * i for i in G)) for n, G in zip(pot.sizes, pot.orbits))) / 2**122
    tex |= {"RhoRounding": up(rounding.sqrt(), 2), "MismatchCost": micro(inside["Mismatch"], 3)}

    def extreme(value, largest):
        order = sorted(range(len(outs)), key=lambda i: value(outs[i]), reverse=largest)
        return [(value(outs[i]), at(listed[i][0], p.m)) for i in order[:2]]

    unit = pot.unit
    tex |= {"UnitRy": show(unit, 6), "CountCRy": show(ball(p.c) * unit, 3), "Kappa": show(pot.kappa, 6), "Omega": show(pot.omega, 6)}
    (margin, where), (second, where2) = extreme(lambda r: Fr(r["margin"]), False)
    tex |= {"Margin": show(margin, 3, up=False), "MarginRy": show(unit * ball(margin), 2, up=False), "MarginAt": where,
            "MarginSecond": show(second, 3, up=False), "MarginSecondAt": where2}
    (top, where), _ = extreme(lambda r: Fr(r["u"]), True)
    tex |= {"TopLevel": check.decimal(top, 9, up=True), "TopAt": where, "TopRoom": scientific(show(p.U - top, 4, up=False))}
    (excess, where), _ = extreme(lambda r: Fr(r["u"]) - Fr(r["l"]), True)
    tex |= {"Excess": up(excess, 3), "ExcessAt": where}
    for i, name in enumerate(("Density", "Vectors")):
        (square, where), _ = extreme(lambda r: Fr(r["c_w^2"][i]), True)
        tex |= {f"Cw{name}": show(ball(square).sqrt(), 4, up=True), f"Cw{name}At": where}
    for name, a in zip(("One", "Two"), sorted(kinetic), strict=True):
        tex[f"Kin{name}Margin"] = show(unit * ball(kinetic[a]), 3, up=False)

    count = check.kpoint.count_waves
    for name, cut in (("P", p.E), ("F", p.F), ("Trial", p.trial)):                              # waves per k: exact counts
        n = [count(j, p.m, Fr(cut)) for j, _ in listed]
        tex |= {f"Waves{name}Min": group(min(n)), f"Waves{name}Max": group(max(n))}
    tex["WavesKin"] = group(count((0, 0, 0), 1, Fr(p.pairs[min(p.pairs)][1])))

    versions = Counter(line["versions"] for line in lines.values())
    if len(versions) != 1:
        raise SystemExit("the log was written with more than one set of library versions")
    k_lines = [lines[check.Log.name(["k", list(j)])] for j, _ in listed]
    tex |= {"CpuHours": f"{sum(x['cpu_s'] for x in lines.values()) / 3600:.2f}", "CpuPerK": f"{sum(x['cpu_s'] for x in k_lines) / len(k_lines):.1f}",
            "PeakGB": f"{max(x['memory_gb'] for x in lines.values()):.2f}", "PeakKGB": f"{max(x['memory_gb'] for x in k_lines):.2f}",
            "Versions": next(iter(versions)), "LogBytes": group(size), "LogShaA": digest[:32], "LogShaB": digest[32:]}
    return tex


def render(tex):
    lines = ["% Written by make_numbers.py from the certificate, the log of run 2 and the DFTK results. Do not edit."]
    for name, value in tex.items():
        if not name.isalpha():
            raise ValueError(f"\\{name} is not a TeX command name")
        lines.append(f"\\newcommand{{\\n{name}}}{{{value}}}")
    return "\n".join(lines) + "\n"


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    check = load_checker()
    cert = json.loads(Path(sys.argv[1]).read_text())
    dftk, levels = (tomllib.loads(path.read_text()) for path in (DFTK, LEVELS))
    tex = from_certificate(cert, check) | from_dftk(dftk, cert) | from_levels(dftk, levels) | from_log(cert, sys.argv[2], check)
    (HERE / "numbers.tex").write_text(render(tex))
    print(f"wrote {len(tex)} numbers to {HERE / 'numbers.tex'}")


if __name__ == "__main__":
    main()
