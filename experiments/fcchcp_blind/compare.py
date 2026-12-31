"""The intervals of the second derivation, formed again from its recorded B0, R, q, a, tau and I, against our certified ones.

Its numbers come from the output of its programs (logs/ from its session, rerun/ from ours) and must agree with its text (reading.md). They are floats: its
proofs are on paper and nothing here encloses a rounding error. Our intervals are read by experiments/fcchcp/decide.py from the records of
our runs. The formulas are those of reading.md, with the allowances for rounding that it states; the arithmetic here is in fractions.

    uv run python experiments/fcchcp_blind/compare.py [LOG]      LOG: output of another run, say rerun/log; exit code 1 on a mismatch
"""
import importlib.util
import re
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
ATOMS = {"fcc": 1, "hcp": 2}
TAU, C_Q, C_A, GAP, EPS = Fr("3e-11"), Fr("0.70"), 4000, Fr("0.13"), Fr("1e-6")
# its allowances for rounding: B0 off by this much, and R, q, a not above these
OFF_B0, MOST_R = Fr("1e-11"), {"fcc": Fr("5.7e-11"), "hcp": Fr("1.15e-10")}
MOST_Q, MOST_A, OFF_ION = Fr("1e-13"), Fr("2e-6"), Fr("1e-12")
BETA_ROOM = Fr("-0.08")          # its proof needs the largest Ritz value below this, at every k
NUMBER = r"(-?\d[\d.]*(?:e[-+]?\d+)?)"


def recorded():
    """What its programs printed in its own session: the self-consistent runs, then the bounds."""
    return (HERE / "logs/log").read_text() + (HERE / "logs/qlog").read_text()


def from_log(text):
    """Per crystal: the numbers its programs printed; of the runs of integ.py the one with the highest degrees, [16 12 10]."""
    out = {}
    for name in ATOMS:
        c = name[0]
        block, = re.findall(rf"^{c} \d+ \[16 12 10\]\n(.*?)^rho ", text + "\n", re.M | re.S)
        sectors = re.findall(rf"^sector \S+ eps {NUMBER} lo {NUMBER} hi {NUMBER} ", block, re.M)
        total, = re.findall(rf"^total {NUMBER} res {NUMBER} err {NUMBER}$", block, re.M)
        tail, = re.findall(rf"^tail {c} {NUMBER}$", block, re.M)
        rho = re.search(rf"^rho {NUMBER} {NUMBER} {NUMBER} ", text[text.index(block) + len(block):], re.M).groups()
        ions = set(re.findall(rf"^{c} [\d.]+ \(np.*?^band range .*? I {NUMBER} total", text, re.M | re.S))
        assert len(ions) == 1 and len(sectors) == {"fcc": 3, "hcp": 1}[name]
        out[name] = {"B0": Fr(total[0]), "R": Fr(total[1]), "q": Fr(total[2]), "a2 low": Fr(rho[1]), "a2 tail": Fr(rho[2]), "tau": Fr(tail),
                     "eps": max(Fr(x[0]) for x in sectors), "largest": max(Fr(x[2]) for x in sectors), "I": Fr(ions.pop())}
    return out


def from_text(text):
    """The same numbers as its text rounds them, and the ends it states: {quantity: {crystal: string}}."""
    text = text.replace("−", "-")
    rows = {"B0": "B₀, Ry", "R": "R, Ry²", "q": "q", "a2 low": "a², low part", "a2 tail": "a², tail allowance"}
    out = {}
    for key, label in rows.items():
        found = re.findall(rf"^\|{re.escape(label)}\|{NUMBER}\|{NUMBER}\|$", text, re.M)
        assert len(found) == 1, (label, found)
        out[key] = dict(zip(ATOMS, found[0]))
    out["I"] = {name: re.search(rf"^\| I {name}, Ha/cell \| {NUMBER} ", text, re.M)[1] for name in ATOMS}
    out["ends"] = {name: re.search(rf"^\| E {name}, Ry/cell .*\[{NUMBER}, {NUMBER}\] \|$", text, re.M).groups() for name in ATOMS}
    out["d"] = re.search(rf"^\| d, micro-Ry/atom .*\[\+{NUMBER}, \+{NUMBER}\]\*\* \|$", text, re.M).groups()
    return out


def root_up(x):
    """A fraction not below the square root of x >= 0."""
    from math import isqrt
    return Fr(isqrt(x.numerator * 10**60 // x.denominator) + 1, 10**30)


def interval(name, x, allowances=True):
    """Its lower and upper bound of E in Ry per cell."""
    n, B0, R, q, a = ATOMS[name], x["B0"], x["R"], x["q"], root_up(x["a2 low"] + x["a2 tail"])
    off = 0
    if allowances:
        off, R, q, a = OFF_B0, MOST_R[name], MOST_Q, MOST_A
    return (B0 - off - C_Q * q - 2 * R / (GAP * (1 - EPS)) - 2 * n * TAU,
            B0 + off + C_Q * q + (a + C_A * q)**2 / 2 + 2 * n * TAU)


def difference(ends, ions, off=0):
    """d = e(fcc) - e(hcp) in micro-Ry per atom from the ends in Ry per cell and I in Ha per cell."""
    ion = 2 * ions["fcc"] - ions["hcp"]
    return (10**6 * (ends["fcc"][0] - ends["hcp"][1] / 2 + ion - 3 * off), 10**6 * (ends["fcc"][1] - ends["hcp"][0] / 2 + ion + 3 * off))


def our_intervals():
    """Ours, from the records: E in Ry per cell, 2I/n in Ry per atom, d in micro-Ry per atom."""
    path = HERE.parent / "fcchcp/decide.py"
    spec = importlib.util.spec_from_file_location("fcchcp_decide_for_blind", path)
    decide = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = decide
    spec.loader.exec_module(decide)
    records = {place: decide.read(place, files) for place, (_, _, files) in decide.PLACES.items()}
    ions = decide.ion_balls.enclose()
    ends = {name: tuple(records[f"{name}-{side}"].ends[side] for side in ("lower", "upper")) for name in ATOMS}
    return {"E": ends, "ions": ions, "d": tuple(10**6 * x for x in decide.differences(records, ions))}


def rounds_to(x, shown):
    """x printed with the digits of `shown`, to one unit in the last."""
    mantissa, _, power = shown.partition("e")
    return abs(x - Fr(shown)) <= Fr(1, 10**len(mantissa.partition(".")[2])) * Fr(10)**int(power or 0)


def mismatches(log, text, ours):
    bad = []

    def ask(true, what):
        if not true:
            bad.append(what)
    ends, ions = {}, {}
    for name, x in log.items():
        for key in ("B0", "R", "q", "a2 low", "a2 tail", "I"):
            ask(rounds_to(x[key], text[key][name]), f"{name}: {key} is {float(x[key])!r} in the log, {text[key][name]} in the text")
        ask(x["R"] <= MOST_R[name] and x["q"] <= MOST_Q and x["a2 low"] + x["a2 tail"] <= MOST_A**2, f"{name}: R, q or a above its allowance")
        ask(x["tau"] <= TAU and x["eps"] <= EPS and x["largest"] <= BETA_ROOM, f"{name}: tau, eps or the largest Ritz value above what its proof takes")
        ends[name], ions[name] = interval(name, x), x["I"]
        stated = tuple(map(Fr, text["ends"][name]))
        for side, mine, its, sign in zip(("lower", "upper"), ends[name], stated, (1, -1)):
            ask(0 <= sign * (mine - its) < Fr("2.1e-10"), f"{name}: its {side} end {float(its)!r} is not {float(mine)!r} rounded outward")
        ask(ours["E"][name][0] <= ends[name][0] <= ends[name][1] <= ours["E"][name][1], f"{name}: the interval of E is not inside ours")
        ask(ours["ions"][name][0] - OFF_ION <= 2 * ions[name] / ATOMS[name] <= ours["ions"][name][1] + OFF_ION, f"{name}: I is off")
    d = difference({name: tuple(map(Fr, text["ends"][name])) for name in ATOMS}, ions, OFF_ION)
    stated = tuple(map(Fr, text["d"]))
    ask(0 <= d[0] - stated[0] < Fr("2e-4") and 0 <= stated[1] - d[1] < Fr("2e-4"), "the interval of d is not the one in the text, rounded outward")
    ask(ours["d"][0] <= stated[0] < stated[1] <= ours["d"][1], "the interval of d is not inside ours")
    return bad


def main():
    log = from_log(Path(sys.argv[1]).read_text() if len(sys.argv) > 1 else recorded())
    text, ours = from_text((HERE / "reading.md").read_text()), our_intervals()
    for name, x in log.items():
        for label, (low, high) in (("with its allowances for rounding", interval(name, x)), ("without", interval(name, x, False)), ("ours, certified", ours["E"][name])):
            print(f"{name} E, Ry per cell: [{float(low):.13f}, {float(high):.13f}]  {label}")
    print("d, micro-Ry per atom: [{}, {}] (its text), [{:.6f}, {:.6f}] (ours, certified)".format(*text["d"], *map(float, ours["d"])))
    bad = mismatches(log, text, ours)
    print("\n".join(bad) or "the intervals come out again from the recorded numbers and lie inside ours")
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
