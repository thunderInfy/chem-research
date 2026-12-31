"""Which of the 120 reactions that the rule of scaling.LEAVE_OUT leaves out move the methane delay? Floats with Cantera, no proof.

    uv run python experiments/vign1/left_out.py    from the root of the repository, after tools/fetch.py; writes left_out.json here

The delay is compare.delay, the rule is check.kept. A reaction is named by its number in grimech30.dat, from 1. It is left out by the rate
multiplier 0. All shifts are relative to the delay of the full mechanism. Every delay goes to out/left_out.jsonl when it is done, and a
delay that stands there is not computed again. Two processes, nice 10."""
import itertools
import json
import multiprocessing
import os
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
from scaling import CASES, GRI30, LEAVE_OUT  # noqa: E402  (first: it limits the threads of OpenBLAS)
import cantera as ct  # noqa: E402
import numpy as np  # noqa: E402
from cantera import ck2yaml  # noqa: E402
from check import kept  # noqa: E402
from chemcert.mechanism import read_mechanism  # noqa: E402
from chemcert.reader import read_thermo  # noqa: E402
from compare import delay  # noqa: E402

DONE, RESULT = Path("out/left_out.jsonl"), HERE / "left_out.json"
RULE = LEAVE_OUT["gri30-c2"]
# Cantera's delays at TIGHT in section 3 of notes/reduction-error.md: full, reduced
KNOWN = {"gri30": (1.100201558389697e-3, 1.098431194123417e-3), "gri30-10atm": (1.721563468701910e-4, 1.715285011592833e-4),
         "gri30-1800K": (1.031555620603111e-4, 1.031118507546303e-4)}
USED, FINER, TIGHT = (1e-10, 1e-18), (1e-12, 1e-20), (1e-14, 1e-24)  # rtol, atol
LIMIT = 1e-3
GRID, MARKS = 4000, (0.5, 0.9, 1.0)  # of `progress`: steps up to the full delay, and the parts of it at which its sums are kept
BUDGET, CLOSED = ("CH3", "C2H5", "H"), ("C2H6", "C2H4", "H2O", "CO")
CHECKED = 12  # so many of the largest shifts are computed at FINER too, and as many spread over the rest


def read():
    """The reactions of our reader and of Cantera, in the order of the file, and the sets of numbers that a rule leaves out."""
    with tempfile.TemporaryDirectory() as folder:
        name = str(Path(folder) / "gri30.yaml")
        ck2yaml.convert(*map(str, GRI30), out_name=name, quiet=True, permissive=True)
        gas = ct.Solution(name)
    ours, thermo = read_mechanism(GRI30[0].read_text(encoding="latin-1")), read_thermo(GRI30[1], skip_unreadable=True)
    for a, b in zip(ours.reactions, gas.reactions(), strict=True):
        net = {s: b.products.get(s, 0) - b.reactants.get(s, 0) for s in {*b.reactants, *b.products}}
        if {s: v for s, v in net.items() if v} != {s: float(v) for s, v in a.nu.items()}:
            raise SystemExit(f"not the same reaction: {a} and {b.equation}")

    def left(rule):
        stay = {id(r) for r in kept({"leave_out": rule}, ours, thermo)}
        return frozenset(k for k, r in enumerate(ours.reactions, 1) if id(r) not in stay)
    atoms = [thermo.species[s].composition for r in ours.reactions for s in r.nu]
    return gas, left, {e: max(a.get(e, 0) for a in atoms) for e in "NCHO"}


def rules(left, most, whole):
    """Every rule of the form of check.kept that leaves out nothing beyond `whole`: {left out: the first such rule}. A count above `most` is
    no condition."""
    found = {}
    for counts in itertools.product(*(range(1, most[e] + 2) for e in most)):
        rule = {e: n for (e, m), n in zip(most.items(), counts) if n <= m}
        if rule and (out := left(rule)) and out <= whole and (out not in found or len(rule) < len(found[out])):
            found[out] = rule
    return found


def start():
    global GAS
    os.nice(10)
    GAS = read()[0]


def one(job):
    case, (rtol, atol), out = job
    for k in range(GAS.n_reactions):
        GAS.set_multiplier(0.0 if k + 1 in out else 1.0, k)
    _, t0, pressure, moles, _ = CASES[case]
    return job, delay(lambda: GAS, dict(t0=t0, rise=400, pressure=pressure, moles=moles), rtol, atol, KNOWN[case][0])


def progress(job):
    """What the reactions have done in a run at USED, integrated over time by the trapezoid rule on an even grid. The amounts are per CH4 at
    the start. `closure`: largest relative distance between the integral and the amount of a species that is there, over CLOSED."""
    case, out, numbers = job
    for k in range(GAS.n_reactions):
        GAS.set_multiplier(0.0 if k + 1 in out else 1.0, k)
    _, t0, pressure, moles, _ = CASES[case]
    GAS.TPX = t0, pressure, {s: float(v) for s, v in moles.items()}
    fuel, nu = GAS["CH4"].concentrations[0], GAS.product_stoich_coeffs - GAS.reactant_stoich_coeffs
    net = ct.ReactorNet([ct.IdealGasReactor(GAS, clone=False)])
    net.rtol, net.atol = USED
    times, total, before, found = np.linspace(0, KNOWN[case][0], GRID + 1), 0, GAS.net_rates_of_progress, {}
    for n, t in enumerate(times[1:], 1):
        net.advance(t)
        now = GAS.net_rates_of_progress
        total, before = total + (before + now) * times[1] / 2 / fuel, now
        if n / GRID in MARKS:
            there = {s: GAS[s].concentrations[0] / fuel for s in (*CLOSED, *BUDGET)}
            budget = {}
            for s in BUDGET:
                flow = nu[GAS.species_index(s)] * total
                budget[s] = {"made": flow[flow > 0].sum(), "lost": -flow[flow < 0].sum(), "there": there[s],
                             "largest": {int(k) + 1: flow[k] for k in np.argsort(-abs(flow))[:8] if flow[k]}}
            found[n / GRID] = {"T": GAS.T, "closure": max(abs(nu[GAS.species_index(s)] @ total / there[s] - 1) for s in CLOSED if there[s]),
                               "net": {k: total[k - 1] for k in numbers}, "budget": budget}
    return found


class Delays(dict):
    """{(case, tolerances, reactions left out): delay in s}, kept in DONE."""

    def __init__(self, pool):
        self.pool = pool
        DONE.parent.mkdir(exist_ok=True)
        for line in DONE.read_text().splitlines() if DONE.exists() else []:
            if line.endswith("}"):  # not cut off by an interruption
                x = json.loads(line)
                self[x["case"], tuple(x["tolerances"]), frozenset(x["out"])] = x["delay"]

    def need(self, outs, tolerances=USED):
        jobs = [job for out in dict.fromkeys(map(frozenset, outs)) for case in KNOWN if (job := (case, tolerances, out)) not in self]
        print(f"{len(jobs)} delays at {tolerances}", flush=True)
        with DONE.open("a") as file:
            for (case, _, out), value in self.pool.imap_unordered(one, jobs):
                self[case, tolerances, out] = value
                print("\n" + json.dumps(dict(case=case, tolerances=tolerances, out=sorted(out), delay=value)), file=file, flush=True)

    def shift(self, out, back=frozenset(), tolerances=USED):
        """(delay without `out` - delay without `back`) / full delay, for the three cases."""
        return [(self[c, tolerances, frozenset(out)] - self[c, tolerances, frozenset(back)]) / self[c, tolerances, frozenset()] for c in KNOWN]


def largest(shifts):
    return max(map(abs, shifts))


def main():
    gas, left, most = read()
    everything, full = left(RULE), frozenset()
    groups = {e: left({e: n}) for e, n in RULE.items()}
    forms = rules(left, most, everything)
    with multiprocessing.Pool(2, start) as pool:
        delays = Delays(pool)
        delays.need([full, everything], TIGHT)
        for case, known in KNOWN.items():
            for out, value in zip((full, everything), known):
                gap = delays[case, TIGHT, out] / value - 1
                print(f"{case}, {len(out)} left out: relative distance from the note {gap:+.1e}", flush=True)
                if abs(gap) > 1e-10:
                    raise SystemExit("does not agree with the note")
        delays.need([full, everything, *groups.values(), *forms])
        delays.need([{k} for k in everything])
        delays.need([everything - {k} for k in everything])
        without = {k: delays.shift({k}) for k in sorted(everything)}
        back = {k: delays.shift(everything - {k}, everything) for k in sorted(everything)}

        order, steps, out = sorted(everything, key=lambda k: -largest(back[k])), [], everything
        while largest(delays.shift(out)) > LIMIT:
            out = out - {order[len(steps)]}
            delays.need([out])
            steps.append({"put back": order[len(steps)], "d": delays.shift(out)})

        sample = {*order[:CHECKED], *order[CHECKED::len(order[CHECKED:]) // CHECKED]}
        checks = [(full, full), (everything, full), *((g, full) for g in groups.values()), (out, full),
                  *(({k}, full) for k in sample), *((everything - {k}, everything) for k in sample)]
        delays.need([o for pair in checks for o in pair], FINER)
        noise = [max(abs(a - b) for a, b in column) for column in
                 zip(*(zip(delays.shift(*pair), delays.shift(*pair, FINER)) for pair in checks))]
        jobs = [(case, o, sorted(groups["C"])) for case in KNOWN for o in (full, everything)]
        runs = dict(zip(((c, len(o)) for c, o, _ in jobs), pool.map(progress, jobs, chunksize=1)))
    result = {
        "what": "floats from left_out.py, nothing proven; shifts relative to the full delay, one for each case; reactions by number in the file, from 1",
        "cantera": ct.__version__, "cases": list(KNOWN), "tolerances": USED, "rule": RULE,
        "full delay in s": [delays[c, USED, full] for c in KNOWN], "d": delays.shift(everything),
        "d at the tightest tolerances": delays.shift(everything, tolerances=TIGHT),
        "noise": {"what": "largest change of a shift from these tolerances to the finer ones", "finer": FINER, "shifts compared": len(checks), "largest": noise},
        "groups": {e: {"left out": sorted(g), "d": delays.shift(g)} for e, g in groups.items()},
        "rules": [{"rule": rule, "left out": len(o), "d": delays.shift(o)} for o, rule in sorted(forms.items(), key=lambda x: len(x[0]))],
        "sum of single shifts": {"left out of the full": [sum(c) for c in zip(*without.values())], "put back": [sum(c) for c in zip(*back.values())]},
        "repair": steps,
        "progress": {"what": f"net progress of the reactions up to parts {MARKS} of the full delay, in mol per mol of CH4 at the start; in "
                     "the budgets by reaction, made positive and lost negative",
                     "full": [runs[c, 0] for c in KNOWN], "reduced": [runs[c, len(everything)] for c in KNOWN]},
        "reactions": {k: {"equation": gas.reaction(k - 1).equation, "left out of the full": without[k], "put back": back[k]} for k in order}}
    text = json.dumps(result, indent=1)
    RESULT.write_text(text + "\n")
    print(f"wrote {RESULT}")


if __name__ == "__main__":
    main()
