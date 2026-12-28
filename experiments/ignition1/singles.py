"""Which entries move the delay: swap each entry of a variant alone and record the change of the delay against A.

    uv run experiments/ignition1/singles.py run B10 825 13.5       # 301 runs, about 3 minutes with 2 processes
    uv run experiments/ignition1/singles.py show                   # the largest ones of every finished or partial list
    uv run experiments/ignition1/singles.py rates 4132 3586        # printed and swapped rates of the entries with these lines

All swaps use one Solution. It holds the published reactions and, for each entry of the variant, a reversible copy of
the forward ones; multipliers of 0 and 1 choose between them, so the mechanism is built once per process. Results go to
out/ignition1-singles/, one line per swap; finished ones are skipped. rtol 1e-6, atol 1e-18."""
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import cantera as ct
import numpy as np
import run
import variants

OUT = variants.ROOT / "out" / "ignition1-singles"
TABLE = variants.Path(__file__).resolve().parent / "singles.csv"
TOLERANCES = 1e-6, 1e-18


class Switched:
    def __init__(self, variant):
        self.mechanism = m = variants.load()
        self.worst = variants.worst_residuals(m)
        self.entries = sorted(m.swapped(variant, self.worst))
        published = ct.Solution(m.path).reactions()
        reactions, copies = list(published), ct.Solution(m.path).reactions()
        self.copy = {}
        for e in self.entries:
            for i in m.forward[e]:
                copies[i].reversible = True
                self.copy.setdefault(e, []).append(len(reactions))
                reactions.append(copies[i])
        for r in reactions:
            r.duplicate = True  # only switches off the test for duplicates
        self.gas = ct.Solution(thermo="ideal-gas", kinetics="gas", species=m.gas.species(), reactions=reactions)
        self.swapped = set()
        for e in self.entries:
            self.set(e, False)

    def set(self, e, swapped):
        for i in self.mechanism.forward[e] + self.mechanism.reverse[e]:
            self.gas.set_multiplier(0 if swapped else 1, i)
        for i in self.copy[e]:
            self.gas.set_multiplier(1 if swapped else 0, i)
        (self.swapped.add if swapped else self.swapped.discard)(e)

    def delay(self, entries, t, atm):
        for e in set(self.swapped) - set(entries):
            self.set(e, False)
        for e in entries:
            self.set(e, True)
        return run.simulate(self.gas, t, atm, *TOLERANCES)["delay"]


_state = {}


def one(job):
    variant, t, atm, which = job
    if variant not in _state:
        _state.clear()
        _state[variant] = Switched(variant)
    s = _state[variant]
    chosen = {"none": [], "all": s.entries}.get(which) if isinstance(which, str) else [which]
    try:
        result = dict(delay=s.delay(chosen, t, atm))
    except ct.CanteraError as error:
        result = dict(error=str(error)[:300])
    name = which if isinstance(which, str) else s.mechanism.names[which]
    return dict(which=name, residual=None if isinstance(which, str) else float(np.exp(s.worst[which])), **result)


def run_list(variant, t, atm):
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{variant}-{t:g}K-{atm:g}atm.jsonl"
    done = {json.loads(line)["which"] for line in path.read_text().splitlines()} if path.exists() else set()
    mechanism = variants.load()
    entries = sorted(mechanism.swapped(variant, variants.worst_residuals(mechanism)))
    jobs = [(variant, t, atm, w) for w in ("none", "all", *entries)
            if (w if isinstance(w, str) else mechanism.names[w]) not in done]
    failed = 0
    with ProcessPoolExecutor(2) as pool, path.open("a") as handle:
        for r in pool.map(one, jobs):
            if "error" in r:
                failed += 1
                print("FAILED", r, flush=True)
            else:
                handle.write(json.dumps(r) + "\n")
                handle.flush()
    print(f"{path.name}: {len(jobs)} runs, {failed} failed", flush=True)
    return failed


def show(count=12):
    rows = []
    for path in sorted(OUT.glob("*.jsonl")):
        found = {r["which"]: r for r in map(json.loads, path.read_text().splitlines())}
        base = found.pop("none")["delay"]
        together = found.pop("all", None)
        change = {n: 100 * (r["delay"] / base - 1) for n, r in found.items()}
        order = sorted(change, key=lambda n: -abs(change[n]))
        print(f"\n{path.stem}: {len(found)} single swaps, sum {sum(change.values()):+.2f} %, "
              f"all at once {100 * (together['delay'] / base - 1) if together else float('nan'):+.2f} %, "
              f"{sum(abs(c) > 0.1 for c in change.values())} above 0.1 %")
        for n in order[:count]:
            print(f"  {change[n]:+.3f} %  {n}  (largest residual: factor {found[n]['residual']:.3g})")
        variant, t, atm = path.stem.split("-")
        rows += [(variant, t[:-1], atm[:-3], n.split(":")[0], n.split(":")[1].strip(), f"{found[n]['residual']:.4g}",
                  f"{change[n]:.4f}") for n in order if abs(change[n]) >= 0.02]
    with TABLE.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["variant", "T", "atm", "lines", "reaction", "largest_residual_factor", "change_percent"])
        writer.writerows(rows)


def to_mol_cm3(reaction):
    """The factor that takes a rate constant from kmol and m3 to mol and cm3. A third body counts as a reactant."""
    third = reaction.third_body is not None and reaction.third_body.name == "M"
    return 1000 ** (sum(reaction.reactants.values()) + third - 1)


def rates(lines, temperatures=(500.0, 825.0, 1225.0, 2000.0)):
    m = variants.load()
    rows, k = m.residuals(temperatures), []
    for t in temperatures:
        m.gas.TP = t, ct.one_atm
        k.append(m.gas.forward_rate_constants)
    for e, name in enumerate(m.names):
        if set(name.split(":")[0].split("+")) & set(lines):
            print(name)
            for way, indices in (("forward", m.forward[e]), ("reverse", m.reverse[e])):
                for i in indices:
                    r = m.gas.reaction(i)
                    unit = to_mol_cm3(r)
                    print(f"  {way}: A {r.rate.pre_exponential_factor * unit:.4g} (mol, cm3, s), n "
                          f"{r.rate.temperature_exponent:g}, E {r.rate.activation_energy / 4.184e6:.5g} kcal/mol")
            unit = to_mol_cm3(m.gas.reaction(m.reverse[e][0]))
            for j, t in enumerate(temperatures):
                printed = k[j][m.reverse[e]].sum() * unit
                print(f"  {t:g} K: kf/kr = {np.exp(rows[j][e]):.3g} Kc; printed kr {printed:.3g}, kf/Kc "
                      f"{printed * np.exp(rows[j][e]):.3g}")


if __name__ == "__main__":
    if sys.argv[1] == "rates":
        sys.exit(rates(sys.argv[2:]))
    if sys.argv[1] == "run":
        sys.exit(run_list(sys.argv[2], float(sys.argv[3]), float(sys.argv[4])) > 0)
    show()
