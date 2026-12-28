"""Ignition delays of n-heptane/air, one JSON file per run in out/ignition1/. Finished runs are skipped.

    uv run experiments/ignition1/run.py grid                          # A, B10, B2, C, D (E with "extra")
    uv run experiments/ignition1/run.py forward                       # B10f and Cf, which replace kf instead of kr
    uv run experiments/ignition1/run.py groups                        # B10 with and without the entries that matter
    uv run experiments/ignition1/run.py one --variant B10 --T 860 --atm 13.5
    uv run experiments/ignition1/run.py list "swap:1323,1841 860 13.5" ...

Homogeneous adiabatic constant-volume reactor, ideal gas, phi = 1, air = O2 + 3.76 N2. The delay is the time of the
largest dT/dt. A variant is a name from variants.py, or swap:LINES or keep:LINES: B10 restricted to, or without, the
entries that contain these lines of the CHEMKIN file. swapf: and keepf: do the same with B10f, and swapf:fast and
keepf:fast take the entries whose kr*Kc is above the limits in variants.py."""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import cantera as ct
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import variants  # noqa: E402

OUT = variants.ROOT / "out" / "ignition1"
TEMPERATURES = tuple(range(650, 1351, 25))
PRESSURES = (13.5, 41)
MIXTURE = "NC7H16:1, O2:11, N2:41.36"
RTOL, ATOL = 1e-8, 1e-18  # atol in kmol, for a reactor of 1 m3 that holds about 0.1 to 0.8 kmol
END = 100.0  # s


def reactor(gas, t0, atm, rtol=RTOL, atol=ATOL, dense=False):
    gas.TPX = t0, atm * ct.one_atm, MIXTURE
    r = ct.IdealGasMoleReactor(gas, clone=False)
    net = ct.ReactorNet([r])
    net.rtol, net.atol, net.max_steps = rtol, atol, 10**6
    if not dense:
        net.derivative_settings = {"skip-third-bodies": True, "skip-falloff": True}
        net.preconditioner = ct.AdaptivePreconditioner()
    return r, net


def peak(t, y, k):
    """Time of the maximum of the parabola through the points k-1, k and k+1."""
    if not 0 < k < len(t) - 1:
        return t[k]
    a, b, c = np.polyfit(t[k - 1:k + 2] - t[k], y[k - 1:k + 2], 2)
    return t[k] - b / (2 * a) if a < 0 else t[k]


def first_stage(t, rate, main):
    """The first local maximum of dT/dt before the main one after which dT/dt falls to less than half; None if there
    is none. Maxima below 1e-6 of the main one are ignored."""
    k = 1
    while k < main:
        if rate[k] >= rate[k - 1] and rate[k] > rate[k + 1] and rate[k] > 1e-6 * rate[main]:
            later = rate[k:main]
            higher = np.flatnonzero(later > rate[k])
            if later[:higher[0] if len(higher) else None].min() < rate[k] / 2:
                return k
        k += 1
    return None


def simulate(gas, t0, atm, rtol=RTOL, atol=ATOL, dense=False):
    """Runs until dT/dt has fallen to 1 % of its largest value. Two other definitions of the delay as a check: the
    largest d[OH]/dt, and T = T0 + 400 K. The peak of [OH] is not one: at 41 atm [OH] often rises long after ignition."""
    r, net = reactor(gas, t0, atm, rtol, atol, dense)
    start, begin = conserved(gas), time.perf_counter()
    oh = net.global_component_index("OH", 0)
    assert net.component_name(0).endswith("temperature"), net.component_name(0)
    times, temperature, rate, radical, main = [], [], [], [], 0
    while True:
        net.step()
        times.append(net.time)
        temperature.append(r.T)
        slope = net.get_derivative(1)
        rate.append(slope[0])
        radical.append(slope[oh])
        if rate[-1] > rate[main]:
            main = len(rate) - 1
        if r.T > t0 + 1000 and rate[-1] < 0.01 * rate[main]:
            break
        if net.time > END:
            raise ct.CanteraError(f"no ignition within {END} s")
    times, rate, radical, temperature = map(np.array, (times, rate, radical, temperature))
    first, k = first_stage(times, rate, main), int((temperature > t0 + 400).argmax())
    return dict(
        delay=peak(times, rate, main), delay_oh=peak(times, radical, int(radical.argmax())),
        delay_400=float(np.interp(t0 + 400, temperature[k - 1:k + 1], times[k - 1:k + 1])),
        first_stage=None if first is None else peak(times, rate, first),
        T_after_first=None if first is None else float(temperature[first + int(rate[first:main].argmin())]),
        T_last=r.T, **drift(gas, start), steps=len(times), seconds=time.perf_counter() - begin)


def conserved(gas):
    return np.array([gas.elemental_mass_fraction(e) for e in "CHON"]), gas.int_energy_mass


def drift(gas, start):
    """Largest relative change of an element's mass, and the change of the internal energy in units of RT."""
    elements, energy = conserved(gas)
    return dict(element_drift=float(np.abs(elements / start[0] - 1).max()),
                energy_drift=float(abs(energy - start[1]) * gas.mean_molecular_weight / (ct.gas_constant * gas.T)))


def end_state(gas, t0, atm):
    """The state after END seconds against the equilibrium at the same U, V and elements. Dense solver."""
    r, net = reactor(gas, t0, atm, dense=True)
    start, volume, begin = conserved(gas), gas.volume_mass, time.perf_counter()
    result = {}
    for t in (1.0, END):
        net.advance(t)
        result[f"T_{t:g}s"] = r.T
    result.update(drift(gas, start), T_end=r.T, seconds=time.perf_counter() - begin)
    x = gas.X.copy()
    gas.TPX = t0, atm * ct.one_atm, MIXTURE
    gas.UV = start[1], volume
    gas.equilibrate("UV", rtol=1e-9)
    ratios = {n: x[gas.species_index(n)] / gas[n].X[0] for n in ("CO", "H2", "OH", "O", "H", "HO2", "H2O2", "CH4")}
    return dict(result, T_equilibrium=gas.T, distance=float(np.abs(x - gas.X).sum() / 2), ratios=ratios)


_state = {}


def solution(name):
    """The Solution of a variant; the mechanism and the last variant stay in memory."""
    if not _state:
        mechanism = variants.load()
        _state.update(mechanism=mechanism, worst=variants.worst_residuals(mechanism), name=None)
    if _state["name"] != name:
        mechanism, worst = _state["mechanism"], _state["worst"]
        kind, _, lines = name.partition(":")
        if lines:
            entries, forward = mechanism.swapped("B10", worst), kind.endswith("f")
            if lines == "fast":
                assert forward
                lines = ",".join(mechanism.names[e].split(":")[0].replace("+", ",")
                                 for e in variants.fast_forward(mechanism) if e in entries)
            listed = {e for e, entry in enumerate(mechanism.names)
                      if set(entry.split(":")[0].split("+")) & set(lines.split(","))}
            assert listed and listed <= entries, f"not all of these are entries of B10: {lines}"
            gas = mechanism.build({"swap": listed, "keep": entries - listed}[kind.removesuffix("f")], forward=forward)[0]
        else:
            gas = mechanism.variant(name, worst)
        _state.update(name=name, gas=gas)
    return _state["gas"]


def run(job):
    variant, t0, atm, label = job
    path = OUT / f"{variant.replace(':', '_').replace(',', '+')[:120]}-{t0:g}K-{atm:g}atm{label and '-' + label}.json"
    if path.exists():
        return json.loads(path.read_text())
    options = {"tight": dict(rtol=RTOL / 100, atol=ATOL / 100), "dense": dict(dense=True)}.get(label, {})
    result = dict(variant=variant, T=t0, atm=atm, label=label)
    try:
        result.update((end_state if label == "end" else simulate)(solution(variant), t0, atm, **options))
    except ct.CanteraError as error:
        return {**result, "error": str(error)}  # not saved, so the next start tries again
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(result, indent=1))
    partial.rename(path)
    return result


def run_all(jobs, processes=2):
    """Jobs with the same variant follow each other, so that each process rarely rebuilds a mechanism."""
    failed = 0
    with ProcessPoolExecutor(processes) as pool:
        for r in pool.map(run, jobs):
            if "error" in r:
                failed += 1
                print(f"FAILED {r['variant']} {r['T']:g} K {r['atm']:g} atm {r['label']}: {r['error']}", flush=True)
            elif r["label"] == "end":
                print(f"{r['variant']} {r['T']:g} K {r['atm']:g} atm after {END:g} s: T {r['T_end']:.3f} K, equilibrium "
                      f"{r['T_equilibrium']:.3f} K, distance {r['distance']:.2e}, {r['seconds']:.0f} s", flush=True)
            else:
                first = "none" if r["first_stage"] is None else f"{r['first_stage']:.6e}"
                print(f"{r['variant']} {r['T']:g} K {r['atm']:g} atm {r['label']} delay {r['delay']:.6e} s, first stage "
                      f"{first}, OH {r['delay_oh']:.6e}, {r['steps']} steps, {r['seconds']:.0f} s", flush=True)
    return failed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("what", choices=["grid", "extra", "forward", "groups", "checks", "one", "list"])
    parser.add_argument("jobs", nargs="*", help='for list: "VARIANT T ATM"')
    parser.add_argument("--variant", default="A")
    parser.add_argument("--T", type=float, default=860)
    parser.add_argument("--atm", type=float, default=13.5)
    parser.add_argument("--label", default="", choices=["", "tight", "dense", "end"])
    parser.add_argument("--processes", type=int, default=2)
    args = parser.parse_args()
    conditions = [(t, p) for p in PRESSURES for t in TEMPERATURES]
    if args.what == "one":
        jobs = [(args.variant, args.T, args.atm, args.label)]
    elif args.what == "list":
        jobs = [(v, float(t), float(p), args.label) for v, t, p in map(str.split, args.jobs)]
    elif args.what == "groups":
        jobs = [("keep:" + g, t, p, "") for g in (KETONES, f"{KETONES},{ALKENES}") for t, p in conditions]
        jobs += [("swap:" + g, t, p, "") for g in (KETONES, ALKENES, FAST) for t, p in RANKED]
        jobs += [("keep:" + BARELY, t, p, "") for t, p in RANKED[:2]]
        jobs += [("keepf:" + g, t, p, "") for g in ("fast", ALLYLOXY, PEROXY, f"{ALLYLOXY},{PEROXY}")
                 for t, p in conditions]
        jobs += [("swapf:" + g, t, p, "") for g in ("fast", ALLYLOXY, PEROXY) for t, p in RANKED + PEAKS]
        jobs += [(way + ACETONYL, t, p, "") for way in ("swapf:", "keepf:") for t, p in conditions]
    elif args.what == "checks":
        jobs = [(v, t, p, "tight") for v in ("A", "B10", "B10f") for t, p in CHECKED]
        jobs += [(v, t, p, "tight") for v in ("A", "C", "Cf") for t, p in CONTROL]
        jobs += [(v, t, p, "tight") for v in ("A", "B10f") for t, p in PEAKS]
        jobs += [(v, t, p, "dense") for v in ("A", "B10") for t, p in CHECKED[1:3]]
        jobs += [(v, t, p, "end") for v in ("A", "D", "E") for t, p in CHECKED[2:]]
    else:
        names = {"grid": variants.VARIANTS[:-1], "extra": ("E",), "forward": variants.FORWARD}[args.what]
        jobs = [(v, t, p, "") for v in names for t, p in conditions]
    return run_all(jobs, args.processes) > 0


CHECKED = ((700, 13.5), (825, 13.5), (1200, 13.5), (850, 41))  # low, NTC, high T, high pressure
CONTROL = ((975, 13.5), (1025, 41))  # where C changes the delay most
RANKED = ((825, 13.5), (875, 41), (1100, 13.5), (1225, 41))  # where singles.py ranks the entries of B10 and B10f
PEAKS = ((900, 13.5), (950, 41))  # where B10f changes the delay most; its entries are ranked here too
KETONES = "4132,4140,5314,5324"  # methyl ketones + HO2 or CH3O2
BARELY = "4132,5314"  # the two of these with HO2; their largest factors are 10.2 and 10.4
ALKENES = "3582,3584,3586,1809"  # hexenes = two radicals, C4H71-3 = C4H6 + H
FAST = "1323,1841,2573,2253,1026,3586"  # kf/Kc above 1e15 cm3/(mol s) and far above the printed reverse rate
ACETONYL = "882"  # CH3COCH2 = CH2CO + CH3
ALLYLOXY = "1549"  # C3H5O + O2 = C2H3CHO + HO2
PEROXY = ",".join(map(str, range(4337, 4368, 2)))  # the 16 lines NC7H16 + C7H15O2 = C7H15 + C7H15O2H

if __name__ == "__main__":
    sys.exit(main())
