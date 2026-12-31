"""The blind values for nine more H2 vectors against the enclosures of our checkers, for the same certificates.

    uv run python experiments/h2_vectors_blind_2/compare.py            # rerun/values and rerun/levels against ours.json
    uv run python experiments/h2_vectors_blind_2/compare.py --ours     # first run our checkers and write ours.json
    uv run python experiments/h2_vectors_blind_2/compare.py --ours FOLDER     # another folder with the outputs values and levels

The blind values are estimates, not enclosures. Exit code 1 if something does not fit, with one line for each mismatch. All
comparisons are exact, in fractions."""
import hashlib
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent))
from h2_vectors_blind.compare import CERTIFICATES, our_values  # noqa: E402

DISTANCES = "0.9", "1.2", "1.3", "1.35", "1.6", "2", "4", "5", "6"
S = {R: F(1) for R in DISTANCES} | {"4": F(11, 20), "5": F(7, 25), "6": F(7, 50)}    # the test compares them with the certificates
# Our bound is the lower end of the interval below, rounded down to nine decimals. At 0.9 more is lost, 5.2e-9: tau is wide there, and FLINT
# divides by a ball with a relative half width above about 1e-6 with coarser bounds (division.py). The bound is still true, only lower.
LOSS = {"0.9": F(6, 10**9)}
NAMES = "N", "E", "tau", "g", "o"


def enclosures(ours):
    """{name: (lower, upper)} from a row of ours.json. There E is called E_s if s < 1."""
    rows = "<u,u>", "E" if "E" in ours else "E_s", "tau", "even", "odd"
    return {name: tuple(map(F, ours[row])) for name, row in zip(NAMES, rows)}


def bound(R, E, tau, g, o, other_E=None):
    """L of P5, written as E - 1/((rho - E)/((rho - e0) tau/s) + 1/(E - e0)). `other_E` replaces the E behind the minus sign."""
    e0, rho = 2 * g + 1 / F(R), 1 / F(R) + min(g - F(1, 2), 2 * o)
    inner = E if other_E is None else other_E
    assert e0 < inner < rho and tau > 0
    return E - 1 / ((rho - inner) / ((rho - e0) * tau / S[R]) + 1 / (inner - e0))


def bound_interval(R, own):
    """Every L that some E, tau, g, o in our enclosures give. In the form above L falls when tau grows, and rises with e0 and with rho,
    so with g and with o. In E it need not be monotonic: the two E are taken at opposite ends."""
    (E0, E1), (t0, t1), (g0, g1), (o0, o1) = (own[name] for name in NAMES[1:])
    return bound(R, E0, t1, g0, o0, E1), bound(R, E1, t0, g1, o1, E0)


def blind_values(values, levels):
    """{R: {name: number}} from the last row for each R in the outputs of main.py and levels.py, the one with the finest settings.
    results.py prints L with 17 digits only, so L is computed here from these numbers."""
    found = {R: {} for R in DISTANCES}
    for R, *numbers in re.findall(r"^(\S+) 512 52 7 (\S+) (\S+) (\S+) bits", values, re.M):
        found[R].update(zip(NAMES[:3], map(F, numbers)))
    for R, *numbers in re.findall(r"^(\S+) 512 40 320 7 64 (\S+) (\S+)$", levels, re.M):
        found[R].update(zip(NAMES[3:], map(F, numbers)))
    for R, row in found.items():
        row["L"] = bound(R, *(row[name] for name in NAMES[1:]))
    return found


def table_values(text):
    """The first table of its text: {R: {name: number as printed}}."""
    rows = re.findall(r"^\| (\S+) \| \S+ \| (\S+) \| (\S+) \| (\S+) \| (\S+) \| (\S+) \| (\S+) \| 15 \|$", text, re.M)
    return {R: dict(zip((*NAMES, "L"), numbers)) for R, *numbers in rows}


def mismatches(blind, ours, table):
    """One line of text for each thing that does not fit."""
    bad = []
    for R in DISTANCES:
        own = enclosures(ours[R])
        for name in NAMES:
            if not own[name][0] <= blind[R][name] <= own[name][1]:
                bad.append(f"R = {R}: {name} is not inside our enclosure")
        low, high = bound_interval(R, own)
        if not low <= blind[R]["L"] <= high:
            bad.append(f"R = {R}: L is not inside the interval that our enclosures give")
        if F(ours[R]["L"]) > low:    # if not, no L in that interval is below our bound
            bad.append(f"R = {R}: our bound {ours[R]['L']} is above the lower end of that interval")
        if low - F(ours[R]["L"]) >= LOSS.get(R, F(1, 10**9)):
            bad.append(f"R = {R}: our bound {ours[R]['L']} is further below that interval than rounding explains")
        for name, number in table[R].items():    # its text says what its programs print; for L also: its formula is ours
            if abs(F(number) - blind[R][name]) > F(1, 2 * 10**len(number.split(".")[1])):
                bad.append(f"R = {R}: {name} in the table of reading.md is not the rounded value")
    return bad


def differences(R, blind, ours):
    """Its L minus our bound, and how far our bound would rise with its tau, its g or its o alone in place of our end."""
    own = enclosures(ours)
    ends = {"E": own["E"][0], "tau": own["tau"][1], "g": own["g"][0], "o": own["o"][0]}
    rises = {name: bound(R, **{**ends, name: blind[name]}) - bound(R, **ends) for name in ("tau", "g", "o")}
    return {"L": blind["L"] - F(ours["L"]), **rises}


def main(arguments):
    if "--ours" in arguments:
        with ProcessPoolExecutor(2) as pool:
            rows = dict(zip(DISTANCES, pool.map(our_values, DISTANCES)))
        (HERE / "ours.json").write_text(json.dumps(rows, indent=1) + "\n")
    folder = Path(([a for a in arguments if a != "--ours"] or [HERE / "rerun"])[0])
    ours = json.loads((HERE / "ours.json").read_text())
    for R in DISTANCES:
        if hashlib.sha256((CERTIFICATES / f"h2-depth-R{R}.json").read_bytes()).hexdigest() != ours[R]["sha256"]:
            print(f"ours.json was made from another certificate at R = {R}: run with --ours")
            return 1
    blind = blind_values((folder / "values").read_text(), (folder / "levels").read_text())
    bad = mismatches(blind, ours, table_values((HERE / "reading.md").read_text()))
    for R in DISTANCES:
        own = enclosures(ours[R])
        print(f"R = {R}: width of our enclosures", *(f"{name} {float(own[name][1] - own[name][0]):.0e}" for name in NAMES), end=" | ")
        rise = {name: f"{float(x):.2e}" for name, x in differences(R, blind[R], ours[R]).items()}
        print(f"its L - ours {rise['L']}; our bound with its tau +{rise['tau']}, its g +{rise['g']}, its o +{rise['o']}")
    print("\n".join(bad) or "all 45 values lie inside our enclosures, and the nine L inside the intervals that these give; none is below our bound")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
