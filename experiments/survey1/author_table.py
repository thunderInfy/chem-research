"""python experiments/survey1/author_table.py [--write]    from results/KEY.json and the mechanism files in cache/
python experiments/survey1/author_table.py --stored [--write]    from results/author_table.json alone

Every single direction above 10 k_lim somewhere in 500-2000 K, for the author of a mechanism: which line to open, at what
T, how large. With --write: results/author_table.json (what is read from the certificates and the files),
author_table.csv (also every direction above 1 k_lim) and notes/author-table.md. Without it, print the note.

Which stored numbers are used: for a single direction the certified lower bound `low` at `T` of the certificate, which does
not depend on F. For a falloff line at a pressure the certificate has one witness for each F: rows above 10 k_lim use
the one for F = 10, never the one for F = 1, which can be at a lower pressure. The columns "above 1" of the CSV use F = 1.

Rows with "entries": a reactant has several transport entries that differ. The checker proves a lower bound of k/k_lim for them,
with the largest sigma and eps of all entries. Here, at one T, an upper one is added, with the smallest (`largest_ratio`).
"""
import csv
import hashlib
import io
import json
import sys
import tomllib
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_recompute as second  # noqa: E402
from mechanisms import MECHANISMS, RANGES, ROOT, bath, options  # noqa: E402
from table import RESULTS, markdown  # noqa: E402

from chemcert import collision_check as check  # noqa: E402
from chemcert.falloff import Undefined, values  # noqa: E402
from chemcert.mechanism import is_plog, plog_table, sides  # noqa: E402
from chemcert.outward import above, below  # noqa: E402

HERE = Path(__file__).resolve().parent
NOTE, STORED, CSV, CAUSES = (ROOT / "notes" / "author-table.md", RESULTS / "author_table.json", RESULTS / "author_table.csv",
                             HERE / "causes.toml")
RANGE, F, HOT = "500-2000", 10, Fraction(1000)
PARTS = {1: "The rate at a stated condition", 2: "The printed kinf only", 3: "Neither of the two"}
FALLOFF_DATA = "LOW", "HIGH", "TROE", "SRI"
WITH_ENERGY = "LOW", "HIGH"  # their third number is in the energy unit of the file; the temperatures of TROE and SRI are in K


# --- From the files: what a row needs, without any decision about it ---

def fold(side):
    """{name in capitals: coefficient}, in alphabetical order. Two names that differ only in case are added."""
    found = {}
    for name, count in side.items():
        found[name.upper()] = found.get(name.upper(), 0) + Fraction(count)
    return {name: str(found[name]) for name in sorted(found)}


def arrhenius(rate, kelvin):
    """A in mol, cm3, s, K as in all the files, n, and E/R in K, exact."""
    return [str(rate.a.value), str(rate.n.value), str(rate.e.value * kelvin)]


def parameters(r, kind, kelvin):
    """The printed numbers from which k of this direction is computed, as exact text in one unit."""
    if kind == check.EXPLICIT:  # the forward rate, LOW, TROE and SRI do not enter a printed reverse rate
        return {"from": "REV", "REV": arrhenius(r.reverse, kelvin)}
    found = {"from": "Kc" if kind == check.THERMAL else "forward"}
    if is_plog(r):
        table = plog_table(r)[0]
        return found | {"PLOG": [[str(p.value), sorted(arrhenius(x, kelvin) for x in rates)] for p, rates in table]}
    found["A, n, E"] = arrhenius(r.forward, kelvin)
    if r.falloff:
        found["collider"] = r.collider.upper()
        for key, text in zip(r.keywords, r.data):
            if key in FALLOFF_DATA:
                numbers = values(key, text.replace(",", " "))
                found[key] = [str(x * kelvin if key in WITH_ENERGY and i == 2 else x) for i, x in enumerate(numbers)]
        found["efficiencies"] = {n.upper(): str(Fraction(v)) for n, v in sorted(r.efficiencies.items())}
    return found


def printed(r, kind):
    """The three numbers of the line, or of REV, as the file prints them."""
    rate = r.reverse if kind == check.EXPLICIT else r.forward
    return "PLOG table" if is_plog(r) else ("REV " if kind == check.EXPLICIT else "") + " ".join(
        x.text for x in (rate.a, rate.n, rate.e))


def card(name, thermo):
    """Where the thermo entry of a species is, and a hash of what enters Kc: Tmid and the fourteen coefficients."""
    s = thermo.species[name]
    numbers = " ".join(str(x.value) for x in (s.tmid, *s.low, *s.high))
    return {"species": name, "line": s.line, "several entries": name in thermo.repeated,
            "data": hashlib.sha256(numbers.encode()).hexdigest()[:16]}


def bounds(ball):
    """[lower, upper bound] of k/k_lim, rounded outward, or None. ball: around its logarithm."""
    return None if ball is None or not ball.is_finite() else [below(ball.exp(), ".6g"), above(ball.exp(), ".6g")]


def largest_ratio(ratio, t):
    """Ball around ln(k/k_lim) at T = t with the smallest sigma and the smallest eps of the entries of each reactant. k_lim grows
    with both, so k/k_lim is at most this for every printed entry and every mix of them, as it is at least ratio.at(t), which has
    the largest. Any sigma and eps between the smallest and the largest are covered too. None if k is not certainly positive."""
    smallest = ratio._limit(*([min(getattr(x, number).value for x in found) for found in ratio.entries] for number in ("sigma", "eps")))
    return ratio._log(ratio.terms(t, t), check.ball(t), check.log_ball(t), smallest)


def at_temperature(direction, problem, t, pressure=None, gas=None):
    """Bounds of k/k_lim at exactly t with the functions of the checker, or None if they show no value there. pressure (atm):
    of a PLOG table, or with gas that of a falloff line in this gas. A falloff line without gas: its printed kinf. If a reactant has
    transport entries that differ, the two bounds are for every entry and every mix of them."""
    of_line = {str(r.line): r for r in problem.mechanism.reactions}
    if any(c.nu is not None and problem.kc_fault(of_line[c.name[:-1]], at=t) for c in direction.channels):
        return None  # among the reasons: the thermo data do not cover t
    if gas:
        rate = check.AtPressure(direction, problem, gas)
        try:
            return None if rate.obstacle else bounds(rate.at(t, pressure))
        except Undefined:
            return None
    if pressure is not None:
        if not direction.defined_at(pressure, t, problem.kelvin):
            return None
        direction, exact = direction.at_pressure(pressure)
        if not exact:
            return None
    ratio = check.Ratio(direction, problem)
    pair = bounds(ratio.at(t))
    if pair and ratio.one_sided:
        pair[1] = bounds(largest_ratio(ratio, t))[1]
    return pair


def facts(problem, found, gas):
    """What the rows of one mechanism need. found: one range of results/KEY.json. The first list has every single direction
    above k_lim, the witnesses at a pressure join it by their channels, and the last ones are those with transport entries that differ."""
    of_line = {str(r.line): r for r in problem.mechanism.reactions}
    falloff = found["falloff at a pressure"]
    witnesses = {"+".join(w["channels"]): w for w in falloff["witnesses"]}
    singles = {"+".join(item["channels"]): item for item in found["exceeding"]}
    one_sided = {"+".join(item["channels"]): item for item in found["transport entries differ"]["exceeding"]}
    rows = []
    for name in {**singles, **witnesses, **one_sided}:
        direction = (problem.one_sided if name in one_sided else problem.directions)[name]
        item, witness = singles.get(name) or one_sided.get(name), witnesses.get(name)
        channels = [(c, of_line[c.name[:-1]]) for c in direction.channels]
        left, right = sides(channels[0][1])
        sides_of = (left, right) if direction.channels[0].name[-1] == "f" else (right, left)
        plog = direction.kind == check.PLOG
        row = {"direction": direction.label, "class": direction.kind,
               "channels": [{"name": c.name, "equation": r.equation, "printed": printed(r, c.kind),
                             "rate": parameters(r, c.kind, problem.kelvin)} for c, r in channels],
               "reactants": fold(sides_of[0]), "products": fold(sides_of[1]),
               "cards": [card(n, problem.thermo) for n in sorted({n for c in direction.channels for n in c.nu or ()})]}
        if item:
            row |= {x: item[x] for x in ("T", "P", "low") if x in item}
            row["low within digits"] = (item["within_digits"] or {}).get("low")
            row["at 1000 K"] = at_temperature(direction, problem, HOT, Fraction(item["P"]) if plog else None)
        if direction.kind == check.HIGH_PRESSURE:
            row["no witness possible"] = check.ENTRIES_DIFFER if name in one_sided else falloff["no witness possible"].get(name)
            row["at a pressure"] = {f: {**w, "gas": gas, "at 1000 K": at_temperature(
                direction, problem, HOT, Fraction(w["P"]), gas)} for f in ("1", str(F))
                if witness and (w := witness["at"][f])}
        if name in one_sided:
            row["entries"] = item["entries"]
            row["at the witness"] = at_temperature(direction, problem, Fraction(item["T"]), Fraction(item["P"]) if plog else None)
        rows.append(row)
    return rows


def extract():
    """The stored file, from the results and the mechanism files that they were made from."""
    from survey import sources  # noqa: PLC0415
    first, last = map(Fraction, RANGES[RANGE])
    stored = {}
    for key in MECHANISMS:
        result, files = json.loads((RESULTS / f"{key}.json").read_text(encoding="utf-8")), sources(key)
        if result["sha256"] != [file.sha256 for file in files]:
            raise SystemExit(f"{key}: the results were made from other files")
        problem = check.load(*files, first, last, **options(key))
        stored[key] = {"name": result["name"], "files": result["files"], "sha256": result["sha256"],
                       "rows": facts(problem, result["collision"][RANGE], bath(key))}
    return {"range_K": RANGES[RANGE], "factor": F, "mechanisms": stored}


# --- From the stored file: parts, groups, tables ---

def answer(pair, factor=F):
    """Is k above factor k_lim, from its two bounds?"""
    if pair is None:
        return "not shown"
    return "yes" if Fraction(pair[0]) > factor else "no" if Fraction(pair[1]) <= factor else "not shown"


def bound_at_hot(row):
    """(">=", lower bound) for the answer yes, ("<=", upper bound) for no, of k/k_lim at 1000 K as stored, or None if the answer is not shown."""
    shown = answer(row["hot"])
    if shown == "not shown":
        return None
    return (">=", row["hot"][0]) if shown == "yes" else ("<=", row["hot"][1])


def hot_cell(row):
    """The bound rounded in its own direction: a lower one down, an upper one up. Empty if there is none. Both ends if the transport
    entries of a reactant differ: they are apart because of the entries, not because of the computation."""
    if "entries" in row and row["hot"]:
        return ends(row["hot"])
    if (found := bound_at_hot(row)) is None:
        return ""
    sign, value = found
    return f"{sign} {(below if sign == '>=' else above)(value, '.4g')}"


def ends(pair):
    return f"{below(pair[0], '.4g')} to {above(pair[1], '.4g')}"


def answer_cell(row):
    shown = answer(row["hot"])
    return f"{shown}, for every printed entry" if "entries" in row and shown != "not shown" else shown


def entries_reason(row):
    """Why such a row has two ends, and the ends. Empty for the other rows."""
    if "entries" not in row:
        return ""
    several = [f"{name} (lines {', '.join(str(x['line']) for x in found)} of the transport file)" for name, found in row["entries"].items()
               if len({(Fraction(x["sigma"]), Fraction(x["eps"])) for x in found}) > 1]
    hot = f" and {ends(row['at 1000 K'])} at {HOT} K" if row["at 1000 K"] else ""
    return (f"transport entries that differ: {' and '.join(several)}; for every printed entry and every mix of them k/k_lim is "
            f"{ends(row['at the witness'])} at {number(row['T'])} K{hot}")


def size(row):
    """Sort key: the bound at 1000 K, largest first, rows without one last, then k/k_lim at the witness."""
    found = bound_at_hot(row)
    return found is None, -Fraction(found[1]) if found else 0, -Fraction(row["value"])


def given(row):
    """How the file gives k."""
    kinds = {c["rate"]["from"] for c in row["channels"]}
    keys = {k for c in row["channels"] for k in c["rate"]}
    form = "PLOG" if "PLOG" in keys else "falloff" if row["class"] == check.HIGH_PRESSURE else ""
    way = {"forward": "forward", "REV": "REV", "Kc": "from Kc"}
    return ", ".join(filter(None, [form, " and ".join(way[k] for k in sorted(kinds))]))


def placed(row, factor):
    """The row with its part, or None if no bound is above factor k_lim. A falloff line with a witness at a pressure
    has its T, P and k/k_lim from that witness."""
    kinf = row.get("low") if row["class"] == check.HIGH_PRESSURE else None
    if row["class"] != check.HIGH_PRESSURE:
        if Fraction(row["low"]) <= factor:
            return None
        return {**row, "part": 1, "value": row["low"], "hot": row["at 1000 K"], "reason": entries_reason(row)}
    if (w := row["at a pressure"].get(str(factor))) and Fraction(w["low"]) > factor:
        return {**row, "part": 1, "value": w["low"], "T": w["T"], "P": w["P"], "gas": w["gas"], "hot": w["at 1000 K"],
                "kinf": kinf, "kinf T": row.get("T"), "reason": ""}
    if kinf is None or Fraction(kinf) <= factor:
        return None
    if any(c["rate"]["from"] == "REV" for c in row["channels"]):  # that part is a rate of its own, no kinf
        part, reason = 3, "a printed REV rate stands under a falloff line, and no pressure was shown"
    else:
        part, reason = 2, "not shown at 1 or 100 atm" + (f" ({why})" if (why := row["no witness possible"]) else "")
    return {**row, "part": part, "value": kinf, "hot": row["at 1000 K"], "kinf": kinf, "kinf T": row["T"], "reason": reason}


def reaction_key(row):
    return json.dumps([row["reactants"], row["products"]])


def line_key(row):
    """Equal for two rows with the same species, direction and printed rate parameters. The lines of a sum in any order."""
    return reaction_key(row) + json.dumps(sorted(json.dumps(c["rate"], sort_keys=True) for c in row["channels"]))


def causes():
    return {key: {int(line): text for line, text in lines.items()}
            for key, lines in tomllib.loads(CAUSES.read_text(encoding="utf-8")).items()}


def build(stored, stated):
    """All rows above k_lim in the order of the table: first those above F k_lim by part and `size`, then the others in the same
    way. Each has a group number; equal numbers are equal lines."""
    rows = []
    for key, mechanism in stored["mechanisms"].items():
        for row in mechanism["rows"]:
            for factor in (F, 1):
                if found := placed(row, factor):
                    text = [stated.get(key, {}).get(int(c["name"][:-1])) for c in row["channels"]]
                    rows.append({**found, "key": key, "mechanism": mechanism["name"], "above": factor,
                                 "cause": "; ".join(dict.fromkeys(filter(None, text)))})
                    break
    order = list(stored["mechanisms"])
    rows.sort(key=lambda r: (-r["above"], r["part"], size(r), order.index(r["key"]),
                             int(r["channels"][0]["name"][:-1]), r["channels"][0]["name"]))
    numbers = {}
    for row in rows:
        row["group"] = numbers.setdefault(line_key(row), len(numbers) + 1)
    for group in grouped(rows).values():
        differ = sorted({c["species"].upper() for r in group for c in r["cards"]
                         if len({d["data"] for s in group for d in s["cards"] if d["species"].upper() == c["species"].upper()}) > 1})
        for row in group:
            row["thermo differs"] = differ
    return rows


def grouped(rows):
    found = {}
    for row in rows:
        found.setdefault(row["group"], []).append(row)
    return found


def near_matches(rows):
    """Lists of rows with one reaction in one direction but several groups, at least one row of each above F k_lim."""
    found = {}
    for row in rows:
        found.setdefault(reaction_key(row), []).append(row)
    return [group for group in found.values() if len({r["group"] for r in group}) > 1 and any(r["above"] == F for r in group)]


def shared_cards(rows, order):
    """[(mechanism, species, line of the card, rows from Kc that it enters)] for each card that enters two or more of the rows. The
    mechanisms are in the order of the keys `order`; in each the largest number of rows is first, then by name."""
    found = {}
    for row in rows:
        for c in row["cards"]:
            found.setdefault((row["key"], c["species"], c["line"]), []).append(row)
    shared = [(users[0]["mechanism"], species, line, users) for (_, species, line), users in found.items() if len(users) > 1]
    return sorted(shared, key=lambda x: (order.index(x[3][0]["key"]), -len(x[3]), x[1]))


def lines_of(row):
    return " + ".join(c["name"][:-1] for c in row["channels"])


def ways_of(row):
    return "/".join(dict.fromkeys(c["name"][-1] for c in row["channels"]))


def number(text):
    """An exact T or P, without an exponent where a float prints none."""
    return f"{float(Fraction(text)):.10g}"


def cards_of(row):
    return ", ".join(f"{c['species']} {c['line']}" + ("*" if c["several entries"] else "") for c in row["cards"])


def group_of(row):
    return f"{row['group']}" + (" (thermo differs)" if row["thermo differs"] else "")


HEAD = ["mechanism", "line", "f/r", "direction", "k given as", "T of witness (K)", "k/k_lim at least", "P (atm)",
        "printed kinf/k_lim at least", "above 10 at 1000 K", "k/k_lim at 1000 K", "thermo cards (species, line)", "group", "inferred cause"]


def cells(row, tick="`"):
    pressure = number(row["P"]) + (f" in {row['gas']}" if "gas" in row else "") if "P" in row else ""
    kinf = below(row["kinf"], ".4g") if row.get("kinf") else ""
    if kinf and Fraction(row["kinf T"]) != Fraction(row["T"]):
        kinf += f" at {number(row['kinf T'])} K"
    return [row["mechanism"], lines_of(row), ways_of(row), f"{tick}{row['direction']}{tick}", given(row), number(row["T"]),
            below(row["value"], ".4g"), pressure, kinf, answer_cell(row), hot_cell(row), cards_of(row), group_of(row), row["cause"]]


def csv_text(rows):
    """Every direction above k_lim. Rows above F k_lim are those of the note, in its order, with the same columns."""
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["shown above", "part", *HEAD, "equation in the file", "note", "within digits k/k_lim at least", "falloff above 1: P (atm)",
                     "falloff above 1: T (K)", "falloff above 1: k/k_lim at least", "transport entries differ"])
    for row in rows:
        digits = row.get("low within digits")
        one = row.get("at a pressure", {}).get("1")
        writer.writerow([row["above"], row["part"], *cells(row, ""), " + ".join(c["equation"] for c in row["channels"]),
                         row["reason"], below(digits, ".4g") if digits else "",
                         *((number(one["P"]), number(one["T"]), below(one["low"], ".4g")) if one else ("", "", "")), "yes" if "entries" in row else ""])
    return out.getvalue()


def counts(rows):
    return f"{len({r['group'] for r in rows})} ({len(rows)})"


def summary(rows, names):
    """Groups (rows) for each mechanism and part, and in total."""
    body = []
    for name in names:
        mine = [r for r in rows if r["mechanism"] == name]
        body.append([name, *(counts([r for r in mine if r["part"] == part]) for part in PARTS), counts(mine)])
    body.append(["all", *(counts([r for r in rows if r["part"] == part]) for part in PARTS), counts(rows)])
    return markdown(["mechanism", *(f"part {p}" for p in PARTS), "groups (rows)"], body)


def where(row):
    return f"{row['mechanism']} {lines_of(row)}{ways_of(row)}" + ("" if row["above"] == F else f" (above 1, not shown above {F})")


def recomputed(every):
    """The section on the comparison with recompute/, with its counts."""
    found = second.compare(every, second.blind())
    total, names = len(found), {r["key"]: r["mechanism"] for r in every}
    differ = {check: second.failing(found, check) for check in (*second.CHECKS, "cell")}
    count = {check: f"{total - len(keys)} of {total}" for check, keys in differ.items()}
    listed = {check: "; ".join(f"{names[key]} {line}{way} ({second.values(found[key, line, way], check)})" for key, line, way in keys)
              for check, keys in differ.items()}
    wrong = "".join(f" **Not the same {second.CHECKS[check]}:** {listed[check]}." for check in second.CHECKS if differ[check])
    others = sum(r["above"] != F for r in every)
    special, rows = [r for r in every if r["above"] == F and "entries" in r], sum(r["above"] == F for r in every)
    return f"""## Recomputed by a second program

Another model (gpt-6.3-astra) wrote its own program in floating point for {total} of the {rows} rows of this note, from the raw mechanism files and without our
numbers, and computed k/k_lim at the T of the witness and at 1000 K, to six digits. At the witness its value, rounded down, is the printed bound in {count["witness"]} rows.
At 1000 K the answer to "above {F}" is the same in {count["answer"]}, and its value, within its rounding, meets our stored pair of bounds
in {count["pair"]}. Rounded like the printed cell at 1000 K it equals the cell in {count["cell"]}{"; not in " + listed["cell"] if differ["cell"] else ""}.{wrong}
{recomputed_ends(every, special, total) if special else ""}
This is not a certificate, and it does not test everything. It says nothing on completeness: only our rows, temperatures and pressures were computed.
A direction that we missed would be missing there too. The {others} other rows of the CSV (above 1 k_lim, not shown above {F}; those whose transport entries differ included) are not in these counts. The choices of input were given, not found again: which files, the first of
repeated cards, the efficiency of N2, and also the formulas, the constants and the form of k_lim. An error in one of these would be in both.
The rows, the instructions, the results and the programs of the first run are in [recompute](../experiments/survey1/recompute/README.md);
`experiments/survey1/compare_recompute.py` makes the comparison.
"""


def recomputed_ends(every, special, total):
    """The paragraph on the rows with several transport entries, which came back in a later run with both ends."""
    names = "; ".join(map(where, special))
    found = second.compare_ends(every, second.later("recompute3"), second.later("recompute2"))
    if wrong := [f"{what} ({numbers})" for what, (agrees, numbers) in found.items() if not agrees]:
        return f"\n**Not the same in the later run for {names}:** {'; '.join(wrong)}.\n"
    both = total + len(special)
    return f"""
The same model computed {names} in later runs, with every choice of sigma and epsilon among the transport entries. The smallest and the largest ratio meet our two ends, within their
rounding, at the T of the witness and at 1000 K, and the answer to "above {F}" is the same. With this row, {both} of {both} rows agree at the T of the witness and {both} of {both} at 1000 K.
The programs of the later runs are not in the repository, only in the logs of the runs.
"""


def note(stored, stated):
    every = build(stored, stated)
    rows = [r for r in every if r["above"] == F]
    first, last = stored["range_K"]
    hot = [answer(r["hot"]) for r in rows]
    at_first, at_last = (sum(Fraction(r["T"]) == end for r in rows) for end in (first, last))
    special_rows = [r for r in rows if "entries" in r]
    differing = f"""- **Transport entries that differ:** {'; '.join(map(where, special_rows))}. A reactant has several transport entries with other numbers, and nothing
  in the file says which one counts. For {'this row' if len(special_rows) == 1 else 'these rows'} the two ends of k/k_lim are for all printed transport entries of that species and any mix of them, and the
  number at the witness is the lower end. The lower end has the largest sigma and the largest epsilon of all entries, which give the largest k_lim, the upper end the smallest. The
  certificate has the lower end at the witness only; the other ends are computed for the table. For the other {len(rows) - len(special_rows)} rows k/k_lim is enclosed for the one set of values that the file has.
""" if special_rows else ""
    text = [f"""# Single directions above {F} k_lim, line by line

Generated by `experiments/survey1/author_table.py --write` from the survey's checked results and the mechanism files. Do not edit it by hand.

For the author of a mechanism: which line to open, at which temperature, and how large the ratio is.

**Order:** within each part by k/k_lim at 1000 K, largest first, rows without that number last, ties by the ratio at the witness. The reason:
a large ratio at the edge of the range says less than one at 1000 K, and {at_first + at_last} of the {len(rows)} witnesses are at an end of the range
({at_first} at {first} K, {at_last} at {last} K).

- **What is listed:** every single direction of the 13 surveyed mechanisms for which a certificate proves k > {F} k_lim at one
  exact temperature between {first} and {last} K. DUPLICATE lines of one form count as one direction, their sum. A direction that
  is not listed was tested and not shown to be above {F} k_lim, or was not tested; the counts of both are in [survey.md](survey.md).
- **k_lim** is the Lennard-Jones collision rate, [a model and not an upper limit for every reaction](collision-limit.md#what-the-limit-is), here with the mechanism's own sigma and epsilon (half of it for two equal
  reactants). F = {F} is our judgement of what is worth a look. "Above" is not "wrong".
- **T of witness:** for a rate without falloff, for PLOG and for a printed kinf it is the T of the largest ratio that the search
  found (300 equally spaced points between neighbouring Tmid of the species in Kc, then three finer grids of 300 around the best one,
  rounded to 0.001 K; for PLOG at each printed pressure, then the pressure with the largest). The rule is another one for a falloff line at a pressure:
  there it is the lowest of 1 and 100 atm at which the search found more than {F} k_lim, and at that pressure the T of the largest ratio on
  grids of 100, 20 and 20 intervals. Larger ratios elsewhere are not excluded by this table.
- **direction** is written in the sense that is above the threshold, with the species of a side in alphabetical order; "r" means that it is
  the reverse of the printed equation, which is in the CSV.
- **k/k_lim at least** is a proved lower bound at that T for the numbers exactly as printed, rounded down.
{differing}- **P:** for PLOG the printed pressure of the witness; for a falloff line the pressure of pure N2 (written as the file writes it).
- **printed kinf:** only for falloff lines, the first three numbers of the line, in reverse divided by Kc. It is not the rate at any pressure. Its T is
  given where it differs from that of the witness.
- **above {F} at 1000 K:** "yes" if the lower bound at exactly 1000 K is above {F}, "no" if the upper bound is at most {F}, otherwise "not shown".
  For PLOG and falloff in part 1 it is taken at the P of the row, in part 2 for the printed kinf. This column and the next are computed for the table in
  ball arithmetic with the functions of `chemcert.collision_check`; they are in no certificate. For the rows of this note a second program, in
  floating point, gives the same values ([below](#recomputed-by-a-second-program)). That is a comparison, not a certificate, and it has two
  limits: it got our rows and temperatures, so it does not test that no direction was missed; and it got our choices of input, so an error in one of these would be in both.
- **k/k_lim at 1000 K:** from the same computation, at the same P. `>=` is a lower bound, rounded down, in the rows with "yes"; `<=` is an upper
  bound, rounded up, in the rows with "no". Empty for "not shown". Two numbers: both ends, where transport entries differ.
- **from Kc:** k is kf/Kc. The row names the line of kf and the thermo cards that enter, with their lines in the thermo file,
  because the line itself may be fine. An asterisk: the file has several entries for the species, and the first is used.
  It does not say that their numbers differ in a way that matters.
- **inferred cause:** only what [survey.md](survey.md#mechanism-by-mechanism) states and marks as inferred. Empty means that it states none.
- **group:** rows with the same number have the same species, coefficients, direction and printed rate parameters (see [below](#groups)).

{len(rows)} rows. At 1000 K: {hot.count('yes')} yes, {hot.count('no')} no, {hot.count('not shown')} not shown.
"""]
    for part, title in PARTS.items():
        mine = [r for r in rows if r["part"] == part]
        text.append(f"## {part}. {title}\n")
        if part == 1:
            text.append(f"Rates that do not depend on pressure, PLOG at the P of the row, and falloff lines with a certified value above {F} k_lim at 1 or 100 atm.\n")
        if part == 2:
            text.append(f"Falloff lines whose printed kinf is above {F} k_lim. For the rate at a pressure, more than {F} k_lim is **not shown at 1 or "
                        "100 atm**. That does not say that the rate stays under it there.\n")
        if part == 3:
            text.append("Falloff directions with a printed REV rate among their lines and no certified value at 1 or 100 atm.\n")
        text.append(markdown(HEAD, [cells(r) for r in mine]) if mine else "No row.\n")
        special = [r for r in mine if r["reason"] not in ("", "not shown at 1 or 100 atm")]
        text += [f"- {where(r)}: {r['reason']}." for r in special] + [""] * bool(special)
    inside = [r for r in rows if "gas" not in r and r["low within digits"] and Fraction(r["low within digits"]) <= F]
    if inside:
        text.append(f"Shown for the numbers exactly as printed, but not for every set of numbers that rounds to them (our lower bound over the digits is at or under {F} k_lim): {'; '.join(map(where, inside))}.\n")
    groups = {n: g for n, g in grouped(every).items() if any(r["above"] == F for r in g) and len(g) > 1}
    text.append(f"""## Groups

Two rows are in one group if they have the same species with the same coefficients on the same sides (names compared without case), the same
direction, and the same printed parameters as exact numbers (A, n, E/R in K; also LOW, TROE, SRI, PLOG, REV and efficiencies where they enter).

**{len({r['group'] for r in rows})} groups for {len(rows)} rows.** Species names that differ between files are not matched, so the number of groups is an upper bound on the number of different lines.
Groups merge only lines with the same numbers. That does not show that one was copied from the other, and the number of groups is not a number of independent errors.

Groups (rows):

{summary(rows, [m['name'] for m in stored['mechanisms'].values()])}
A group with rows in several mechanisms counts once in each of them, and once in the last line.

Groups with more than one row, with members that are only above 1 k_lim:
""")
    text += [f"- {n}: `{g[0]['direction']}`: {'; '.join(map(where, g))}"
             + (f". Thermo differs: {', '.join(g[0]['thermo differs'])}" if g[0]["thermo differs"] else "") for n, g in groups.items()]
    text.append("\n## Thermo cards that enter two or more rows\n\nA count, not a cause: common species such as OH and HO2 appear in many reactions. "
                "Per mechanism, the cards that enter two or more of the rows above from Kc.\n")
    shared = shared_cards(rows, list(stored["mechanisms"]))
    text.append(markdown(["mechanism", "species", "line of the card", "rows", "lines of these rows"],
                         [[name, species, line, len(users), ", ".join(lines_of(r) + ways_of(r) for r in users)]
                          for name, species, line, users in shared]) if shared else "None.\n")
    text.append(recomputed(every))
    text.append("## Near matches\n\nThe same species and direction, but other rate parameters or another way to give k. Not grouped. "
                "Energies in the unit of each file.\n")
    near = near_matches(every)
    text += [f"- `{g[0]['direction']}`: " + "; ".join(f"{where(r)}, {given(r)}: `{' + '.join(c['printed'] for c in r['channels'])}`"
                                                      for r in g) for g in near] or ["None."]
    return "\n".join(text) + "\n"


def main():
    if "--stored" in sys.argv:
        stored = json.loads(STORED.read_text(encoding="utf-8"))
    else:
        stored = extract()
    stated = causes()
    made = {STORED: json.dumps(stored, indent=1, ensure_ascii=False) + "\n", CSV: csv_text(build(stored, stated)),
            NOTE: note(stored, stated)}
    if "--write" not in sys.argv:
        print(made[NOTE])
        return
    for path, content in made.items():
        path.write_text(content, encoding="utf-8")
        print(f"written: {path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
