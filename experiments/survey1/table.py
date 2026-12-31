"""python experiments/survey1/table.py [--write]

Make the tables of notes/survey.md from results/*.json, and results/survey.csv and unbalanced.csv. Without --write, print them. With --write,
replace the text between <!-- table NAME --> and <!-- end --> in the note, and write the CSV files."""
import csv
import io
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanisms import FACTORS, MECHANISMS, RANGES, ROOT  # noqa: E402

from chemcert.outward import above, below, exp  # noqa: E402

RESULTS, NOTE = Path(__file__).resolve().parent / "results", ROOT / "notes" / "survey.md"
PRIOR = ROOT / "experiments" / "priorart2" / "results"
F = [str(f) for f in FACTORS]
CLASSES = "forward", "explicit reverse", "reverse from thermo", "PLOG", "high-pressure limit"
TOTALS = "complete", "complete for P -> 0", "with high-pressure limits", "incomplete"
# the reasons of chemcert.collision_check, in the order of the table, with a short heading
REASONS = {
    "one reactant molecule": "one reactant", "a third body takes part": "third body",
    "three or more reactant molecules": "3 or more reactants",
    "irreversible: no reverse rate": "no reverse (=>)", "the thermo data do not cover the range": "thermo range",
    "transport data of a reactant: several transport entries that differ": "transport entries differ",
    "transport data of a reactant: no transport data": "no transport data", "A = 0": "A = 0",
    "a species has no thermo data": "no thermo data", "rate form other than Arrhenius": "other rate form",
    "transport data of a reactant: a transport line of this name cannot be read": "a transport line cannot be read",
}
# the other reasons it can give. No surveyed mechanism has them; a table gets a column for one that occurs
RARE = {
    "PLOG with efficiencies, which have no defined meaning there": "PLOG with efficiencies",
    "PLOG together with (+M) or REV": "PLOG with (+M) or REV",
    "PLOG data that cannot be read as a pressure and three rate parameters": "PLOG data unreadable",
    "PLOG pressures not in ascending order, which the CHEMKIN manual asks for": "PLOG pressures not ascending",
    "PLOG with a single pressure, where the CHEMKIN manual asks for two": "PLOG with one pressure",
    "Chebyshev or another pressure dependence without a printed high-pressure limit": "other pressure dependence",
    "(+M) without LOW: a falloff reaction without its low-pressure limit": "(+M) without LOW",
    "FORD/RORD orders differ from mass action": "other orders",
    "a reactant coefficient is not an integer": "non-integer coefficient",
    "a species is not a gas in the thermo data": "not a gas", "a reactant is charged": "charged reactant",
    "a reactant contains an element without an atomic weight in our table": "no atomic weight",
    "the mass of a reactant is not positive": "mass not positive",
    "transport data of a reactant: eps or sigma is not positive": "eps or sigma not positive",
    "transport data of a reactant: several names fit": "several transport names fit",
    "elements or charge do not balance exactly": "not balanced",
}
HEADINGS = REASONS | RARE
CONTINUITY, POSITIVE = "compatible with continuity", "cp/R>0"
PRINTED, WITHIN = "cp/R>=5/2 as printed", "compatible with cp/R>=5/2"


def load():
    results = {k: json.loads((RESULTS / f"{k}.json").read_text(encoding="utf-8"))
               for k in MECHANISMS if (RESULTS / f"{k}.json").exists()}
    return results, *(json.loads((RESULTS / f"{n}.json").read_text(encoding="utf-8")) for n in ("balance", "cantera"))


def markdown(head, rows):
    lines = ["| " + " | ".join(map(str, row)) + " |" for row in [head, ["---"] * len(head), *rows]]
    return "\n".join(lines) + "\n"


def verdict(counts):
    """'VERIFIED / REFUTED', and UNKNOWN if there is one."""
    counts = dict(counts or {})
    text = f"{counts.pop('VERIFIED', 0)} / {counts.pop('REFUTED', 0)}"
    return text + "".join(f" / {n} {name}" for name, n in counts.items())


def exceeding(entry):
    """'REFUTED at F = 1 / 2 / 10 / 100 of N'."""
    if entry is None:
        return "-"
    unknown = sum(entry[f].get("UNKNOWN", 0) for f in F)
    return (" / ".join(str(entry[f].get("REFUTED", 0)) for f in F) + f" of {entry['tested']}"
            + (f" ({unknown} UNKNOWN)" if unknown else ""))


def rounding(rows):
    """How many REFUTED verdicts are not shown to hold for all numbers that round to the printed digits, by factor."""
    lost = [sum(row["verdicts"][f] == "REFUTED" and not (row["within_digits"] and Fraction(row["within_digits"]["low"])
                                                         > int(f)) for row in rows) for f in F]
    return " / ".join(map(str, lost)) if any(lost) else "0"


def known(key, channels):
    """A mark behind the name of the mechanism: whether a finding is in the list that Yalamanchi et al. (2020) printed for this
    mechanism, and in their Table 1 for AramcoMech 1.3. Empty where we have no list. The list is not in the repository: it is
    what their method as we implemented it finds, with the differences in results/printed.json. The other cells stay as
    tools/published.json has them."""
    lists = json.loads((PRIOR / "printed.json").read_text(encoding="utf-8"))
    if key not in lists:
        return ""
    ours = json.loads((PRIOR / f"{key}.json").read_text(encoding="utf-8"))["exceeding"]
    differences = lists[key]["their method as we implemented it"]
    listed = ({name for row in ours for name in row["channels"]} - set(differences["only in our implementation"])
              | {row["line"] for row in differences["only in their list"]})
    if not listed & set(channels):
        return " [not in their list]"
    rows = json.loads((PRIOR / "table1.json").read_text(encoding="utf-8")) if key == "aramco" else []
    published = {row["number"] for row in rows if row["line"] in channels}
    return f" [their list; Table 1, row {min(published)}]" if published else " [their list]"


def findings_table(results, name, most=6):
    """The largest ratios of each mechanism, without PLOG."""
    rows = []
    for key, r in results.items():
        found = sorted((e for e in r["collision"][name]["exceeding"] if e["class"] != "PLOG"), key=lambda e: -Fraction(e["low"]))
        for e in found[:most]:
            rows.append([r["name"] + known(key, e["channels"]), f"`{e['direction']}`", " + ".join(e["channels"]), e["class"],
                         below(e["low"], ".3g"), f"{float(Fraction(e['T'])):.0f}"])
        rows += [[r["name"], f"and {len(found) - most} more", "", "", "", ""]] if len(found) > most else []
        rows += [[r["name"], "none", "", "", "", ""]] if not found else []
    return markdown(["Mechanism", "direction", "line", "class", "k/k_lim at least", "at T (K)"], rows)


def plog_findings_table(results, name, factor=10):
    """Every PLOG direction that is REFUTED at this factor."""
    rows = [[r["name"] + known(key, e["channels"]), f"`{e['direction']}`", " + ".join(e["channels"]), below(e["low"], ".3g"),
             f"{float(Fraction(e['T'])):.0f}", f"{float(e['P']):g}"]
            for key, r in results.items() for e in sorted(r["collision"][name]["exceeding"], key=lambda e: -Fraction(e["low"]))
            if e["class"] == "PLOG" and e["verdicts"][str(factor)] == "REFUTED"]
    return markdown(["Mechanism", "direction", "line", "k/k_lim at least", "at T (K)", "at P (atm)"], rows)


def plog_table(results):
    """The mechanisms with PLOG lines: what is tested, and why the other directions are not."""
    rows = []
    for r in results.values():
        for name, c in r["collision"].items():
            p = c["PLOG"]
            if p["lines"]:
                left = "; ".join(f"{HEADINGS[reason]} {n}" for reason, n in p["not tested"].items())
                assert not p["not positive"] and not p["sign not shown"], r["name"]
                rows.append([r["name"], name, p["lines"], 2 * p["lines"], p["single directions"], p["tested"],
                             p["several lines"], len(p["lines with different pressures"]), exceeding(c["verdicts"].get("PLOG")),
                             left])
    return markdown(["Mechanism", "T (K)", "PLOG lines", "directions", "tested", "as sums over duplicates", "sums of several lines",
                     "of these with different pressures", "REFUTED at 1 / 2 / 10 / 100", "not tested"], rows)


def cantera_plog_table(results, cantera):
    rows = []
    for key, c in cantera.items():
        if p := c.get("PLOG"):
            rows.append([results[key]["name"], p["lines"], p["directions"], *p["k compared"].values(),
                         f"{p['largest relative difference']:.0e}", len(p["directions with another k"])])
    return markdown(["Mechanism", "PLOG lines", "directions", "k at printed P", "between two", "below the lowest", "above the highest",
                     "largest relative difference", "directions with another k"], rows)


def collision_table(results, name):
    rows = []
    for r in results.values():
        c = r["collision"][name]
        left = sum(c["not tested"].values())
        rows.append([r["name"], *(exceeding(c["verdicts"].get(k)) for k in CLASSES),
                     left, c["not tested"].get(
                         "the thermo data do not cover the range", 0), rounding(c["exceeding"])])
    return markdown(["Mechanism", "forward", "explicit reverse", "reverse from thermo", "PLOG, at any P", "high-pressure limit", "not tested",
                     "of these, for the thermo range", "REFUTED not shown to hold within the digits"], rows)


def not_tested_table(results, name):
    counts = {r["name"]: r["collision"][name]["not tested"] for r in results.values()}
    found = {reason for c in counts.values() for reason in c}
    assert found <= set(HEADINGS), found - set(HEADINGS)
    columns = [*REASONS, *(reason for reason in RARE if reason in found)]
    return markdown(["Mechanism", *(HEADINGS[reason] for reason in columns), "all"],
                    [[mechanism, *(c.get(reason, 0) for reason in columns), sum(c.values())] for mechanism, c in counts.items()])


def total_table(results, name):
    rows = []
    for r in results.values():
        t = r["collision"][name]["total"]
        rows.append([r["name"], *(exceeding(t["verdicts"].get(k)) for k in TOTALS), t["no limit"], t["only left out"]])
    return markdown(["Mechanism", *TOTALS, "no k_lim", "only channels left out"], rows)


def total_plog_table(results):
    """The sums that have PLOG lines, and what is still left out next to them or elsewhere."""
    rows = []
    for r in results.values():
        for name, c in r["collision"].items():
            t = c["total"]
            if t["with PLOG"]:
                left = "; ".join(f"{HEADINGS.get(reason, reason)} {n}" for reason, n in t["left out"].get("incomplete", {}).items())
                rows.append([r["name"], name, *(t["with PLOG"].get(k, 0) for k in TOTALS),
                             t["PLOG lines with different pressures"], left or "-"])
    return markdown(["Mechanism", "T (K)", *TOTALS, "PLOG lines with different pressures", "left out of the incomplete sums"], rows)


def only_total_table(results):
    """Every pair REFUTED at a factor at which no single direction is."""
    rows = []
    for r in results.values():
        for name, c in r["collision"].items():
            found = {}
            for f, items in c["total"]["REFUTED only as a sum"].items():
                for e in items:
                    found.setdefault((e["direction"], e["class"]), (e, []))[1].append(f)
            for (pair, kind), (e, factors) in found.items():
                rows.append([r["name"], name, pair, kind, " + ".join(e["channels"]), ", ".join(factors), below(e["low"], ".4g"),
                             above(e["largest single, at most"], ".4g"), f"{float(Fraction(e['T'])):.0f}",
                             f"{float(e['P']):g}" if "P" in e else "none" if kind == "with high-pressure limits" else "any"])
    return markdown(["Mechanism", "T (K)", "pair", "kind", "lines", "F", "sum/k_lim at least", "each direction at most", "at T (K)",
                     "at P (atm)"], rows)


def cantera_total_table(results):
    rows = []
    for key, ranges in json.loads((RESULTS / "cantera-totals.json").read_text(encoding="utf-8")).items():
        for name, c in ranges.items():
            rows.append([results[key]["name"], name, c["sums"], c["REFUTED at F = 1"], above(str(c["largest relative difference"]), ".1e"),
                         len(c["another number of channels"]), len(c["incomplete: k/k_lim listed, with the left-out channels, T, P"])])
    return markdown(["Mechanism", "T (K)", "sums with PLOG", "of these REFUTED at F = 1", "largest relative difference",
                     "sums with other channels", "incomplete, compared apart"], rows)


def thermo_table(results):
    rows = []
    for r in results.values():
        t = r["thermo"]
        v = t["verdicts"]
        name, size = t["largest g/RT jumps"][0]
        rows.append([r["name"], t["species"], len(t["without thermo data"]), *(verdict(v.get(c)) for c in
                     (CONTINUITY, POSITIVE, PRINTED, WITHIN)), t["g/RT jumps above"]["0.001"], f"{below(str(size), '.3g')} ({name})"])
    return markdown(["Mechanism", "species", "without thermo data", "continuity", "cp > 0", "cp/R >= 5/2 as printed",
                     "cp/R >= 5/2 within digits", "g/RT jump > 0.001", "largest g/RT jump"], rows)


def element_table(results):
    rows = []
    for r in results.values():
        e = r["elements"]
        lumped = sum(u["non-integer coefficients"] for u in e["unbalanced"])
        rows.append([r["name"], e["reactions"], len(e["unbalanced"]), lumped, len(e["undecided"]),
                     e["with non-integer coefficients"]])
    return markdown(["Mechanism", "reactions", "unbalanced", "of these with non-integer coefficients", "undecided",
                     "reactions with non-integer coefficients"], rows)


def balance_table(results, balance):
    rows = []
    for key, b in balance.items():
        sizes = [f"{w['verdict']}, {below(exp(w['size'][0]), '.3g')}" for w in b["whole range"].values()]
        rows.append([results[key]["name"] if key in results else MECHANISMS[key][0], b["lines"], b["lines tested"],
                     b["entries"], *sizes])
    return markdown(["Mechanism", "lines", "tested", "as entries", "at every T, as printed", "at some T, as printed",
                     "at every T, within digits", "at some T, within digits"], rows)


def cantera_table(results, cantera):
    rows = []
    for key, c in cantera.items():
        converted = c.get("converted")
        rows.append([results[key]["name"] if key in results else MECHANISMS[key][0], len(c["repairs"]),
                     "{} / {}".format(*c["species"]) if converted else "not converted",
                     "{} / {}".format(*c["reactions"]) if converted else "",
                     c.get("k compared", ""), len(c.get("directions with another k", ())),
                     f"{c['largest other relative difference']:.0e}" if converted else "",
                     f"{len(c['unbalanced'])} of {c['balance checked']}" if converted else "", len(c["differences"])])
    return markdown(["Mechanism", "repairs of the copy", "species, ours / Cantera", "reactions, ours / Cantera", "k compared",
                     "directions with another k", "largest other difference", "unbalanced, Cantera's compositions",
                     "other differences"], rows)


def tables():
    results, balance, cantera = load()
    found = {"thermo": thermo_table(results), "elements": element_table(results),
             "balance": balance_table(results, balance), "cantera": cantera_table(results, cantera)}
    for name in RANGES:
        found |= {f"collision {name}": collision_table(results, name), f"total {name}": total_table(results, name),
                  f"not tested {name}": not_tested_table(results, name)}
        found[f"findings PLOG {name}"] = plog_findings_table(results, name)
    found["findings"] = findings_table(results, "500-2000")
    found |= {"PLOG": plog_table(results), "cantera PLOG": cantera_plog_table(results, cantera),
              "total PLOG": total_plog_table(results), "only in total": only_total_table(results),
              "cantera total": cantera_total_table(results)}
    return found


def unbalanced_csv():
    """Every reaction whose elements do not balance exactly, and every one that we cannot decide."""
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["mechanism", "line", "equation", "products_minus_reactants", "non_integer_coefficients", "undecided"])
    for r in load()[0].values():
        for u in r["elements"]["unbalanced"]:
            amounts = "; ".join(f"{element} {float(Fraction(v)):.3g}" for element, v in u["products minus reactants"].items())
            writer.writerow([r["name"], u["line"], u["equation"], amounts,
                             "yes" if u["non-integer coefficients"] else "no", ""])
        writer.writerows([r["name"], u["line"], u["equation"], "", "", u["reason"]] for u in r["elements"]["undecided"])
    return out.getvalue()


def survey_csv():
    """One line per mechanism, range, class and factor."""
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["mechanism", "range_K", "sum_over_channels", "class", "factor", "tested", "VERIFIED", "REFUTED",
                     "UNKNOWN", "directions_not_tested", "of_these_thermo_range"])
    for r in load()[0].values():
        for name, c in r["collision"].items():
            left = [sum(c["not tested"].values()), c["not tested"].get("the thermo data do not cover the range", 0)]
            for total, table in (("no", c["verdicts"]), ("yes", c["total"]["verdicts"])):
                for kind in (TOTALS if total == "yes" else CLASSES):
                    if kind in table:
                        writer.writerows([r["name"], name, total, kind, f, table[kind]["tested"],
                                          *(table[kind][f].get(v, 0) for v in ("VERIFIED", "REFUTED", "UNKNOWN")), *left]
                                         for f in F)
    return out.getvalue()


def filled(text):
    """The note with its tables made again."""
    for name, table in tables().items():
        text = re.sub(rf"(<!-- table {re.escape(name)} -->\n).*?(<!-- end -->)", lambda m: m[1] + table + m[2], text, flags=re.S)
    return text


if __name__ == "__main__":
    if "--write" in sys.argv:
        NOTE.write_text(filled(NOTE.read_text(encoding="utf-8")), encoding="utf-8")
        (RESULTS / "unbalanced.csv").write_text(unbalanced_csv(), encoding="utf-8")
        (RESULTS / "survey.csv").write_text(survey_csv(), encoding="utf-8")
    else:
        for title, content in tables().items():
            print(f"{title}\n\n{content}")
