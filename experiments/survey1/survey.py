"""python experiments/survey1/survey.py search|check KEY [KEY ...]

search: write the certificates of the thermo and collision checks to out/survey1/ (not in the repo: they are large).
check: read files and certificates again, run the separate checkers and write experiments/survey1/results/KEY.json. The
verdicts there are those of accepted certificates; a certificate that is refused or missing stops the script.

KEY: see mechanisms.py. Nothing is tested here that the commands of chemcert do not test."""
import json
import sys
from collections import Counter
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mechanisms import FACTORS, MECHANISMS, OUT, RANGES, bath, options, paths  # noqa: E402

from chemcert import check, collision, collision_check, collision_total_check, search  # noqa: E402
from chemcert.mechanism import imbalance, read_mechanism  # noqa: E402
from chemcert.outward import below  # noqa: E402
from chemcert.reader import ReadError, thermo_of  # noqa: E402
from chemcert.source import Source  # noqa: E402

RESULTS = Path(__file__).resolve().parent / "results"
READING = "duplicates", "repair_columns", "skip_unreadable"


def sources(key):
    """The input files, each read once, so that the hashes in a result are those of the data behind it."""
    return [Source.read(path) for path in paths(key)]


def read(key, files):
    """(mechanism, its thermo data without the species it does not use, used species without thermo data). files: sources(key)."""
    mechanism = read_mechanism(files[0].columns)
    thermo = thermo_of(files[1], **options(key))
    used = {name: thermo.species[name] for name in mechanism.species if name in thermo.species}
    return mechanism, replace(thermo, species=used), [n for n in mechanism.species if n not in used]


def run_search(key):
    OUT.mkdir(parents=True, exist_ok=True)
    files = sources(key)
    _, thermo, _ = read(key, files)
    certificates = [{**c, "input_sha256": files[1].sha256} for c in search.certify(thermo)]
    (OUT / f"{key}-thermo.json").write_text(json.dumps(certificates), encoding="utf-8")
    flags = []
    for name, value in options(key).items():
        flags += [f"--{name.replace('_', '-')}"] + ([value] if isinstance(value, str) else [])
    for name, ends in RANGES.items():
        for total in ([], ["--total"]):
            out = OUT / f"{key}-{name}{'-total' if total else ''}.json"
            arguments = [*paths(key), "--range", *ends, "--factor", *FACTORS, *total, *flags, "--bath", bath(key),
                         "--out", out]
            if collision.main(list(map(str, arguments))):
                raise SystemExit(f"{key} {name}: no certificate")


def check_thermo(key, files):
    """Verdict counts by claim, and what stands out."""
    _, thermo, missing = read(key, files)
    certificates = json.loads((OUT / f"{key}-thermo.json").read_text(encoding="utf-8"))
    wanted = {(name, claim) for name, species in thermo.species.items() for claim in check.claims_for(species)}
    counts, jumps, refuted = {}, [], {}
    for c in certificates:
        check.require(c["input_sha256"] == files[1].sha256, "another thermo file")
        check.require((c["species"], c["claim"]) in wanted, "given twice, or not a claim about this input")
        check.verify(c, thermo)
        wanted.discard((c["species"], c["claim"]))
        if c["claim"] == check.G_JUMP:
            jumps.append((min(abs(Fraction(x)) for x in c["witness"]["enclosure"]), c["species"]))
            continue
        counts.setdefault(c["claim"], Counter())[c["verdict"]] += 1
        if c["verdict"] != "VERIFIED" and c["claim"] != check.CONTINUITY:
            refuted.setdefault(f"{c['claim']}: {c['verdict']}", []).append(c["species"])
    if wanted:
        raise SystemExit(f"{key}: no accepted certificate for {sorted(wanted)}")
    return {"species": len(thermo.species), "without thermo data": missing, "verdicts": counts, "not verified": refuted,
            "certificates": len(certificates), "remarks": list(thermo.remarks),
            "repeated": {n: d for n, d in thermo.repeated.items() if n in thermo.species},
            "largest g/RT jumps": [[name, float(below(size, ".4g"))] for size, name in sorted(jumps)[:-6:-1]],
            "g/RT jumps above": {str(limit): sum(size > Fraction(limit) for size, _ in jumps)
                                 for limit in ("0.0001", "0.001", "0.01", "0.1")}}


def row(item):
    names = "channels", "direction", "class", "T", "P", "low", "within_digits", "verdicts"
    return {name: item[name] for name in names if name in item}


def counted(items):
    """{F: {verdict: number}}"""
    return {str(f): Counter(i["verdicts"][str(f)] for i in items) for f in FACTORS}


def verdict_table(items):
    """{class: {"tested": number, F: {verdict: number}}}"""
    found = {}
    for item in items:
        entry = found.setdefault(item["class"], {"tested": 0, **{str(f): Counter() for f in FACTORS}})
        entry["tested"] += 1
        for f, verdict in item["verdicts"].items():
            entry[f][verdict] += 1
    return found


def plog_facts(problem, accepted):
    """How the tested PLOG directions are built, and the printed rates that are not shown to be positive."""
    directions = [d for d in problem.directions.values() if d.kind == collision_check.PLOG]
    grids = [{tuple(p.value for p, _ in c.rate) for c in d.channels} for d in directions]
    plain = {d.label.replace("(+M)", "") for d in problem.directions.values() if d.kind != collision_check.PLOG}
    lines = {r.line for r in problem.mechanism.reactions if collision_check.is_plog(r)}
    return {"lines": len(lines), "single directions": sum(len(d.channels) for d in directions),
            "not tested": Counter(reason for line, *_, reason in problem.excluded if line in lines),
            "tested": len(directions), "several lines": sum(len(d.channels) > 1 for d in directions),
            "lines with different pressures": ["+".join(c.name for c in d.channels)
                                               for d, grid in zip(directions, grids) if len(grid) > 1],
            "also as a line of another form": ["+".join(c.name for c in d.channels) for d in directions
                                               if d.label in plain],
            "not positive": {k: t for i in accepted for k, t in i.get("not_positive", {}).items()},
            "sign not shown": ["+".join(i["channels"]) for i in accepted if i["high"] is None]}


def total_facts(sums, totals, singles):
    """Which sums have PLOG lines, what is left out, and what is REFUTED only as a sum. sums, singles: accepted items."""
    pairs = {item["direction"] + item["class"]: totals.sums["+".join(item["channels"])] for item in sums}
    with_plog = [pair for pair in pairs.values() if pair.plog()]
    single = {channel: item for item in singles for channel in item["channels"]}
    refuted = [item for item in sums if item["verdicts"]["1"] == "REFUTED"]
    alone = {str(f): [i for i in refuted if i["verdicts"][str(f)] == "REFUTED" and
                      not any(single[c]["verdicts"][str(f)] == "REFUTED" for c in i["channels"])] for f in FACTORS}
    return {"with PLOG": Counter(pair.kind for pair in with_plog),
            "PLOG lines with different pressures": sum(
                len({tuple(p.value for p, _ in c.rate) for c in pair.plog()}) > 1 for pair in with_plog),
            "left out": {kind: Counter(reason for pair in pairs.values() if pair.kind == kind
                                       for *_, reason in pair.left_out) for kind in collision_total_check.CLASSES[1:3]},
            "REFUTED, not for the total": [i["direction"] for i in refuted if not i["refuted_extends"]
                                           and i["class"] != collision_total_check.AT_HIGH_PRESSURE],
            "P -> 0, REFUTED only above the lowest P": [
                i["direction"] for i in refuted if i["class"] == collision_total_check.LOW_DENSITY and "P" in i
                and i["P"] != next(iter(pairs[i["direction"] + i["class"]].pressures()))],
            "REFUTED only as a sum": {f: [{**row(i), "largest single, at most": max(
                (single[c]["high"] for c in i["channels"]), key=Fraction)} for i in items] for f, items in alone.items()}}


def one_sided_facts(problem, items):
    """The directions with a reactant whose transport entries differ, tested against the largest k_lim of any choice of entries. They
    also count under "not tested". "above 10 k_lim" marks the rows that need a recomputation of their own."""
    return {"directions": sum(len(d.channels) for d in problem.one_sided.values()), "tested": len(items), "verdicts": counted(items),
            "exceeding": [{**row(i), "entries": i["entries"], "above 10 k_lim": Fraction(i["low"]) > 10}
                          for i in sorted(items, key=lambda i: -Fraction(i["low"])) if i["verdicts"]["1"] == "REFUTED"]}


def check_collisions(key, name, files):
    """One range: the singles, and the sums over all channels of a pair."""
    accepted, witnesses, one_sided, problems, problem = collision_check.check_all(OUT / f"{key}-{name}.json", *files)
    if problems or len(accepted) != len(problem.directions) or len(witnesses) != len(problem.falloffs()) \
            or len(one_sided) != len(problem.one_sided):
        raise SystemExit(f"{key} {name}: {problems}")
    sums, bounded, problems, totals = collision_total_check.check_all(OUT / f"{key}-{name}-total.json", *files)
    if problems or len(sums) != len(totals.sums) or len(bounded) != len(totals.bounded):
        raise SystemExit(f"{key} {name} total: {problems}")
    if problem.excluded and {len(x) for x in problem.excluded} != {4}:
        raise SystemExit("unexpected form of the excluded directions")
    range_lines = [f"{line}{way}" for line, way, _, reason in problem.excluded
                   if reason == collision_check.THERMO_RANGE]
    return {"lines": len(problem.mechanism.reactions), "directions tested": len(accepted),
            "verdicts": verdict_table(accepted), "PLOG": plog_facts(problem, accepted),
            "not tested": Counter(reason for *_, reason in problem.excluded),
            "thermo range": range_lines,
            "exceeding": [row(i) for i in sorted(accepted, key=lambda i: -Fraction(i["low"]))
                          if i["verdicts"]["1"] != "VERIFIED"],
            "transport entries differ": one_sided_facts(problem, one_sided),
            "falloff at a pressure": {
                "gas": bath(key), "tested": len(witnesses), "verdicts": counted(witnesses),
                "no witness possible": {"+".join(i["channels"]): i["reason"] for i in witnesses if i["reason"]},
                "witnesses": [{name: i[name] for name in ("channels", "direction", "at")}
                              for i in witnesses if any(i["at"].values())]},
            "total at every pressure": {
                "tested": len(bounded), "verdicts": counted(bounded), "without a bound": totals.not_bounded,
                "not verified": [{name: i[name] for name in ("channels", "direction", "high", "verdicts")}
                                 for i in bounded if i["verdicts"]["1"] != "VERIFIED"]},
            "total": {"tested": len(sums), "verdicts": verdict_table(sums), "no limit": len(totals.no_limit),
                      "only left out": len(totals.only_left_out), **total_facts(sums, totals, accepted),
                      "exceeding": [row(i) for i in sorted(sums, key=lambda i: -Fraction(i["low"]))
                                    if i["verdicts"]["1"] != "VERIFIED"]}}


def balance(key, files):
    """Exact element and charge balance of every reaction line. No rate is used, so no line is left out for its form."""
    mechanism, thermo, _ = read(key, files)
    unbalanced, undecided, lumped = [], [], 0
    for r in mechanism.reactions:
        fractional = any(Fraction(n).denominator != 1 for side in (r.left, r.right) for n in side.values())
        lumped += fractional
        try:
            found = imbalance(r, thermo)
        except ReadError as err:
            undecided.append({"line": r.line, "equation": r.equation, "reason": str(err)})
            continue
        if found:
            unbalanced.append({"line": r.line, "equation": r.equation, "products minus reactants":
                               {e: str(v) for e, v in found.items()}, "non-integer coefficients": fractional})
    return {"reactions": len(mechanism.reactions), "unbalanced": unbalanced, "undecided": undecided,
            "with non-integer coefficients": lumped}


def run_check(key):
    RESULTS.mkdir(exist_ok=True)
    files = sources(key)
    result = {"name": MECHANISMS[key][0], "files": MECHANISMS[key][1:4], "reading": options(key),
              "sha256": [file.sha256 for file in files],
              "thermo": check_thermo(key, files), "elements": balance(key, files),
              "collision": {name: check_collisions(key, name, files) for name in RANGES}}
    (RESULTS / f"{key}.json").write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"{key}: every certificate accepted", flush=True)


if __name__ == "__main__":
    for mechanism_key in sys.argv[2:]:
        {"search": run_search, "check": run_check}[sys.argv[1]](mechanism_key)
