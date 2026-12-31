"""experiments/survey1/author_table.py: the committed table against the stored results, and parts, groups and rounding at made-up lines."""
import csv
import io
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import pytest
from plain_imports import PlainImports
import test_transport_entries as entries
from test_collision import problem

from chemcert import collision_check as check
from chemcert.collision_search import certificate

SURVEY = PlainImports(Path(__file__).resolve().parents[1] / "experiments" / "survey1")
with SURVEY:
    import author_table as table
    import survey


@pytest.fixture(autouse=True)
def survey_modules():
    """The programs import some of their modules only when they are called."""
    with SURVEY:
        yield


STORED = json.loads(table.STORED.read_text(encoding="utf-8"))
LOW = "LOW/1E40 0E0 0E0/"  # so large that k is kinf at 1 atm


def rows_of(reactions, units="KELVINS", **thermo):
    """The stored rows of a made-up mechanism, from the certificate that the search makes for it."""
    return stored_rows(problem(reactions, first=500, last=2000, units=units, **thermo))


def stored_rows(p):
    made = certificate(p, survey.FACTORS, gas="C")
    found = {"exceeding": [survey.row(i) for i in made["items"] if i["verdicts"]["1"] != "VERIFIED"],
             "falloff at a pressure": {
                 "no witness possible": {"+".join(w["channels"]): w["reason"] for w in made["witnesses"] if w["reason"]},
                 "witnesses": [w for w in made["witnesses"] if any(w["at"].values())]},
             "transport entries differ": survey.one_sided_facts(p, made["one_sided"])}
    return table.facts(p, found, "C")


def build(*mechanisms):
    """The rows of the table for mechanisms m0, m1, ..., each a list of stored rows."""
    return table.build({"mechanisms": {f"m{i}": {"name": f"M{i}", "rows": rows} for i, rows in enumerate(mechanisms)}}, {})


def groups(*texts):
    """The number of groups of the lines, one mechanism for each. All have to be in the table."""
    rows = build(*(rows_of(*([text] if isinstance(text, str) else text)) for text in texts))
    assert len(rows) == len(texts)
    return len({r["group"] for r in rows})


# --- The committed files ---

def test_the_committed_table_is_what_the_script_makes_from_the_stored_file():
    stated = table.causes()
    assert table.NOTE.read_text(encoding="utf-8") == table.note(STORED, stated)
    assert table.CSV.read_text(encoding="utf-8") == table.csv_text(table.build(STORED, stated))


def test_the_stored_file_has_the_numbers_of_the_survey_and_every_direction_above_the_limit():
    assert STORED["range_K"] == list(table.RANGES[table.RANGE]) and list(STORED["mechanisms"]) == list(table.MECHANISMS)
    for key, mine in STORED["mechanisms"].items():
        result = json.loads((table.RESULTS / f"{key}.json").read_text(encoding="utf-8"))
        assert mine["sha256"] == result["sha256"], key
        found = result["collision"][table.RANGE]
        rows = {"+".join(c["name"] for c in row["channels"]): row for row in mine["rows"]}
        singles = {"+".join(i["channels"]): i for i in found["exceeding"]}
        witnesses = {"+".join(w["channels"]): w["at"] for w in found["falloff at a pressure"]["witnesses"]}
        differ = {"+".join(i["channels"]): i for i in found["transport entries differ"]["exceeding"]}
        assert set(rows) == set(singles) | set(witnesses) | set(differ), key
        assert {name: row["entries"] for name, row in rows.items() if "entries" in row} == {n: i["entries"] for n, i in differ.items()}
        for name, item in {**singles, **differ}.items():
            assert [rows[name].get(x) for x in ("T", "P", "low")] == [item.get(x) for x in ("T", "P", "low")], (key, name)
        for name, at in witnesses.items():
            for f in ("1", "10"):  # each with its own witness
                kept = rows[name]["at a pressure"].get(f)
                assert (kept and {x: kept[x] for x in ("T", "P", "low")}) == at[f], (key, name, f)


def test_the_table_has_as_many_rows_as_the_survey_has_refuted_directions():
    built = table.build(STORED, {})
    for key in table.MECHANISMS:
        result = json.loads((table.RESULTS / f"{key}.json").read_text(encoding="utf-8"))
        found = result["collision"][table.RANGE]
        items = found["exceeding"] + found["transport entries differ"]["exceeding"]
        for f in (1, 10):
            assert sum(r["key"] == key and r["above"] >= f for r in built) == sum(i["verdicts"][str(f)] == "REFUTED" for i in items)


def test_every_stated_cause_belongs_to_a_row_and_says_that_it_is_inferred():
    built = table.build(STORED, {})
    lines = {(r["key"], int(c["name"][:-1])) for r in built for c in r["channels"]}
    for key, stated in table.causes().items():
        for line, text in stated.items():
            assert (key, line) in lines and text.startswith("inferred: ")


# --- Groups ---

def test_the_same_line_in_another_unit_or_order_is_one_group():
    assert groups(("A+B=>C 1E17 0 1000", "CAL/MOLE"), ("B+A=>C 10E16 0. 1.0", "KCAL/MOLE")) == 1
    assert groups(("A+B=>C 1E17 0 4184", "JOULES/MOLE"), ("A+B=>C 1E17 0 1000", "CAL/MOLE")) == 1
    assert groups(("A+B=>C 1E17 0 1000", "KELVINS"), ("A+B=>C 1E17 0 1000", "CAL/MOLE")) == 2


def test_the_same_line_with_names_in_another_case_is_one_group():
    rows = rows_of("A+B=>C 1E17 0 0")
    other = [{**rows[0], "reactants": table.fold({"b": 1, "a": 1})}]
    assert len({r["group"] for r in build(rows, other)}) == 1
    assert table.fold({"b": 1, "A": 2}) == table.fold({"a": 2, "B": 1}) != table.fold({"a": 1, "B": 1})


def test_coefficients_count():
    assert groups("A+A=>D2 1E17 0 0", "2A=>D2 1E17 0 0") == 1 and groups("A+B=>C 1E17 0 0", "A+A=>C 1E17 0 0") == 2


@pytest.mark.parametrize("other", ["1.001E17 0 0", "1E17 0.001 0", "1E17 0 0.001"])
def test_one_parameter_with_another_last_digit_is_another_group_and_a_near_match(other):
    rows = build(rows_of("A+B=>C 1E17 0 0"), rows_of(f"A+B=>C {other}"))
    assert len({r["group"] for r in rows}) == 2 and [len(g) for g in table.near_matches(rows)] == [2]
    assert table.near_matches(build(rows_of("A+B=>C 1E17 0 0"), rows_of("A+B=>C 1E17 0 0"))) == []


def test_the_other_direction_and_another_source_of_k_are_other_groups():
    assert groups("A+B=>C+D2 1E17 0 0", "C+D2=>A+B 1E17 0 0") == 2
    rows = build(rows_of("A+B=C+D2 1E10 0 0\nREV/1E17 0 0/"), rows_of("C+D2=>A+B 1E17 0 0"))
    assert [table.given(r) for r in rows] == ["REV", "forward"] and len({r["group"] for r in rows}) == 2


@pytest.mark.parametrize("data", ["LOW/2E40 0 0/", f"{LOW}\nTROE/.6 100 1000/", f"{LOW}\nSRI/.45 797 979/", f"{LOW}\nC/2.0/"])
def test_the_falloff_data_count(data):
    first = f"A+B(+M)=>D2(+M) 1E17 0 0\n{LOW}"
    assert groups(first, f"B+A(+M)=>D2(+M) 1.0E17 0 0\n{LOW}") == 1
    assert groups(first, f"A+B(+M)=>D2(+M) 1E17 0 0\n{data}") == 2


def test_plog_tables_count_and_the_row_has_the_pressure_of_the_witness():
    def text(second, own="1E10"):
        return f"A+B=>C {own} 0 0\nPLOG/1 1E17 0 0/\nPLOG/10 {second} 0 0/"
    assert groups(text("1E16"), text("1.0E16", own="2E10")) == 1  # the three numbers of the line itself do not enter
    assert groups(text("1E16"), text("1.1E16")) == 2
    (row,) = build(rows_of(text("1E16")))
    assert (row["part"], F(row["P"]), table.given(row)) == (1, 1, "PLOG, forward")


def test_duplicate_lines_are_one_row_and_their_order_does_not_count():
    one, two = "A+B=>C 1E17 0 0\nDUPLICATE", "A+B=>C 2E17 0 10\nDUPLICATE"
    assert groups(f"{one}\n{two}", f"{two}\n{one}") == 1 and groups(f"{one}\n{two}", f"{one}\n{one}") == 2
    (row,) = build(rows_of(f"{one}\n{two}"))
    assert table.lines_of(row) == "8 + 10" and table.ways_of(row) == "f"


def test_other_thermo_data_are_marked_only_where_they_enter():
    text = "2C=A+B 1E17 0 0"
    rows = build(rows_of(text), rows_of(text, B=("H   1", 1, 0)))
    forward, reverse = ([r for r in rows if table.ways_of(r) == way] for way in "fr")
    assert len(forward) == len(reverse) == 2 and len({r["group"] for r in rows}) == 2
    assert [r["thermo differs"] for r in reverse] == [["B"], ["B"]] and "thermo differs" in table.group_of(reverse[0])
    assert [r["thermo differs"] for r in forward] == [[], []] and all(not r["cards"] for r in forward)
    assert [c["species"] for c in reverse[0]["cards"]] == ["A", "B", "C"]


# --- Parts, order, rounding ---

def test_the_two_parts_with_lines_of_the_right_kind():
    shown = "A+B(+M)=>D2(+M) 1E17 0 0\nLOW/1E40 0 0/"
    kinf_only = "A+B(+M)=>D2(+M) 1E19 0 0\nLOW/1E10 0 0/"
    undefined = "A+B(+M)=>D2(+M) 1E18 0 0\nLOW/1E40 0 0/\nTROE/.5 0 100/"
    rows = build(*map(rows_of, ("A+C=>B+C 1E18 0 0", shown, kinf_only, undefined)))
    assert [(r["key"], r["part"], r["above"]) for r in rows] == [("m0", 1, 10), ("m1", 1, 10), ("m2", 2, 10), ("m3", 2, 10)]
    assert (rows[1]["P"], rows[1]["gas"]) == ("1", "C") and F(rows[1]["value"]) <= F(rows[1]["kinf"])
    assert rows[2]["reason"] == "not shown at 1 or 100 atm" and rows[3]["reason"].startswith("not shown at 1 or 100 atm (")
    assert table.cells(rows[2])[7] == ""  # no pressure


def test_a_rev_rate_under_a_falloff_line_without_a_pressure_is_in_the_third_part():
    row = {"class": check.HIGH_PRESSURE, "low": "50", "T": "500", "at 1000 K": None, "at a pressure": {},
           "no witness possible": None, "channels": [{"rate": {"from": "REV"}}]}
    assert table.placed(row, 10)["part"] == 3 and "REV" in table.placed(row, 10)["reason"]
    assert table.placed({**row, "channels": [{"rate": {"from": "Kc"}}]}, 10)["part"] == 2


def test_above_ten_only_the_witness_for_ten_is_used():
    at = {"1": {"T": "700", "P": "1", "low": "2", "gas": "C", "at 1000 K": None}}
    row = {"class": check.HIGH_PRESSURE, "low": "50", "T": "500", "at 1000 K": None, "at a pressure": at,
           "no witness possible": None, "channels": [{"rate": {"from": "Kc"}}]}
    assert table.placed(row, 10)["part"] == 2 and table.placed(row, 1)["value"] == "2"
    at["10"] = {**at["1"], "P": "100", "low": "10.5"}
    found = table.placed(row, 10)
    assert (found["part"], found["P"], found["value"], found["kinf"]) == (1, "100", "10.5", "50")


def test_ten_itself_is_not_above_ten():
    row = {"class": "other", "low": "10", "at 1000 K": None}
    assert table.placed(row, 10) is None and table.placed({**row, "low": "10.00001"}, 10)["part"] == 1


def made_up(line, value, hot, cards=()):
    """A stored row above 10 k_lim that is not a falloff line."""
    return {"class": "other", "low": value, "T": "500", "at 1000 K": hot, "reactants": [[f"A{line}", 1]], "products": [["B", 1]],
            "channels": [{"name": f"{line}r", "rate": {"from": "Kc"}}], "cards": [{"species": s, "line": n} for s, n in cards]}


def test_rows_are_sorted_by_the_bound_at_1000_k_then_by_the_witness():
    rows = [made_up(1, "9000", None), made_up(2, "20", ["1", "2"]), made_up(3, "30", ["1.5", "2"]), made_up(4, "11", ["50", "51"]),
            made_up(5, "5000", ["9", "11"]), made_up(6, "800", ["0.1", "3"]), made_up(7, "12", ["40", "90"])]
    placed = sorted(({**r, **table.placed(r, 10)} for r in rows), key=table.size)
    assert [table.lines_of(r) for r in placed] == ["4", "7", "6", "3", "2", "1", "5"]  # 1 and 5 have no bound; 3 and 2 have the same one


def test_the_committed_rows_are_in_that_order_in_each_part():
    built = table.build(STORED, {})
    for above in (10, 1):
        for part in table.PARTS:
            rows = [r for r in built if (r["above"], r["part"]) == (above, part)]
            found = [(F(b[1]) if (b := table.bound_at_hot(r)) else F(-1), F(r["value"])) for r in rows]
            assert found == sorted(found, reverse=True)
    numbers = [r["group"] for r in built]
    assert list(dict.fromkeys(numbers)) == list(range(1, max(numbers) + 1))


@pytest.mark.parametrize("pair, cell", [(["19.99999", "20.1"], ">= 19.99"), (["1.00001", "2.00001"], "<= 2.001"), (["9", "10"], "<= 10"),
                                        (["9", "11"], ""), (None, "")])
def test_the_cell_at_1000_k_is_a_lower_bound_rounded_down_or_an_upper_bound_rounded_up(pair, cell):
    assert table.hot_cell({"hot": pair}) == cell


def test_the_committed_cells_at_1000_k_are_on_the_safe_side():
    built = table.build(STORED, {})
    for row, line in zip(built, csv.DictReader(io.StringIO(table.csv_text(built))), strict=True):
        shown, cell = line["above 10 at 1000 K"], line["k/k_lim at 1000 K"]
        if "entries" in row:
            low, high = map(F, row["hot"])
            printed = [F(x) for x in cell.split(" to ")]
            assert shown == {"yes": "yes, for every printed entry", "no": "no, for every printed entry"}.get(table.answer(row["hot"]), "not shown")
            assert low * F(999, 1000) < printed[0] <= low <= high <= printed[1] < high * F(1001, 1000)
            continue
        if shown == "not shown":
            assert cell == ""
            continue
        sign, printed = cell.split()
        low, high = map(F, row["hot"])
        assert sign == {"yes": ">=", "no": "<="}[shown]
        assert low * F(999, 1000) < F(printed) <= low if shown == "yes" else high <= F(printed) < high * F(1001, 1000)


def test_a_card_is_counted_once_for_each_row_of_its_mechanism():
    first = [made_up(1, "20", None, [("OH", 5), ("X", 9)]), made_up(2, "30", None, [("OH", 5), ("X", 9)]), made_up(3, "40", None, [("OH", 5)]),
             made_up(4, "50", None, [("Y", 7)])]
    second = [made_up(1, "20", None, [("OH", 5), ("Y", 7)])]
    rows = [{**r, "key": key, "mechanism": key.upper()} for key, some in (("b", second), ("a", first)) for r in some]
    found = [(name, species, line, [table.lines_of(r) for r in users]) for name, species, line, users in table.shared_cards(rows, ["a", "b"])]
    assert found == [("A", "OH", 5, ["1", "2", "3"]), ("A", "X", 9, ["1", "2"])]


def test_the_counts_in_the_note_are_those_of_the_rows():
    rows = [r for r in table.build(STORED, {}) if r["above"] == 10]
    text = table.NOTE.read_text(encoding="utf-8")
    ends = [sum(F(r["T"]) == end for r in rows) for end in STORED["range_K"]]
    assert f"{sum(ends)} of the {len(rows)} witnesses are at an end of the range\n({ends[0]} at 500 K, {ends[1]} at 2000 K)" in text
    for name, species, line, users in table.shared_cards(rows, list(STORED["mechanisms"])):
        assert sum(r["mechanism"] == name and {"species": species, "line": line}.items() <= c.items() for r in rows for c in r["cards"]) == len(users)
        assert f"| {name} | {species} | {line} | {len(users)} |" in text


def test_the_ratio_at_the_witness_is_rounded_down():
    built = table.build(STORED, {})
    lines = list(csv.DictReader(io.StringIO(table.csv_text(built))))
    for row, line in zip(built, lines, strict=True):
        printed, exact = F(line["k/k_lim at least"]), F(row["value"])
        assert exact * F(999, 1000) < printed <= exact
        if row.get("kinf"):
            assert F(line["printed kinf/k_lim at least"].split()[0]) <= F(row["kinf"])
    assert table.cells({**built[0], "value": "19.99999"})[6] == "19.99"


# --- At 1000 K ---

@pytest.mark.parametrize("pair, expected", [(["10.0001", "11"], "yes"), (["9", "10"], "no"), (["10", "10.1"], "not shown"),
                                            (["9", "11"], "not shown"), (None, "not shown")])
def test_the_answer_from_two_bounds(pair, expected):
    assert table.answer(pair) == expected


def test_the_bounds_at_1000_k_enclose_the_ratio_and_give_the_answer():
    text = "A+B=>C 1E18 0 0\nA+C=>B 1E27 -4 0"
    p = problem(text)
    for d in p.directions.values():
        low, high = map(float, table.at_temperature(d, p, F(1000)))
        exact = float(check.Ratio(d, p).at(F(1000)).exp())
        assert low <= exact * (1 + 1e-12) and exact * (1 - 1e-12) <= high < low * 1.0001
    assert {table.lines_of(r): table.answer(r["hot"]) for r in build(rows_of(text))} == {"8": "yes", "9": "no"}


def test_no_answer_where_the_data_do_not_hold():
    p = problem("2C=A+B 1E17 0 0\nA+B(+M)=>D2(+M) 1E18 0 0\nLOW/1E40 0 0/\nTROE/.5 0 100/")
    assert table.at_temperature(p.directions["8r"], p, F(1000)) and table.at_temperature(p.directions["8f"], p, F(6000))
    assert table.at_temperature(p.directions["8r"], p, F(6000)) is None  # the thermo data end at 5000 K
    falloff = p.directions["9f"]
    assert table.at_temperature(falloff, p, F(1000)) and table.at_temperature(falloff, p, F(1000), F(1), "C") is None


def test_the_answer_for_falloff_and_plog_is_at_the_pressure_of_the_row():
    p = problem("A+B(+M)=>D2(+M) 1E19 0 0\nLOW/1E22 0 0/\nA+B=>C 1 0 0\nPLOG/1 1E17 0 0/\nPLOG/10 1E19 0 0/")
    falloff, plog = p.directions["8f"], p.directions["10f"]
    one, hundred, kinf = (float(table.at_temperature(falloff, p, F(1000), *at)[0]) for at in ((F(1), "C"), (F(100), "C"), ()))
    assert one < hundred < kinf
    low, high = (float(table.at_temperature(plog, p, F(1000), F(x))[0]) for x in (1, 10))
    assert high == pytest.approx(100 * low, rel=1e-4)


# --- Transport entries that differ: both ends ---

def differing(line, *found, name="A"):
    """The problem on 500-2000 K for one line of A and B, where A has these transport entries (eps in K, sigma in Angstrom)."""
    return entries.problem(line, entries.table(*found, name=name), first=500, last=2000)


def every_mix(line, t, *found):
    """k/k_lim at t for every choice of a sigma and an eps from these entries of A, each from a file with that one entry."""
    ratios = []
    for (eps, _), (_, sigma) in product(found, repeat=2):
        p = differing(line, (eps, sigma))
        ratios.append(float(check.Ratio(p.directions["8f"], p).at(F(t)).exp()))
    return ratios


@pytest.mark.parametrize("found", [(entries.WIDE, entries.DEEP), (entries.SMALL, entries.LARGE), ((250, 3), entries.WIDE, entries.DEEP)])
@pytest.mark.parametrize("t", [500, 1000])
def test_every_mix_of_the_entries_lies_between_the_two_ends_and_reaches_them(found, t):
    line = "A+B=>C 1E16 0 0"
    p = differing(line, *found)
    low, high = map(float, table.at_temperature(p.one_sided["8f"], p, F(t)))
    mixes = every_mix(line, t, *found)
    assert low < high and all(low <= x * (1 + 1e-12) and x * (1 - 1e-12) <= high for x in mixes)
    assert low == pytest.approx(min(mixes), rel=1e-5) and high == pytest.approx(max(mixes), rel=1e-5)


@pytest.mark.parametrize("scale, answer", [("0.9", "no"), ("1.1", "not shown"), ("3", "yes")])
def test_ends_on_both_sides_of_ten_show_nothing(scale, answer):
    """The A factor is chosen so that the upper end is at 10 times the scale. The ends are more than a factor 1.5 and less than 2.5 apart."""
    found = entries.WIDE, entries.DEEP
    p = differing("A+B=>C 1E14 0 0", *found)
    top = float(table.at_temperature(p.one_sided["8f"], p, HOT := F(1000))[1])
    line = f"A+B=>C {1e15 * float(scale) / top:.6E} 0 0"
    p = differing(line, *found)
    pair = table.at_temperature(p.one_sided["8f"], p, HOT)
    assert 1.5 < float(pair[1]) / float(pair[0]) < 2.5 and table.answer(pair) == answer
    if answer == "not shown":
        assert F(pair[0]) < 10 < F(pair[1]) and min(every_mix(line, 1000, *found)) < 10 < max(every_mix(line, 1000, *found))


def test_equal_entries_and_one_entry_have_one_value():
    p = differing("A+B=>C 1E16 0 0", entries.WIDE, entries.WIDE)
    low, high = map(float, table.at_temperature(p.directions["8f"], p, F(1000)))
    assert not p.one_sided and high < low * 1.0001


def test_a_row_with_entries_that_differ_says_so_and_has_both_ends():
    p = differing("A+B=>C 1E17 0 0\nA+C=>B 5E15 0 0\nB+C=>A 1E17 0 0", entries.WIDE, entries.DEEP)
    rows = {table.lines_of(r): r for r in build(stored_rows(p))}
    ten, one, plain = rows["8"], rows["9"], rows["10"]
    assert [r["above"] for r in (ten, one, plain)] == [10, 1, 10] and [r["part"] for r in rows.values()] == [1, 1, 1]
    low, high = ten["at the witness"]
    assert F(low) <= F(ten["value"]) < F(high) and ten["value"] == ten["low"]
    cells = dict(zip(table.HEAD, table.cells(ten)))
    assert cells["above 10 at 1000 K"] == "yes, for every printed entry" and cells["k/k_lim at 1000 K"] == table.ends(ten["hot"])
    assert "A (lines 5, 6 of the transport file)" in ten["reason"] and f"is {table.ends((low, high))} at" in ten["reason"]
    lines = {r["line"]: r for r in csv.DictReader(io.StringIO(table.csv_text(list(rows.values()))))}
    assert [(lines[x]["transport entries differ"], bool(lines[x]["note"])) for x in ("8", "9", "10")] == [("yes", True), ("yes", True), ("", False)]


def test_a_falloff_line_with_entries_that_differ_has_no_witness_at_a_pressure():
    p = differing(f"A+B(+M)=>D2(+M) 1E17 0 0\n{LOW}", entries.WIDE, entries.DEEP)
    (row,) = build(stored_rows(p))
    assert row["part"] == 2 and "transport entries differ" in row["reason"] and row["at a pressure"] == {}


def test_the_row_of_creck_has_both_ends():
    """Line 2770 in reverse: the ends at 500 and 1000 K against the numbers found before the table had them."""
    row = next(r for r in table.build(STORED, {}) if r["key"] == "creck" and table.lines_of(r) == "2770")
    assert (row["above"], table.ways_of(row), row["T"], row["direction"]) == (10, "r", "500", "C6H5+HO2=>C6H6+O2")
    assert "transport entries that differ: C6H5 (lines 466, 960, 1093 of the transport file);" in row["reason"]
    for pair, low, high in ((row["hot"], "0.371456429756", "0.386691879995"), (row["at the witness"], "22.3840317753", "23.4704339736")):
        assert F(pair[0]) <= F(low) < F(pair[0]) * F(100001, 100000) and F(high) <= F(pair[1]) < F(high) * F(100001, 100000)
    assert table.answer_cell(row) == "no, for every printed entry"
