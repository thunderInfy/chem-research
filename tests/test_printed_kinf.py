"""What the collision checkers test for each rate form, and what their output says about it.

For a falloff line they test the printed kinf(T). They once called it "k for P -> infinity", which is kinf Finf in the rate formula, so
both verdicts could be false for the claim as worded. The first three cases are from the attack that found this
(notes/attack-moving-frame.md)."""
import json
import re
from fractions import Fraction as F
from math import exp, log10
from pathlib import Path

import pytest
from made_up import mechanism_text, thermo_text, with_phase
from test_collision import TRANSPORT, k_lim, problem, run

from chemcert import balance_check, collision_check, collision_total_check
from chemcert.collision_search import certify
from chemcert.collision_total import certify_total

CHECKERS = {False: "chemcert.collision_check", True: "chemcert.collision_total_check"}
STATEMENT = ("k is the printed high-pressure rate constant kinf(T), the first three numbers of the line",
             "need not equal the limit of the rate formula at high pressure, which is kinf Finf",
             "Both verdicts are about the printed constant, not about the rate that the mechanism uses at any pressure")
OLD_WORDS = re.compile(r"P ?-> ?inf|\bk (for|at) (P\b|infinite)", re.IGNORECASE)


def commands(folder, contents, first, last, total):
    """(output of the search, output of the checker, certificate, input paths), after both have accepted."""
    paths = []
    for name, text in contents.items():
        paths.append(folder / name)
        paths[-1].write_text(text)
    out, option = folder / "certificate.json", ["--total"] if total else []
    made = run("chemcert", "collision", *paths, "--range", first, last, "--factor", 1, *option, "--out", out)
    assert made.returncode == 0, made.stderr
    checked = run(CHECKERS[total], out, *paths)
    assert checked.returncode == 0 and "OK: every certificate checks" in checked.stdout, checked.stdout
    return made.stdout, checked.stdout, json.loads(out.read_text()), paths


# --- The three inputs of the attack: O + O at 800 to 801 K ---

def finf(auxiliary, t, log_pr=1e9):
    """The broadening factor of the CHEMKIN formulas at Pr = 10^log_pr, written out again."""
    keyword, *numbers = auxiliary.strip("/").replace("/", " ").split()
    if keyword == "SRI":
        a, b, c, d, e = map(float, numbers)
        return (a * exp(-b / t) + exp(-t / c))**(1 / (1 + log_pr**2)) * d * t**e
    if keyword == "TROE":
        a, t3, t1 = map(float, numbers)
        center = log10((1 - a) * exp(-t / t3) + a * exp(-t / t1))
        x, n = log_pr - 0.4 - 0.67 * center, 0.75 - 1.27 * center
        return 10**(center / (1 + (x / (n - 0.14 * x))**2))
    return 0.0  # no efficiency is positive, so Pr = 0


@pytest.mark.parametrize("total", [False, True])
@pytest.mark.parametrize("a, auxiliary, verdict, ratio, formula", [
    ("1e14", "SRI/1 100 300 2 0/", "VERIFIED", 0.94571631, 1.89143263),
    ("1.1e14", "TROE/.5 100 100/", "REFUTED", 1.04028794, 0.89200080),
    ("1.1e14", "O/0/ O2/0/", "REFUTED", 1.04028794, 0)])
def test_the_verdict_is_about_kinf_and_the_output_says_so(a, auxiliary, verdict, ratio, formula, total, tmp_path):
    """The formula at infinite pressure is on the other side of k_lim each time."""
    text = ("ELEMENTS\nH O N C AR\nEND\nSPECIES\nO O2\nEND\nREACTIONS \n"
            f"2O(+M)=>O2(+M) {a} 0 0\nLOW/1e18 0 0/\n{auxiliary}\nEND\n")
    contents = {"mech.txt": text, "therm.txt": thermo_text(O=("O   1", 0, 0), O2=("O   2", 0, 0)), "tran.txt": "O 0 100.0 3.0 0 0 0\n"}
    made, checked, cert, _ = commands(tmp_path, contents, 800, 801, total)
    (item,) = cert["items"]
    assert item["verdicts"] == {"1": verdict} and "high-pressure limit" in item["class"]
    assert float(a) / (k_lim(800, mass=15.999 / 2) / 2) == pytest.approx(ratio, rel=1e-6)
    assert ratio * finf(auxiliary, 800) == pytest.approx(formula, rel=1e-6)
    assert (formula > 1) != (verdict == "REFUTED")
    for output in (made, checked):
        assert not OLD_WORDS.search(output)
    assert all(part in checked for part in STATEMENT)
    assert "about its printed high-pressure rate constant kinf(T)" in made.replace("\n", " ")
    assert not OLD_WORDS.search(json.dumps(cert))


def test_the_statement_on_the_limit_of_the_formula_names_its_conditions():
    """SRI/-1 1000 1000/ has B = 0 at 1000 K: the formula is then 0 at every finite pressure, and its limit is not kinf Finf."""
    a, b, c = -1, 1000, 1000
    assert a * exp(-b / 1000) + exp(-1000 / c) == 0
    for total in (False, True):
        module = collision_total_check if total else collision_check
        lines = module.assumptions({"integral": "(2,2)*", "half_for_identical": True}, "CAL/MOLE")
        (line,) = [line for line in lines if "which is kinf Finf" in line]
        for condition in ("k0/kinf > 0", "a gas of the mixture has an efficiency > 0", "exp(-T/c) > 0"):
            assert condition in line, line


def test_what_is_not_proved_is_not_called_impossible():
    lines = " ".join(collision_total_check.assumptions({"integral": "(2,2)*", "half_for_identical": True}, "CAL/MOLE"))
    assert "it is sufficient that every left-out rate constant is >= 0 there. It is not necessary" in lines
    assert "False says that we do not prove this, not that the total is below" in lines
    assert "no such bound is certified here" in collision_total_check.BOUND_CLAIM


# --- REV on a falloff line: the reverse direction is tested with the printed constant ---

EXCEPTION = "in reverse the printed REV rate if there is one, otherwise kinf/Kc"


@pytest.mark.parametrize("total", [False, True])
@pytest.mark.parametrize("reverse, verdict", [("1e10", "VERIFIED"), ("1.1e14", "REFUTED"), (None, "REFUTED")])
def test_rev_on_a_falloff_line_counts_and_every_text_says_so(reverse, verdict, total, tmp_path):
    """O2 (+M) = O + O (+M) at 800 to 801 K, with made-up thermo data. By kinf/Kc the reverse rate is far above k_lim, with REV it is what REV prints."""
    text = ("ELEMENTS\nH O N C AR\nEND\nSPECIES\nO O2\nEND\nREACTIONS\nO2(+M)<=>2O(+M) 1e10 0 0\nLOW/1e18 0 0/\n"
            + (f"REV/{reverse} 0 0/\n" if reverse else "") + "END\n")
    contents = {"mech.txt": text, "therm.txt": thermo_text(O=("O   1", 3e4, 0), O2=("O   2", 0, 0)),
                "tran.txt": "O 0 100.0 3.0 0 0 0\n"}
    made, checked, cert, _ = commands(tmp_path, contents, 800, 801, total)
    (item,) = cert["items"]
    assert item["channels"] == ["8r"] and item["verdicts"] == {"1": verdict} and "high-pressure limit" in item["class"]
    limit = k_lim(800, mass=15.999 / 2) / 2
    if reverse:
        assert float(F(item["low"])) == pytest.approx(float(reverse) / limit, rel=1e-3)
    else:
        assert float(F(item["low"])) > 1e6
    module = collision_total_check if total else collision_check
    assert collision_check.REVERSE == EXCEPTION and cert["claim"] == module.CLAIM and EXCEPTION in cert["claim"]
    assert [EXCEPTION in line for line in cert["assumptions"] if "kinf(T)" in line] == [True]
    assert f"kinf(T), the first three numbers of the line; {EXCEPTION}." in checked
    assert f"about its printed high-pressure rate constant kinf(T), {EXCEPTION}" in made.replace("\n", " ")
    if total:
        assert EXCEPTION in cert["meaning"][collision_total_check.AT_HIGH_PRESSURE]
        assert all(collision_total_check.MEANING[collision_total_check.AT_HIGH_PRESSURE] in output for output in (made, checked))
    else:
        assert f"rate constants kinf(T) of falloff lines, {EXCEPTION} (1 of 1):" in made
    assert not re.search("in reverse(?! the printed REV)", made + checked + json.dumps(cert))


@pytest.mark.parametrize("total", [False, True])
def test_rev_on_a_falloff_line_with_the_thermo_data_of_gri(total, tmp_path):
    """The input of the fifth attack (notes/attack-moving-frame.md): kinf/Kc would be 1.2e27 k_lim."""
    cache = Path(__file__).resolve().parents[1] / "cache"
    if not (cache / "thermo30.dat").exists() or not (cache / "transport.dat").exists():
        pytest.skip("the GRI files are not in cache/")
    text = ("ELEMENTS\nH O N C AR\nEND\nSPECIES\nO O2 H H2 OH H2O HO2 H2O2 N2\nEND\nREACTIONS\n"
            "O2(+M)<=>2O(+M) 1e10 0 0\nLOW/1e18 0 0/\nREV/1e10 0 0/\nEND\n")
    contents = {"mech.txt": text, **{name: (cache / name).read_text(encoding="latin-1") for name in ("thermo30.dat", "transport.dat")}}
    _, _, cert, _ = commands(tmp_path, contents, 800, 801, total)
    (item,) = cert["items"]
    assert item["channels"] == ["8r"] and item["verdicts"] == {"1": "VERIFIED"} and EXCEPTION in cert["claim"]
    assert float(F(item["low"])) == pytest.approx(1.1646123e-4, rel=1e-6)


def test_the_exponent_of_fcent():
    """x/(N - 0.14 x) -> -1/0.14, so Finf = Fcent^(1/(1 + 1/0.14^2)), about Fcent^0.0192."""
    assert finf("TROE/.5 100 100/", 800) == pytest.approx(exp(-8)**(1 / (1 + 1 / 0.14**2)), rel=1e-6)
    assert "Fcent^(1/(1 + 1/0.14^2)) for TROE" in collision_check.KINF and "d T^e for SRI" in collision_check.KINF


# --- One rate form after the other. The first line of A + B is half of k_lim at 1000 K. ---

HALF, TENTH = (f"{share * k_lim(1000):.12E} 0E0 0E0" for share in (0.5, 0.1))
FALLOFF = f"A+B(+M)=>D2(+M) {HALF}\nLOW/1E16 0E0 0E0/\n"
FORMS = {"LOW": FALLOFF, "TROE": FALLOFF + "TROE/0.5 1E2 1E2/", "SRI": FALLOFF + "SRI/1E0 1E2 3E2 5E0 0E0/",
         "HIGH": f"A+B(+M)=>D2(+M) {HALF}\nHIGH/{TENTH}/",
         "HIGH and TROE": f"A+B(+M)=>D2(+M) {HALF}\nHIGH/{TENTH}/\nTROE/0.5 1E2 1E2/",
         "PLOG": f"A+B=>D2 1E0 0E0 0E0\nPLOG/1E0 {HALF}/\nPLOG/1E1 {TENTH}/",
         "CHEB": f"A+B(+M)=>D2(+M) {HALF}\nTCHEB/3E2 3E3/\nPCHEB/1E-2 1E2/\nCHEB/2 2 1E1 0E0 0E0 0E0/"}
OTHER = f"A+B=>C+C {TENTH}\n"  # line 8; the form under test is line 9


def both(reactions):
    p = problem(reactions, 900, 1100)
    return p, collision_total_check.Totals(p)


def shares(direction, p):
    """{pressure: k/k_lim at 1000 K}, after the checker has accepted a certificate."""
    make, module = ((certify_total, collision_total_check) if isinstance(direction, collision_total_check.Pair) else
                    (certify, collision_check))
    module.verify(make(direction, p, [F(1)]), direction, p, [F(1)])
    return {pressure: exp(float(collision_check.Ratio(part, p).at(F(1000)))) for pressure, (part, *_) in direction.slices().items()}


@pytest.mark.parametrize("form", ["LOW", "TROE", "SRI"])
def test_a_falloff_line_is_tested_as_its_printed_kinf(form):
    p, sums = both(OTHER + FORMS[form])
    alone = p.directions["9f"]
    assert alone.kind == collision_check.HIGH_PRESSURE and list(shares(alone, p).values()) == pytest.approx([0.5])
    main, second = sums.sums["8f"], sums.sums["8f+9f"]
    assert second.kind == collision_total_check.AT_HIGH_PRESSURE and list(shares(second, p).values()) == pytest.approx([0.6])
    assert main.kind == collision_total_check.LOW_DENSITY and list(shares(main, p).values()) == pytest.approx([0.1])


@pytest.mark.parametrize("form", ["HIGH", "HIGH and TROE", "CHEB"])
def test_chemically_activated_and_chebyshev_lines_are_not_tested(form):
    """The first line of HIGH is the constant for low pressure, and that of CHEB is not used at all: neither is a kinf."""
    p, sums = both(OTHER + FORMS[form])
    assert list(p.directions) == list(sums.sums) == ["8f"]
    assert (9, "f", collision_check.OTHER_PRESSURE) in [(line, way, reason) for line, way, _, reason in p.excluded]
    pair = sums.sums["8f"]
    ((name, _, reason),) = collision_total_check.left_out(pair)
    assert pair.kind == collision_total_check.INCOMPLETE and (name, reason) == ("9f", collision_check.OTHER_PRESSURE)
    assert list(shares(pair, p).values()) == pytest.approx([0.1])
    for lines in (collision_check.input_lines(p), collision_total_check.input_lines(sums)):
        assert any(collision_check.OTHER_PRESSURE in line for line in lines) and not any("kinf" in line for line in lines)


def test_plog_has_its_own_class_and_sentence():
    p, sums = both(OTHER + FORMS["PLOG"])
    assert p.directions["9f"].kind == collision_check.PLOG
    assert list(shares(p.directions["9f"], p).values()) == pytest.approx([0.5, 0.1])
    (pair,) = sums.sums.values()  # no line with kinf, so no second sum
    assert pair.kind == collision_total_check.COMPLETE and list(shares(pair, p).values()) == pytest.approx([0.6, 0.2])
    texts = collision_check.assumptions(p.definition, "KELVINS")
    assert [text for text in texts if "kinf" in text] == [collision_check.KINF]
    assert collision_check.KINF.startswith("For a falloff line (LOW, alone or with TROE or SRI) k is")
    assert not re.search("PLOG|CHEB|HIGH", collision_check.KINF) and any(text.startswith("PLOG: ") for text in texts)


def test_a_second_sum_with_a_plog_line_mixes_two_things():
    """kinf has 0.5; the PLOG line has 0.5 at 1 atm and 0.1 at 10 atm. The second sum is 0.5 + 0.1, which is k at no pressure."""
    p, sums = both(FORMS["PLOG"] + "\n" + FORMS["LOW"])
    (second,) = (pair for pair in sums.sums.values() if pair.kind == collision_total_check.AT_HIGH_PRESSURE)
    assert list(shares(second, p).values()) == pytest.approx([0.6])
    meaning = collision_total_check.MEANING[collision_total_check.AT_HIGH_PRESSURE]
    for part in ("PLOG lines at their highest printed pressure", "It mixes the two", "the PLOG rate is that of a finite pressure",
                 "Both verdicts are about this sum of printed constants, not about the total rate at any pressure"):
        assert part in meaning, part
    assert "each PLOG line at its highest printed pressure" in collision_total_check.CLAIM


@pytest.mark.parametrize("total", [False, True])
def test_no_output_has_the_old_words(total, tmp_path):
    contents = {"mech.txt": mechanism_text(OTHER + "\n".join(FORMS.values())), "therm.txt": thermo_text(), "tran.txt": TRANSPORT}
    made, checked, *_ = commands(tmp_path, contents, 900, 1100, total)
    assert not OLD_WORDS.search(made + checked) and all(part in checked for part in STATEMENT)
    assert (collision_total_check.MEANING[collision_total_check.AT_HIGH_PRESSURE] in checked) == total


# --- Certificates that were saved under the old claim ---

OLD_CLAIM = {False: "k <= F k_lim at every T in the range",
             True: "the sum of k over the listed channels of A + B is <= F k_lim at every T in the range and every pressure, or for "
                   "P -> infinity if it has high-pressure limits"}
SECOND_CLAIM = {  # kinf(T) already, but without the exception for REV
    False: "k <= F k_lim at every T in the range; for a falloff line k is its printed high-pressure rate constant kinf(T), in "
           "reverse kinf/Kc",
    True: "the sum of k over the listed channels of A + B is <= F k_lim at every T in the range and every pressure. A sum with "
          "high-pressure limits is about printed constants and not about a pressure: kinf(T) of each falloff line, in reverse "
          "kinf/Kc, and each PLOG line at its highest printed pressure"}
OLD_ASSUMPTION = "k is the sum of the channels listed. For the high-pressure limit it is k for P -> infinity only."


@pytest.mark.parametrize("total", [False, True])
def test_a_certificate_for_the_old_claim_is_rejected(total, tmp_path):
    """Also if only one of its texts is old: every text that a certificate stores must be the one of the checker."""
    contents = {"mech.txt": mechanism_text(FORMS["LOW"]), "therm.txt": thermo_text(), "tran.txt": TRANSPORT}
    *_, cert, paths = commands(tmp_path, contents, 900, 1100, total)
    k = cert["assumptions"].index(collision_check.KINF)
    assert cert["assumptions"][k - 1] == "k is the sum of the channels listed."
    old = {**cert, "assumptions": [*cert["assumptions"][:k - 1], OLD_ASSUMPTION, *cert["assumptions"][k + 1:]]}
    cases = [({**old, "claim": OLD_CLAIM[total]}, "unknown claim"), ({**cert, "claim": OLD_CLAIM[total]}, "unknown claim"),
             ({**cert, "claim": SECOND_CLAIM[total]}, "unknown claim"), (old, "the assumptions are not the ones used")]
    if total:
        meaning = {**cert["meaning"], collision_total_check.AT_HIGH_PRESSURE: "The sum with k of A + B (+M) for P -> infinity added"}
        cases.append(({**cert, "meaning": meaning}, "the meaning of the classes is not the one used"))
    for changed, complaint in cases:
        (tmp_path / "old.json").write_text(json.dumps(changed))
        checked = run(CHECKERS[total], tmp_path / "old.json", *paths)
        assert checked.returncode == 1 and complaint in checked.stdout and "OK: every" not in checked.stdout, checked.stdout


# --- A blank phase ---

def test_a_blank_phase_is_taken_as_a_gas_and_the_output_says_so():
    p, _ = both("A+B=D2 1E0 0E0 0E0\nA+C=>D2 1E0 0E0 0E0")

    def outputs():
        return (collision_check.input_lines(p), collision_total_check.input_lines(collision_total_check.Totals(p)),
                balance_check.input_lines(balance_check.Problem(p.mechanism, p.thermo), []))

    assert not any("blank phase" in line for lines in outputs() for line in lines)
    for name in ("A", "D2", "P+"):  # P+ is in no reaction
        p.thermo = with_phase(p.thermo, name, "")
    for lines in outputs():
        assert lines.count("Assumed: a species with a blank phase is taken as a gas (2 species of the reactions)") == 1
