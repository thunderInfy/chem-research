"""The faults of the thermo checker that a reading of 30 December 2026 found, each as a test that failed before its repair.

The numbers of the findings are those of the reading (see notes/claims.md)."""
import json
import subprocess
import sys

import pytest

from chemcert import check

PLAIN = ("3.", "0.E0", "0.E0", "0.E0", "0.E0", "0.E0", "0.E0")


def card(name, temperatures=("1.", "2.", "3."), high=PLAIN, low=PLAIN, phase="G", composition="H   1"):
    """One CHEMKIN record with the coefficients as they are given, so that a zero can have an exponent or not."""
    first, middle, last = temperatures
    lines = [f"{name:<24}{composition:<20}{phase}{first:>10}{last:>10}{middle:>8}".ljust(79) + "1"]
    a = [*high, *low]
    lines += ["".join(f"{x:>15}" for x in a[5 * k:5 * k + 5]).ljust(79) + str(k + 2) for k in range(3)]
    return "\n".join(lines)


def with_(index, value, base=PLAIN):
    return tuple(value if i == index else x for i, x in enumerate(base))


class Case:
    def __init__(self, folder, cards, reactions=None, species="A B", options=()):
        self.thermo, self.reactions, self.path = folder / "thermo.dat", None, folder / "certificates.json"
        self.thermo.write_text("\n".join(["THERMO", "    1.000    2.000     3.000", *cards, "END", ""]))
        if reactions is not None:
            self.reactions = folder / "mech.inp"
            self.reactions.write_text(f"SPECIES {species} END\nREACTIONS\n{reactions}\nEND\n")
        self.search = self.call("chemcert", self.thermo, *self.reaction_option(), "--out", self.path, *options)

    def reaction_option(self):
        return ("--reactions", self.reactions) if self.reactions else ()

    @staticmethod
    def call(module, *args):
        return subprocess.run([sys.executable, "-m", module, *map(str, args)], capture_output=True, text=True)

    @property
    def certificates(self):
        assert self.search.returncode == 0, self.search.stderr
        return json.loads(self.path.read_text())

    def check(self, certificates=None):
        if certificates is not None:
            self.path.write_text(json.dumps(certificates))
        return self.call("chemcert.check", self.path, self.thermo, *self.reaction_option())


def of(certificates, claim):
    return next(cert for cert in certificates if cert["claim"] == claim)


@pytest.mark.parametrize("jumps", [[{"exceeds_threshold": "YES"}], [], None])
def test_1_the_summary_counts_only_what_was_verified(tmp_path, jumps):
    case = Case(tmp_path, [card("A")], options=("--threshold", "1"))
    certificates = case.certificates
    assert "0 of 1 jumps exceed 1 in size" in case.check().stdout
    of(certificates, check.G_JUMP)["witness"]["jumps"] = jumps
    result = case.check(certificates)
    assert result.returncode == 1, result.stderr
    assert f"REJECTED A: {check.G_JUMP}" in result.stdout and "jumps exceed" not in result.stdout


def test_2_a_photon_reaction_has_no_thermal_kc(tmp_path):
    photon = card("HV", high=with_(5, "2."), composition="E   0")
    case = Case(tmp_path, [card("A"), card("B"), photon], "A+HV=B 1 0 0\nA=B 1 0 0")
    assert [entry["line"] for entry in of(case.certificates, check.LN_KC)["witness"]["jumps"]] == [4]
    for output in (case.search.stdout, case.check().stdout):
        assert "1 reaction left out (a photon takes part, so there is no thermal Kc): 3: A+HV=B" in output


def test_2_a_declared_hv_is_a_species(tmp_path):
    case = Case(tmp_path, [card("A"), card("B"), card("HV", composition="E   0")], "A+HV=B 1 0 0", species="A B HV")
    assert len(of(case.certificates, check.LN_KC)["witness"]["jumps"]) == 1


def test_3_a_jump_is_claimed_only_where_every_species_has_data(tmp_path):
    case = Case(tmp_path, [card("A"), card("B", ("4.", "5.", "6."), with_(5, "5."))], "A=B 1 0 0")
    assert of(case.certificates, check.LN_KC)["witness"]["jumps"] == []
    for output in (case.search.stdout, case.check().stdout):
        assert ("2 temperatures left out (not every species has thermo data on both sides): "
                "3: A=B at 2 K, 3: A=B at 5 K") in output


@pytest.mark.parametrize("limits, claimed", [(("1.", "2.", "3."), 1), (("2.", "2.5", "3."), 1), (("1.", "1.5", "2."), 1)])
def test_3_an_end_of_a_range_is_not_inside_it(tmp_path, limits, claimed):
    """B begins or ends exactly at the Tmid of A, 2 K: there is no jump of ln Kc at 2 K, but there is one at Tmid of B."""
    case = Case(tmp_path, [card("A"), card("B", limits)], "A=B 1 0 0")
    assert len(of(case.certificates, check.LN_KC)["witness"]["jumps"]) == claimed


@pytest.mark.parametrize("phase", ["S", "L", "X"])
def test_3_a_reaction_with_a_solid_is_out_of_scope(tmp_path, phase):
    case = Case(tmp_path, [card("A"), card("B", phase=phase)], "A=B 1 0 0")
    assert of(case.certificates, check.LN_KC)["witness"]["jumps"] == []
    for output in (case.search.stdout, case.check().stdout):
        assert "1 reaction left out (a species is not a gas): 3: A=B" in output


YAML = """phases:
- name: gas
  thermo: ideal-gas
  species: {selector}
species:
- name: H2
  composition: {{H: 2}}
  thermo:
    model: NASA7
    temperature-ranges: [200.0, 1000.0, 3000.0]
    data:
    - [2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
"""


@pytest.mark.parametrize("selector", ["all", "[H2]"])
def test_4_all_species_of_a_gas_phase_are_gases(tmp_path, selector):
    case = Case(tmp_path, [])
    case.thermo = tmp_path / "thermo.yaml"
    case.thermo.write_text(YAML.format(selector=selector))
    result = case.call("chemcert", case.thermo, "--out", case.path)
    assert result.returncode == 0, result.stderr
    assert of(case.certificates, check.CP_PRINTED)["verdict"] == "REFUTED"
    assert "1 of 1 species tested as gases" in case.check().stdout


@pytest.mark.parametrize("selector", ["none", "[{other.yaml/species: all}]", "[{species: [H2]}]", "[H3]"])
def test_4_a_selector_that_we_do_not_support_is_refused(tmp_path, selector):
    path = tmp_path / "thermo.yaml"
    path.write_text(YAML.format(selector=selector))
    result = Case.call("chemcert", path, "--out", tmp_path / "certificates.json")
    assert result.returncode == 2 and "phases" in result.stderr


def test_4_an_unknown_phase_code_gives_a_remark(tmp_path):
    output = Case(tmp_path, [card("A"), card("B", phase="X")]).check().stdout
    assert "Reader: " in output and "phase code X" in output
    assert "1 of 2 species tested as gases" in output


def test_5_no_summary_under_mixed_thresholds(tmp_path):
    case = Case(tmp_path, [card("A"), card("B", high=with_(5, "2."))], options=("--threshold", "2"))
    certificates = case.certificates
    for cert in certificates:
        if cert["claim"] == check.G_JUMP and cert["species"] == "B":
            cert["threshold"], cert["witness"]["exceeds_threshold"] = "0", "YES"
    result = case.check(certificates)
    assert result.returncode == 1 and "several thresholds" in result.stdout
    assert "jumps exceed" not in result.stdout


def test_5_limits_are_compared_as_numbers(tmp_path):
    case = Case(tmp_path, [card("A"), card("B")], options=("--threshold", "1"))
    certificates = case.certificates
    of(certificates, check.G_JUMP)["threshold"] = "1.0"
    result = case.check(certificates)
    assert result.returncode == 0, result.stdout
    assert "0 of 2 jumps exceed" in result.stdout


def test_5_the_count_says_what_it_leaves_out(tmp_path):
    case = Case(tmp_path, [card("A"), card("B")], "A=B 1 0 0", options=("--threshold", "1"))
    certificates = case.certificates
    for claim in (check.G_JUMP, check.LN_KC):
        cert = of(certificates, claim)
        cert.update(verdict="UNKNOWN", reason="not decided")
        del cert["witness"]
    output = case.check(certificates).stdout
    assert "0 of 1 jumps exceed 1 in size; 1 more UNKNOWN" in output
    assert "0 of 0 jumps exceed 1 in size; 1 more UNKNOWN" in output


@pytest.mark.parametrize("enclosure", ["00", {"-1e-21": "6", "1e-21": "7"}, ["0"], ["0", "0", "0"]])
def test_6_an_enclosure_is_a_list_of_two_strings(tmp_path, enclosure):
    case = Case(tmp_path, [card("A")])
    certificates = case.certificates
    of(certificates, check.G_JUMP)["witness"]["enclosure"] = enclosure
    assert f"REJECTED A: {check.G_JUMP}" in case.check(certificates).stdout


@pytest.mark.parametrize("line", ["3.0000000000000001", "3.0"])
def test_6_a_line_is_an_integer(tmp_path, line):
    case = Case(tmp_path, [card("A"), card("B")], "A=B 1 0 0")
    text = json.dumps(case.certificates)
    assert '"line": 3' in text
    case.path.write_text(text.replace('"line": 3', f'"line": {line}'))
    assert f"REJECTED reactions: {check.LN_KC}" in case.check().stdout


def test_6_the_jumps_are_a_list(tmp_path):
    case = Case(tmp_path, [card("A"), card("B")], "A=>B 1 0 0")
    certificates = case.certificates
    assert of(certificates, check.LN_KC)["witness"]["jumps"] == []
    of(certificates, check.LN_KC)["witness"]["jumps"] = {}
    assert f"REJECTED reactions: {check.LN_KC}" in case.check(certificates).stdout


@pytest.mark.parametrize("reason", [True, " ", 1, ["x"]])
def test_6_a_reason_is_a_text(tmp_path, reason):
    case = Case(tmp_path, [card("A")])
    certificates = case.certificates
    of(certificates, check.G_JUMP).update(verdict="UNKNOWN", reason=reason)
    assert f"REJECTED A: {check.G_JUMP}" in case.check(certificates).stdout


def test_7_the_logarithm_of_one_is_zero(tmp_path):
    """At Tmid = 1 K the jump of s has no logarithm: a1 = 2 above and 3 below, and the rest makes all three jumps vanish."""
    high = ("2.E0", "1.E0", "0.E0", "0.E0", "0.E0", "0.5E0", "0.E0")
    low = ("3.E0", "0.E0", "0.E0", "0.E0", "0.E0", "0.E0", "1.E0")
    case = Case(tmp_path, [card("A", ("0.5", "1.", "2."), high, low)])
    certificates = case.certificates
    cert = of(certificates, check.CONTINUITY)
    exact = [str(check.Fraction(x)) for x in high + low]
    cert.update(verdict="VERIFIED", witness={"free": "a7 high", "coefficients": [*exact[:6], None, *exact[7:]]})
    for key in ("reason", "wide_zeros"):
        cert.pop(key, None)
    result = case.check(certificates)
    assert result.returncode == 0, result.stdout


@pytest.mark.parametrize("keyword", ["FORD", "RORD"])
def test_7_an_order_without_a_species_is_an_input_error(tmp_path, keyword):
    case = Case(tmp_path, [card("A"), card("B")], f"A=B 1 0 0\n{keyword} //")
    assert case.search.returncode == 2 and "line 4" in case.search.stderr, case.search.stderr
