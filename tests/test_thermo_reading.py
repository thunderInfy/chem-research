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


@pytest.mark.parametrize("keyword", ["FORD", "RORD"])
def test_7_an_order_without_a_species_is_an_input_error(tmp_path, keyword):
    case = Case(tmp_path, [card("A"), card("B")], f"A=B 1 0 0\n{keyword} //")
    assert case.search.returncode == 2 and "line 4" in case.search.stderr, case.search.stderr
