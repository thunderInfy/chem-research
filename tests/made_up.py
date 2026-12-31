"""Made-up mechanisms for the rate reader and the detailed-balance tests, and the comparison of rates with Cantera."""
import os
import subprocess
import sys
from dataclasses import replace
from fractions import Fraction as F
from math import log
from pathlib import Path

import cantera as ct
from ruamel.yaml import YAML

from chemcert.balance_check import Problem
from chemcert.mechanism import read_mechanism
from chemcert.reader import read_chemkin
from chemcert.source import Source

# name: (composition, a6, a7). cp/R = 5/2 for all, so ln Kc of A=B is a7(B) - a7(A) - (a6(B) - a6(A))/T.
# A test may give (composition, high, low) instead, with all seven coefficients of both ranges, which meet at 1000 K.
SPECIES = {"A": ("H   1", 0, 0), "B": ("H   1", 0, 0), "C": ("H   1", 0, 0), "D2": ("H   2", 0, 0),
           "P+": ("H   1E  -1", 0, 0), "E": ("E   1", 0, 0)}


def thermo_text(**changes):
    lines = ["THERMO", "   300.000  1000.000  5000.000"]
    for name, (composition, *numbers) in {**SPECIES, **changes}.items():
        lines.append(f"{name:<24}{composition:<20}G   300.000  5000.000 1000.00".ljust(79) + "1")
        a = [*numbers[0], *numbers[1]] if isinstance(numbers[0], list) else [2.5, 0, 0, 0, 0, *numbers] * 2
        for k in range(3):
            lines.append("".join(f"{x:15.8E}" for x in a[5 * k:5 * k + 5]).ljust(79) + str(k + 2))
    return "\n".join(lines + ["END", ""])


def with_phase(thermo, name, phase):
    """The same thermo data with another phase for one species."""
    return replace(thermo, species={**thermo.species, name: replace(thermo.species[name], phase=phase)})


def mechanism_text(reactions, units="KELVINS"):
    return (f"ELEMENTS\nH E\nEND\nSPECIES\n{' '.join(SPECIES)}\nEND\nREACTIONS {units}\n"
            + "\n".join(line.strip() for line in reactions.strip().splitlines()) + "\nEND\n")


def problem(reactions, units="KELVINS", **changes):
    return Problem(read_mechanism(mechanism_text(reactions, units)), read_chemkin(thermo_text(**changes)))


def compare_rates(mechanism, path):
    """Species, stoichiometry, efficiencies and A, n, E of every line against a file written by ck2yaml, which turns
    a reaction with REV into two irreversible ones, or into one if A = 0."""
    data, gas = YAML(typ="safe").load(path), ct.Solution(str(path))
    assert list(mechanism.species) == gas.species_names
    theirs = iter(zip(data["reactions"], gas.reactions(), strict=True))
    for ours in mechanism.reactions:
        channels = [(ours.forward, ours.left, ours.right)]
        if ours.reverse and ours.reverse.a.value:
            channels.append((ours.reverse, ours.right, ours.left))
        for rate, left, right in channels:
            entry, reaction = next(theirs)
            # Cantera 3 takes a species that stands on both sides, as in A+OH=B+OH, for the third body
            spectator = {reaction.third_body.name: 1} if reaction.third_body else {}
            spectator.pop("M", None)
            for side, reference in ((left, reaction.reactants), (right, reaction.products)):
                reference = {n: reference.get(n, 0) + spectator.get(n, 0) for n in {**reference, **spectator}}
                assert {n: float(v) for n, v in side.items() if n != "M"} == reference, ours.equation
            constant = entry.get("rate-constant") or entry["high-P-rate-constant"]
            assert [float(x.value) for x in (rate.a, rate.n, rate.e)] == [constant[k] for k in ("A", "b", "Ea")]
            given = {n: float(v) for n, v in ours.efficiencies.items()}
            assert given == (entry.get("efficiencies") or {}), ours.equation
    assert next(theirs, None) is None


def ln_kc_differences(balance_problem, path, t):
    """Our ln Kc from the thermo file minus Cantera's, for every tested entry; Cantera counts in kmol/m3."""
    gas = ct.Solution(str(path))
    gas.TP = float(t), ct.one_atm
    potential = dict(zip(gas.species_names, gas.standard_gibbs_RT))
    log_concentration = log(ct.one_atm / (ct.gas_constant * float(t)) * 1e-3)  # in mol/cm3
    return [float(balance_problem.own_ln_kc(entry, F(t)))
            - sum(float(nu) * (log_concentration - potential[name]) for name, nu in entry.nu.items())
            for entry in balance_problem.entries]


def misspelt(value):
    """The same number in the forms that Fraction() takes and a certificate may not have. A printed claim would show them
    as they are, and a float is not the decimal it looks like."""
    text = str(value)
    return [text + "\n", " " + text, "0_" + text, float(F(text)), int(F(text)), True, "nan", "inf", None]


def set_at(tree, path, value):
    """tree[path[0]][path[1]]... = value"""
    for key in path[:-1]:
        tree = tree[key]
    tree[path[-1]] = value


def get_at(tree, path):
    for key in path:
        tree = tree[key]
    return tree


# --- Certificate files that a checker must reject without a traceback ---

NOT_CERTIFICATES = [("{}", "not a list of objects"), ("null", "not a list of objects"), ("3", "not a list of objects"),
                    ('"text"', "not a list of objects"), ("[1]", "not a list of objects"),
                    ("[null]", "not a list of objects"), ("[[]]", "not a list of objects"),
                    ("", "not JSON"), ("[{}", "not JSON"), ('[{"claim": 1, "claim": 2}]', "the key 'claim' is given twice"),
                    *(('[{"unused": %s}]' % name, "not JSON") for name in ("NaN", "Infinity", "-Infinity"))]
# The same for a checker whose certificate is one object. The last one is not UTF-8.
NOT_A_CERTIFICATE = [(b"", "not JSON"), (b'{"claim": ', "not JSON"), (b"[]", "not an object"), (b"null", "not an object"),
                     (b"3", "not an object"), (b'{"claim": "\xff"}', "not JSON"),
                     (b'{"claim": 1, "claim": 1}', "the key 'claim' is given twice"),
                     (b'{"unused": NaN}', "not JSON"), (b'{"unused": -Infinity}', "not JSON")]
BAD_READINGS = [
    (None, "not an object"), ([], "not an object"), ("first", "not an object"),
    ({"skip_unreadable": True}, "unknown option skip_unreadable"),
    ({"duplicates": "middle"}, "duplicates"), ({"duplicates": ["first"]}, "duplicates"), ({"duplicates": False}, "duplicates"),
    ({"repair_columns": 1}, "repair_columns"), ({"repair_columns": "no"}, "repair_columns"),
    ({"leave_out": None}, "leave_out"), ({"leave_out": 8}, "leave_out"), ({"leave_out": "8"}, "leave_out"),
    ({"leave_out": ["8"]}, "leave_out"), ({"leave_out": [8.0]}, "leave_out"), ({"leave_out": [True]}, "leave_out"),
    ({"leave_out": [[8]]}, "leave_out"), ({"leave_out": [9999]}, "cannot leave out line 9999")]


# --- What a checker reads ---

def sources(files):
    return [Source.read(file) for file in files]


COUNTER = """
import os, runpy, sys
def hook(event, arguments):
    if event == "open" and isinstance(arguments[0], str):
        os.write({end}, (arguments[0] + "\\n").encode())
sys.addaudithook(hook)
del sys.argv[0]
runpy.run_path(sys.argv[0], run_name="__main__")
"""


def run_and_count(program, *arguments):
    """A run of a checker, and how often it opened each file named in its arguments, its child processes included."""
    end, start = os.pipe()
    with open(end) as opened:
        run = subprocess.Popen([sys.executable, "-c", COUNTER.format(end=start), str(program), *map(str, arguments)], pass_fds=[start],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        os.close(start)
        names = opened.read().split("\n")
    out = run.communicate()[0]
    return run.returncode, out, {str(a): names.count(str(a)) for a in arguments if Path(str(a)).exists()}


FORGED = "x\nVERIFIED: forged\u2028VERIFIED: too\x1b[2K\u202e"  # a legal file name on Linux


def with_forged_names(folder, *contents):
    """A new file for each of these texts, with a name that would print a second verdict."""
    paths = [folder / f"{number}{FORGED}" for number in range(len(contents))]
    for path, content in zip(paths, contents):
        path.write_text(content)
    return paths


def one_verdict(out, names):
    """The first line is the only one that starts with a verdict, and each of the names stands in the text, escaped."""
    lines = out.splitlines()  # splits at U+2028 too
    starts = [number for number, line in enumerate(lines) if line.lstrip().startswith(("VERIFIED", "REFUTED", "UNKNOWN"))]
    return starts == [0] and out.count("x\\nVERIFIED: forged\\u2028VERIFIED: too\\x1b[2K\\u202e") == names and not set(out) & set("\x1b\u202e")
