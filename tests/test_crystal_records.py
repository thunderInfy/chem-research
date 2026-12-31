"""Each record in src/chemcert/crystals belongs to its certificate, to the printed output, and to the crystal and potential of the checker code."""
import copy
import hashlib
import json
import re
import subprocess
import types
from fractions import Fraction as Fr
from functools import cache
from pathlib import Path

import numpy as np
import pytest

import chemcert
from chemcert import ewald

ROOT = Path(__file__).resolve().parents[1]
FOLDER = Path(chemcert.__file__).parent / "crystals"
RECORDS = {name: json.loads((FOLDER / f"helium-{name}.json").read_text()) for name in ("fcc", "hcp")}
PUBLIC = {"fcc": "e6a83421cee35416c066ef943e3294d35556a7f9", "hcp": "632903247e86033e2de773651d7db50d6b40f269"}
RAN = {**PUBLIC, "fcc": "1521b0d1872212a3293c3de3d57432a3f02c69ac"}  # the note has the first seven digits
RUN = "experiments/rhfnband/runs/hcp-21-21-13-one-run/"
CERTIFICATE = "experiments/rhfnband/runs/hcp-21-21-13/hcp.json"  # the run used the certificate of the older run


@cache
def text(path):
    return (ROOT / path).read_text()


@cache
def digest(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


@cache
def loader():
    path = ROOT / "experiments/rhfnband/load.py"
    module = types.ModuleType("rhfnband_load_for_records")
    module.__file__ = str(path)
    exec(compile(path.read_bytes(), str(path), "exec"), module.__dict__)
    return module.Loader()


@cache
def expected_model(kind):
    """From the code and the certificate only."""
    psp = loader().get("rhfpsp/kpoint.py")
    if kind == "fcc":
        model = json.loads(text("experiments/rhfpsp/certificates/helium-40.json"))["model"]
        assert model == {"kind": "rhf-3d", "lattice": "fcc", "k": "full zone", "a_bohr": psp.A_HE, "pairs_per_cell": 1, "pseudopotential": psp.HELIUM}
        geometry = {"type": "fcc", "a_squared_bohr2": Fr(psp.A_HE)**2}
    else:
        ratio = 1 / loader().get("crystal").hcp().A[2][2]
        assert json.loads(text(CERTIFICATE))["model"] == "hcp-helium"
        geometry = {"type": "hcp", "a_squared_bohr2": loader().get("rhfhcp/kpoint.py").A2, "c2_over_a2": ratio}
    return {
        "theory": {"method": "reduced Hartree-Fock", "exchange_correlation": "none", "nuclei": "clamped", "temperature_kelvin": 0, "basis": "complete"},
        "geometry": geometry,
        "potential": {"form": "GTH local", "z": Fr(psp.HELIUM["Z"]), "r_loc_bohr": Fr(psp.HELIUM["r"]), "c1_hartree": Fr(psp.HELIUM["C1"]),
                      "c2_hartree": Fr(psp.HELIUM["C2"]), "nonlocal": "none"},
        "zone": "full"}


def exact(model):
    """With every number as a fraction."""
    if isinstance(model, dict):
        return {name: exact(x) for name, x in model.items()}
    return Fr(model) if re.fullmatch(r"[-0-9./]+", model) else model


def printed(kind):
    """The two ends, the decimals, the hash and size of the log, and the commit, as the outputs and notes in the repository give them."""
    if kind == "fcc":
        certificate, note = json.loads(text("experiments/rhfpsp/certificates/helium-40.json")), text("notes/rhf-local-psp.md")
        low, high = certificate["E_low"], certificate["E_high"]
        assert f"VERIFIED E_inf >= {low} Ry per cell\n" in note and f"VERIFIED E_inf <= {high} Ry per cell\n" in note
        size = re.search(r"because of its size, ([\d,]+) bytes. Its sha256 is\s+([0-9a-f]{64})", note)
        commit = re.search(r"The second used the present files.*?frozen export of commit ([0-9a-f]+)\.", note)[1]
        return Fr(low), Fr(high), f"[{low}, {high}]", int(size[1].replace(",", "")), size[2], commit
    output, readme, provenance = (text(RUN + name) for name in ("output.txt", "README.md", "provenance.txt"))
    (low, high), = re.findall(r"exactly: \[(-?\d+/\d+), (-?\d+/\d+)\]", output)
    (below, above), = re.findall(r"PROVEN, given the assumptions above: (\S+) <= E <= (\S+) Ry per cell", output)
    size = re.search(r"It has ([\d ]+) bytes and the sha256\s+`([0-9a-f]{64})`", readme)
    assert digest(CERTIFICATE) in provenance and digest("experiments/rhfhcp/rho.json") in provenance
    commit = re.search(r"The sources at commit (\w+) of the main branch give this key", readme)[1]
    return Fr(low), Fr(high), f"[{below}, {above}]", int(size[1].replace(" ", "")), size[2], commit


def tie(kind, record):
    """An error unless the record says what the repository says."""
    assert record["name"] == f"helium-{kind}"
    assert exact(record["model"]) == expected_model(kind)
    low, high, decimals, size, log, commit = printed(kind)
    interval = record["interval"]
    assert (Fr(interval["lower"]), Fr(interval["upper"]), interval["printed"]) == (low, high, decimals)
    assert (interval["unit"], interval["per"], interval["omits"]) == ("Ry", "primitive cell", ["ewald", "psp_g0"])
    assert record["certificate"]["sha256"] == digest(record["certificate"]["path"])
    assert record["certificate"]["path"] == {"fcc": "experiments/rhfpsp/certificates/helium-40.json", "hcp": CERTIFICATE}[kind]
    assert (record["log"]["bytes"], record["log"]["sha256"]) == (size, log) and "not in the repository" in record["log"]["available"]
    assert (record["commit"]["run"], record["commit"]["public"]) == (RAN[kind], PUBLIC[kind]) and RAN[kind].startswith(commit)
    commands = record["recompute"]["commands"]
    assert f"git checkout {PUBLIC[kind]}" in commands
    if kind == "hcp":
        assert commands[-1] in text(RUN + "README.md") and CERTIFICATE in commands[-1]
        assert interval["source"].endswith(f" {RUN}output.txt")
    else:
        assert commands[-1].replace("new.log", "LOG") in text("notes/rhf-local-psp.md")


@pytest.mark.parametrize("kind", RECORDS)
def test_record(kind):
    tie(kind, RECORDS[kind])


@pytest.mark.parametrize("kind", RECORDS)
def test_interval_is_closed_and_has_its_decimals(kind):
    low, high = (Fr(RECORDS[kind]["interval"][end]) for end in ("lower", "upper"))
    below, above = map(Fr, RECORDS[kind]["interval"]["printed"].strip("[]").split(", "))
    assert below <= low < high <= above and low - below < Fr("1e-8") and above - high < Fr("1e-8")


@pytest.mark.parametrize("kind", RECORDS)
def test_public_commit_has_the_files(kind):
    """A reader checks out the public commit: its checker files and certificate must be those of today (fcc) or its density and certificate (hcp)."""
    paths = {"fcc": ["experiments/rhfpsp/check.py", "experiments/rhfpsp/kpoint.py", RECORDS["fcc"]["certificate"]["path"]],
             "hcp": ["experiments/rhfhcp/rho.json", CERTIFICATE]}[kind]
    for path in paths:
        shown = subprocess.run(["git", "show", f"{PUBLIC[kind]}:{path}"], cwd=ROOT, capture_output=True)
        if shown.returncode:
            pytest.skip("the history is not here (a shallow clone)")
        assert hashlib.sha256(shown.stdout).hexdigest() == digest(path)


def leaves(x, path=()):
    if isinstance(x, dict | list):
        for key, value in x.items() if isinstance(x, dict) else enumerate(x):
            yield from leaves(value, (*path, key))
    else:
        yield path, x


@pytest.mark.parametrize("kind", RECORDS)
def test_one_changed_digit(kind):
    """Every digit of the model, the ends and decimals of the interval, the hashes, the size of the log and the commit, one after the other."""
    tried = 0
    for path, value in leaves(RECORDS[kind]):
        if path[0] not in ("model", "interval", "certificate", "log", "commit") or path[-1] in ("source", "available", "note"):
            continue
        for i, digit in enumerate(str(value)):
            if not digit.isdigit():
                continue
            changed = str(value)[:i] + str((int(digit) + 1) % 10) + str(value)[i + 1:]
            forged = copy.deepcopy(RECORDS[kind])
            place = forged
            for key in path[:-1]:
                place = place[key]
            place[path[-1]] = type(value)(changed)
            with pytest.raises((AssertionError, OSError, ZeroDivisionError)):
                tie(kind, forged)
            tried += 1
    assert tried > 150


@pytest.mark.parametrize("kind", RECORDS)
def test_lattice_and_atoms_are_those_of_the_checker(kind):
    """The metric of ewald.py is the inverse of the A that the checker of hcp uses, and the atoms give its structure factor."""
    geometry = RECORDS[kind]["model"]["geometry"]
    ours = ewald.fcc(geometry["a_squared_bohr2"]) if kind == "fcc" else ewald.hcp(geometry["a_squared_bohr2"], geometry["c2_over_a2"])
    dual = [[Fr(geometry["a_squared_bohr2"]) * x for x in row] for row in ewald.inverse(ours.metric)]
    assert dual == [[Fr(x) for x in row] for row in getattr(loader().get("crystal"), kind)().A]
    if kind == "fcc":
        assert ours.positions == ((0, 0, 0),)
        return
    for G in ((h, k, l) for h in range(-2, 3) for k in range(-2, 3) for l in range(-3, 4)):
        x, y = loader().get("rhfhcp/kpoint.py").structure(np.array([G]))[0].tolist()
        assert abs(float(ewald.structure(ours, G)) - (x + y * 3**0.5)**2) < 1e-12
