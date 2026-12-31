"""experiments/fcchcp/decide.py: the numbers it forms, and every mix-up of the records that it must refuse."""
import hashlib
import importlib.util
import json
import re
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

import pytest
from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parents[1]
PROGRAM = ROOT / "experiments/fcchcp/decide.py"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


with PlainImports():  # it imports ion_balls.py of its folder
    decide = load("fcchcp_decide", PROGRAM)
FILES = {place: files for place, (_, _, files) in decide.PLACES.items()}
CAUTION = "Each of these may be far larger than the difference; we have no estimate for each here."


@pytest.fixture(scope="module")
def ions():
    return decide.ion_balls.enclose()


@pytest.fixture(scope="module")
def records():
    return {place: decide.read(place, files) for place, files in FILES.items()}


def altered(tmp_path, place, number, old, new):
    """The files of a record, one of them with the only `old` replaced."""
    files = list(FILES[place])
    text = files[number].read_text()
    assert text.count(old) == 1, (old, text.count(old))
    files[number] = tmp_path / files[number].name
    files[number].write_text(text.replace(old, new))
    return files


# --- the numbers --------------------------------------------------------------------------------------------------------------

def test_the_numbers_from_the_printed_decimals(records, ions):
    """By hand from what the outputs print, in micro-Ry: the hcp upper end is a decimal per cell, rounded up, so D is a little larger."""
    least, most = (10**6 * x for x in decide.differences(records, ions))
    by_hand = (Fr("-1.4058228752") - Fr("-2.81185459") / 2) * 10**6 - Fr("98.191014941187")
    assert 0 <= least - by_hand < Fr("0.005") + Fr("1e-9")
    other = (Fr("-1.40580999") - Fr("-2.81189987") / 2) * 10**6 - Fr("98.191014941186")
    assert 0 <= other - most < Fr("0.015")
    assert decide.decimal(least, 6, False) == "6.230373" and decide.decimal(most, 6, True) == "41.750602"


def test_each_end_is_taken_on_its_safe_side(records):
    """With wide ion-ion intervals D takes the low end of fcc and the high end of hcp, M the others."""
    wide = {"fcc": (Fr(-3), Fr(-2)), "hcp": (Fr(-5), Fr(-1))}
    least, most = decide.differences(records, wide)
    ends = {place: next(x for side, x in r.ends.items() if side in place) / r.atoms for place, r in records.items()}
    assert least == ends["fcc-lower"] - 3 - ends["hcp-upper"] + 1
    assert most == ends["fcc-upper"] - 2 - ends["hcp-lower"] + 5


def test_the_verdict_and_what_stands_next_to_it(records, ions, capsys):
    assert decide.report(records, ions) == 0
    text = capsys.readouterr().out
    assert "\nVERIFIED  hcp is lower than fcc in this model by at least 6.230373 micro-Ry per atom\n" in text
    assert "lower by at most 41.750602 micro-Ry" in text and "does not say which structure helium has" in text
    assert CAUTION in text
    for words in ("trusted, not checked here", "no exchange", "fcc-lower-strip", "explicit-trial-state", "nband-zone", "ion-ion.md"):
        assert words in text


def test_unknown_with_the_weaker_upper_end(records, ions, capsys):
    """The record of rhfnband has an upper end of hcp too, a true one, but it does not decide."""
    weaker = {**records, "hcp-upper": decide.read("hcp-upper", FILES["hcp-lower"])}
    assert decide.report(weaker, ions) == 1
    text = capsys.readouterr().out
    assert "\nUNKNOWN  " in text and "VERIFIED" not in text
    assert "\n  other side: E_fcc - E_hcp <= 41.750602 micro-Ry per atom; by these bounds either sign is possible\n" in text
    assert "hcp is lower" not in text


def test_the_other_side_names_no_sign_that_the_bounds_exclude(records, ions, capsys):
    """hcp moved up until the upper end M is negative: E_fcc - E_hcp <= M still holds, and then only one sign is possible."""
    _, most = decide.differences(records, ions)
    moved = {**ions, "hcp": tuple(x + most + Fr(1, 10**6) for x in ions["hcp"])}
    assert decide.report(records, moved) == 1
    text = capsys.readouterr().out
    assert "\n  other side: E_fcc - E_hcp <= -1.000000 micro-Ry per atom\n" in text
    assert "either sign" not in text and "hcp is lower" not in text


def test_no_verdict_at_equality_and_none_from_a_contradiction(records, ions, capsys):
    least, most = decide.differences(records, ions)
    moved = {**ions, "hcp": tuple(x + least for x in ions["hcp"])}
    assert decide.differences(records, moved)[0] == 0 and decide.report(records, moved) == 1
    assert "hcp is lower" not in capsys.readouterr().out
    crossed = {**ions, "fcc": (ions["fcc"][0] + 1, ions["fcc"][1])}
    with pytest.raises(ArithmeticError):
        decide.report(records, crossed)


@pytest.mark.parametrize("path", ["README.md", "notes/ion-ion.md", "notes/fcc-hcp-helium.md", "notes/claims.md"])
def test_the_caution_is_the_same_sentence_everywhere(path):
    """The effects left out are a caution without an estimate."""
    text = (ROOT / path).read_text()
    assert CAUTION in text and not re.search(r"can be far larger than", text)


# --- what it refuses ----------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("place, given, reason", [
    ("hcp-upper", "fcc-upper", "needs hcp, this is fcc"),
    ("fcc-upper", "hcp-upper", "needs fcc, this is hcp"),
    ("fcc-lower", "hcp-lower", "needs fcc, this is hcp"),
    ("hcp-lower", "fcc-lower", "needs hcp, this is fcc"),
    ("fcc-lower", "fcc-upper", "needs a bound from below"),
    ("fcc-upper", "fcc-lower", "needs a bound from above"),
    ("hcp-lower", "hcp-upper", "needs a bound from below"),
])
def test_records_in_the_wrong_place(place, given, reason):
    with pytest.raises(decide.InputError, match=reason):
        decide.read(place, FILES[given])


FCC, HCP, LOW = "fcc-lower", "hcp-upper", "hcp-lower"
MODEL = '"kind": "rhf-3d", "lattice": "fcc", "pairs_per_cell": 1, "pseudopotential": {"C1": "-9.11202340", "C2": "1.69836797"'


@pytest.mark.parametrize("place, number, old, new, reason", [
    # per cell and per atom
    (HCP, 0, "E <= -2.81185459 Ry per cell", "E <= -2.81185459 Ry per atom", "a bound per cell"),
    (HCP, 0, "the energy per primitive cell, in Ry", "the energy per atom, in Ry", "the unit and the potential"),
    (HCP, 0, "the energy per primitive cell, in Ry", "the energy per primitive cell, in Ha", "the unit and the potential"),
    (HCP, 0, "per primitive cell 2 atoms, 4 electrons, 2 doubly", "per primitive cell 1 atom, 2 electrons, 1 doubly", "1 atoms per cell"),
    (HCP, 0, "2 atoms, 4 electrons", "2 atoms, 2 electrons", "2 electrons and one band"),
    (FCC, 0, "-1.4058228752 Ry per cell", "-1.4058228752 Ry per atom", "a bound per cell"),
    # the kind of bound
    (HCP, 0, "E <= -2.81185459", "E >= -2.81185459", "a bound per cell"),
    (FCC, 0, "E_inf >= -1.4058228752", "E_inf <= -1.4058228752", "a bound per cell"),
    (HCP, 0, "PROVEN, given", "NOT PROVEN, given", "0 lines with PROVEN"),
    (HCP, 0, "\nPROVEN, given", "\nPROVEN, given the assumptions above: E <= -2.9 Ry per cell\nPROVEN, given", "2 lines with PROVEN"),
    # density, shape, potential, model
    (HCP, 0, "a^2 = 27.38 bohr^2", "a^2 = 27.37 bohr^2", "another lattice constant"),
    (HCP, 0, "(c/a)^2 = 8/3", "(c/a)^2 = 9/3", "another lattice constant"),
    ("fcc-upper", 0, "a = 7.4 bohr", "a = 7.5 bohr", "another lattice constant"),
    (HCP, 0, "r_loc = 0.2 bohr", "r_loc = 0.3 bohr", "another pseudopotential"),
    (HCP, 0, "C1 = -9.11202340", "C1 = -9.11202341", "another pseudopotential"),
    (FCC, 0, '"a_bohr": "7.4"', '"a_bohr": "7.5"', "models in the output and the certificate differ"),
    (FCC, 1, '"grid": 26', '"grid": 27', "another grid"),
    (LOW, 2, '"27.38"', '"27.37"', "the crystals in the output and in the file of the crystal differ"),
    (LOW, 2, '"1.69836797"', '"1.69836798"', "the crystals in the output and in the file of the crystal differ"),
    (LOW, 0, "a^2 = 27.38 bohr^2", "a^2 = 27.37 bohr^2", "the crystals in the output and in the file of the crystal differ"),
    (LOW, 0, "(c/a)^2 = 8/3", "(c/a)^2 = 9/3", "the crystals in the output and in the file of the crystal differ"),
    (LOW, 0, "C1 = -9.11202340", "C1 = -9.11202341", "the crystals in the output and in the file of the crystal differ"),
    (LOW, 0, "2 atoms, 4 electrons", "2 atoms, 2 electrons", "the content of the cell"),
    (LOW, 0, "of 2 atoms, in Ry", "of 2 atoms, in Ha", "the unit"),
    (LOW, 0, "the ion-ion (Ewald) energy, and", "nothing but", "what is left out"),
    (LOW, 0, "no exchange, no correlation", "LDA", "the model"),
    ("hcp-lower", 2, '"exchange_correlation": "none"', '"exchange_correlation": "LDA"', "another model"),
    ("hcp-lower", 2, '"psp_g0"', '"other"', "another unit, cell or energy"),
    (HCP, 0, "no exchange, no correlation", "LDA", "the model"),
    (HCP, 0, "in the limit of the full zone", "on this grid", "the model"),
    (FCC, 0, "so no exchange or correlation", "with exchange", "the assumptions"),
    # orbits
    (HCP, 0, "336 of 336 orbits", "335 of 336 orbits", "not all orbits"),
    (HCP, 0, "orbit 1 n (0, 0, 1) size 2: 63186 waves", "orbit 1 n (0, 0, 1) size 1: 63186 waves", "are not those of the certificate"),
    (HCP, 0, "\norbit 1 n (0, 0, 1)", "\nno orbit 1 n (0, 0, 1)", "are not those of the certificate"),
    (FCC, 0, "511 orbits, eta", "510 orbits, eta", "510 orbits in the output, 511 in the certificate"),
    (FCC, 0, "again: 0; computed in this run: 513", "again: 8; computed in this run: 505", "8 results are from an existing log"),
    (FCC, 0, "computed in this run: 513", "computed in this run: 511", "511 results computed, need one for each orbit"),
    (LOW, 0, "2 pairs, 336 k-points", "2 pairs, 335 k-points", "335 orbits in the output"),
    (LOW, 0, "2 pairs, 336 k-points", "1 pairs, 336 k-points", "not all pairs"),
    (LOW, 0, "0 pairs, 0 k-points", "0 pairs, 1 k-points", "1 results are from an existing log"),
    # an edited number
    (HCP, 0, "E <= -2.81185459", "E <= -2.81185559", "the exact bound and its decimal differ"),
    (HCP, 0, "exactly: -8498309", "exactly: -8498319", "the exact bound and its decimal differ"),
    (FCC, 0, ">= -1.4058228752", ">= -1.4058218752", "not the sum of its printed terms"),
    (FCC, 0, ">= -1.4058228752", ">= -1.4058228751", "SHA-256"),
    (HCP, 0, "CPU time of all orbits 4929 s", "CPU time of all orbits 4928 s", "SHA-256"),
    (HCP, 1, '"trial"', '"trial" ', "SHA-256"),
    ("hcp-lower", 0, "-2.81189987 <= E", "-2.81189887 <= E", "the exact ends and their decimals differ"),
    ("hcp-lower", 2, '"-106230573391085456874439/', '"-106230573391085456874438/', "the ends in the file of the crystal differ"),
])
def test_altered_records(tmp_path, place, number, old, new, reason):
    with pytest.raises(decide.InputError, match=re.escape(reason)):
        decide.read(place, altered(tmp_path, place, number, old, new))


def test_another_model_in_both_files_of_fcc(tmp_path):
    """The output and the certificate agree with each other, but not with the other crystal."""
    for old, new, reason in (('"7.4"', '"7.5"', "another lattice constant"), ('"1.69836797"', '"1.7"', "another pseudopotential"),
                             ('"pairs_per_cell": 1', '"pairs_per_cell": 2', "2 atoms per cell"), ('"lattice": "fcc"', '"lattice": "hcp"', "this is hcp")):
        files = [altered(tmp_path, FCC, i, old, new)[i] for i in (0, 1)]
        with pytest.raises(decide.InputError, match=reason):
            decide.read(FCC, files)


def test_a_consistent_forgery_of_the_bound_is_stopped_by_the_hash(tmp_path):
    """The exact bound and its decimal are lowered together: nothing in the text shows it."""
    upper = Fr("-2.812")
    text = FILES[HCP][0].read_text().replace("E <= -2.81185459", "E <= -2.81200000")
    text = re.sub(r"exactly: \S+", f"exactly: {upper}", text)
    (tmp_path / "output.txt").write_text(text)
    with pytest.raises(decide.InputError, match="SHA-256"):
        decide.read(HCP, (tmp_path / "output.txt", FILES[HCP][1]))


def test_missing_orbits_in_both_files(tmp_path):
    """The last orbit is taken out of the certificate and the output, and the counts are changed."""
    cert = json.loads(FILES[HCP][1].read_text())
    cert["orbits"].pop()
    text = FILES[HCP][0].read_text().replace("336 of 336 orbits", "335 of 335 orbits")
    text = re.sub(r"\norbit 335 .*", "", text)
    (tmp_path / "output.txt").write_text(text)
    (tmp_path / "certificate.json").write_text(json.dumps(cert))
    with pytest.raises(decide.InputError, match="points, the grid has 5733"):
        decide.read(HCP, (tmp_path / "output.txt", tmp_path / "certificate.json"))


@pytest.mark.parametrize("place, files, reason", [
    (HCP, (FILES[HCP][0], FILES["fcc-upper"][1]), "the names of the crystal differ"),
    (HCP, (FILES[HCP][0], FILES[FCC][1]), "not a readable record|need one"),
    (HCP, (FILES[HCP][0],), "not a record"),
    (HCP, (*FILES[HCP], FILES["hcp-lower"][2]), "not a record"),
    ("hcp-lower", FILES["hcp-lower"][:2], "not a record"),
    (HCP, (FILES[HCP][0], FILES[HCP][0]), "not a readable record"),
])
def test_files_that_do_not_belong_together(place, files, reason):
    with pytest.raises(decide.InputError, match=reason):
        decide.read(place, files)


def test_no_record_has_results_from_a_log():
    for output, *_ in FILES.values():
        line, = re.findall(r"^.*from an existing log, not computed again: .*$", output.read_text(), re.M)
        assert re.search(r"not computed again: (0|0 pairs, 0 k-points)(;|$)", line)


def test_the_older_record_of_rhfnband_is_refused():
    """Its last call took 4 of 338 results from the log of two earlier calls. The interval is the same."""
    output, *rest = FILES[LOW]
    older = ROOT / "experiments/rhfnband/runs/hcp-21-21-13/output.txt"
    exact = re.compile(r"^  exactly: .*$", re.M)
    assert exact.findall(older.read_text()) == exact.findall(output.read_text())
    with pytest.raises(decide.InputError, match="4 results are from an existing log"):
        decide.read(LOW, (older, *rest))


def test_the_ion_ion_energy_is_that_of_the_same_crystals(monkeypatch):
    """The geometry and the charge that the records must have are the constants of ion_balls.py, not a second copy."""
    assert decide.SHAPE == {"fcc": (decide.ion_balls.FCC_A2, None), "hcp": (decide.ion_balls.HCP_A2, decide.ion_balls.HCP_C2)}
    assert decide.POTENTIAL[0] == decide.ion_balls.Z
    monkeypatch.setitem(decide.SHAPE, "hcp", (Fr("27.39"), Fr(8, 3)))
    with pytest.raises(decide.InputError, match="another lattice constant"):
        decide.read(HCP, FILES[HCP])


# --- the records --------------------------------------------------------------------------------------------------------------

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def test_the_known_hashes_are_those_of_the_four_records_and_of_their_provenance():
    assert decide.KNOWN == {tuple(map(sha, files)) for files in FILES.values()}
    for output, certificate, *_ in FILES.values():
        assert sha(certificate) in (output.parent / "provenance.txt").read_text()


# A record belongs to the sources that made it, not to those of today. The runs were made on work branches, whose commits (in provenance.txt)
# are not on main. These are commits on main with the same bytes. If the bytes were others, the key would not be that of the record.
EXPLICIT_AT, FCCLOWER_AT = "14707595ae2830a1adc5b9d3755ad0dac58a4cdf", "1bab0aabf20c1adfcc2e64b78736a7ea530debda"
RHFNBAND_AT = "632903247e86033e2de773651d7db50d6b40f269"
EXPLICIT_SOURCES = ("rhfnband/load.py", "rhfnband/crystal.py", "rhfnband/zone.py", "rhfhcp/kpoint.py", "rhfblock/kpoint.py", "rhfpsp/kpoint.py",
                    "rhfpsp/estimate.py", "rhfscreen/estimate.py", "rhflih/estimate.py", "explicit/bound.py", "explicit/check.py")
RHFNBAND_SOURCES = ("rhfnband/load.py", "rhfnband/crystal.py", "rhfnband/zone.py", "rhfnband/strip.py", "rhfnband/check.py", "rhfhcp/kpoint.py",
                    "rhfblock/kpoint.py", "rhfpsp/kpoint.py", "rhfpsp/estimate.py", "rhfscreen/estimate.py", "rhflih/estimate.py")
FCCLOWER_SOURCES = ("fcclower/check.py", "rhfpsp/check.py", "rhfpsp/kpoint.py", "rhfpsp/estimate.py", "rhf3k/check.py", "rhf3/check.py", "band1/check.py")
RHO = {HCP: "rhfhcp/rho.json", LOW: "rhfhcp/rho.json", "fcc-upper": "rhfpsp/certificates/helium-40.json"}


def committed(commit, names):
    """{name: bytes} of files in experiments/ at that commit. Without the history this fails, it does not skip: CI fetches all of it."""
    found = {}
    for name in names:
        shown = subprocess.run(["git", "show", f"{commit}:experiments/{name}"], cwd=ROOT, capture_output=True)
        assert shown.returncode == 0, f"{name} at {commit[:7]}: this test needs the git history (git fetch --unshallow). {shown.stderr.decode()}"
        found[name] = shown.stdout
    return found


def digest(data):
    return hashlib.sha256(data).hexdigest()


def hashed(data):
    return digest(json.dumps(data, sort_keys=True).encode())


def loader_key(place, sources, rho):
    """The formula of Loader.key in rhfnband/load.py, written out. The versions of the libraries are those that the output names."""
    versions = dict(x.split(" ") for x in re.search(r"part of the key: (.*?)\.?\n", FILES[place][0].read_text())[1].split(", "))
    return hashed([{name: digest(x) for name, x in sources.items()}, versions, {"certificate": sha(FILES[place][1]), "rho": digest(rho)}])


def fcclower_key(sources):
    """The formula of key() in fcclower/check.py, written out."""
    cert = json.loads(FILES[FCC][1].read_text())
    proof = {name: x for name, x in cert["proof"].items() if name != "orbits"}
    return hashed({"model": cert["model"], "proof": proof, "sources": [digest(x) for x in sources.values()]})


def printed_key(text):
    key, = re.findall(r"^key ([0-9a-f]{64})$", text, re.M)
    return key


def one_bit_changed(sources):
    """For each file, all the sources with one bit of that file flipped."""
    for name, data in sources.items():
        middle = len(data) // 2
        yield {**sources, name: data[:middle] + bytes([data[middle] ^ 1]) + data[middle + 1:]}


@pytest.mark.parametrize("place, commit, names", [
    (HCP, EXPLICIT_AT, EXPLICIT_SOURCES), ("fcc-upper", EXPLICIT_AT, EXPLICIT_SOURCES), (LOW, RHFNBAND_AT, RHFNBAND_SOURCES)])
def test_the_key_of_a_record_is_that_of_the_sources_of_its_commit(place, commit, names):
    """A key is a hash of the sources of the checker, the certificate, rho and the versions of the libraries. This does not prove that a run
    took place: anybody can compute a key. It finds a record of another version of the checker."""
    sources, key = committed(commit, names), printed_key(FILES[place][0].read_text())
    rho, = committed(commit, [RHO[place]]).values()
    assert loader_key(place, sources, rho) == key
    assert digest(rho) in (FILES[place][0].parent / "provenance.txt").read_text()
    assert all(loader_key(place, x, rho) != key for x in one_bit_changed(sources))
    assert loader_key(place, sources, rho + b" ") != key


def test_the_key_of_the_fcclower_record_is_that_of_the_sources_of_its_commit():
    """The output does not print this key; the provenance names it and the hash of each source."""
    sources, provenance = committed(FCCLOWER_AT, FCCLOWER_SOURCES), (FILES[FCC][0].parent / "provenance.txt").read_text()
    key = printed_key(provenance)
    assert fcclower_key(sources) == key
    for name, data in sources.items():
        assert f"\n{digest(data)}  experiments/{name}\n" in provenance
    assert all(fcclower_key(x) != key for x in one_bit_changed(sources))


def test_the_fresh_run_of_fcclower_computed_every_orbit():
    """One progress line for each of the 511 orbits and for both pairs (a, b)."""
    text = FILES[FCC][0].read_text()
    printed = re.findall(r"^\[(\d+, \d+, \d+)\]: ", text, re.M)
    orbits = [", ".join(map(str, x["j"])) for x in json.loads(FILES[FCC][1].read_text())["proof"]["orbits"]]
    assert sorted(printed) == sorted(orbits) and len(set(orbits)) == 511 and len(re.findall(r"^pair a = ", text, re.M)) == 2


def test_the_older_record_of_fcclower_is_refused():
    """Its run took 8 of 513 results from the log of the pilot: both pairs and the 6 orbits without a progress line, those of the table in
    section 6 of notes/fcc-lower-strip.md. Its checker did not print how many, so the record is refused for not saying it."""
    older = ROOT / "experiments/fcclower/runs/helium-26/output.txt"
    text, bound = older.read_text(), re.compile(r"^PROVEN .*$", re.M)
    assert bound.findall(text) == bound.findall(FILES[FCC][0].read_text()) != []
    printed = re.findall(r'^\{"j": \[(\d+, \d+, \d+)\]', text, re.M)
    orbits = [", ".join(map(str, x["j"])) for x in json.loads(FILES[FCC][1].read_text())["proof"]["orbits"]]
    assert (len(printed), len(set(printed)), len(orbits)) == (505, 505, 511) and set(printed) < set(orbits)
    assert set(orbits) - set(printed) == {"0, 0, 0", "12, 6, 4", "16, 10, 2", "20, 4, 2", "25, 1, 1", "26, 4, 4"}
    assert "8 rows of the pilot (2 kinetic tasks, 6 orbits)" in (older.parent / "provenance.txt").read_text()
    with pytest.raises(decide.InputError, match="the number of results from a log"):
        decide.read(FCC, (older, FILES[FCC][1]))


# --- the command --------------------------------------------------------------------------------------------------------------

def command(*args):
    return subprocess.run([sys.executable, PROGRAM, *map(str, args)], capture_output=True, text=True, cwd="/")


def test_the_command():
    done = command()
    assert done.returncode == 0 and "\nVERIFIED  hcp is lower than fcc in this model by at least 6.230373 " in done.stdout and not done.stderr
    done = command("--hcp-upper", *FILES["hcp-lower"])
    assert done.returncode == 1 and "\nUNKNOWN  " in done.stdout
    done = command("--fcc-lower", *FILES["hcp-lower"], "--hcp-upper", *FILES["fcc-upper"])
    assert done.returncode == 2 and not done.stdout and "fcc-lower needs fcc, this is hcp" in done.stderr
    done = command("--hcp-upper", "/no/such/file", FILES[HCP][1])
    assert done.returncode == 2 and not done.stdout and "/no/such/file" in done.stderr
