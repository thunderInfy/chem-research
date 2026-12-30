"""The built wheel contains the certificates and records that programs of the package read, byte for byte."""
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def wheel(tmp_path_factory):
    folder = tmp_path_factory.mktemp("wheel")
    done = subprocess.run(["uv", "build", "--wheel", "--out-dir", str(folder), str(ROOT)], capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stderr
    file, = folder.glob("*.whl")
    with zipfile.ZipFile(file) as archive:
        yield archive


@pytest.mark.parametrize("folder, count", [("crystals", 2), ("twoel/certificates", 5)])
def test_wheel_contains_the_data(wheel, folder, count):
    files = sorted((ROOT / "src" / "chemcert" / folder).glob("*.json"))
    assert len(files) >= count
    assert sorted(x for x in wheel.namelist() if x.startswith(f"chemcert/{folder}/") and x.endswith(".json")) == [
        f"chemcert/{folder}/{file.name}" for file in files]
    for file in files:
        assert wheel.read(f"chemcert/{folder}/{file.name}") == file.read_bytes()


def test_wheel_contains_the_two_electron_checkers(wheel):
    assert {f"chemcert/twoel/{x}.py" for x in ("__init__", "he_check", "h2plus_check", "h2_check", "h2_depth_check", "heh2plus_check", "hehp_check")} <= set(wheel.namelist())


def test_a_claim_is_checked_with_the_unpacked_wheel_alone(wheel, tmp_path):
    """Outside the repository, with the code and the certificates of the wheel. -P and the path keep the source folder out."""
    wheel.extractall(tmp_path / "installed")
    (tmp_path / "claim.json").write_text(json.dumps({
        "system": "Li+", "quantity": "total energy", "energy": "-7.2799", "tolerance": "0.0001", "unit": "Ha",
        "model": "exact nonrelativistic energy, fixed point nuclei"}))

    def python(*arguments):
        return subprocess.run([sys.executable, "-P", *arguments], cwd=tmp_path, env={"PYTHONPATH": str(tmp_path / "installed")}, capture_output=True,
                              text=True, timeout=120)
    where = python("-c", "import chemcert.molecule_claim as m; print(m.__file__, m.he_check.__file__, m.FOLDER, sep='\\n')")
    assert where.returncode == 0 and all(Path(x).is_relative_to(tmp_path / "installed") for x in where.stdout.splitlines()), where
    run = python("-m", "chemcert.molecule_claim", "claim.json")
    assert (run.returncode, run.stderr) == (0, "") and "VERIFIED" in run.stdout.splitlines()
    # The reaction, with the certificates of the wheel. A stated interval replaces the half minute that the checker of HeH+ takes.
    (tmp_path / "claim.json").write_text(json.dumps({
        "system": "HeH+", "R_bohr": "1.46", "quantity": "reaction energy He + H+ -> HeH+ at this R", "energy": "-0.075", "tolerance": "0.001", "unit": "Ha",
        "model": "exact nonrelativistic energy, fixed point nuclei"}))
    run = python("-c", """if True:
        import sys
        from fractions import Fraction
        import chemcert.molecule_claim as m
        m.hehp_check.interval = lambda certificate: (Fraction("-2.979001498"), Fraction("-2.978704196"))
        sys.argv[1:] = ["claim.json"]
        print(m.hehp_check.__file__)
        sys.exit(m.main())""")
    file, *lines = run.stdout.splitlines()
    assert (run.returncode, run.stderr) == (0, "") and "VERIFIED" in lines and Path(file).is_relative_to(tmp_path / "installed")
