"""The built wheel contains the certificates and records that programs of the package read, byte for byte."""
import subprocess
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
    assert {f"chemcert/twoel/{x}.py" for x in ("__init__", "he_check", "h2plus_check", "h2_check")} <= set(wheel.namelist())
