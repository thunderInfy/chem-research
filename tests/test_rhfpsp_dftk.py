"""The rules of experiments/rhfpsp/dftk/PLAN.md applied to the stored results of DFTK. Julia is not run here."""
import json
import tomllib
from pathlib import Path

import pytest

HERE = Path(__file__).parents[1] / "experiments" / "rhfpsp"
RESULTS = tomllib.loads((HERE / "dftk" / "results.toml").read_text())
CERTIFICATE = json.loads((HERE / "certificates" / "helium-40.json").read_text())
LOW, HIGH = float(CERTIFICATE["E_low"]), float(CERTIFICATE["E_high"])


def energy(run):
    return RESULTS[run]["energy"]


def test_same_potential_as_the_certificate():
    psp, model = CERTIFICATE["model"]["pseudopotential"], RESULTS["model"]
    assert model["shipped_equals_note"]
    assert [model["shipped_Z"], model["shipped_rloc"]] == [float(psp["Z"]), float(psp["r"])]
    assert model["shipped_cloc_Ha"][:2] == [float(psp["C1"]), float(psp["C2"])]
    assert model["largest_difference_from_formula_1"] < 1e-14
    assert model["V_at_G_0"] == 0


def test_verdict_of_the_plan():
    runs = [r for r in RESULTS.values() if "energy" in r]
    assert len(runs) == 12
    for r in runs:
        assert r["converged"] and r["density_change"] < 1e-10
        assert r["Kinetic"] + r["AtomicLocal"] + r["Hartree"] == pytest.approx(r["energy"], abs=1e-12)

    series = [energy(f"k4_E{cutoff}") for cutoff in (100, 150, 200, 250, 300, 350)]
    steps = [a - b for a, b in zip(series, series[1:])]
    assert all(0 < 2 * b <= a for a, b in zip(steps, steps[1:]))               # the plan's condition for taking the last step as the error left

    parts = [abs(steps[-1]),
             max(abs(energy("k8_E300") - energy("k6_E300")), abs(energy("k8_E300") - energy("k6shifted_E300"))),
             abs(RESULTS["k8_E350"]["energy_change"])]
    assert max(parts) <= 1e-5
    e = sum(parts)
    assert e == pytest.approx(1.72e-7, abs=1e-9)                               # as in the note
    assert abs(energy("k8_E350") - (energy("k8_E300") - steps[-1])) < e        # additivity
    assert LOW < energy("k8_E350") - e and energy("k8_E350") + e < HIGH

    assert energy("control_half_hartree_k4_E300") < LOW - 0.69                 # the wrong Hartree factor is seen
