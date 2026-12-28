# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""What levels.jl needs from our side, written to cache/levels-input.toml: the density of the certificate, the W that kpoint.py forms
from it, and the two proven intervals from a log of `check.py trial`.

    uv run experiments/rhfpsp/dftk/levels_input.py LOG
"""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent))
import kpoint  # noqa: E402

cert = json.loads((HERE.parent / "certificates" / "helium-40.json").read_text())
model, proof = cert["model"], cert["proof"]
rho = {tuple(map(int, G.split())): Fr(int(x), 2**proof["rho"]["bits"]) for G, x in proof["rho"]["coefficients"].items()}
pot = kpoint.Potential(rho, model["a_bohr"], model["pseudopotential"], proof["g2"], far=None)

intervals = {}
for line in Path(sys.argv[1]).read_text().splitlines():
    entry = json.loads(line)
    intervals[tuple(entry["task"][1])] = [float(Fr(entry["out"][end])) for end in "lu"]

out = [f"g2 = {proof['g2']}", f"interval_at_1_half_0 = {intervals[40, 20, 0]}", f"interval_at_L = {intervals[20, 20, 20]}",
       f"G = {[list(G) for G in pot.orbits]}",                                 # one per orbit, in units of 2 pi/a, without G = 0
       f"rho = {[float(rho.get(G, 0)) for G in pot.orbits]}",                  # electrons per cell; rho_0 = 2
       f"W = {[float((x * pot.unit).mid()) for x in pot.W_ball]}"]             # Ry
(HERE / "cache").mkdir(exist_ok=True)
(HERE / "cache" / "levels-input.toml").write_text("\n".join(out) + "\n")
print(len(pot.orbits), "orbits,", len(pot.G), "coefficients; delta =", float(pot.delta) * float(pot.unit), "Ry")
