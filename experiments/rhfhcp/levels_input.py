# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""For levels.jl: one line "h k l W rho" per G to cache/rhfhcp-operator.txt; W in Ry, rho in electrons per cell. No G = 0.

    uv run experiments/rhfhcp/levels_input.py
"""
import kpoint as kp

pot = kp.Potential(kp.read_rho(), far=None)
unit = float(pot.unit)
lines = []
for g, i, s in zip(pot.G.tolist(), pot.orbit.tolist(), pot.sign.tolist()):
    rho = pot.rho.get(pot.orbits[i], 0)
    lines.append(f"{g[0]} {g[1]} {g[2]} {s * pot.rational[i] / 2**kp.WBITS * unit!r} {float(s * rho)!r}")
path = kp.HERE.parents[1] / "cache" / "rhfhcp-operator.txt"
path.write_text("\n".join(lines) + "\n")
print(len(lines), "coefficients to", path.name)
