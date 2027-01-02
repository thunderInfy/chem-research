"""Writes sigma.json, the trial density, from the float program ../nogap_float/nogap.py. Nothing that is proved depends on how it was made:
sodium.py reads integers and checks the form of the file.

    uv run python experiments/nogap_sodium/make_sigma.py [--cutoff 20] [--mesh 16] [--out FILE]

The Fourier coefficients (electrons per cell) of the self-consistent density are averaged over each star of the 48 operations of the cube,
rounded to multiples of 2^-48, and written once per star as [x, y, z, integer] with x >= y >= z >= 0. Coefficients below 2^-44 at the far end
are dropped."""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "nogap_float"))
import nogap  # noqa: E402
import numpy as np  # noqa: E402

BITS = 48


def main(words):
    p = argparse.ArgumentParser()
    p.add_argument("--cutoff", type=float, default=20)
    p.add_argument("--mesh", type=int, default=16)
    p.add_argument("--out", default=str(HERE / "sigma.json"))
    a = p.parse_args(words)
    c = nogap.ground("na", a.cutoff, a.mesh)
    rho = c.rho                                                              # Fourier coefficients already, electrons per cell
    n = np.stack(np.meshgrid(*[np.fft.fftfreq(s, 1 / s).round().astype(int) for s in c.shape], indexing="ij"), -1).reshape(-1, 3)
    m = np.rint(n @ c.B / (2 * np.pi / (4.2906 / nogap.BOHR))).astype(int)    # integer triples with an even sum
    flat = rho.ravel()
    if abs(flat[0] - 1) > 1e-6:
        raise SystemExit(f"sigma_0 = {flat[0]}: one electron per cell expected")
    print(f"electrons {flat[0].real:.12f}, largest imaginary part {abs(flat.imag).max():.1e}")
    rows = {}
    for t, x in zip(np.sort(abs(m), axis=1)[:, ::-1].tolist(), flat.real):
        rows.setdefault(tuple(t), []).append(x)
    spread = max(np.ptp(x) for k, x in rows.items() if sum(t * t for t in k) < 60)
    print(f"largest spread inside a star {spread:.1e}")
    value = {k: round(float(np.mean(x)) * 2**BITS) for k, x in rows.items()}
    last = max(sum(t * t for t in k) for k, x in value.items() if abs(x) >= 16)
    top = range(int(last**0.5) + 1)
    stars = sorted(((x * x + y * y + z * z, x, y, z) for x in top for y in top[:x + 1] for z in top[:y + 1] if (x + y + z) % 2 == 0))
    out = [[x, y, z, value.get((x, y, z), 0)] for s, x, y, z in stars if s <= last]
    out[0][3] = 2**BITS                                                      # one electron, exactly
    made = f"../nogap_float/nogap.py, sodium, cutoff {a.cutoff:g} Ry, mesh {a.mesh}^3, occupations of width 0.005 Ry"
    lines = ",\n  ".join(json.dumps(x) for x in out)
    Path(a.out).write_text(f'{{"made by": {json.dumps(made)},\n "bits": {BITS},\n "stars": [\n  {lines}]}}\n')
    print(f"{len(out)} stars, |m|^2 <= {last}")


if __name__ == "__main__":
    main(sys.argv[1:])
