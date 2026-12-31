"""d = e(fcc) - e(hcp) in Ry per atom from the two records of check.py and the ion-ion energy in balls; comparison with other intervals.

    uv run experiments/gaproute/difference.py [results/fcc.json results/hcp.json]

e = (E + ion-ion energy of the cell) / atoms. The records are believed: their numbers are proved by check.py on the certificates whose
hashes they carry, and this program tests that the certificates and programs in this directory have those hashes. The ion-ion part is
experiments/fcchcp/ion_balls.py, which our older route uses too.
"""
import hashlib
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "fcchcp")]
import ion_balls  # noqa: E402
from check import decimal  # noqa: E402

ATOMS = {"fcc": 1, "hcp": 2}
# Ry per primitive cell. T7b, T7c, T8a, T8b of notes/theorems.md, certified by another route.
CERTIFIED = {"fcc": (Fr("-1.4058228752"), Fr(-424879998805944591829687, 302231454903657293676544)),
             "hcp": (Fr(-106230573391085456874439, 37778931862957161709568), Fr(-849830904673636906664785, 302231454903657293676544))}
CERTIFIED_D = (Fr("6.230373e-6"), Fr("41.750602e-6"))                 # T9c, Ry per atom
# The blind run, in floats, rounded by its author; d in Ry per atom.
FLOATS = {"fcc": (Fr("-1.4058217878"), Fr("-1.4058217866")), "hcp": (Fr("-2.8118584398"), Fr("-2.8118584375"))}
FLOATS_D = (Fr("9.2399e-6"), Fr("9.2423e-6"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    """The interval of a record, after testing that it belongs to the files here."""
    r = json.loads(Path(path).read_text())
    name = r["crystal"]
    if r["certificate_sha256"] != sha(HERE / "certificates" / f"{name}.xz"):
        raise ValueError(f"{name}: the record is of another certificate")
    for f, h in r["program_sha256"].items():
        if h != sha(HERE / f):
            raise ValueError(f"{name}: {f} has changed since the record was made")
    return name, (Fr(r["lower"]), Fr(r["upper"]))


def difference(e, ions):
    """Ends of e(fcc) - e(hcp). e: Ry per cell. ions: Ry per atom."""
    f, h = ([e[c][i] / ATOMS[c] + ions[c][i] for i in range(2)] for c in ("fcc", "hcp"))
    return f[0] - h[1], f[1] - h[0]


def meet(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def main(paths):
    e = dict(read(p) for p in paths)
    ok = True
    for name in ATOMS:
        lo, hi = e[name]
        print(f"E({name}) in [{decimal(lo, 13, False)}, {decimal(hi, 13, True)}] Ry per cell; width per atom {float((hi - lo) / ATOMS[name]) * 1e6:.4f} micro-Ry")
        for text, other in (("certified before", CERTIFIED[name]), ("blind run, floats", FLOATS[name])):
            both = meet(e[name], other)
            ok &= both
            print(f"    {text}: [{float(other[0]):.10f}, {float(other[1]):.10f}]: {'overlap' if both else 'DISJOINT'}")
    lo, hi = d = difference(e, ion_balls.enclose())
    print(f"d = e(fcc) - e(hcp) in [{decimal(lo * 10**6, 5, False)}, {decimal(hi * 10**6, 5, True)}] micro-Ry per atom: "
          + ("hcp is lower" if lo > 0 else "fcc is lower" if hi < 0 else "the sign is open"))
    for text, other in (("certified before", CERTIFIED_D), ("blind run, floats", FLOATS_D)):
        both = meet(d, other)
        ok &= both
        print(f"    {text}: [{float(other[0]) * 1e6:.6f}, {float(other[1]) * 1e6:.6f}]: {'overlap' if both else 'DISJOINT'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or [HERE / "results" / f"{c}.json" for c in ATOMS]))
