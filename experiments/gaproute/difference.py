"""d = e(fcc) - e(hcp) in Ry per atom from the two records of check.py and the ion-ion energy in balls; comparison with other intervals.

    uv run experiments/gaproute/difference.py [fcc.json hcp.json] [--rerun]

e = (E + ion-ion energy of the cell) / atoms. A record is TRUSTED here, not proved: anyone can write a file with other numbers and the right
hashes. That the hashes are those of the certificates and programs in this directory shows only which files a true record belongs to. The
proof is the run of check.py on the two certificates; --rerun does both runs (about 15 minutes) and compares the exact ends. The ion-ion part
is experiments/fcchcp/ion_balls.py, computed here in every run; our older route uses it too, and no hash in a record covers it.
"""
import argparse
import hashlib
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "fcchcp")]
import check  # noqa: E402
import ion_balls  # noqa: E402
from check import decimal  # noqa: E402

ATOMS = {"fcc": 1, "hcp": 2}
PROGRAMS = ("check.py", "core.py")
# Ry per primitive cell. T7b, T7c, T8a, T8b of notes/theorems.md, certified by another route.
CERTIFIED = {"fcc": (Fr("-1.4058228752"), Fr(-424879998805944591829687, 302231454903657293676544)),
             "hcp": (Fr(-106230573391085456874439, 37778931862957161709568), Fr(-849830904673636906664785, 302231454903657293676544))}
CERTIFIED_D = (Fr("6.230373e-6"), Fr("41.750602e-6"))                 # T9c, Ry per atom
# The blind run, in floats, rounded by its author; d in Ry per atom.
FLOATS = {"fcc": (Fr("-1.4058217878"), Fr("-1.4058217866")), "hcp": (Fr("-2.8118584398"), Fr("-2.8118584375"))}
FLOATS_D = (Fr("9.2399e-6"), Fr("9.2423e-6"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, name):
    """The interval of the record of this crystal, after testing that it belongs to the files here."""
    r = json.loads(Path(path).read_text())

    def test(condition, text):
        if not condition:
            raise ValueError(f"{path}: {text}")
    test(r["crystal"] == name, f"the record is not of {name}")
    test(r["certificate_sha256"] == sha(HERE / "certificates" / f"{name}.xz"), "the record is of another certificate")
    test(set(r["program_sha256"]) == set(PROGRAMS), "the record does not name the programs that made it")
    for f in PROGRAMS:
        test(r["program_sha256"][f] == sha(HERE / f), f"{f} has changed since the record was made")
    lo, hi = Fr(r["lower"]), Fr(r["upper"])
    test(lo <= hi, "the ends are in the wrong order")
    test((r["lower_decimal"], r["upper_decimal"]) == (decimal(lo, 14, False), decimal(hi, 14, True)), "the decimals are not those of the ends")
    return lo, hi


def rerun(name):
    """The interval from a run of the checker: this is the proof."""
    data, digest = check.load(HERE / "certificates" / f"{name}.xz")
    print(f"check of certificates/{name}.xz, sha256 {digest}", flush=True)
    out = check.check(data)
    return Fr(out["lower"]), Fr(out["upper"])


def difference(e, ions):
    """Ends of e(fcc) - e(hcp). e: Ry per cell. ions: Ry per atom."""
    f, h = ([e[c][i] / ATOMS[c] + ions[c][i] for i in range(2)] for c in ("fcc", "hcp"))
    return f[0] - h[1], f[1] - h[0]


def meet(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def main(paths, again=False):
    e = {name: read(p, name) for name, p in zip(ATOMS, paths, strict=True)}
    ok = True
    if again:
        for name in ATOMS:
            same = rerun(name) == e[name]
            ok &= same
            print(f"{name}: the run of the checker gives {'exactly the ends of the record' if same else 'OTHER ENDS than the record'}")
    else:
        print("The two records are trusted, not proved here (--rerun runs the checker).")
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
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("records", nargs="*", help="the records of fcc and hcp, in this order")
    p.add_argument("--rerun", action="store_true")
    a = p.parse_args()
    if len(a.records) not in (0, 2):
        p.error("two records, or none for those in results/")
    sys.exit(main(a.records or [HERE / "results" / f"{c}.json" for c in ATOMS], a.rerun))
