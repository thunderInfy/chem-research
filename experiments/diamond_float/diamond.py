"""Self-consistent density and band edges of diamond in reduced Hartree-Fock: Hartree term and GTH-PADE carbon (q4), no exchange, no
correlation. Floats: nothing here is an enclosure, and nothing is a statement about real diamond.

    uv run python experiments/diamond_float/diamond.py run K Q GRID [START]   self-consistent field on the sphere |G| <= K, v cut at Q;
                                                                            GRID: 6, 8, .. or g4 (4^3 Gauss points per tetrahedron)
    uv run python experiments/diamond_float/diamond.py compare LABEL LABEL ..
    uv run python experiments/diamond_float/diamond.py edges LABEL [M]        the line from Gamma to X, and the edges over the mesh M of the wedge (4)
    uv run python experiments/diamond_float/diamond.py tail LABEL
    uv run python experiments/diamond_float/diamond.py columns|R|density ..   as frame.py of ../argon_float, same words

The programs of ../argon_float do the work. This file loads its own copies of them, with the crystal, the scratch folder, the results file and
C2 set for diamond, so that the argon programs of the same process are left as they are. A label is c-K-Q-GRID. Energies in Ry per cell of
two atoms, lengths in bohr. Scratch: $DIAMOND_SCRATCH or /tmp/c0379-diamond.
"""
import fcntl
import importlib.util
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARGON = HERE.parent / "argon_float"


def copies(*names):
    """Fresh copies of programs of ../argon_float that see each other, without a trace in sys.modules."""
    touched = (*names, "gaproute_general_floats", "rhfnonlocal_for_general")
    before, out = {x: sys.modules.pop(x, None) for x in touched}, []
    try:
        for name in names:
            spec = importlib.util.spec_from_file_location(name, ARGON / f"{name}.py")
            sys.modules[name] = module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            out.append(module)
    finally:
        for x, module in before.items():
            sys.modules.pop(x, None)
            if module is not None:
                sys.modules[x] = module
    return out


scf, frame, lemma7 = copies("scf", "frame", "lemma7")
fl = scf.fl
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

lemma7.C2 = 1.8                                                              # a float from the note; the proof is another piece of work
scf.SCRATCH = Path(os.environ.get("DIAMOND_SCRATCH", "/tmp/c0379-diamond"))
scf.RESULTS = HERE / "results.json"


def crystal(name, Q):
    """Diamond with density and potential cut at Q: the atoms at +-(1, 1, 1) a/8, the origin at the centre of a bond."""
    if name != "c":
        raise ValueError("diamond only")
    (A, atoms, N), table = fl.DIAMOND, {fl.C: fl.C_NL}
    c = fl.Crystal(A, atoms, N, Q * Q / 4, Q * Q, table)
    c.name = name
    return c


scf.crystal = crystal
plain = scf.save


def save(section, key, value):
    """`save` of scf.py, one process at a time."""
    scf.SCRATCH.mkdir(exist_ok=True)
    with open(scf.SCRATCH / "results.lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        plain(section, key, value)


scf.save = save


def unit(c):
    """2 pi / a."""
    return 2 * np.pi / (2 * c.A[0, 1])


def levels(s, k, count):
    return s.solve(np.asarray(k, float), count, None, 1e-6)[0][:count]       # a cold start: a symmetry of the last k cannot hide a level


def edges(label, steps=20, m=4):
    """Levels 1 to 6 on Gamma-X, then levels 4 and 5 on the mesh m of the wedge; the lowest point for level 5 is refined without a
    constraint to the line."""
    c, s = scf.load(label)
    m = int(m)
    N, t, begin = c.N, np.linspace(0, 1, steps + 1), time.process_time()
    line = np.array([levels(s, (x * unit(c), 0, 0), N + 2) for x in t])
    points = scf.mesh_points(c, m)[1]
    e = np.array([levels(s, k, N + 1) for k in points])
    i, j = e[:, N - 1].argmax(), e[:, N].argmin()
    x = t[line[:, N].argmin()]
    simplex = [(x - .05, 0, 0), (x + .05, 0, 0), (x, .05, 0), (x, .02, .05)]
    fit = minimize(lambda y: levels(s, y * unit(c), N + 1)[N], simplex[0], method="Nelder-Mead",
                   options=dict(initial_simplex=simplex, xatol=1e-4, fatol=1e-8))
    top = max(e[i, N - 1], line[:, N - 1].max())
    scf.save("edges", label, {
        "line": [dict(x=a, levels=y) for a, y in zip(t.round(4), line)], "mesh": m, "points": len(points),
        "mesh: top": e[i, N - 1], "mesh: top at": points[i] / unit(c), "mesh: next": e[j, N], "mesh: next at": points[j] / unit(c),
        "top": top, "next": fit.fun, "next at": fit.x, "indirect gap": fit.fun - top, "direct gap": (e[:, N] - e[:, N - 1]).min(),
        "CPU s": round(time.process_time() - begin)})


def main(words):
    what, *rest = words or [""]
    if what == "run":
        label = scf.run("c", float(rest[0]), float(rest[1]), rest[2], *rest[3:])
        scf.save("scf", label, scf.summary(label))
    elif what == "compare":
        scf.compare(rest)
    elif what in ("edges", "tail"):
        dict(edges=lambda x, m=4: edges(x, m=m), tail=scf.tail)[what](*rest)
    elif what in ("columns", "R", "density"):
        frame.main(words)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
