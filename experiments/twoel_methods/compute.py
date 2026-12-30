"""Energies of H, He, Li+ and H2 (R = 1.4 bohr) with PySCF: every method in every basis of a fixed list. Nothing here is proven or trusted.

    uv run --no-project --with pyscf==2.15.1 --with numpy==2.5.5 --with scipy==1.18.1 \
        python experiments/twoel_methods/compute.py experiments/twoel_methods/results.json

The output holds each energy twice: "energy", rounded to 9 decimals, is the printed number that compare.py judges; "raw" is the float.
A combination that fails keeps its row, with the reason. Two processes with one thread each.
"""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import json
import platform
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy
import pyscf
import scipy
from pyscf import cc, dft, fci, gto, mp, scf
from pyscf.dft import libxc

SYSTEMS = {  # atoms in bohr, charge, spin = number of unpaired electrons
    "H": ("H 0 0 0", 0, 1),
    "He": ("He 0 0 0", 0, 0),
    "Li+": ("Li 0 0 0", 1, 0),
    "H2": ("H 0 0 0; H 0 0 1.4", 0, 0),
}
BASES = [aug + f"cc-pV{x}Z" for aug in ("", "aug-") for x in "DTQ5"]
FUNCTIONALS = {  # name -> PySCF's name; what libxc makes of it is recorded in the output
    "SVWN5": "slater,vwn5",
    "PBE": "pbe,pbe",
    "BLYP": "b88,lyp",
    "B3LYP": "b3lypg",  # VWN_RPA, as in Gaussian
    "PBE0": "pbe0",
    "r2SCAN": "r2scan",
}
METHODS = ["HF", "MP2", "FCI", *FUNCTIONALS]
SCF_TOL, GRADIENT_TOL = 1e-11, 1e-7
GRID, FINER_GRID = (150, 770), (300, 1454)  # radial and angular points per atom, not pruned
FINER_BASIS = "aug-cc-pVTZ"                 # every functional is repeated here with FINER_GRID
FCI_MAX = 120  # orbitals. Beyond, pyscf.fci needs 8 n^4 bytes, 5 GB for the one larger case; CCSD, equal for two electrons, is taken


def run(mf):
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle, mf.verbose = SCF_TOL, GRADIENT_TOL, 200, 0
    if getattr(mf, "_eri", None) is None:
        mf.max_memory = 3000
    mf.kernel()
    return mf


def row(energy, converged, **more):
    if not converged:
        return {"failed": "not converged", "raw": float(energy), **more}
    return {"energy": f"{energy:.9f}", "raw": float(energy), **more}


def kohn_sham(mol, xc, grid):
    mf = (dft.UKS if mol.spin else dft.RKS)(mol)
    mf.xc, mf.grids.atom_grid, mf.grids.prune = xc, grid, None
    run(mf)
    return row(mf.e_tot, mf.converged, cycles=int(mf.cycles), grid=list(grid), electrons_on_grid=float(numpy.sum(
        mf._numint.nr_vxc(mol, mf.grids, mf.xc, mf.make_rdm1(), 0 if not mol.spin else 1)[0])))


def full_ci(mol, mf):
    if mol.nelectron == 1:  # no repulsion: the lowest eigenvalue of the one-electron operator
        return row(scipy.linalg.eigh(mf.get_hcore(), mf.get_ovlp(), eigvals_only=True)[0] + mol.energy_nuc(), True, by="eigenvalue")
    cluster = cc.CCSD(mf)
    cluster.conv_tol, cluster.conv_tol_normt, cluster.max_cycle = 1e-11, 1e-8, 200
    cluster.kernel()
    if mol.nao > FCI_MAX:
        return row(cluster.e_tot, cluster.converged, by="CCSD")
    solver = fci.FCI(mf)
    solver.conv_tol, solver.max_cycle, solver.verbose = 1e-12, 300, 0
    energy, _ = solver.kernel()
    return row(energy, solver.converged, by="pyscf.fci", ccsd=float(cluster.e_tot), ccsd_converged=bool(cluster.converged))


def attempt(function, *args):
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            start = time.time()
            out = function(*args)
        out["seconds"] = round(time.time() - start, 1)
        said = sorted({str(w.message)[:200] for w in caught})
        return out | ({"warnings": said} if said else {})
    except Exception as err:
        return {"failed": f"{type(err).__name__}: {str(err)[:200]}"}


def combination(task):
    """All methods for one system in one basis."""
    name, basis = task
    out = {"system": name, "basis": basis}
    atom, charge, spin = SYSTEMS[name]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mol = gto.M(atom=atom, unit="Bohr", charge=charge, spin=spin, basis=basis, cart=False, verbose=0, max_memory=4000)
    except Exception as err:
        return out | {"rows": {m: {"failed": f"{type(err).__name__}: {err}"} for m in METHODS}}
    overlap = numpy.linalg.eigvalsh(mol.intor("int1e_ovlp"))
    out |= {"orbitals": int(mol.nao), "smallest_overlap_eigenvalue": float(overlap[0])}
    mf = run((scf.UHF if spin else scf.RHF)(mol))
    rows = {"HF": row(mf.e_tot, mf.converged, cycles=int(mf.cycles))}

    def mp2():
        if mol.nelectron == 1:
            return row(mf.e_tot, mf.converged, by="HF: one electron has no correlation energy")
        second = mp.MP2(mf)
        second.kernel()
        return row(second.e_tot, True)
    rows["MP2"] = attempt(mp2)
    rows["FCI"] = attempt(full_ci, mol, mf)
    for method, xc in FUNCTIONALS.items():
        rows[method] = attempt(kohn_sham, mol, xc, GRID)
    out["rows"] = rows
    if basis == FINER_BASIS:
        out["finer_grid"] = {method: attempt(kohn_sham, mol, xc, FINER_GRID) for method, xc in FUNCTIONALS.items()}
    print(name, basis, "done", flush=True)
    return out


def main(path, bases=BASES):
    tasks = [(name, basis) for basis in reversed(bases) for name in SYSTEMS]  # the large ones first
    with ProcessPoolExecutor(2) as pool:
        found = list(pool.map(combination, tasks))
    found.sort(key=lambda x: (list(SYSTEMS).index(x["system"]), BASES.index(x["basis"])))
    out = {
        "versions": {"pyscf": pyscf.__version__, "libxc": libxc.__version__, "numpy": numpy.__version__, "scipy": scipy.__version__,
                     "python": platform.python_version(), "machine": platform.machine()},
        "settings": {"scf_energy_tolerance": SCF_TOL, "scf_gradient_tolerance": GRADIENT_TOL, "grid": GRID, "finer_grid": FINER_GRID,
                     "prune": None, "functions": "spherical", "unit": "bohr, hartree", "date": time.strftime("%Y-%m-%d", time.gmtime())},
        "systems": {name: dict(zip(("atoms", "charge", "unpaired"), x)) for name, x in SYSTEMS.items()},
        "functionals": {m: {"pyscf_name": xc, "libxc": repr(libxc.parse_xc(xc)).replace("np.int32", "")} for m, xc in FUNCTIONALS.items()},
        "combinations": found}
    with open(path, "w") as file:
        json.dump(out, file, indent=1)
        file.write("\n")


if __name__ == "__main__":
    main(sys.argv[1], *([sys.argv[2].split(",")] if len(sys.argv) > 2 else []))
