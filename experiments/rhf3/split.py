# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Where does the width come from? Vary one cutoff at a time.

    uv run experiments/rhf3/split.py

Every row is a certificate built by make.py from one SCF run at Ecut 80; both bounds are computed by the functions of
check.py, so they are proven for that row. Density term: D(rho_gamma - rho, rho_gamma - rho) / 2. Linear term: Tr(H_rho
gamma) minus the certified lower bound of the linear problem. All cutoffs are in units of (2 pi/a)^2.
"""
import time

import make

REFERENCE = 80
TABLES = {
    "Ecut of the lower bound (rho cut at the same |G|^2, trial state at 80)": [(e, e, 80) for e in (20, 30, 40, 50, 60)],
    "|G|^2 cutoff of rho (Ecut 40, trial state at 80)": [(40, c, 80) for c in (11, 20, 30, 40, 60, 80)],
    "Ecut of the trial state (lower bound at 60, rho cut at 60)": [(60, 60, e) for e in (20, 30, 40, 50, 60)],
}


def main():
    ks, sizes = make.grid(2)
    model = {**make.MODEL, "grid": 2}
    f, states, rho = make.ground_state(model, ks, sizes, REFERENCE)
    for title, rows in TABLES.items():
        print(f"\n{title}\n")
        print("| Ecut | rho cut | trial Ecut | width | density term | linear term | time |\n|---|---|---|---|---|---|---|")
        for ecut, cut, ecut_up in rows:
            t = time.time()
            trial = states if ecut_up == REFERENCE else [f.solve(k, ecut_up) for k in ks]
            _, width, density = make.certificate(model, ks, sizes, (f, trial, rho, ecut_up), ecut, cut)
            print(f"| {ecut} | {cut} | {ecut_up} | {width:.1e} | {density:.1e} | {width - density:.1e} "
                  f"| {time.time() - t:.0f} s |", flush=True)


if __name__ == "__main__":
    main()
